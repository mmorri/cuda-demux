// One block owns a window, one thread owns a destination 4-mer. The CRF
// recurrence runs across frames inside the block, including the reverse pass.
#include <cuda_fp16.h>
#include <stdint.h>

namespace {
__device__ float block_max(float x, float* warps) {
    const int lane = threadIdx.x % 32;
    const int warp = threadIdx.x / 32;
    for (int delta = 16; delta; delta >>= 1)
        x = fmaxf(x, __shfl_down_sync(0xffffffff, x, delta));
    if (lane == 0) warps[warp] = x;
    __syncthreads();
    if (warp == 0) {
        x = lane < 8 ? warps[lane] : -INFINITY;
        for (int delta = 4; delta; delta >>= 1)
            x = fmaxf(x, __shfl_down_sync(0xffffffff, x, delta));
        if (lane == 0) warps[0] = x;
    }
    __syncthreads();
    return warps[0];
}
}  // namespace

extern "C" __global__ void pod5_traceback(const __half* scores, int frames, const int64_t* lengths,
                                         const int64_t* begin, const int64_t* end,
                                         uint8_t* moves, uint8_t* calls, float* errors) {
    __shared__ float value[256], maxima[8];
    __shared__ int final_state, source, emitted;
    const int s = threadIdx.x;
    const int window = blockIdx.x;
    const int length = lengths[window] < frames ? int(lengths[window]) : frames;
    const int first = begin[window], last = end[window];
    value[s] = 0;
    if (s == 0) final_state = 256;
    __syncthreads();

    for (int t = 0; t < length; ++t) {
        const size_t frame = size_t(t) * gridDim.x + window;
        const __half* row = scores + (frame * 256 + s) * 4;
        float best = value[s] + 2.0f;
        uint8_t move = 0;
        for (int b = 0; b < 4; ++b) {
            const float step = value[s / 4 + 64 * b] + __half2float(row[b]);
            if (step > best) { best = step; move = b + 1; }
        }
        moves[frame * 256 + s] = move;
        const float peak = block_max(best, maxima);
        value[s] = best - peak;
        __syncthreads();
    }
    // argmax takes the lowest state on a tie.
    if (value[s] == 0) atomicMin(&final_state, s);
    value[s] = 0;
    __syncthreads();

    int path = final_state;
    for (int t = length - 1; t >= 0; --t) {
        const size_t frame = size_t(t) * gridDim.x + window;
        const __half* row = scores + frame * 1024;
        if (s == 0) {
            const int move = moves[frame * 256 + path];
            emitted = path % 4;
            if (move) path = path / 4 + 64 * (move - 1);
            source = move && first <= t && t < last ? path : -1;
            calls[frame] = source < 0 ? 4 : emitted;
        }

        float w[4];
        for (int b = 0; b < 4; ++b) {
            const int dest = 4 * (s % 64) + b;
            w[b] = __half2float(row[4 * dest + s / 64]) + value[dest];
        }
        const float peak = fmaxf(fmaxf(w[0], w[1]), fmaxf(w[2], w[3]));
        for (float& v : w) v = expf(v - peak);
        const float sum = (w[0] + w[1]) + (w[2] + w[3]);
        const float step = peak + logf(sum), stay = value[s] + 2.0f;
        const float behind = fmaxf(step, stay) + log1pf(expf(-fabsf(step - stay)));
        const float norm = block_max(behind, maxima);
        if (s == source) errors[frame] = 1.0f - w[emitted] / sum;
        value[s] = behind - norm;
        __syncthreads();
    }
}
