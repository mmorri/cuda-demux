#include "nanopore_match.h"
#include "common.h"

#include <cuda_runtime.h>
#include <stdexcept>

namespace nanopore {
namespace {

void check(cudaError_t result, const char* operation) {
    if (result != cudaSuccess) {
        throw std::runtime_error(std::string(operation) + ": " + cudaGetErrorString(result));
    }
}

__host__ __device__ int base_index(char c) {
    switch (c) {
        case 'A': case 'a': return 0;
        case 'C': case 'c': return 1;
        case 'G': case 'g': return 2;
        case 'T': case 't': return 3;
        default: return 4;
    }
}

struct Barcode {
    uint64_t forward[5]{};
    uint64_t reverse[5]{};
    int length;
};

// Myers' bit-vector Levenshtein recurrence. The zero shifted into positive
// below gives free leading text (alignment to any substring of this end).
__device__ int distance(const char* text, int n, const uint64_t* masks, int length) {
    uint64_t positive = ~uint64_t{0}, negative = 0;
    const uint64_t last = uint64_t{1} << (length - 1);
    int score = length, best = length;
    for (int i = 0; i < n && best != 0; ++i) {
        const uint64_t equal = masks[base_index(text[i])];
        const uint64_t vertical = equal | negative;
        const uint64_t horizontal = (((equal & positive) + positive) ^ positive) | equal;
        uint64_t plus = negative | ~(horizontal | positive);
        uint64_t minus = positive & horizontal;
        score += ((plus & last) != 0) - ((minus & last) != 0);
        best = min(best, score);
        plus <<= 1;
        minus <<= 1;
        positive = minus | ~(vertical | plus);
        negative = plus & vertical;
    }
    return best;
}

struct Hit {
    int score;
    int sample;  // -1 for no unique best hit
};

__device__ void consider(Hit& best, Hit candidate) {
    if (candidate.score < best.score) best = candidate;
    else if (candidate.score == best.score && candidate.sample != best.sample) best.sample = -1;
}

__device__ int barcode_score(const char* end, int length, const Barcode& barcode) {
    const int f = distance(end, length, barcode.forward, barcode.length);
    return f == 0 ? 0 : min(f, distance(end, length, barcode.reverse, barcode.length));
}

constexpr int threads = 64;
__global__ void match(const ReadEnds* reads, const Barcode* panel, int samples,
                      int max_edits, int* result) {
    const ReadEnds& read = reads[blockIdx.x];
    Hit front{max_edits + 1, -1}, rear = front;
    for (int i = threadIdx.x; i < samples; i += threads) {
        consider(front, {barcode_score(read.front, read.length, panel[i]), i});
        if (read.has_separate_rear) {
            consider(rear, {barcode_score(read.rear, read.length, panel[i]), i});
        }
    }
    __shared__ Hit front_hits[threads], rear_hits[threads];
    front_hits[threadIdx.x] = front;
    rear_hits[threadIdx.x] = rear;
    __syncthreads();
    if (threadIdx.x == 0) {
        for (int i = 1; i < threads; ++i) {
            consider(front, front_hits[i]);
            consider(rear, rear_hits[i]);
        }
        int sample = front.score <= max_edits ? front.sample : rear.sample;
        if (rear.score <= max_edits && rear.sample != sample) sample = -1;
        result[blockIdx.x] = sample;
    }
}

}  // namespace

struct Matcher::Buffers {
    Barcode* panel = nullptr;
    ReadEnds* reads = nullptr;
    int* result = nullptr;
    int samples = 0;

    ~Buffers() {
        cudaFree(result);
        cudaFree(reads);
        cudaFree(panel);
    }
};

Matcher::Matcher(const std::vector<std::string>& barcodes, int capacity, int device)
    : buffers_(std::make_unique<Buffers>()) {
    check(cudaSetDevice(device), "selecting Nanopore CUDA device");
    std::vector<Barcode> panel(barcodes.size());
    for (size_t i = 0; i < panel.size(); ++i) {
        auto& b = panel[i];
        b.length = static_cast<int>(barcodes[i].size());
        const auto reverse = SampleInfo::reverseComplement(barcodes[i]);
        for (int j = 0; j < b.length; ++j) {
            b.forward[base_index(barcodes[i][j])] |= uint64_t{1} << j;
            b.reverse[base_index(reverse[j])] |= uint64_t{1} << j;
        }
    }
    buffers_->samples = static_cast<int>(panel.size());
    const size_t bytes = panel.size() * sizeof(Barcode);
    check(cudaMalloc(&buffers_->panel, bytes), "allocating barcode panel");
    check(cudaMemcpy(buffers_->panel, panel.data(), bytes, cudaMemcpyHostToDevice), "copying barcode panel");
    check(cudaMalloc(&buffers_->reads, capacity * sizeof(ReadEnds)), "allocating read ends");
    check(cudaMalloc(&buffers_->result, capacity * sizeof(int)), "allocating barcode assignments");
}

Matcher::~Matcher() = default;

std::vector<int> Matcher::classify(const std::vector<ReadEnds>& ends, int max_edits) {
    check(cudaMemcpy(buffers_->reads, ends.data(), ends.size() * sizeof(ReadEnds),
                     cudaMemcpyHostToDevice), "copying read ends");
    match<<<ends.size(), threads>>>(buffers_->reads, buffers_->panel, buffers_->samples,
                                    max_edits, buffers_->result);
    check(cudaGetLastError(), "launching Nanopore barcode matcher");
    std::vector<int> result(ends.size());
    check(cudaMemcpy(result.data(), buffers_->result, result.size() * sizeof(int),
                     cudaMemcpyDeviceToHost), "reading barcode assignments");
    return result;
}

}  // namespace nanopore
