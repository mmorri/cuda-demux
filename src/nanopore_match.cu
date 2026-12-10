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

// Tagging: one thread per (read, barcode, slot); no arbitration between barcodes.
constexpr int tag_threads = 256;
__global__ void tag_kernel(const ReadEnds* reads, const Barcode* panel, const int* windows,
                    int samples, long long total, bool forward_only, TagSlot* result) {
    const long long index = static_cast<long long>(blockIdx.x) * tag_threads + threadIdx.x;
    if (index >= total) return;
    const long long pair = index / tag_slots;
    const int sample = static_cast<int>(pair % samples);
    result[index] = tag_slot(reads[pair / samples], panel[sample], windows[sample],
                             static_cast<int>(index % tag_slots), forward_only);
}

}  // namespace

struct Matcher::Buffers {
    Barcode* panel = nullptr;
    ReadEnds* reads = nullptr;
    int* result = nullptr;
    int* windows = nullptr;
    TagSlot* slots = nullptr;
    int samples = 0;
    int capacity = 0;

    ~Buffers() {
        cudaFree(slots);
        cudaFree(windows);
        cudaFree(result);
        cudaFree(reads);
        cudaFree(panel);
    }
};

Matcher::Matcher(const std::vector<std::string>& barcodes, int capacity, int device,
                 const std::vector<int>& windows)
    : buffers_(std::make_unique<Buffers>()) {
    check(cudaSetDevice(device), "selecting Nanopore CUDA device");
    std::vector<Barcode> panel(barcodes.size());
    for (size_t i = 0; i < panel.size(); ++i) panel[i] = encode_barcode(barcodes[i]);
    buffers_->samples = static_cast<int>(panel.size());
    buffers_->capacity = capacity;
    const size_t bytes = panel.size() * sizeof(Barcode);
    check(cudaMalloc(&buffers_->panel, bytes), "allocating barcode panel");
    check(cudaMemcpy(buffers_->panel, panel.data(), bytes, cudaMemcpyHostToDevice), "copying barcode panel");
    check(cudaMalloc(&buffers_->reads, capacity * sizeof(ReadEnds)), "allocating read ends");
    check(cudaMalloc(&buffers_->result, capacity * sizeof(int)), "allocating barcode assignments");
    std::vector<int> search(panel.size(), end_window);
    for (size_t i = 0; i < windows.size() && i < search.size(); ++i) search[i] = windows[i];
    check(cudaMalloc(&buffers_->windows, search.size() * sizeof(int)), "allocating barcode windows");
    check(cudaMemcpy(buffers_->windows, search.data(), search.size() * sizeof(int),
                     cudaMemcpyHostToDevice), "copying barcode windows");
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

void Matcher::tag(const std::vector<ReadEnds>& ends, bool forward_only, std::vector<TagSlot>& slots) {
    const size_t per_read = static_cast<size_t>(buffers_->samples) * tag_slots;
    slots.resize(ends.size() * per_read);
    if (ends.empty()) return;
    if (!buffers_->slots) {
        check(cudaMalloc(&buffers_->slots, buffers_->capacity * per_read * sizeof(TagSlot)),
              "allocating barcode tags");
    }
    check(cudaMemcpy(buffers_->reads, ends.data(), ends.size() * sizeof(ReadEnds),
                     cudaMemcpyHostToDevice), "copying read ends");
    const long long total = static_cast<long long>(slots.size());
    tag_kernel<<<static_cast<unsigned>((total + tag_threads - 1) / tag_threads), tag_threads>>>(
        buffers_->reads, buffers_->panel, buffers_->windows, buffers_->samples, total,
        forward_only, buffers_->slots);
    check(cudaGetLastError(), "launching Nanopore barcode tagger");
    check(cudaMemcpy(slots.data(), buffers_->slots, slots.size() * sizeof(TagSlot),
                     cudaMemcpyDeviceToHost), "reading barcode tags");
}

}  // namespace nanopore
