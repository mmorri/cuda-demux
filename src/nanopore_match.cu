#include "nanopore_match.h"
#include "common.h"

#include <chrono>
#include <cuda_runtime.h>
#include <stdexcept>

namespace nanopore {
namespace {

void check(cudaError_t result, const char* operation) {
    if (result != cudaSuccess) {
        throw std::runtime_error(std::string(operation) + ": " + cudaGetErrorString(result));
    }
}

// Adds the time since the previous lap to one phase.
class Lap {
public:
    explicit Lap(bool on) : on_(on), last_(std::chrono::steady_clock::now()) {}
    void operator()(double& phase) {
        if (!on_) return;
        const auto now = std::chrono::steady_clock::now();
        phase += std::chrono::duration<double>(now - last_).count();
        last_ = now;
    }

private:
    bool on_;
    std::chrono::steady_clock::time_point last_;
};

struct Hit {
    int score;
    int sample;  // -1 for no unique best hit
};

__device__ void consider(Hit& best, Hit candidate) {
    if (candidate.score < best.score) best = candidate;
    else if (candidate.score == best.score && candidate.sample != best.sample) best.sample = -1;
}

// Scores above max_edits never win or tie below, so they need not be exact.
__device__ int barcode_score(const char* end, int length, const Barcode& barcode, int max_edits) {
    const int f = bounded_distance(end, length, barcode.forward, barcode.length, max_edits);
    return f == 0 ? 0 : min(f, bounded_distance(end, length, barcode.reverse, barcode.length, max_edits));
}

// Demultiplexing runs as two flat kernels. A block per read left most of the
// device idle with a small panel and made every thread search four windows
// in turn. First, one thread per (read, barcode, end) scores a barcode in
// both orientations.
constexpr int flat_threads = 256;
__global__ void score_kernel(const ReadEnds* reads, const Barcode* panel, int samples, long long total,
                             int max_edits, unsigned char* scores) {
    const long long index = static_cast<long long>(blockIdx.x) * flat_threads + threadIdx.x;
    if (index >= total) return;
    const long long pair = index / 2;
    const ReadEnds& read = reads[pair / samples];
    const bool rear = index & 1;
    scores[index] = rear && !read.has_separate_rear ? no_match : static_cast<unsigned char>(
        barcode_score(rear ? read.rear : read.front, read.length, panel[pair % samples], max_edits));
}

// Then one thread per read keeps the unique best barcode of each end.
__global__ void assign_kernel(const unsigned char* scores, int samples, int reads, int max_edits, int* result) {
    const int read = blockIdx.x * flat_threads + threadIdx.x;
    if (read >= reads) return;
    const unsigned char* score = scores + static_cast<long long>(read) * samples * 2;
    Hit front{max_edits + 1, -1}, rear = front;
    for (int i = 0; i < samples; ++i) {
        consider(front, {score[2 * i], i});
        consider(rear, {score[2 * i + 1], i});
    }
    int sample = front.score <= max_edits ? front.sample : rear.sample;
    if (rear.score <= max_edits && rear.sample != sample) sample = -1;
    result[read] = sample;
}

// Tagging: one thread per (read, barcode, slot); no arbitration between barcodes.
__global__ void tag_kernel(const ReadEnds* reads, const Barcode* panel, const int* windows,
                    int samples, long long total, bool forward_only, int max_edits, TagSlot* result) {
    const long long index = static_cast<long long>(blockIdx.x) * flat_threads + threadIdx.x;
    if (index >= total) return;
    const long long pair = index / tag_slots;
    const int sample = static_cast<int>(pair % samples);
    result[index] = tag_slot(reads[pair / samples], panel[sample], windows[sample],
                             static_cast<int>(index % tag_slots), forward_only, max_edits);
}

}  // namespace

struct Matcher::Buffers {
    Barcode* panel = nullptr;
    ReadEnds* reads = nullptr;
    int* result = nullptr;
    int* windows = nullptr;
    unsigned char* scores = nullptr;
    TagSlot* slots = nullptr;
    int samples = 0;
    int capacity = 0;
    bool timing = false;
    Matcher::Times times;

    ~Buffers() {
        cudaFree(slots);
        cudaFree(scores);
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

void Matcher::set_timing(bool on) { buffers_->timing = on; }
const Matcher::Times& Matcher::times() const { return buffers_->times; }

std::vector<int> Matcher::classify(const std::vector<ReadEnds>& ends, int max_edits) {
    if (ends.empty()) return {};
    const size_t per_read = static_cast<size_t>(buffers_->samples) * 2;
    if (!buffers_->scores) {
        check(cudaMalloc(&buffers_->scores, buffers_->capacity * per_read), "allocating barcode scores");
    }
    Lap lap(buffers_->timing);
    check(cudaMemcpy(buffers_->reads, ends.data(), ends.size() * sizeof(ReadEnds),
                     cudaMemcpyHostToDevice), "copying read ends");
    lap(buffers_->times.copy_in);
    const int reads = static_cast<int>(ends.size());
    const long long total = static_cast<long long>(per_read) * reads;
    score_kernel<<<static_cast<unsigned>((total + flat_threads - 1) / flat_threads), flat_threads>>>(
        buffers_->reads, buffers_->panel, buffers_->samples, total, max_edits, buffers_->scores);
    check(cudaGetLastError(), "launching Nanopore barcode matcher");
    assign_kernel<<<(reads + flat_threads - 1) / flat_threads, flat_threads>>>(
        buffers_->scores, buffers_->samples, reads, max_edits, buffers_->result);
    check(cudaGetLastError(), "launching Nanopore barcode assignment");
    if (buffers_->timing) check(cudaDeviceSynchronize(), "running Nanopore barcode matcher");
    lap(buffers_->times.kernel);
    std::vector<int> result(ends.size());
    check(cudaMemcpy(result.data(), buffers_->result, result.size() * sizeof(int),
                     cudaMemcpyDeviceToHost), "reading barcode assignments");
    lap(buffers_->times.copy_out);
    return result;
}

void Matcher::tag(const std::vector<ReadEnds>& ends, bool forward_only, int max_edits,
                  std::vector<TagSlot>& slots) {
    const size_t per_read = static_cast<size_t>(buffers_->samples) * tag_slots;
    slots.resize(ends.size() * per_read);
    if (ends.empty()) return;
    if (!buffers_->slots) {
        check(cudaMalloc(&buffers_->slots, buffers_->capacity * per_read * sizeof(TagSlot)),
              "allocating barcode tags");
    }
    Lap lap(buffers_->timing);
    check(cudaMemcpy(buffers_->reads, ends.data(), ends.size() * sizeof(ReadEnds),
                     cudaMemcpyHostToDevice), "copying read ends");
    lap(buffers_->times.copy_in);
    const long long total = static_cast<long long>(slots.size());
    tag_kernel<<<static_cast<unsigned>((total + flat_threads - 1) / flat_threads), flat_threads>>>(
        buffers_->reads, buffers_->panel, buffers_->windows, buffers_->samples, total,
        forward_only, max_edits, buffers_->slots);
    check(cudaGetLastError(), "launching Nanopore barcode tagger");
    if (buffers_->timing) check(cudaDeviceSynchronize(), "running Nanopore barcode tagger");
    lap(buffers_->times.kernel);
    check(cudaMemcpy(slots.data(), buffers_->slots, slots.size() * sizeof(TagSlot),
                     cudaMemcpyDeviceToHost), "reading barcode tags");
    lap(buffers_->times.copy_out);
}

}  // namespace nanopore
