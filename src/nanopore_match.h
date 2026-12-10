#pragma once

#include <cstdint>
#include <memory>
#include <string>
#include <vector>

#ifdef __CUDACC__
#define NANOPORE_HOST_DEVICE __host__ __device__
#else
#define NANOPORE_HOST_DEVICE
#endif

namespace nanopore {

constexpr int end_window = 150;
constexpr int max_barcode_length = 64;

struct ReadEnds {
    char front[end_window];
    char rear[end_window];
    int length;
    bool has_separate_rear;
};

// Tagging mode: every barcode is searched on its own at both read ends and in
// both orientations, so one read can carry several barcodes. Slot order per
// (read, barcode): front/forward, front/reverse, rear/forward, rear/reverse.
constexpr int tag_slots = 4;
constexpr unsigned char no_match = 255;

struct TagSlot {
    // Best edit distance in this window when it is within the run's limit;
    // otherwise some value above the limit, no_match if not searched.
    unsigned char edits;
    unsigned char end;    // 1-based window offset of the last base of the leftmost best match
};

struct Barcode {
    uint64_t forward[5]{};
    uint64_t reverse[5]{};
    int length = 0;
};

NANOPORE_HOST_DEVICE inline int base_index(char c) {
    switch (c) {
        case 'A': case 'a': return 0;
        case 'C': case 'c': return 1;
        case 'G': case 'g': return 2;
        case 'T': case 't': return 3;
        default: return 4;
    }
}

// Bit masks of an ACGT barcode and of its reverse complement.
inline Barcode encode_barcode(const std::string& sequence) {
    Barcode b;
    b.length = static_cast<int>(sequence.size());
    for (int j = 0; j < b.length; ++j) {
        const int base = base_index(sequence[j]);
        b.forward[base] |= uint64_t{1} << j;
        if (base < 4) b.reverse[3 - base] |= uint64_t{1} << (b.length - 1 - j);
    }
    return b;
}

// Myers' bit-vector Levenshtein recurrence. The zero shifted into positive
// below gives free leading text (alignment to any substring of this end).
// With end set, it receives the 1-based offset of the last text base of the
// leftmost best match (unchanged when no prefix of the text improves on the
// barcode length).
NANOPORE_HOST_DEVICE inline int distance(const char* text, int n, const uint64_t* masks,
                                         int length, int* end = nullptr) {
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
        if (score < best) {
            best = score;
            if (end) *end = i + 1;
        }
        plus <<= 1;
        minus <<= 1;
        positive = minus | ~(vertical | plus);
        negative = plus & vertical;
    }
    return best;
}

// Prefilter. A barcode within max_edits of some substring of the text leaves
// at least one of max_edits + 1 consecutive pieces of the barcode unchanged in
// it (pigeonhole). A Shift-And scan for the pieces costs a fraction of the
// recurrence above and rules out most texts that hold no match.
NANOPORE_HOST_DEVICE inline bool may_match(const char* text, int n, const uint64_t* masks,
                                           int length, int max_edits) {
    const int pieces = max_edits + 1;
    uint64_t starts = 0, ends = 0;
    for (int p = 0; p < pieces; ++p) {
        starts |= uint64_t{1} << (p * length / pieces);
        ends |= uint64_t{1} << ((p + 1) * length / pieces - 1);
    }
    uint64_t state = 0, seen = 0;
    for (int i = 0; i < n; ++i) {
        state = ((state << 1) | starts) & masks[base_index(text[i])];
        seen |= state;
    }
    return (seen & ends) != 0;
}

// distance() when it can be within max_edits; otherwise the barcode length,
// which is above max_edits for every accepted panel.
NANOPORE_HOST_DEVICE inline int bounded_distance(const char* text, int n, const uint64_t* masks,
                                                 int length, int max_edits, int* end = nullptr) {
    return may_match(text, n, masks, length, max_edits) ? distance(text, n, masks, length, end) : length;
}

// One tagging slot. The front window is the first min(read, window) bases and
// the rear window the last ones; a read that fits in the window is searched
// once, as the front.
NANOPORE_HOST_DEVICE inline TagSlot tag_slot(const ReadEnds& read, const Barcode& barcode, int window,
                                             int slot, bool forward_only, int max_edits) {
    TagSlot out{no_match, 0};
    const bool reverse = slot & 1, rear = slot & 2;
    if (reverse && forward_only) return out;
    const int n = read.length < window ? read.length : window;
    const char* text = read.front;
    if (rear) {
        if (read.has_separate_rear) text = read.rear + (read.length - n);
        else if (read.length > n) text = read.front + (read.length - n);
        else return out;
    }
    int end = 0;
    const int edits = bounded_distance(text, n, reverse ? barcode.reverse : barcode.forward,
                                       barcode.length, max_edits, &end);
    out.edits = static_cast<unsigned char>(edits);
    out.end = static_cast<unsigned char>(end);
    return out;
}

class Matcher {
public:
    // windows: per-barcode search window for tag(); empty means end_window for all.
    Matcher(const std::vector<std::string>& barcodes, int capacity, int device,
            const std::vector<int>& windows = {});
    ~Matcher();
    // Returns the zero-based barcode index, or -1 for an unclassified read.
    std::vector<int> classify(const std::vector<ReadEnds>& ends, int max_edits);
    // Fills ends.size() * barcodes * tag_slots results, read by read.
    void tag(const std::vector<ReadEnds>& ends, bool forward_only, int max_edits,
             std::vector<TagSlot>& slots);

    // Wall seconds per GPU phase. Timing waits for each kernel to finish, so
    // that it is not charged to the copy that follows; off by default.
    struct Times { double copy_in = 0, kernel = 0, copy_out = 0; };
    void set_timing(bool on);
    const Times& times() const;

private:
    struct Buffers;
    std::unique_ptr<Buffers> buffers_;
};

}  // namespace nanopore
