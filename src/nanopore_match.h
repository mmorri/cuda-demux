#pragma once

#include <cstdint>
#include <memory>
#include <string>
#include <vector>

namespace nanopore {

constexpr int end_window = 150;
constexpr int max_barcode_length = 64;

struct ReadEnds {
    char front[end_window];
    char rear[end_window];
    int length;
    bool has_separate_rear;
};

class Matcher {
public:
    Matcher(const std::vector<std::string>& barcodes, int capacity, int device);
    ~Matcher();
    // Returns the zero-based barcode index, or -1 for an unclassified read.
    std::vector<int> classify(const std::vector<ReadEnds>& ends, int max_edits);

private:
    struct Buffers;
    std::unique_ptr<Buffers> buffers_;
};

}  // namespace nanopore
