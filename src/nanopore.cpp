#include "nanopore.h"
#include "nanopore_match.h"
#include "pod5_input.h"
#include "common.h"

#include <algorithm>
#include <array>
#include <cerrno>
#include <cctype>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <string>
#include <unordered_set>
#include <utility>
#include <vector>

#include <fcntl.h>
#include <unistd.h>
#include <zlib.h>

namespace fs = std::filesystem;
namespace {

struct Panel {
    std::vector<std::string> names;
    std::vector<std::string> sequences;
};

Panel load_panel(const fs::path& path, int max_edits) {
    std::ifstream in(path);
    if (!in) throw std::runtime_error("Cannot open barcode FASTA: " + path.string());
    Panel panel;
    std::unordered_set<std::string> names, sequences;
    std::string line;
    while (std::getline(in, line)) {
        if (!line.empty() && line.back() == '\r') line.pop_back();
        if (line.empty()) continue;
        if (line.front() == '>') {
            auto name = line.substr(1, line.find_first_of(" \t", 1) - 1);
            const auto bad = name.find_first_not_of("abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789_-.");
            if (name.empty() || name.front() == '.' || bad != std::string::npos ||
                name == "unclassified" || !names.insert(name).second) {
                throw std::runtime_error("Invalid, reserved or duplicate barcode FASTA ID: " + name);
            }
            panel.names.push_back(name);
            panel.sequences.emplace_back();
        } else {
            if (panel.names.empty()) throw std::runtime_error("Expected a barcode FASTA header starting with '>'");
            auto& seq = panel.sequences.back();
            for (char c : line) {
                if (c == ' ' || c == '\t') continue;
                if (c >= 'a' && c <= 'z') c = static_cast<char>(c - 'a' + 'A');
                if (c != 'A' && c != 'C' && c != 'G' && c != 'T')
                    throw std::runtime_error("Non-ACGT barcode in " + panel.names.back());
                seq.push_back(c);
            }
            if (seq.size() > nanopore::max_barcode_length)
                throw std::runtime_error("Barcode exceeds 64 bases: " + panel.names.back());
        }
    }
    if (in.bad()) throw std::runtime_error("Error reading barcode FASTA: " + path.string());
    if (panel.names.empty()) throw std::runtime_error("Empty barcode FASTA");
    for (size_t i = 0; i < panel.names.size(); ++i) {
        const auto& seq = panel.sequences[i];
        if (seq.size() <= static_cast<size_t>(max_edits))
            throw std::runtime_error("Barcode length must exceed --barcode-edits: " + panel.names[i]);
        if (!sequences.insert(std::min(seq, SampleInfo::reverseComplement(seq))).second)
            throw std::runtime_error("Duplicate barcode sequence or reverse complement: " + panel.names[i]);
    }
    return panel;
}

bool is_fastq_path(const fs::path& path) {
    auto name = path.filename().string();
    std::transform(name.begin(), name.end(), name.begin(), [](unsigned char c) { return std::tolower(c); });
    fs::path lower(name);
    if (lower.extension() == ".gz") lower = lower.stem();
    return lower.extension() == ".fastq" || lower.extension() == ".fq";
}

std::vector<fs::path> input_files(const fs::path& input) {
    if (fs::is_regular_file(input)) return {input};
    if (!fs::is_directory(input)) throw std::runtime_error("Cannot open FASTQ input: " + input.string());
    std::vector<fs::path> files;
    for (const auto& entry : fs::directory_iterator(input)) {
        if (is_fastq_path(entry.path()) && entry.is_regular_file())
            files.push_back(entry.path());
    }
    if (files.empty()) throw std::runtime_error("No FASTQ files in " + input.string() + "; for POD5, supply --model");
    std::sort(files.begin(), files.end());
    return files;
}

struct Record {
    std::string header, sequence, plus, quality;
    size_t bytes() const { return header.size() + sequence.size() + plus.size() + quality.size() + 4; }
};

class FastqInputError : public std::runtime_error {
public:
    using std::runtime_error::runtime_error;
};

// zlib transparently reads gzip members and plain files. Scan chunks so an
// ultra-long read can span buffers without a fixed line limit.
class FastqInput {
public:
    FastqInput(const fs::path& path, gzFile file) : path_(path), file_(file) {
        if (!file_) throw std::runtime_error("Cannot open FASTQ: " + path_);
    }
    ~FastqInput() { gzclose(file_); }

    bool next(Record& r) {
        if (!line(r.header)) return false;
        ++record_;
        if (r.header.size() < 2 || r.header[0] != '@' ||
            !line(r.sequence) || r.sequence.empty() || !line(r.plus) || r.plus.empty() || r.plus[0] != '+' ||
            !line(r.quality) || r.quality.size() != r.sequence.size()) {
            throw FastqInputError("Invalid four-line FASTQ record " + std::to_string(record_) + " in " + path_);
        }
        return true;
    }

private:
    bool line(std::string& s) {
        s.clear();
        while (true) {
            if (pos_ == count_) {
                const int n = gzread(file_, buffer_.data(), buffer_.size());
                if (n <= 0) {
                    int err;
                    const char* message = gzerror(file_, &err);
                    if (n < 0 || (err != Z_OK && err != Z_STREAM_END))
                        throw FastqInputError("Reading " + path_ + ": " + message);
                    if (s.empty()) return false;
                    break;
                }
                pos_ = 0;
                count_ = static_cast<size_t>(n);
            }
            const char* start = buffer_.data() + pos_;
            const char* newline = static_cast<const char*>(std::memchr(start, '\n', count_ - pos_));
            const size_t length = newline ? static_cast<size_t>(newline - start) : count_ - pos_;
            s.append(start, length);
            pos_ += length;
            if (newline) { ++pos_; break; }
        }
        if (!s.empty() && s.back() == '\r') s.pop_back();
        return true;
    }

    std::string path_;
    gzFile file_;
    std::array<char, 65536> buffer_;
    size_t pos_ = 0, count_ = 0, record_ = 0;
};

// Create exclusively: an input file or previous run can share this directory.
// Release ownership only after every stream (including gzip trailers) closes.
class Output {
public:
    explicit Output(fs::path path) : path_(std::move(path)) {}
    ~Output() {
        if (file_) gzclose(file_);
        if (owned_) {
            std::error_code ignored;
            fs::remove(path_, ignored);
        }
    }

    void open(const std::string& mode) {
        int fd = ::open(path_.c_str(), O_WRONLY | O_CREAT | O_EXCL | O_CLOEXEC, 0666);
        if (fd < 0) throw std::runtime_error("Creating " + path_.string() + ": " + std::strerror(errno));
        owned_ = true;
        file_ = gzdopen(fd, mode.c_str());
        if (!file_) {
            ::close(fd);
            throw std::runtime_error("Cannot initialize FASTQ output: " + path_.string());
        }
    }

    void write(const Record& r) {
        for (const auto* line : {&r.header, &r.sequence, &r.plus, &r.quality}) {
            size_t offset = 0;
            while (offset < line->size()) {
                const int n = static_cast<int>(std::min<size_t>(line->size() - offset, 1u << 30));
                if (gzwrite(file_, line->data() + offset, n) != n) write_error();
                offset += n;
            }
            if (gzputc(file_, '\n') < 0) write_error();
        }
    }
    void close() {
        int rc = gzclose(file_);
        file_ = nullptr;
        if (rc != Z_OK) write_error();
    }
    void keep() { owned_ = false; }

private:
    [[noreturn]] void write_error() const { throw std::runtime_error("Error writing " + path_.string()); }
    fs::path path_;
    gzFile file_ = nullptr;
    bool owned_ = false;
};

}  // namespace

void demux_nanopore(const std::string& input, const std::string& barcodes,
                    const std::string& output, bool gzip, int gzip_level,
                    int max_edits, int batch_size, int device, bool verbose,
                    const std::string& model) {
    const auto panel = load_panel(barcodes, max_edits);
    if (model.empty() && fs::path(input).extension() == ".pod5")
        throw std::runtime_error("Raw POD5 input needs a basecalling model; supply --model <HAC_MODEL.zip>");
    if (!model.empty() && fs::is_regular_file(input) && is_fastq_path(input))
        throw std::runtime_error("--model expects POD5 input. Omit --model to demultiplex FASTQ.");
    const auto files = model.empty() ? input_files(input) : std::vector<fs::path>{};
    if (fs::is_directory(input) && fs::exists(output) && fs::equivalent(input, output))
        throw std::runtime_error("Choose an output directory distinct from the FASTQ input directory");
    nanopore::Matcher matcher(panel.sequences, batch_size, device);

    fs::create_directories(output);
    std::vector<std::unique_ptr<Output>> writers;
    const std::string mode = gzip ? "wb" + std::to_string(gzip_level) : "wbT";
    auto names = panel.names;
    names.emplace_back("unclassified");
    for (const auto& name : names) {
        const auto path = fs::path(output) / (name + (gzip ? ".fastq.gz" : ".fastq"));
        writers.push_back(std::make_unique<Output>(path));
        writers.back()->open(mode);
    }

    constexpr size_t byte_budget = 8u << 20;
    size_t batch_bytes = 0, total = 0, unclassified = 0;
    std::vector<Record> batch;
    std::vector<nanopore::ReadEnds> ends;
    auto flush = [&] {
        if (batch.empty()) return;
        ends.resize(batch.size());
        for (size_t i = 0; i < batch.size(); ++i) {
            const auto& seq = batch[i].sequence;
            auto& e = ends[i];
            e.length = static_cast<int>(std::min<size_t>(seq.size(), nanopore::end_window));
            e.has_separate_rear = seq.size() > nanopore::end_window;
            seq.copy(e.front, e.length);
            if (e.has_separate_rear) seq.copy(e.rear, e.length, seq.size() - e.length);
        }
        const auto slots = matcher.classify(ends, max_edits);
        for (size_t i = 0; i < slots.size(); ++i) {
            const bool unknown = slots[i] < 0;
            writers[unknown ? panel.names.size() : static_cast<size_t>(slots[i])]->write(batch[i]);
            unclassified += unknown;
        }
        total += batch.size();
        batch.clear();
        batch_bytes = 0;
    };

    auto process_stream = [&](FastqInput& stream) {
        Record read;
        while (stream.next(read)) {
            const size_t bytes = read.bytes();
            if (batch_bytes + bytes > byte_budget) flush();
            batch.push_back(std::move(read));
            batch_bytes += bytes;
            if (batch.size() == static_cast<size_t>(batch_size) || batch_bytes >= byte_budget) flush();
        }
    };
    if (model.empty()) {
        for (const auto& path : files) {
            if (verbose) std::cerr << "Reading " << path << '\n';
            FastqInput stream(path, gzopen(path.c_str(), "rb"));
            process_stream(stream);
        }
    } else {
        Pod5Input caller(input, model, device);
        try {
            FastqInput stream("POD5 worker output", caller.take_stream());
            process_stream(stream);
        } catch (const FastqInputError& e) {
            // The read end is closed before waiting, so a malformed producer
            // cannot block here trying to fill a pipe nobody is reading.
            caller.finish(e.what());
            throw;
        }
        caller.finish();  // EOF alone also occurs if inference fails mid-run.
    }
    flush();
    for (auto& w : writers) w->close();
    for (auto& w : writers) w->keep();
    std::cout << "Nanopore reads: " << total << ", classified: " << total - unclassified
              << ", unclassified: " << unclassified << '\n';
}
