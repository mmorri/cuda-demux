#include "nanopore.h"
#include "nanopore_match.h"
#include "pod5_input.h"
#include "common.h"

#include <algorithm>
#include <array>
#include <cerrno>
#include <charconv>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <map>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <unordered_set>
#include <utility>
#include <vector>

#include <fcntl.h>
#include <omp.h>
#include <unistd.h>
#include <zlib.h>

namespace fs = std::filesystem;
namespace {

struct Panel {
    std::vector<std::string> names;
    std::vector<std::string> sequences;
    std::vector<int> windows;  // tagging only; demultiplexing searches end_window bases
};

// With tagging set, "window=N" in a header's description limits that barcode's
// search to the first and last N bases. Demultiplexing ignores descriptions.
Panel load_panel(const fs::path& path, int max_edits, bool tagging = false) {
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
            panel.windows.push_back(nanopore::end_window);
            std::istringstream words(tagging ? line.substr(name.size() + 1) : std::string());
            for (std::string word; words >> word;) {
                if (word.rfind("window=", 0) != 0) continue;
                int window = 0;
                const char* end = word.data() + word.size();
                const auto parsed = std::from_chars(word.data() + 7, end, window);
                if (parsed.ec != std::errc{} || parsed.ptr != end || window < 1 || window > nanopore::end_window)
                    throw std::runtime_error("window= must be an integer between 1 and 150: " + name);
                panel.windows.back() = window;
            }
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
        if (seq.size() > static_cast<size_t>(panel.windows[i]))
            throw std::runtime_error("window= is shorter than the barcode: " + panel.names[i]);
        if (!sequences.insert(std::min(seq, SampleInfo::reverseComplement(seq))).second)
            throw std::runtime_error("Duplicate barcode sequence or reverse complement: " + panel.names[i]);
    }
    return panel;
}

// "-" is standard input. A FIFO or character device (such as /dev/stdin or a
// shell process substitution) is read as one stream as well.
const char* const standard_input = "-";

std::vector<fs::path> input_files(const fs::path& input) {
    if (input == standard_input || fs::is_regular_file(input) || fs::is_fifo(input) ||
        fs::is_character_file(input))
        return {input};
    if (!fs::is_directory(input)) throw std::runtime_error("Cannot open FASTQ input: " + input.string());
    std::vector<fs::path> files;
    for (const auto& entry : fs::directory_iterator(input)) {
        auto path = entry.path();
        if (path.extension() == ".gz") path = path.stem();
        if ((path.extension() == ".fastq" || path.extension() == ".fq") && entry.is_regular_file())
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

// zlib transparently reads gzip members and plain files. Scan chunks so an
// ultra-long read can span buffers without a fixed line limit.
class FastqInput {
public:
    FastqInput(const fs::path& path, gzFile file) : path_(path), file_(file) {
        if (!file_) throw std::runtime_error("Cannot open FASTQ: " + path_);
    }
    // A FASTQ file, or standard input for "-". zlib reads plain and gzip data.
    explicit FastqInput(const fs::path& path)
        : FastqInput(path == standard_input ? fs::path("standard input") : path,
                     path == standard_input ? gzdopen(dup(STDIN_FILENO), "rb") : gzopen(path.c_str(), "rb")) {}
    ~FastqInput() { gzclose(file_); }

    // A record whose sequence and quality lines are both empty is a read of
    // length zero, which basecallers emit after trimming. It is kept: it
    // matches no barcode. A file that ends before the quality line is invalid.
    bool next(Record& r) {
        if (!line(r.header)) return false;
        ++record_;
        if (r.header.size() < 2 || r.header[0] != '@' ||
            !line(r.sequence) || !line(r.plus) || r.plus.empty() || r.plus[0] != '+' ||
            !line(r.quality) || r.quality.size() != r.sequence.size()) {
            throw std::runtime_error("Invalid four-line FASTQ record " + std::to_string(record_) + " in " + path_);
        }
        return true;
    }

private:
    bool line(std::string& s) {
        s.clear();
        while (true) {
            if (pos_ == count_) {
                const int n = gzread(file_, buffer_.data(), buffer_.size());
                // zlib flags a truncated gzip stream on the read that returns its
                // last decodable bytes. zlib 1.2 repeats the error at end of
                // file; zlib 1.3 clears it on the next call. Check every read.
                int err;
                const char* message = gzerror(file_, &err);
                if (n < 0 || (err != Z_OK && err != Z_STREAM_END))
                    throw std::runtime_error("Reading " + path_ + ": " + message);
                if (n == 0) {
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
        // Uncompressed output passes through zlib's buffer unchanged. Its 8 KiB
        // default costs one write() per few records.
        if (mode.find('T') != std::string::npos) gzbuffer(file_, 1u << 18);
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
    void text(const std::string& s) {
        size_t offset = 0;
        while (offset < s.size()) {
            const int n = static_cast<int>(std::min<size_t>(s.size() - offset, 1u << 30));
            if (gzwrite(file_, s.data() + offset, n) != n) write_error();
            offset += n;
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

// --timing: wall seconds per phase of the host loop. Each call charges the
// time since the previous one, so the phases add up to the total.
class Phases {
public:
    Phases() : on_(timing_requested()), start_(clock::now()), last_(start_) {}
    bool on() const { return on_; }
    void operator()(double& phase) {
        if (!on_) return;
        const auto now = clock::now();
        phase += std::chrono::duration<double>(now - last_).count();
        last_ = now;
    }
    double total() const { return std::chrono::duration<double>(clock::now() - start_).count(); }

    static bool timing_requested() {
        const char* value = std::getenv("CUDA_DEMUX_TIMING");
        return value && value[0] && value[0] != '0';
    }

private:
    using clock = std::chrono::steady_clock;
    bool on_;
    clock::time_point start_, last_;
};

std::string json_string(const std::string& s);

void print_gpu_times(const nanopore::Matcher::Times& gpu, size_t batches) {
    std::fprintf(stderr, "Timing (s): GPU split: copy to device %.3f, kernel %.3f, copy from device %.3f; "
                         "%zu batches\n", gpu.copy_in, gpu.kernel, gpu.copy_out, batches);
}

}  // namespace

void demux_nanopore(const std::string& input, const std::string& barcodes,
                    const std::string& output, bool gzip, int gzip_level,
                    int max_edits, int batch_size, int device, bool verbose,
                    const std::string& model, const std::string& summary) {
    Phases lap;
    double t_setup = 0, t_read = 0, t_pack = 0, t_gpu = 0, t_write = 0, t_close = 0;
    size_t batches = 0;
    const auto panel = load_panel(barcodes, max_edits);
    if (model.empty() && fs::path(input).extension() == ".pod5")
        throw std::runtime_error("Raw POD5 input needs a basecalling model; supply --model <HAC_MODEL.zip>");
    if (!model.empty() && input == standard_input)
        throw std::runtime_error("POD5 input is a file or directory; standard input carries FASTQ only");
    const auto files = model.empty() ? input_files(input) : std::vector<fs::path>{};
    if (fs::is_directory(input) && fs::exists(output) && fs::equivalent(input, output))
        throw std::runtime_error("Choose an output directory distinct from the FASTQ input directory");
    nanopore::Matcher matcher(panel.sequences, batch_size, device);
    matcher.set_timing(lap.on());

    fs::create_directories(output);
    std::unique_ptr<Output> report;
    if (!summary.empty()) {
        report = std::make_unique<Output>(summary);
        report->open("wbT");
    }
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
    std::vector<size_t> assigned(names.size());  // reads per output file
    std::vector<Record> batch;
    std::vector<nanopore::ReadEnds> ends;
    lap(t_setup);
    auto flush = [&] {
        if (batch.empty()) return;
        lap(t_read);
        ++batches;
        ends.resize(batch.size());
        for (size_t i = 0; i < batch.size(); ++i) {
            const auto& seq = batch[i].sequence;
            auto& e = ends[i];
            e.length = static_cast<int>(std::min<size_t>(seq.size(), nanopore::end_window));
            e.has_separate_rear = seq.size() > nanopore::end_window;
            seq.copy(e.front, e.length);
            if (e.has_separate_rear) seq.copy(e.rear, e.length, seq.size() - e.length);
        }
        lap(t_pack);
        const auto slots = matcher.classify(ends, max_edits);
        lap(t_gpu);
        for (size_t i = 0; i < slots.size(); ++i) {
            const bool unknown = slots[i] < 0;
            const size_t file = unknown ? panel.names.size() : static_cast<size_t>(slots[i]);
            writers[file]->write(batch[i]);
            ++assigned[file];
            unclassified += unknown;
        }
        total += batch.size();
        batch.clear();
        batch_bytes = 0;
        lap(t_write);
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
            FastqInput stream(path);
            process_stream(stream);
        }
    } else {
        Pod5Input caller(input, model, device);
        FastqInput stream(input, caller.take_stream());
        process_stream(stream);
        caller.finish();  // EOF alone also occurs if inference fails mid-run.
    }
    flush();
    lap(t_read);
    if (report) {
        std::ostringstream json;
        json << "{\n  \"mode\": \"demultiplex\",\n  \"input\": " << json_string(input)
             << ",\n  \"barcode_edits\": " << max_edits
             << ",\n  \"reads\": " << total
             << ",\n  \"reads_classified\": " << total - unclassified
             << ",\n  \"reads_unclassified\": " << unclassified
             << ",\n  \"barcodes\": [";
        for (size_t b = 0; b < panel.names.size(); ++b)
            json << (b ? "," : "") << "\n    {\"name\": " << json_string(panel.names[b])
                 << ", \"length\": " << panel.sequences[b].size() << ", \"reads\": " << assigned[b] << "}";
        json << "\n  ]\n}\n";
        report->text(json.str());
        report->close();
    }
    for (auto& w : writers) w->close();
    for (auto& w : writers) w->keep();
    if (report) report->keep();
    lap(t_close);
    std::cout << "Nanopore reads: " << total << ", classified: " << total - unclassified
              << ", unclassified: " << unclassified << '\n';
    if (lap.on()) {
        std::fprintf(stderr, "Timing (s): total %.3f = setup %.3f + read and parse %.3f + pack read ends %.3f "
                             "+ GPU %.3f + write FASTQ %.3f + close outputs %.3f\n",
                     lap.total(), t_setup, t_read, t_pack, t_gpu, t_write, t_close);
        print_gpu_times(matcher.times(), batches);
    }
}

namespace {

std::string json_string(const std::string& s) {
    std::string out = "\"";
    for (unsigned char c : s) {
        if (c == '"' || c == '\\') { out += '\\'; out += static_cast<char>(c); }
        else if (c < 0x20) {
            char buffer[8];
            std::snprintf(buffer, sizeof buffer, "\\u%04x", c);
            out += buffer;
        } else out += static_cast<char>(c);
    }
    return out + '"';
}

// The tagging search on the host: the per-slot routine the kernel runs, spread
// over the OpenMP threads. Needs no CUDA device.
void tag_on_cpu(const std::vector<nanopore::ReadEnds>& ends, const std::vector<nanopore::Barcode>& panel,
                const std::vector<int>& windows, bool forward_only, int max_edits,
                std::vector<nanopore::TagSlot>& slots) {
    const size_t samples = panel.size();
    slots.resize(ends.size() * samples * nanopore::tag_slots);
    #pragma omp parallel for schedule(static)
    for (size_t r = 0; r < ends.size(); ++r) {
        nanopore::TagSlot* out = &slots[r * samples * nanopore::tag_slots];
        for (size_t b = 0; b < samples; ++b)
            for (int k = 0; k < nanopore::tag_slots; ++k)
                *out++ = nanopore::tag_slot(ends[r], panel[b], windows[b], k, forward_only, max_edits);
    }
}

struct TagCounts {
    size_t reads = 0, forward = 0, reverse = 0, front = 0, rear = 0;
    std::array<size_t, 5> edits{};  // reads by their best distance to this barcode
};

}  // namespace

void tag_nanopore(const NanoporeTagOptions& o) {
    Phases lap;
    double t_setup = 0, t_read = 0, t_match = 0, t_tally = 0, t_close = 0;
    size_t batches = 0;
    const auto panel = load_panel(o.barcodes, o.max_edits, true);
    if (fs::path(o.input).extension() == ".pod5")
        throw std::runtime_error("--tag reads basecalled FASTQ; POD5 input is not supported in this mode");
    const auto files = input_files(o.input);
    const size_t samples = panel.names.size();
    std::unique_ptr<nanopore::Matcher> matcher;
    std::vector<nanopore::Barcode> host_panel;
    if (o.cpu) {
        for (const auto& sequence : panel.sequences) host_panel.push_back(nanopore::encode_barcode(sequence));
    } else {
        matcher = std::make_unique<nanopore::Matcher>(panel.sequences, o.batch_size, o.device, panel.windows);
        matcher->set_timing(lap.on());
    }

    // Create both reports first, so a name collision fails before any work.
    std::unique_ptr<Output> summary, table;
    if (!o.summary.empty()) {
        summary = std::make_unique<Output>(o.summary);
        summary->open("wbT");
    }
    if (!o.reads_table.empty()) {
        table = std::make_unique<Output>(o.reads_table);
        table->open("wbT");
        table->text("read_id\tread_length\tbarcode\tend\torientation\tedits\tmatch_end\n");
    }

    size_t total = 0, skipped = 0, tagged = 0, multiple = 0;
    std::vector<TagCounts> counts(samples);
    std::map<std::vector<size_t>, size_t> combinations;  // exact barcode set -> reads
    std::vector<nanopore::ReadEnds> ends;
    std::vector<std::string> ids;
    std::vector<size_t> lengths;
    std::vector<nanopore::TagSlot> slots;
    std::string rows;
    lap(t_setup);
    auto flush = [&] {
        if (ends.empty()) return;
        lap(t_read);
        ++batches;
        if (matcher) matcher->tag(ends, o.forward_only, o.max_edits, slots);
        else tag_on_cpu(ends, host_panel, panel.windows, o.forward_only, o.max_edits, slots);
        lap(t_match);
        std::vector<size_t> found;
        for (size_t r = 0; r < ends.size(); ++r) {
            found.clear();
            for (size_t b = 0; b < samples; ++b) {
                const nanopore::TagSlot* slot = &slots[(r * samples + b) * nanopore::tag_slots];
                int best = nanopore::no_match;
                bool hit[nanopore::tag_slots];
                for (int k = 0; k < nanopore::tag_slots; ++k) {
                    hit[k] = slot[k].edits <= o.max_edits;
                    if (!hit[k]) continue;
                    best = std::min<int>(best, slot[k].edits);
                    if (!table) continue;
                    // Read coordinate of the last matched base. The rear window
                    // is the last window[b] bases of the read.
                    const size_t end = (k & 2) ? lengths[r] - panel.windows[b] + slot[k].end : slot[k].end;
                    rows += ids[r];
                    rows += '\t' + std::to_string(lengths[r]) + '\t' + panel.names[b] +
                            ((k & 2) ? "\trear" : "\tfront") + ((k & 1) ? "\treverse\t" : "\tforward\t") +
                            std::to_string(slot[k].edits) + '\t' + std::to_string(end) + '\n';
                }
                if (best == nanopore::no_match) continue;
                found.push_back(b);
                auto& c = counts[b];
                ++c.reads;
                c.forward += hit[0] || hit[2];
                c.reverse += hit[1] || hit[3];
                c.front += hit[0] || hit[1];
                c.rear += hit[2] || hit[3];
                ++c.edits[best];
            }
            if (found.empty()) continue;
            ++tagged;
            multiple += found.size() > 1;
            ++combinations[found];
        }
        if (table) {
            table->text(rows);
            rows.clear();
        }
        ends.clear();
        ids.clear();
        lengths.clear();
        lap(t_tally);
    };

    for (const auto& path : files) {
        if (o.verbose) std::cerr << "Reading " << path << '\n';
        FastqInput stream(path);
        Record read;
        while (stream.next(read)) {
            ++total;
            const auto& seq = read.sequence;
            if (seq.size() < static_cast<size_t>(o.min_length)) {
                ++skipped;
                continue;
            }
            ends.emplace_back();
            auto& e = ends.back();
            e.length = static_cast<int>(std::min<size_t>(seq.size(), nanopore::end_window));
            e.has_separate_rear = seq.size() > nanopore::end_window;
            seq.copy(e.front, e.length);
            if (e.has_separate_rear) seq.copy(e.rear, e.length, seq.size() - e.length);
            lengths.push_back(seq.size());
            if (table) ids.push_back(read.header.substr(1, read.header.find_first_of(" \t", 1) - 1));
            if (ends.size() == static_cast<size_t>(o.batch_size)) flush();
        }
    }
    flush();
    lap(t_read);

    if (summary) {
        std::ostringstream json;
        json << "{\n  \"mode\": \"tag\",\n  \"input\": " << json_string(o.input)
             << ",\n  \"barcode_edits\": " << o.max_edits
             << ",\n  \"orientations\": \"" << (o.forward_only ? "forward" : "both")
             << "\",\n  \"min_length\": " << o.min_length
             << ",\n  \"reads\": " << total
             << ",\n  \"reads_skipped_short\": " << skipped
             << ",\n  \"reads_tagged\": " << tagged
             << ",\n  \"reads_untagged\": " << total - skipped - tagged
             << ",\n  \"reads_with_multiple_barcodes\": " << multiple
             << ",\n  \"barcodes\": [";
        for (size_t b = 0; b < samples; ++b) {
            const auto& c = counts[b];
            json << (b ? "," : "") << "\n    {\"name\": " << json_string(panel.names[b])
                 << ", \"length\": " << panel.sequences[b].size() << ", \"window\": " << panel.windows[b]
                 << ", \"reads\": " << c.reads << ", \"forward\": " << c.forward
                 << ", \"reverse\": " << c.reverse << ", \"front\": " << c.front
                 << ", \"rear\": " << c.rear << ", \"reads_by_edits\": [";
            for (int e = 0; e <= o.max_edits; ++e) json << (e ? ", " : "") << c.edits[e];
            json << "]}";
        }
        // Reads by the exact set of barcodes they carry, then by each pair
        // they carry at least (two different barcodes on one read).
        json << "\n  ],\n  \"combinations\": [";
        std::map<std::pair<size_t, size_t>, size_t> pairs;
        bool first = true;
        for (const auto& [members, reads] : combinations) {
            json << (first ? "" : ",") << "\n    {\"barcodes\": [";
            first = false;
            for (size_t i = 0; i < members.size(); ++i) {
                json << (i ? ", " : "") << json_string(panel.names[members[i]]);
                for (size_t j = i + 1; j < members.size(); ++j) pairs[{members[i], members[j]}] += reads;
            }
            json << "], \"reads\": " << reads << "}";
        }
        json << "\n  ],\n  \"pairs\": [";
        first = true;
        for (const auto& [pair, reads] : pairs) {
            json << (first ? "" : ",") << "\n    {\"barcodes\": [" << json_string(panel.names[pair.first]) << ", "
                 << json_string(panel.names[pair.second]) << "], \"reads\": " << reads << "}";
            first = false;
        }
        json << "\n  ]\n}\n";
        summary->text(json.str());
    }
    for (auto* report : {summary.get(), table.get()}) if (report) report->close();
    for (auto* report : {summary.get(), table.get()}) if (report) report->keep();
    lap(t_close);

    std::cout << "Nanopore reads: " << total << ", tagged: " << tagged
              << ", untagged: " << total - skipped - tagged;
    if (o.min_length > 0) std::cout << ", skipped (shorter than " << o.min_length << "): " << skipped;
    std::cout << ", multiple barcodes: " << multiple;
    if (samples <= 12) {
        for (size_t b = 0; b < samples; ++b) std::cout << (b ? ", " : "; ") << panel.names[b] << ": " << counts[b].reads;
    }
    std::cout << '\n';
    if (lap.on()) {
        std::fprintf(stderr, "Timing (s): total %.3f = setup %.3f + read, parse and pack read ends %.3f "
                             "+ %s %.3f + tally and table %.3f + write reports %.3f\n",
                     lap.total(), t_setup, t_read, matcher ? "GPU" : "CPU matching", t_match, t_tally, t_close);
        if (matcher) print_gpu_times(matcher->times(), batches);
        else std::fprintf(stderr, "Timing (s): %zu batches, %d OpenMP threads\n", batches, omp_get_max_threads());
    }
}
