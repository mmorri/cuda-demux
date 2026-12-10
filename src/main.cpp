#include <charconv>
#include <chrono>
#include <cstdlib>
#include <exception>
#include <iomanip>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>

#include "bcl_parser.h"
#include "demux.h"
#include "fastq_writer.h"
#include "nanopore.h"

namespace {

void print_usage() {
    std::cerr << "Usage: cuda-demux --version\n"
                 "       cuda-demux --input <RUN_FOLDER> --samplesheet <CSV> --output <OUTPUT_FOLDER>\n"
                 "  [--gzip] [--gzip-level N]        gzip FASTQ output (level 1-9, default 1)\n"
                 "  [--barcode-mismatches N]         mismatches allowed per index (0-4, default 1)\n"
                 "  [--batch-size N] [--gpu-mem-fraction F] [--device N]\n"
                 "  [--verbose]\n"
                 "       cuda-demux --nanopore --input <POD5, FASTQ[.gz] or DIRECTORY> --barcodes <FASTA>\n"
                 "                  --output <DIRECTORY> [--barcode-edits N] [--device N] [--batch-size N]\n"
                 "                  [--model HAC_MODEL.zip] [--gzip] [--gzip-level N] [--verbose] [--timing]\n"
                 "                  [--summary <JSON>]\n"
                 "  --model <HAC_MODEL.zip>  basecall DNA POD5 input (file or directory) before demultiplexing\n"
                 "  --input -          read plain or gzipped FASTQ from standard input\n"
                 "  --barcode-edits N  edits per Nanopore barcode (0-4, default 2)\n"
                 "       cuda-demux --nanopore --tag --input <FASTQ[.gz] or DIRECTORY> --barcodes <FASTA>\n"
                 "                  [--summary <JSON>] [--tag-reads <TSV>] [--forward-only] [--min-length N]\n"
                 "                  [--cpu] [--barcode-edits N] [--device N] [--batch-size N] [--verbose] [--timing]\n"
                 "  --tag              report every barcode found on each read (several per read allowed);\n"
                 "                     reads are counted, not rewritten. A FASTA header may carry window=N\n"
                 "                     (1-150) to limit that barcode's search to the first and last N bases\n"
                 "  --summary <JSON>   write the counts per barcode to this file (either Nanopore mode)\n"
                 "  --tag-reads <TSV>  write one row per barcode hit (reads without a hit are not listed)\n"
                 "  --forward-only     with --tag, search the barcodes as given, not their reverse complements\n"
                 "  --min-length N     with --tag, count reads shorter than N bases as skipped\n"
                 "  --cpu              with --tag, match on the host with OpenMP threads instead of the GPU\n"
                 "  --timing           with --nanopore, print wall seconds per phase to stderr\n";
}

int number(const std::string& value, const char* name, int low, int high) {
    int n;
    const auto end = value.data() + value.size();
    const auto parsed = std::from_chars(value.data(), end, n);
    if (parsed.ec != std::errc{} || parsed.ptr != end || n < low || n > high)
        throw std::runtime_error(std::string(name) + " must be an integer between " +
                                 std::to_string(low) + " and " + std::to_string(high));
    return n;
}

int env_number(const char* name, int fallback, int low, int high) {
    const char* value = std::getenv(name);
    return value ? number(value, name, low, high) : fallback;
}

double seconds_since(std::chrono::steady_clock::time_point t0) {
    return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
}

}  // namespace

int main(int argc, char* argv[]) {
    try {
        std::string input_folder;
        std::string samplesheet;
        std::string barcodes, opt_edits, model;
        std::string summary, tag_reads, opt_min_length;
        bool nanopore = false, tag = false, forward_only = false, cpu = false;
        std::string output_folder;
        bool gzip_output = false;
        std::string opt_gzip_level = "1";
        std::string opt_batch_size;
        std::string opt_mem_fraction;
        std::string opt_device;
        std::string opt_mismatches;

        for (int i = 1; i < argc; ++i) {
            std::string arg = argv[i];
            const bool has_value = (i + 1 < argc);
            if (arg == "--input" && has_value) { input_folder = argv[++i]; }
            else if (arg == "--nanopore") { nanopore = true; }
            else if (arg == "--model" && has_value) { model = argv[++i]; }
            else if (arg == "--tag") { tag = true; }
            else if (arg == "--summary" && has_value) { summary = argv[++i]; }
            else if (arg == "--tag-reads" && has_value) { tag_reads = argv[++i]; }
            else if (arg == "--forward-only") { forward_only = true; }
            else if (arg == "--cpu") { cpu = true; }
            else if (arg == "--min-length" && has_value) { opt_min_length = argv[++i]; }
            else if (arg == "--barcodes" && has_value) { barcodes = argv[++i]; }
            else if (arg == "--barcode-edits" && has_value) { opt_edits = argv[++i]; }
            else if (arg == "--samplesheet" && has_value) { samplesheet = argv[++i]; }
            else if (arg == "--output" && has_value) { output_folder = argv[++i]; }
            else if (arg == "--gzip") { gzip_output = true; }
            else if (arg == "--gzip-level" && has_value) { gzip_output = true; opt_gzip_level = argv[++i]; }
            else if (arg == "--barcode-mismatches" && has_value) { opt_mismatches = argv[++i]; }
            else if (arg == "--batch-size" && has_value) { opt_batch_size = argv[++i]; }
            else if (arg == "--gpu-mem-fraction" && has_value) { opt_mem_fraction = argv[++i]; }
            else if (arg == "--device" && has_value) { opt_device = argv[++i]; }
            else if (arg == "--no-adaptive-probe") { /* accepted for compatibility; no effect */ }
            else if (arg == "--verbose") { setenv("CUDA_DEMUX_VERBOSE", "1", 1); }
            else if (arg == "--timing") { setenv("CUDA_DEMUX_TIMING", "1", 1); }
            else if (arg == "--help" || arg == "-h") { print_usage(); return 0; }
            else if (arg == "--version") { std::cout << "cuda-demux " CUDA_DEMUX_VERSION "\n"; return 0; }
            else {
                std::cerr << "Unknown or incomplete argument: " << arg << "\n";
                print_usage();
                return 1;
            }
        }
        if (nanopore && (!samplesheet.empty() || !opt_mismatches.empty() || !opt_mem_fraction.empty()))
            throw std::runtime_error("--samplesheet, --barcode-mismatches and --gpu-mem-fraction apply to Illumina input");
        if (!nanopore && (!barcodes.empty() || !opt_edits.empty() || !model.empty()))
            throw std::runtime_error("--barcodes, --barcode-edits and --model require --nanopore");
        if (!nanopore && !summary.empty()) throw std::runtime_error("--summary requires --nanopore");
        if (!tag && (!tag_reads.empty() || forward_only || cpu || !opt_min_length.empty()))
            throw std::runtime_error("--tag-reads, --forward-only, --min-length and --cpu "
                                     "require --nanopore --tag");
        if (tag) {
            if (!nanopore) throw std::runtime_error("--tag requires --nanopore");
            if (!output_folder.empty() || gzip_output || !model.empty())
                throw std::runtime_error("--tag writes no reads: --output, --gzip and --model do not apply; "
                                         "use --summary and --tag-reads");
            if (input_folder.empty() || barcodes.empty()) {
                print_usage();
                return 1;
            }
            if (!opt_batch_size.empty()) setenv("CUDA_DEMUX_BATCH_SIZE", opt_batch_size.c_str(), 1);
            if (!opt_device.empty()) setenv("CUDA_DEMUX_DEVICE", opt_device.c_str(), 1);
            const char* verbose = std::getenv("CUDA_DEMUX_VERBOSE");
            NanoporeTagOptions options;
            options.input = input_folder;
            options.barcodes = barcodes;
            options.summary = summary;
            options.reads_table = tag_reads;
            options.max_edits = opt_edits.empty() ? 2 : number(opt_edits, "--barcode-edits", 0, 4);
            // Only the read ends are held, so a batch can be large: fewer kernel
            // launches and thread hand-offs than the demultiplexing default.
            options.batch_size = env_number("CUDA_DEMUX_BATCH_SIZE", 65535, 1, 65535);
            options.device = env_number("CUDA_DEMUX_DEVICE", 0, 0, std::numeric_limits<int>::max());
            options.min_length = opt_min_length.empty() ? 0
                : number(opt_min_length, "--min-length", 0, std::numeric_limits<int>::max());
            options.forward_only = forward_only;
            options.cpu = cpu;
            options.verbose = verbose && verbose[0] && verbose[0] != '0';
            tag_nanopore(options);
            return 0;
        }
        if (input_folder.empty() || output_folder.empty() || (nanopore ? barcodes.empty() : samplesheet.empty())) {
            print_usage();
            return 1;
        }
        if (!opt_batch_size.empty()) setenv("CUDA_DEMUX_BATCH_SIZE", opt_batch_size.c_str(), 1);
        if (!opt_mem_fraction.empty()) setenv("CUDA_DEMUX_MEM_FRACTION", opt_mem_fraction.c_str(), 1);
        if (!opt_device.empty()) setenv("CUDA_DEMUX_DEVICE", opt_device.c_str(), 1);
        if (!opt_mismatches.empty()) setenv("CUDA_DEMUX_MISMATCHES", opt_mismatches.c_str(), 1);

        if (nanopore) {
            const char* verbose = std::getenv("CUDA_DEMUX_VERBOSE");
            demux_nanopore(input_folder, barcodes, output_folder, gzip_output,
                           number(opt_gzip_level, "--gzip-level", 1, 9),
                           opt_edits.empty() ? 2 : number(opt_edits, "--barcode-edits", 0, 4),
                           env_number("CUDA_DEMUX_BATCH_SIZE", 4096, 1, 65535),
                           env_number("CUDA_DEMUX_DEVICE", 0, 0, std::numeric_limits<int>::max()),
                           verbose && verbose[0] && verbose[0] != '0', model, summary);
            return 0;
        }

        const auto t_start = std::chrono::steady_clock::now();
        const RunLayout run = parse_run_layout(input_folder);

        FastqWriter writer(output_folder, gzip_output, std::stoi(opt_gzip_level));
        Demuxer demuxer(run, samplesheet, writer);

        // One lane at a time: parse, demux, release.
        double t_parse = 0.0, t_demux = 0.0;
        size_t lanes_done = 0;
        for (size_t i = 0; i < run.lane_dirs.size(); ++i) {
            const auto t0 = std::chrono::steady_clock::now();
            const LaneBclData lane = parse_lane(run, i);
            const auto t1 = std::chrono::steady_clock::now();
            if (lane.num_clusters == 0) continue;
            demuxer.process_lane(lane);
            const auto t2 = std::chrono::steady_clock::now();
            t_parse += std::chrono::duration<double>(t1 - t0).count();
            t_demux += std::chrono::duration<double>(t2 - t1).count();
            ++lanes_done;
        }
        if (lanes_done == 0) {
            std::cerr << "No lanes with passing-filter clusters; aborting." << std::endl;
            return 2;
        }
        writer.close();
        demuxer.print_summary();
        std::cout << std::fixed << std::setprecision(1)
                  << "BCL parsing took " << t_parse << " s, demultiplexing took " << t_demux
                  << " s (total " << seconds_since(t_start) << " s)" << std::endl;

        std::cout << "Demultiplexing completed successfully." << std::endl;
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "Fatal error: " << e.what() << std::endl;
        return 1;
    } catch (...) {
        std::cerr << "Fatal error: unknown exception" << std::endl;
        return 1;
    }
}
