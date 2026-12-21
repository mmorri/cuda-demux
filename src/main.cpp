#include <cerrno>
#include <charconv>
#include <chrono>
#include <cstdlib>
#include <cstring>
#include <exception>
#include <iomanip>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <unistd.h>

#include "bcl_parser.h"
#include "demux.h"
#include "fastq_writer.h"
#include "nanopore.h"
#include "split_bam.h"

namespace {

void print_usage() {
    std::cerr << "Usage: cuda-demux --input <RUN_FOLDER> --samplesheet <CSV> --output <OUTPUT_FOLDER>\n"
                 "  [--gzip] [--gzip-level N]        gzip FASTQ output (level 1-9, default 1)\n"
                 "  [--barcode-mismatches N]         mismatches allowed per index (0-4, default 1)\n"
                 "  [--batch-size N] [--gpu-mem-fraction F] [--device N]\n"
                 "  [--verbose]\n"
                 "       cuda-demux --split-bam <nanopore|pacbio|iontorrent|sample>\n"
                 "                  --input <BAM> --output <NEW_DIRECTORY>\n"
                 "  --split-bam        group existing BAM assignments (requires Python with pysam)\n"
                 "       cuda-demux --nanopore --input <POD5, FASTQ[.gz] or DIRECTORY> --barcodes <FASTA>\n"
                 "                  --output <DIRECTORY> [--barcode-edits N] [--device N] [--batch-size N]\n"
                 "                  [--model HAC_MODEL.zip] [--call-batch N] [--calibrated-quality] [--strict]\n"
                 "                  [--gzip] [--gzip-level N] [--verbose]\n"
                 "  --model <HAC_MODEL.zip>  basecall DNA POD5 input (file or directory) before demultiplexing\n"
                 "  --call-batch N     signal windows basecalled together (default 512; lower it to use less GPU memory)\n"
                 "  --calibrated-quality  write qualities measured on control DNA (5 kHz model only)\n"
                 "  --strict           stop on an unreadable POD5 file or read\n"
                 "  --barcode-edits N  edits per Nanopore barcode (0-4, default 2)\n";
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
        std::string samplesheet, bam_mode;
        int bam_options = 0;
        std::string barcodes, opt_edits, model, opt_call_batch;
        bool nanopore = false, calibrated_quality = false, strict = false;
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
            if (arg == "--split-bam" && has_value) { bam_mode = argv[++i]; ++bam_options; }
            else if (arg == "--input" && has_value) { input_folder = argv[++i]; }
            else if (arg == "--nanopore") { nanopore = true; }
            else if (arg == "--model" && has_value) { model = argv[++i]; }
            else if (arg == "--call-batch" && has_value) { opt_call_batch = argv[++i]; }
            else if (arg == "--strict") { strict = true; }
            else if (arg == "--calibrated-quality") { calibrated_quality = true; }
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
            else if (arg == "--help" || arg == "-h") { print_usage(); return 0; }
            else {
                std::cerr << "Unknown or incomplete argument: " << arg << "\n";
                print_usage();
                return 1;
            }
        }
        if (bam_options) {
            // This mode consumes exactly three pairs of arguments, in any order.
            if (argc != 7 || bam_options != 1 || input_folder.empty() || output_folder.empty() ||
                (bam_mode != "nanopore" && bam_mode != "pacbio" &&
                 bam_mode != "iontorrent" && bam_mode != "sample"))
                throw std::runtime_error("Use --split-bam nanopore|pacbio|iontorrent|sample "
                                         "with only --input and --output");
            const char* python = std::getenv("CUDA_DEMUX_PYTHON");
            if (!python || !*python) python = "python3";
            execlp(python, python, "-I", "-c", split_bam_script, bam_mode.c_str(),
                   input_folder.c_str(), output_folder.c_str(), static_cast<char*>(nullptr));
            throw std::runtime_error("Starting BAM helper: " + std::string(std::strerror(errno)));
        }
        if (nanopore && (!samplesheet.empty() || !opt_mismatches.empty() || !opt_mem_fraction.empty()))
            throw std::runtime_error("--samplesheet, --barcode-mismatches and --gpu-mem-fraction apply to Illumina input");
        if (!nanopore && (!barcodes.empty() || !opt_edits.empty() || !model.empty()))
            throw std::runtime_error("--barcodes, --barcode-edits and --model require --nanopore");
        if (!opt_call_batch.empty()) {
            if (model.empty()) throw std::runtime_error("--call-batch applies to POD5 input and requires --model");
            number(opt_call_batch, "--call-batch", 1, 65535);
            setenv("CUDA_DEMUX_CALL_BATCH", opt_call_batch.c_str(), 1);  // read by the POD5 worker
        }
        if (strict) {
            if (model.empty()) throw std::runtime_error("--strict applies to POD5 input and requires --model");
            setenv("CUDA_DEMUX_POD5_STRICT", "1", 1);
        }
        if (calibrated_quality) {
            if (model.empty()) throw std::runtime_error("--calibrated-quality applies to POD5 input and requires --model");
            setenv("CUDA_DEMUX_CALL_QUALITY", "calibrated", 1);  // read by the POD5 worker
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
                           env_number("CUDA_DEMUX_BATCH_SIZE", 512, 1, 65535),
                           env_number("CUDA_DEMUX_DEVICE", 0, 0, std::numeric_limits<int>::max()),
                           verbose && verbose[0] && verbose[0] != '0', model);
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
