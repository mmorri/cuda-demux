#pragma once

#include <string>

// Demultiplex POD5 or basecalled FASTQ with a user-supplied barcode FASTA.
// A non-empty summary names a JSON file for the read count per barcode.
void demux_nanopore(const std::string& input, const std::string& barcodes,
                    const std::string& output, bool gzip, int gzip_level,
                    int max_edits, int batch_size, int device, bool verbose,
                    const std::string& model, const std::string& summary = std::string());

// Tagging: search every barcode independently, so that a read carrying several
// (for example an adapter at each end) reports all of them. Reads stay in the
// input; only counts and an optional per-read table are written.
struct NanoporeTagOptions {
    std::string input, barcodes;
    std::string summary;      // JSON report path, optional
    std::string reads_table;  // TSV with one row per hit, optional
    int max_edits = 2;
    int batch_size = 65535;
    int device = 0;
    int min_length = 0;       // shorter reads are counted and left unsearched
    bool forward_only = false;
    bool cpu = false;         // match on the host with OpenMP; no CUDA device is used
    bool verbose = false;
};
void tag_nanopore(const NanoporeTagOptions& options);
