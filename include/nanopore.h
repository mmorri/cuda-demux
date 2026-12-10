#pragma once

#include <string>

// Demultiplex POD5 or basecalled FASTQ with a user-supplied barcode FASTA.
void demux_nanopore(const std::string& input, const std::string& barcodes,
                    const std::string& output, bool gzip, int gzip_level,
                    int max_edits, int batch_size, int device, bool verbose,
                    const std::string& model);
