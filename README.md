# CUDA-Demux

**CUDA-Demux** converts raw Oxford Nanopore DNA POD5 to per-sample FASTQ on NVIDIA GPUs. It also demultiplexes previously basecalled Nanopore FASTQ and Illumina BCL/CBCL runs.

## Features
- **GPU Acceleration**: Fast barcode matching using CUDA kernels
- **CBCL Support**: Native support for compressed BCL (CBCL) files from NovaSeq and NextSeq platforms
- **Multi-threaded**: Parallel BCL/CBCL file parsing and decompression
- **Dual Indexing**: Support for single and dual-indexed libraries
- **High Performance**: Process billions of reads efficiently

## Repository
The code is hosted on GitHub at: [https://github.com/mmorri/cuda-demux](https://github.com/mmorri/cuda-demux).

## Installation
### Prerequisites
- CUDA Toolkit 11.0 or later
- CMake 3.16 or later
- A C++17-compatible compiler (GCC 7+ or Clang 5+)
- NVIDIA GPU with compute capability 5.2 or higher
- zlib development libraries
- OpenMP support
- libdeflate (optional, `libdeflate-dev`, or `-DENABLE_FETCH_LIBDEFLATE=ON` to fetch and
  static-link it): 2-3x faster gzip; zlib is used when absent

### Build Instructions
1. Clone the repository:
   ```bash
   git clone https://github.com/mmorri/cuda-demux.git
   cd cuda-demux
   ```
2. Create a build directory:
   ```bash
   mkdir build
   cd build
   ```
3. Configure the project with CMake:
   ```bash
   cmake .. -DCMAKE_BUILD_TYPE=Release
   # or, to fetch and statically link libdeflate (what the release packages use;
   # worth ~28% end to end, since gzip is the bottleneck):
   cmake .. -DCMAKE_BUILD_TYPE=Release -DENABLE_FETCH_LIBDEFLATE=ON
   ```
4. Compile the tool:
   ```bash
   make -j$(nproc)
   ```
5. Verify the binary is created:
   ```bash
   ls cuda-demux
   ./cuda-demux --version
   ```
   `--version` prints the `git describe` of the checkout at configure time.
   When building from a source archive, pass `-DCUDA_DEMUX_VERSION=<release>`.

## Nanopore sequencing on NVIDIA Jetson Orin

Build on the Orin under JetPack with the CUDA toolkit, a C++17 compiler, CMake,
zlib, OpenMP and TinyXML2 installed. From the repository root, select Orin's
compute capability 8.7. [NVIDIA GPU compute capabilities](https://developer.nvidia.com/cuda/gpus)

```bash
cmake -S . -B build-orin -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_CUDA_COMPILER=/usr/local/cuda/bin/nvcc -DCMAKE_CUDA_ARCHITECTURES=87
cmake --build build-orin --parallel 2
```

### Raw DNA POD5 to per-sample FASTQ

The raw caller supports simplex R10.4.1 / E8.2 Kit 14 DNA at 400 bases/s.
Install CUDA-enabled PyTorch in the Python environment used by `python3`;
on Orin, use the build for your JetPack version. The POD5 path uses the
published Bonito HAC weights directly and runs independently of Dorado.
[NVIDIA PyTorch installation](https://docs.nvidia.com/deeplearning/frameworks/install-pytorch-jetson-platform/index.html) · [Bonito models](https://github.com/nanoporetech/bonito)

Install the signal reader and select the model for the run's acquisition rate.
Keep the downloaded ZIP intact. The caller verifies its digest and checks
the chemistry metadata on each read.

```bash
python3 -m pip install 'pod5==0.3.39' 'tomli; python_version < "3.11"'
# 5 kHz DNA. For 4 kHz, change v4.3.0 to v4.1.0.
MODEL=dna_r10.4.1_e8.2_400bps_hac@v4.3.0.zip
curl -fLO "https://cdn.oxfordnanoportal.com/software/analysis/bonito/$MODEL"
```

For SQK-NBD114-96, use the supplied `barcodes/SQK-NBD114-96.fa`. For a
subset or custom sample names, create one FASTA entry per sample. Use the sequence
from your kit and the desired output name as the first word of each header.
For example, a native barcoding run using only NB01 and NB02 would use the
following `barcodes.fa`. [Oxford Nanopore barcode sequences](https://nanoporetech.com/document/chemistry-technical-document)

```fasta
>NB01
CACAAAGACACCGACAACTTTCTT
>NB02
ACAGACGACTACAAACGGAATCGA
```

Run the complete workflow on one POD5 file or a directory of POD5 files.
Directories are searched recursively. Signal is processed one read at a time.
The encoder runs on the GPU in overlapping windows and the host decodes its
4-mer CRF scores. Called reads stream directly into the barcode matcher.

```bash
./build-orin/cuda-demux --nanopore --input pod5/ --model "$MODEL" \
  --barcodes barcodes/SQK-NBD114-96.fa --output demultiplexed/ --gzip
```

Each FASTQ record carries the POD5 read UUID, run ID, channel and model.
Quality characters estimate substitution confidence conditional on a base
being emitted. These estimates have not been calibrated against empirical
read error rates. Reads with no called bases are skipped and counted on stderr.

### Already-basecalled FASTQ

For untrimmed four-line FASTQ, use the same barcode FASTA and omit `--model`.

```bash
./build-orin/cuda-demux --nanopore --input fastq_pass/ --barcodes barcodes.fa \
  --output demultiplexed/ --gzip
```

- `--input` accepts one plain or gzipped FASTQ, or a directory containing
  `.fastq`, `.fq`, `.fastq.gz` or `.fq.gz` files at its top level. Files are
  processed in filename order. `--input -` reads plain or gzipped FASTQ from
  standard input; a named pipe is read the same way.
- A record with an empty sequence and an empty quality line (a read of length
  zero) is accepted. It matches no barcode and is written to `unclassified`.
- The GPU searches the first and last 150 bases for each barcode in both
  orientations. A substitution, insertion or deletion costs one edit.
  `--barcode-edits N` sets the maximum per barcode (0–4, default 2).
  A unique best match at one end is sufficient. Ties within the threshold,
  conflicting end assignments and reads without a match go to `unclassified`.
  The matcher uses barcode sequence alone and supports single barcodes of up to
  64 A/C/G/T bases per sample.
- Outputs are `<FASTA_ID>.fastq[.gz]` and `unclassified.fastq[.gz]`. The
  header (including read ID and metadata), sequence, separator, and qualities
  are preserved in input order within each file. Select a fresh output path
  for each run. Existing FASTQ files with the same names are protected.
- The run prints the total, classified and unclassified read counts.
  `--summary <JSON>` also writes the read count of every barcode to a new
  file.
- Barcode matching batches default to 4096 reads with an 8 MiB FASTQ data budget. A read larger
  than the budget is processed individually. Only the end windows are sent
  to the GPU. Use `--batch-size N` and `--device N` to select the read cap
  and CUDA device.

### Tagging: several barcodes per read

Demultiplexing assigns at most one barcode to a read, so a read that carries
two different sequences of the panel (for example a library adapter at each
end) goes to `unclassified`. `--tag` reports instead every panel sequence found
on every read. Reads are counted and stay in the input; no FASTQ is written.

```bash
./build-orin/cuda-demux --nanopore --tag --input fastq_pass/ --barcodes adapters.fa \
  --summary tags.json --tag-reads tags.tsv
```

- Each FASTA entry is searched on its own in the first and last bases of the
  read, forward and reverse-complemented, within `--barcode-edits` (0–4,
  default 2). The window is 150 bases. A header may carry `window=N` (1–150)
  to narrow it for that entry, e.g. `>primer window=100`. Demultiplexing
  ignores this attribute. A read no longer than the window is searched once
  and reported as `front`.
- `--forward-only` searches the sequences as written only. `--min-length N`
  counts shorter reads as skipped and leaves them unsearched.
- There is no arbitration between entries. If two entries match the same
  place within the threshold, both are reported, each with its own edit
  distance; the consumer decides. A read with the same entry at both ends
  counts once for that entry.
- Standard output is one line: reads, tagged (at least one entry), untagged,
  reads with more than one entry and, for panels of up to 12 entries, the
  reads per entry.
- `--summary <JSON>`: the same totals, and per entry the reads carrying it,
  split by orientation (`forward`, `reverse`), end (`front`, `rear`) and best
  edit distance (`reads_by_edits`). `combinations` counts reads by the exact
  set of entries they carry; `pairs` counts reads carrying at least both
  entries of a pair, e.g. both adapters of a fully tagged fragment.
- `--tag-reads <TSV>`: one row per hit with read ID, read length, entry, end,
  orientation, edit distance and `match_end`, the 1-based read position of the
  last base of the leftmost best match in that window. Reads without a hit are
  not listed. Rows follow input order, then panel order.
- `--cpu` runs the same search on host threads (OpenMP, `OMP_NUM_THREADS`)
  and needs no CUDA device. Hits and counts equal the GPU's.
- Tagging batches default to 65535 reads (`--batch-size`), since only the read
  ends are held in memory.
- Existing report files are protected, as FASTQ outputs are. POD5 input is not
  supported in this mode.

Both Nanopore modes accept `--timing`, which prints the wall seconds spent
reading, matching and writing to standard error. Before the edit-distance
recurrence runs on a window, a cheaper exact scan checks whether any of
`--barcode-edits` + 1 consecutive pieces of the barcode occurs there; a match
within the limit must contain one. Windows without one are skipped, which
changes no assignment.

### Reference validation

The POD5 acceptance test downloads checksum-pinned models and fixtures into
the specified cache. It checks the per-sample assignments on six 5 kHz reads
and compares the one shared read ID with a published FASTQ call. It then
compares 14 independent 4 kHz reads with the mapped genomic sequence
reconstructed from the reference BAM. Every reference base is scored, with
free overhangs on the called read to allow for adapters. The test reports one
minus edit distance divided by reference length for each read and in aggregate.
[Barcoded POD5 fixture](https://github.com/nanoporetech/dorado/tree/651980f48c21eb93a5c46c65e1f004136f02c07a/tests/data/barcode_demux/read_group_test) · [Mapped reference fixture](https://github.com/nanoporetech/remora/tree/0787dae2da818c49a3aaade10515b1e6df88e6bd/tests/data)

```bash
python3 -m pip install edlib pysam
python3 tests/check_pod5.py ./build-orin/cuda-demux --cache ~/.cache/cuda-demux/check-pod5
```

On an RTX A4500 the raw 4 kHz test produced 3,804 edits across 87,252
reference bases (95.64% aggregate agreement, 81.36–98.97% per read).
The 5 kHz fixture produced two NB37, two NB42 and two unclassified reads.
The Orin `sm_87` GPU kernels were built on the workstation. On-device
throughput and memory use still need measurement. The FASTQ-only regression
test is `python3 tests/test_nanopore.py ./build-orin/cuda-demux`.

## Illumina usage

```bash
./cuda-demux --input <RUN_FOLDER> --samplesheet <SAMPLESHEET.CSV> --output <OUTPUT_FOLDER> [--gzip]

# Output / matching
  [--gzip]                  # write .fastq.gz (multi-member gzip, level 1 by default)
  [--gzip-level N]          # gzip level 1-9 (implies --gzip)
  [--barcode-mismatches N]  # mismatches allowed per index, 0-4 (default 1, like bcl-convert)

# Advanced GPU controls
  [--batch-size N]
  [--gpu-mem-fraction F]    # 0.05–0.95 fraction when cudaMemGetInfo unavailable
  [--device IDX]            # select CUDA device index
  [--verbose]               # per-file / per-batch diagnostics and phase timings
```

### Arguments

- `--input`: Path to the Illumina run folder containing the Data/Intensities/BaseCalls directory
- `--samplesheet`: Path to the CSV file with sample information and barcode mappings
- `--output`: Path to the directory where FASTQ files will be generated

### Output

One `<Sample_ID>_L<lane>_R1_001.fastq[.gz]` (and `_R2_` for paired runs) per sample and
lane, plus `undetermined_L<lane>_R{1,2}_001.fastq[.gz]`. Every sample in the sheet gets a
file even if no read matched it. Reads are written in cluster order and named
`@<Sample_ID>_<n>/1`, `@<Sample_ID>_<n>/2`. No-calls are emitted as `N` with quality `#`.
Quality scores use the bin table stored in each CBCL header.

### Index orientation

The i5 (Index2) orientation is taken from `RunInfo.xml` (`IsReverseComplement` on the
second index read) when present. Older runs without that attribute fall back to an
instrument-name heuristic from `RunParameters.xml`; `CUDA_DEMUX_I5_RC=0|1` overrides both.

### Example

```bash
./cuda-demux \
  --input /path/to/NovaSeqX_Run \
  --samplesheet /path/to/SampleSheet.csv \
  --output /path/to/output
```

## Illumina input requirements

### Run Folder Structure
The tool expects a standard Illumina run folder structure:
```
Run_Folder/
├── RunInfo.xml
├── RunParameters.xml
├── SampleSheet.csv
└── Data/
    └── Intensities/
        └── BaseCalls/
            └── L001/
                ├── C1.1/
                │   ├── L001_1.cbcl
                │   └── L001_2.cbcl
                ├── C2.1/
                └── ...
```

### Sample Sheet Format
The sample sheet should follow the Illumina format with sections for:
- `[Header]` - Run metadata
- `[Reads]` - Read structure
- `[BCLConvert_Data]` - Sample barcode mappings

Example:
```csv
[Header]
FileFormatVersion,2
RunName,MyRun
InstrumentPlatform,NextSeq1k2k

[Reads]
Read1Cycles,151
Read2Cycles,151
Index1Cycles,10
Index2Cycles,10

[BCLConvert_Data]
Sample_ID,Index,Index2
Sample1,ATCGATCGAT,TAGCTAGCTA
Sample2,GCTAGCTAGC,CGATCGATCG
```

## Performance

The tool is optimized for:
- Large-scale sequencing runs (tested with >1 billion clusters)
- NovaSeq, NextSeq, and other Illumina platforms using CBCL format
- Multi-GPU systems (future enhancement)

### Benchmarks
MiSeq i100 Plus run, 32.2M passing-filter clusters, 2x151 + 2x10, 24 samples, `--gzip`,
RTX A4500 + 24-core/48-thread host: **8 s wall** (1.2 s CBCL ingest, 5 s demux + gzip),
14 GB RSS, 3.7 GB of output. The GPU decodes batch k+1 while the host formats and
compresses batch k on every core; each compressed chunk is an independent gzip member
(as produced by pigz / bcl-convert). gzip compression is the remaining bottleneck: the
same run takes 11.2 s when built against zlib instead of libdeflate, all of the
difference being compression time (7.6 s vs 4.7 s).

### Pipeline
1. `RunInfo.xml` gives the read structure and i5 orientation; lanes are processed one at
   a time (peak host memory is one lane: PF clusters x cycles bytes).
2. CBCL ingest (OpenMP over cycles): header bin table + `non_pf_excluded` flag, tiles
   mapped by id to the filter files, blocks inflated with libdeflate/zlib.
3. GPU: shared-memory transpose from cycle-major to read-major text, 2-bit barcode
   packing, popcount matching against the sample table in constant memory.
4. Host: reads grouped by sample, formatted and compressed in parallel, written in
   cluster order.

## Illumina limitations

- The whole lane (PF clusters × cycles, one byte each) is held in host RAM while demuxing
- Requires sufficient GPU memory for barcode matching; batch size adapts to free memory
- Reads are named by ordinal, not by tile/x/y coordinates

## Illumina GPU memory sizing and batching

The batch size (clusters per GPU pass) is derived from free device memory
(`cudaMemGetInfo`, or a 2 GiB assumption if unavailable) times a working fraction, capped
at 1M clusters; two batches are in flight at once. Overrides:

- `--batch-size N` / `CUDA_DEMUX_BATCH_SIZE`
- `--gpu-mem-fraction F` / `CUDA_DEMUX_MEM_FRACTION` (0.05–0.95, default 0.40)
- `--device N` / `CUDA_DEMUX_DEVICE`
- `--barcode-mismatches N` / `CUDA_DEMUX_MISMATCHES`
- `OMP_NUM_THREADS` for CBCL ingest and FASTQ compression threads

`--no-adaptive-probe` is accepted for compatibility but has no effect.

## Validation

`tests/reference_check.py` is an independent numpy CBCL decoder. It decodes a run straight
from the CBCL/filter files, applies the same matching rule, and compares a sample of reads
(every N-th cluster plus the first/last of the lane) against the tool's FASTQ output,
including per-sample read counts:

```bash
python3 tests/reference_check.py --run <RUN_FOLDER> --samplesheet <CSV> --output <OUT_DIR>
```

`tests/make_subset_run.py` cuts a few tiles out of a real run into a small, valid run
folder (default: the first tile of each surface), handy as a seconds-long regression
fixture for a given instrument layout:

```bash
python3 tests/make_subset_run.py --run <RUN_FOLDER> --out <SUBSET_FOLDER> --lanes 1
```

Unit tests (`cuda-demux-unit-tests`, built with `-DBUILD_TESTING=ON`) cover the FASTQ
writer, including multi-member gzip output and batch ordering.

## Troubleshooting

1. **CUDA errors**: Ensure your GPU driver and CUDA toolkit are properly installed
2. **Memory issues**: Reduce batch size or ensure sufficient GPU memory
3. **File not found**: Verify the run folder structure matches Illumina standards

## Contributing

Contributions are welcome! Please:
1. Fork the repository
2. Create a feature branch
3. Make your changes
4. Submit a pull request

## License

This project is licensed under the MIT License - see the [LICENSE](LICENSE) file for details.

## Acknowledgments

- Uses tinyxml2 for XML parsing
- CUDA toolkit for GPU acceleration
- zlib for CBCL decompression
