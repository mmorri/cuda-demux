# CUDA-Demux

**CUDA-Demux** converts raw Oxford Nanopore DNA POD5 to per-sample FASTQ on NVIDIA GPUs. It also demultiplexes previously basecalled Nanopore FASTQ and Illumina BCL/CBCL runs. It can split BAM files by existing assignments from Oxford Nanopore, PacBio and Ion Torrent.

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
   ```

## Supported inputs

| Source | Input | Mode | Output |
| --- | --- | --- | --- |
| Illumina | BCL or CBCL run folder with sample sheet | Default | FASTQ |
| Oxford Nanopore | Basecalled FASTQ or FASTQ.gz | `--nanopore` | FASTQ |
| Oxford Nanopore | Supported Kit 14 DNA POD5 and model | `--nanopore --model` | FASTQ |
| [Oxford Nanopore Dorado](https://software-docs.nanoporetech.com/dorado/latest/barcoding/barcoding/) | BAM with `BC:Z` labels | `--split-bam nanopore` | BAM per barcode or alias |
| [PacBio HiFi](https://pacbiofileformats.readthedocs.io/en/13.1/BAM.html#barcode-analysis) | BAM with `bc:B:S` index pairs | `--split-bam pacbio` | BAM per ordered pair |
| [Ion Torrent](https://documents.thermofisher.com/TFS-Assets/LSG/manuals/MAN0017530_TorrentSuite5.8_UG.pdf#page=393) | BAM with `RG:Z` linked to `@RG ID` | `--split-bam iontorrent` | BAM per full read group |
| Any platform | BAM with `RG:Z` linked to `@RG SM` | `--split-bam sample` | BAM per sample name |

### Split an already assigned BAM

This optional CPU mode reads existing metadata. It preserves the header, records,
tags, and relative order within each group. It does not call bases, infer barcodes
from sequences, convert to FASTQ, or generate BAM indexes. It works with
unaligned BAMs and requires no input index. The compiled CLI still links the CUDA
runtime. The standalone Python entry point runs without the CUDA build.

```bash
python3 -m venv .venv-bam
.venv-bam/bin/python -m pip install pysam==0.23.3
export CUDA_DEMUX_PYTHON="$PWD/.venv-bam/bin/python"

build/cuda-demux --split-bam pacbio --input assigned.bam --output by-pair
# Standalone equivalent for a CPU-only system
"$CUDA_DEMUX_PYTHON" -I src/split_bam.py pacbio assigned.bam by-pair-cpu
```

Use a new output directory on a filesystem that supports hard links. Each group
has a numbered, sanitized filename. `groups.tsv` maps the original label to its
record count and filename. Missing assignments go to `unclassified.bam` with an
empty label in the table. Empty input, no usable assignments, invalid tag types
and existing output directories are errors. The splitter opens one writer per
group, so the number of groups must fit the process's open-file limit.

- For Dorado, the label `unclassified` also goes to the unclassified file.
- For PacBio, indices are zero-based. The pair `0-4` stays distinct from `4-0`.
  Use one barcode numbering scheme per input file.
- Ion Torrent mode keeps the run ID in each group. A run with only one read
  group produces one assigned file. Sample mode combines read groups with
  identical sample names. Unresolved read groups are unclassified.

To add another vendor's preassigned BAM format, implement its metadata lookup
in `classifier()` in `src/split_bam.py`, expose the mode in `src/main.cpp` and
add synthetic header and tag fixtures to `tests/test_split_bam.py`. Validate
vendor exports separately before claiming support for a new raw format.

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

Use the integrated caller to turn raw signal into per-sample FASTQ in one pass,
without installing a separate basecalling executable. It supports simplex R10.4.1 / E8.2 Kit 14 DNA at 400 bases/s.
Install CUDA-enabled PyTorch in the environment used by `python3`. To select
a virtual environment explicitly, set `CUDA_DEMUX_PYTHON` to its Python
executable. On Orin, use the PyTorch build for your JetPack version. The POD5 path uses the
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
Directories are searched recursively. Each read's signal is cut into
overlapping windows, and windows from consecutive reads are called together,
512 at a time by default. The encoder runs on the GPU. On Orin and other
GPUs with compute capability 7.5 or higher, a compiled CUDA kernel traces
the 4-mer CRF scores. Each block processes one complete window. Called reads stream into the barcode matcher in input order.

```bash
./build-orin/cuda-demux --nanopore --input pod5/ --model "$MODEL" \
  --barcodes barcodes/SQK-NBD114-96.fa --output demultiplexed/ --gzip
```

`--call-batch N` sets how many signal windows are called together (default
512). The environment variable `CUDA_DEMUX_CALL_BATCH` does the same. A
smaller batch needs less GPU memory and takes longer. If the GPU runs out of
memory, the caller halves the batch, says so on stderr and continues. The
network runs in half precision, so another batch size can change the last
place of some scores and, with them, a few bases in a hundred thousand.

By default, the caller skips unreadable POD5 files and reads with damaged
signal. It writes the affected paths and read IDs (when available) to stderr
and reports the number of files and reads skipped. Use `--strict` to stop at
the first such error and remove FASTQ files created by that invocation.
In both modes, incompatible chemistry, a basecaller failure, or an input
with no callable reads fails the run.

Each FASTQ record carries the POD5 read UUID, run ID, channel and model.
Quality characters estimate substitution confidence conditional on a base
being emitted. By default the estimates are written as they are, capped at
Q40, and they are too high: on the 14 reference reads of the acceptance test,
bases written at Q40 are wrong 59 times in 25,943 (Q26), and those written
at Q30 are right as often as Q19 would predict.

`--calibrated-quality` writes instead, for each estimate, the Phred value
observed on Lambda control DNA, between Q3 and Q35. It is available for the
5 kHz model only. The table was fitted on the control reads of one MinION run
and checked on a run from another flow cell, where calibrated and observed
values agreed to about one unit. A called base counts as wrong when it is
mismatched or inserted against the reference; missing bases are not counted.
Check the table against your own control reads before filtering on it. Reads
with no called bases are skipped and counted on stderr.

### Already-basecalled FASTQ

For untrimmed four-line FASTQ, use the same barcode FASTA and omit `--model`.

```bash
./build-orin/cuda-demux --nanopore --input fastq_pass/ --barcodes barcodes.fa \
  --output demultiplexed/ --gzip
```

- `--input` accepts one plain or gzipped FASTQ, or a directory containing
  `.fastq`, `.fq`, `.fastq.gz` or `.fq.gz` files at its top level. Files are
  processed in filename order.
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
- Barcode matching batches default to 512 reads with an 8 MiB FASTQ data budget. A read larger
  than the budget is processed individually. Only the end windows are sent
  to the GPU. Use `--batch-size N` and `--device N` to select the read cap
  and CUDA device.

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

On 414 Lambda control reads from a 5 kHz MinION run, the earlier batched
decoder achieved 96.81% alignment identity. Dorado HAC with the same model
achieved 97.01% on those reads. [Review measurements](POD5_NEXT_STEPS.md)

On an RTX A4500 the raw 4 kHz test produced 3,804 edits across 87,252
reference bases (95.64% aggregate agreement, 81.36–98.97% per read).
The 5 kHz fixture produced two NB37, two NB42 and two unclassified reads.
The earlier batched PyTorch decoder ran on a Jetson AGX Orin 64GB
(JetPack 6) and gave the same
3,804 edits. Calling the 14 reads (1,016,064 samples) takes 9 s there with
batched windows, against 52 s with one window per network pass, start-up
included. Throughput and memory use on full runs still need measurement. The
FASTQ-only regression test is `python3 tests/test_nanopore.py ./build-orin/cuda-demux`.

CTest runs `pod5-decode-cpu` when its Python interpreter has NumPy and PyTorch.
It checks the batched encoder and traceback against one-window references on
synthetic input. Run it directly with `python3 tests/check_pod5_decode.py`. To exercise the compiled kernel,
run `python3 tests/check_pod5_decode.py --device cuda:0 --ptx build-orin/generated/pod5_traceback.ptx`.
The executable includes the PTX and loads it through the CUDA driver at runtime.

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

[MIT + NO CLAUDE License (MITNC-1.0)](LICENSE).

## Acknowledgments

- Uses tinyxml2 for XML parsing
- CUDA toolkit for GPU acceleration
- zlib for CBCL decompression
