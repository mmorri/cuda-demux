# POD5 caller: suggested next steps

Suggestions that follow from a review of the POD5 basecaller (commit `7f99333`) and the changes on the branch
`review/batched-gpu-decode`, tested on a Jetson AGX Orin 64 GB (JetPack 6, CUDA 12.6). They are ordered by how much
they matter. Figures come from the repo's own 14 reference reads and 6 barcoded reads, and from 100 and 1,000 reads
of a 5 kHz MinION run with Lambda control DNA (truth: Lambda NC_001416.1).

## Where the branch leaves things

| | `7f99333` | branch tip |
|---|---|---|
| 100 real reads (2,287,617 samples), wall time with start-up | 94.6 s | 9.0 s |
| 1,000 real reads (22,992,199 samples), calling only, default batch | not run | 34.9 s (659,000 samples/s) |
| Same bases as `7f99333` | | 99 of 100 reads; 1 base of 167,990 differs (half-precision rounding) |
| Acceptance test | 3,804 edits in 87,252 bases | the same |
| Quality values | about 10 Phred too high | unchanged by default; `--calibrated-quality` (5 kHz) |

Accuracy on 414 Lambda reads, same 1,000 reads, same device:

| caller | edits | alignment columns | identity | wall time |
|---|---|---|---|---|
| this caller (HAC v4.3.0 weights) | 41,113 | 1,287,311 | 96.81% | 38.4 s |
| Dorado 2.1.2, HAC v4.3.0 | 38,394 | 1,285,403 | 97.01% | 8.3 s |
| Dorado 2.1.2, SUP v5.2.0 | 18,985 | 1,285,176 | 98.52% | 23.0 s |

## 1. Purpose of the integrated caller

The integrated caller serves the one-pass POD5-to-sample-FASTQ workflow without a separate basecalling executable.
The README records the same-weight Lambda comparison above. The original review considered two directions:

- **No second program to install** (one binary, one pass from POD5 to sorted reads): then say so in the README,
  state the accuracy cost above, and keep the caller simple.
- **Accuracy comparable to Dorado**: then the decoder needs a beam search over the posteriors instead of the
  single best path, the start-of-read signal should be trimmed before the normalisation quantiles are taken
  (`src/pod5_basecall.py`, the quantile step), and the window seams should be stitched rather than decoded from a
  free start each time. These are the likely causes of the gap; none was measured on its own.

## 2. Compiled CUDA traceback (implemented)

Before the compiled kernel, the traceback ran on the GPU with one Python step per frame. Its time falls in proportion to
the batch: 87.4 s at batch 128, 24.8 s at 512 (default), 8.9 s at 2,048 on the 1,000 reads, while the encoder stays
near 9 s. One CUDA kernel (or a TorchScript/Triton loop) for the whole frame loop would remove most of that time at
any batch size and make the default batch a question of memory only. A MinION run wrote about 632,000 samples per
second; the default batch now just keeps up with one flow cell, with no margin.

The executable now ships a single CUDA kernel for the forward and reverse
frame loops. On the RTX A4500, decoding 64 FP16 windows of 1,500 frames
took 3.9 ms versus 731.8 ms with the PyTorch loop (median of three warm runs,
same scores, including copying the calls to the host). On the 14-read POD5
fixture the sequences and qualities were byte-identical. End-to-end wall time
including startup was 2.54 s versus 3.45 s in one run of each version.
These workstation timings cover the compiled kernel; the AGX Orin figures
above were measured with the earlier batched implementation.

## 3. Do not lose a run to one bad file or read

One truncated `.pod5` in a directory ends the run with `IOError: Invalid signature in file`, exit 1, and all
output is removed. A read with a non-finite sample does the same. Suggestion: skip and count unreadable files and
reads on stderr (as empty reads already are), and fail only when nothing could be called; or add `--strict` for the
current behaviour.

## 4. Report the worker's own failure

When the Python worker dies in the middle of a record, the message is
`Fatal error: Invalid four-line FASTQ record N in <file>.pod5`, which blames the input. In the POD5 path, catch the
parse error, call `finish()`, and report the worker's exit code or signal first (`src/nanopore.cpp`, the FASTQ
parser and `caller.finish()`).

## 5. Make the tests prove more

- `tests/check_pod5.py` now limits the genomic fixture to 4,200 edits against the measured 3,804.
- 5 kHz accuracy rests on one 300-base comparison with a fast-model call. Add a 5 kHz reference comparison
  against a known sequence.
- Nothing checks quality values. Add a check of predicted against observed error on the reference reads.
- Register `tests/check_pod5_decode.py` (CPU only, a few seconds, no model files) in CTest so CI runs it.

## 6. Quality values

`--calibrated-quality` brings the mean distance between written and observed quality from 10.1 to 0.38 on the run
it was fitted on and to 0.91 on a run from another flow cell. Before making it the default:

- check it on more runs and on more than one organism;
- count deletions, which the current fit leaves out;
- fit a table for the 4 kHz model (none could be made: no control reads at 4 kHz);
- until then, say in the README how far off the default values are (a base written Q40 behaves as about Q30,
  Q20 as about Q11), not only that they are uncalibrated.

## 7. Smaller items

- `--model` with FASTQ input reports a POD5 signature error; say "--model expects POD5 input" instead.
- Measure the window seams: each window is traced from a free start, so a base can be duplicated or dropped at a
  seam. The code comment says this cannot happen.
- Let the user name the Python interpreter (for example `CUDA_DEMUX_PYTHON`); today `python3` is taken from `PATH`.
- `configure_file(@ONLY)` would substitute any `@word@` in the script, and the whole script travels as one
  argument (Linux limit 128 KiB; 18 KiB today). A comment in the script would prevent surprises.
- README pins `pod5==0.3.39`; 0.3.49 works. Either loosen the pin or say why it is needed.
- Add the read start time to the FASTQ header; tools that order reads in time expect it.
- Detect duplicate read ids across the files of a directory.
- Say in the README that the model archive must be the unmodified download (it is accepted by digest), and name
  the licence the weights are published under.

## Open questions

1. Is half precision required? It is why calls depend slightly on the batch: with the batch halved under memory
   pressure, 9 to 18 bases of 167,990 changed on the 100 reads.
2. Default batch: 512 (2.6 GiB of GPU memory, safe beside other GPU work) or larger (2,048 needs 7.6 GiB and halves
   the time)?
