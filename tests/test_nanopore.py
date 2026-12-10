"""Exercise the Nanopore CLI. GPU tests use only generated reads."""
import gzip
import os
import random
import signal
import subprocess
import sys
import tempfile
from pathlib import Path


def run(binary, reads, panel, out, *options, env=None, timeout=None):
    return subprocess.run(
        [binary, "--nanopore", "--input", reads, "--barcodes", panel,
         "--output", out, *options], capture_output=True, text=True, env=env, timeout=timeout)


def check(ok, message):
    if not ok:
        raise AssertionError(message)


def record(name, seq):
    return f"@{name} runid=test ch=12\n{seq}\n+{name}\n" + "I" * len(seq) + "\n"


def reverse(seq):
    return seq.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def invalid_panels(binary, root):
    reads = root / "in.fastq"
    reads.write_text(record("r", "AGTT"))
    panel, out = root / "barcodes.fa", root / "out"
    for invalid, error in [
        (">../elsewhere\nACGT", "FASTA ID"),
        (">unclassified\nACGT", "FASTA ID"),
        (">a\nACGT\n>a\nCGGT", "FASTA ID"),
        (">a\nACGTN", "Non-ACGT"),
        (">a\nAA", "length"),
        (">a\n" + "A" * 65, "64 bases"),
        (">a\nACCT\n>b\nAGGT", "reverse complement"),
    ]:
        panel.write_text(invalid)
        result = run(binary, reads, panel, out)
        check(result.returncode != 0 and error in result.stderr, result.stderr)
    check(not out.exists(), "invalid panel created output")
    panel.write_text(">a\nACCT\n")
    for name in ("in.fastq", "in.FQ.GZ"):
        reads = root / name
        reads.touch()
        result = run(binary, reads, panel, out, "--model", "weights.zip")
        check(result.returncode and "--model expects POD5 input" in result.stderr, result.stderr)
    result = run(binary, reads, panel, out, "--strict")
    check(result.returncode and "--strict applies to POD5 input" in result.stderr, result.stderr)
    check(not out.exists(), "invalid POD5 arguments created output")


def worker_failures(binary, root, panel):
    raw, worker, out = root / "input.pod5", root / "test-worker", root / "worker-errors"
    raw.touch()
    for finish, error in [("exit 23", "exited with code 23"),
                          ("kill -TERM $$", f"terminated by signal {signal.SIGTERM:d}"),
                          ("exit 0", "")]:
        worker.write_text("#!/bin/sh\nprintf '@good\\nACGT\\n+\\nIIII\\n@partial\\nACGT\\n+\\nI'\n" + finish + "\n")
        worker.chmod(0o700)
        result = run(binary, raw, panel, out, "--model", "weights.zip", "--batch-size", "1",
                     env={**os.environ, "CUDA_DEMUX_PYTHON": str(worker)}, timeout=60)
        prefix = f"POD5 basecaller {error}. " if error else ""
        diagnostic = f"Fatal error: {prefix}Invalid four-line FASTQ record 2 in POD5 worker output"
        check(result.returncode and diagnostic in result.stderr, result.stderr)
        check(not list(out.iterdir()), "worker failure left partial FASTQ files")


def gpu_tests(binary, root, allow_skip):
    reads = root / "reads"
    reads.mkdir()
    panel, out = root / "panel.fa", root / "out"
    a, b = "ACGATCCTGCAATGGCTACGAGTC", "GGATGGTCCTCGACATAGCGTTCG"
    rng = random.Random(37)
    long_code = "".join(rng.choices("ACGT", k=64))
    panel.write_text(f">a first barcode\n{a[:8].lower()}\n{a[8:]}\n>b\n{b}\n>long\n{long_code}\n>unused\n" +
                     "TTGCTAGATTACCGTAGATCCAGG\n")
    spacer = "N" * 350
    cases = [
        ("a", "NNN" + a + spacer),
        ("b", spacer + reverse(b).lower() + "NNN"),
        ("a", a[:10] + "T" + a[10:] + spacer),
        ("b", b[:7] + b[8:] + spacer),
        ("a", a[:4] + "A" + a[5:12] + "C" + a[13:] + spacer),
        ("a", reverse(a) + spacer + a),
        ("unclassified", a + spacer + b),
        ("unclassified", "N" * 150 + b + "N" * 150),
        ("unclassified", "AC"),
        ("unclassified", a + "N" + b),  # equal scores in one short window
        ("long", "NNNN" + reverse(long_code[:28] + long_code[29:])),
        ("a", "N" * (4 * 1024 * 1024 + 5) + reverse(a)),
    ]
    records = [record(f"r{i}", seq) for i, (_, seq) in enumerate(cases)]
    # Opposite creation order, concatenated gzip members, CRLF, final line
    # without a terminator, long lines and batches spanning files.
    (reads / "b.fq.gz").write_bytes(gzip.compress(records[5].encode()) +
                                     gzip.compress("".join(records[6:]).rstrip("\n").encode()))
    (reads / "a.fastq").write_bytes("".join(records[:5]).replace("\n", "\r\n").encode())
    result = run(binary, reads, panel, out, "--gzip-level", "2", "--batch-size", "3")
    if allow_skip and result.returncode and "selecting Nanopore CUDA device" in result.stderr and any(
            s in result.stderr for s in ["no CUDA-capable device", "driver version is insufficient"]):
        print(result.stderr)
        sys.exit(77)
    check(result.returncode == 0, result.stderr)
    check("Nanopore reads: 12, classified: 8, unclassified: 4" in result.stdout, result.stdout)
    for name in ["a", "b", "long", "unused", "unclassified"]:
        expected = "".join(rec for rec, (dest, _) in zip(records, cases) if dest == name)
        actual = gzip.decompress((out / (name + ".fastq.gz")).read_bytes()).decode()
        check(actual == expected, f"incorrect records in {name}")

    # One hit from the second panel entry handled by thread zero (index 64).
    # Equal-distance ties between those samples must survive the reduction.
    codes = [a] + ["".join(rng.choices("ACGT", k=24)) for _ in range(63)] + [a[:-1] + "A"]
    panel.write_text("".join(f">s{i}\n{seq}\n" for i, seq in enumerate(codes)))
    single = root / "one.fastq"
    exact = record("exact", codes[64])
    tie = record("tie", a[:-1] + "N")
    single.write_text(exact + tie)
    plain = root / "plain"
    result = run(binary, single, panel, plain, "--barcode-edits", "1")
    check(result.returncode == 0, result.stderr)
    check((plain / "s64.fastq").read_text() == exact, "sample index 64 lost")
    check((plain / "unclassified.fastq").read_text() == tie, "ambiguous read assigned")

    worker_failures(binary, root, panel)

    # A malformed record after a flushed batch must report failure and clean
    # its outputs. Existing files must survive both collisions and retries.
    panel.write_text(f">a\n{a}\n>b\n{b}\n")
    failure_out = root / "failure"
    single.write_text(record("good", a) + "@bad\nACGT\n+\nII\n")
    result = run(binary, single, panel, failure_out, "--batch-size", "1")
    check(result.returncode != 0 and "record 2" in result.stderr, result.stderr)
    check(not list(failure_out.iterdir()), "partial output after invalid FASTQ")
    damaged = root / "damaged.fq.gz"
    damaged.write_bytes(gzip.compress(record("good", a).encode())[:-6])
    result = run(binary, damaged, panel, failure_out)
    check(result.returncode != 0 and not list(failure_out.iterdir()), "damaged gzip accepted")
    existing = failure_out / "b.fastq"
    existing.write_text("keep")
    result = run(binary, single, panel, failure_out)
    check(result.returncode != 0 and existing.read_text() == "keep", "existing output overwritten")
    check(list(failure_out.iterdir()) == [existing], "partial output after collision")


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as directory:
        root = Path(directory)
        if "--validate" in sys.argv:
            invalid_panels(sys.argv[1], root)
        else:
            gpu_tests(sys.argv[1], root, "--allow-no-gpu" in sys.argv)
