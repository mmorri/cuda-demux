"""Exercise the Nanopore CLI. GPU tests use only generated reads."""
import gzip
import json
import random
import subprocess
import sys
import tempfile
from pathlib import Path


def run(binary, reads, panel, out, *options):
    return subprocess.run(
        [binary, "--nanopore", "--input", reads, "--barcodes", panel,
         "--output", out, *options], capture_output=True, text=True)


def check(ok, message):
    if not ok:
        raise AssertionError(message)


def record(name, seq):
    return f"@{name} runid=test ch=12\n{seq}\n+{name}\n" + "I" * len(seq) + "\n"


def reverse(seq):
    return seq.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def invalid_panels(binary, root):
    result = subprocess.run([binary, "--version"], capture_output=True, text=True)
    check(result.returncode == 0 and result.stdout.startswith("cuda-demux ") and
          len(result.stdout.split()) == 2, result.stdout + result.stderr)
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
    counts = root / "counts.json"
    result = run(binary, reads, panel, out, "--gzip-level", "2", "--batch-size", "3", "--summary", counts)
    if allow_skip and result.returncode and "selecting Nanopore CUDA device" in result.stderr and any(
            s in result.stderr for s in ["no CUDA-capable device", "driver version is insufficient"]):
        print(result.stderr)
        sys.exit(77)
    check(result.returncode == 0, result.stderr)
    check(result.stdout == "Nanopore reads: 12, classified: 8, unclassified: 4\n", result.stdout)
    report = json.loads(counts.read_text())
    check((report["mode"], report["barcode_edits"], report["reads"], report["reads_classified"],
           report["reads_unclassified"]) == ("demultiplex", 2, 12, 8, 4), report)
    check(report["barcodes"] == [{"name": "a", "length": 24, "reads": 5}, {"name": "b", "length": 24, "reads": 2},
                                 {"name": "long", "length": 64, "reads": 1},
                                 {"name": "unused", "length": 24, "reads": 0}], report["barcodes"])
    # An existing summary is kept; the run fails before writing reads.
    result = run(binary, reads, panel, root / "again", "--summary", counts)
    check(result.returncode != 0 and json.loads(counts.read_text()) == report, "summary overwritten")
    check(not list((root / "again").iterdir()), "partial output after summary collision")
    for name in ["a", "b", "long", "unused", "unclassified"]:
        expected = "".join(rec for rec, (dest, _) in zip(records, cases) if dest == name)
        actual = gzip.decompress((out / (name + ".fastq.gz")).read_bytes()).decode()
        check(actual == expected, f"incorrect records in {name}")

    # The same records as one gzip stream on standard input, and through a pipe
    # named as a path, give the same files.
    stream = gzip.compress("".join(records).encode())
    for name, source in [("piped", "-"), ("device", "/dev/stdin")]:
        piped = root / name
        result = subprocess.run([binary, "--nanopore", "--input", source, "--barcodes", panel, "--output", piped,
                                 "--batch-size", "3"], input=stream, capture_output=True)
        check(result.returncode == 0 and b"classified: 8, unclassified: 4" in result.stdout, result.stderr)
        for sample in ["a", "b", "long", "unused", "unclassified"]:
            check((piped / (sample + ".fastq")).read_bytes() ==
                  gzip.decompress((out / (sample + ".fastq.gz")).read_bytes()), f"{name} input differs in {sample}")
    result = subprocess.run([binary, "--nanopore", "--input", "-", "--barcodes", panel, "--output", root / "cut"],
                            input=stream[:-8], capture_output=True, text=False)
    check(result.returncode != 0 and b"Reading standard input" in result.stderr, result.stderr)
    check(not list((root / "cut").iterdir()), "partial output after damaged standard input")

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

    # A read of length zero is kept and matches nothing. A file that ends
    # where its quality line should start is rejected.
    panel.write_text(f">a\n{a}\n>b\n{b}\n")
    empty = record("empty", "")
    single.write_text(record("first", a) + empty + record("last", b))
    result = run(binary, single, panel, root / "zero", "--batch-size", "2")
    check(result.returncode == 0 and "reads: 3, classified: 2, unclassified: 1" in result.stdout,
          result.stdout + result.stderr)
    check((root / "zero" / "unclassified.fastq").read_text() == empty, "zero-length read not preserved")
    single.write_text(record("first", a) + empty[:-1])
    result = run(binary, single, panel, root / "zero_cut")
    check(result.returncode != 0 and "record 2" in result.stderr and not list((root / "zero_cut").iterdir()),
          "record without a quality line accepted")

    # A malformed record after a flushed batch must report failure and clean
    # its outputs. Existing files must survive both collisions and retries.
    panel.write_text(f">a\n{a}\n>b\n{b}\n")
    failure_out = root / "failure"
    single.write_text(record("good", a) + "@bad\nACGT\n+\nII\n")
    result = run(binary, single, panel, failure_out, "--batch-size", "1", "--summary", failure_out / "counts.json")
    check(result.returncode != 0 and "record 2" in result.stderr, result.stderr)
    check(not list(failure_out.iterdir()), "partial output after invalid FASTQ")
    damaged = root / "damaged.fq.gz"
    damaged.write_bytes(gzip.compress(record("good", a).encode())[:-6])
    result = run(binary, damaged, panel, failure_out)
    check(result.returncode != 0 and not list(failure_out.iterdir()), "damaged gzip accepted")
    # The same damage where every record still decodes: only the missing
    # trailer, or the cut second member, tells. Larger than one read buffer.
    whole = gzip.compress("".join(record(f"g{i}", a + b) for i in range(2000)).encode())
    for name, content in [("trailer", whole[:-8]), ("member", whole + whole[:-1]),
                          ("middle", whole + whole[:len(whole) // 2])]:
        damaged.write_bytes(content)
        result = run(binary, damaged, panel, failure_out, "--batch-size", "64")
        check(result.returncode != 0 and "Reading" in result.stderr, f"damaged gzip ({name}): {result.stderr}")
        check(not list(failure_out.iterdir()), f"partial output after damaged gzip ({name})")
        report = root / "damaged.json"
        result = subprocess.run([binary, "--nanopore", "--tag", "--cpu", "--input", damaged, "--barcodes", panel,
                                 "--summary", report], capture_output=True, text=True)
        check(result.returncode != 0 and not report.exists(), f"damaged gzip tagged ({name})")
    existing = failure_out / "b.fastq"
    existing.write_text("keep")
    result = run(binary, single, panel, failure_out)
    check(result.returncode != 0 and existing.read_text() == "keep", "existing output overwritten")
    check(list(failure_out.iterdir()) == [existing], "partial output after collision")


def tag_tests(binary, root):
    """--tag reports every barcode on a read; the default mode assigns at most one."""
    # Two adapters that occur together on one read, and a shorter one searched
    # in the first and last 100 bases only.
    left = "ACACTCTTTCCCTACACGACGCTCTTCCGATCT"
    right = "AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC"
    short = "AAGCAGTGGTATCAACGCAGAGT"
    panel = root / "tags.fa"
    panel.write_text(f">left\n{left}\n>right 3' adapter\n{right}\n>short window=100 note\n{short}\n")
    gap = "N" * 350
    one_edit = left[:11] + "G" + left[12:]
    cases = [
        ("both", left + gap + right, [("left", "front", "forward", 0, 33), ("right", "rear", "forward", 0, 417)]),
        ("near", "NNN" + left + "NNNNN" + right + gap,
         [("left", "front", "forward", 0, 36), ("right", "front", "forward", 0, 75)]),
        ("turned", gap + reverse(left).lower(), [("left", "rear", "reverse", 0, 383)]),
        ("edit", one_edit + gap, [("left", "front", "forward", 1, 33)]),
        ("outside", "N" * 110 + short + gap, []),
        ("inside", "N" * 70 + short + gap, [("short", "front", "forward", 0, 93)]),
        ("ends", left + gap + reverse(left),
         [("left", "front", "forward", 0, 33), ("left", "rear", "reverse", 0, 416)]),
        ("fits", "NN" + right, [("right", "front", "forward", 0, 36)]),
        ("tail", "N" * 100 + short, [("short", "rear", "forward", 0, 123)]),
        ("tiny", "AC", []),
        ("none", gap, []),
    ]
    reads = root / "tagged.fastq"
    reads.write_text("".join(record(name, seq) for name, seq, _ in cases))

    def tag(*options):
        return subprocess.run([binary, "--nanopore", "--tag", "--input", reads, "--barcodes", panel,
                               *options], capture_output=True, text=True)

    def table(edits=2, forward_only=False, min_length=0):
        lines = ["read_id\tread_length\tbarcode\tend\torientation\tedits\tmatch_end"]
        for name, seq, hits in cases:
            for barcode, end, orientation, distance, position in hits:
                if len(seq) >= min_length and distance <= edits and not (forward_only and orientation == "reverse"):
                    lines.append(f"{name}\t{len(seq)}\t{barcode}\t{end}\t{orientation}\t{distance}\t{position}")
        return "\n".join(lines) + "\n"

    summary, rows = root / "tags.json", root / "tags.tsv"
    result = tag("--summary", summary, "--tag-reads", rows, "--batch-size", "3")
    check(result.returncode == 0, result.stderr)
    check(result.stdout == "Nanopore reads: 11, tagged: 8, untagged: 3, multiple barcodes: 2; "
                           "left: 5, right: 3, short: 2\n", result.stdout)
    check(rows.read_text() == table(), rows.read_text())
    report = json.loads(summary.read_text())
    check((report["reads"], report["reads_tagged"], report["reads_untagged"], report["reads_skipped_short"],
           report["reads_with_multiple_barcodes"]) == (11, 8, 3, 0, 2), "tag totals")
    check(report["barcodes"][0] == {"name": "left", "length": 33, "window": 150, "reads": 5, "forward": 4,
                                    "reverse": 2, "front": 4, "rear": 2, "reads_by_edits": [4, 1, 0]},
          report["barcodes"][0])
    check(report["barcodes"][2]["window"] == 100 and report["barcodes"][2]["reads"] == 2, "barcode window")
    check(report["combinations"] == [{"barcodes": ["left"], "reads": 3},
                                     {"barcodes": ["left", "right"], "reads": 2},
                                     {"barcodes": ["right"], "reads": 1},
                                     {"barcodes": ["short"], "reads": 2}], report["combinations"])
    check(report["pairs"] == [{"barcodes": ["left", "right"], "reads": 2}], report["pairs"])

    # Existing reports are kept, and a failed run leaves none behind.
    result = tag("--summary", summary)
    check(result.returncode != 0 and json.loads(summary.read_text()) == report, "summary overwritten")
    # Every variant on the GPU and with the host matcher, which must agree.
    for options, text in [((), table()),
                          (("--barcode-edits", "0"), table(edits=0)),
                          (("--barcode-edits", "4", "--batch-size", "2"), table(edits=4)),
                          (("--forward-only",), table(forward_only=True)),
                          (("--min-length", "150"), table(min_length=150))]:
        outputs = []
        for matcher in [(), ("--cpu",)]:
            rows.unlink()
            result = tag("--tag-reads", rows, "--timing", *options, *matcher)
            check(result.returncode == 0 and rows.read_text() == text, f"{options} {matcher}: {result.stderr}")
            check(result.stderr.count("Timing (s):") == 2, result.stderr)
            outputs.append(result.stdout)
        check(outputs[0] == outputs[1], f"{options}: host and GPU counts differ")
    check("skipped (shorter than 150): 3" in result.stdout, result.stdout)
    for matcher in [(), ("--cpu",)]:
        result = subprocess.run([binary, "--nanopore", "--tag", "--input", "-", "--barcodes", panel,
                                 "--min-length", "1", *matcher], input=record("empty", "") + record("one", left),
                                capture_output=True, text=True)
        check(result.returncode == 0 and "reads: 2, tagged: 1, untagged: 0, skipped (shorter than 1): 1" in
              result.stdout, f"zero-length read {matcher}: {result.stdout}{result.stderr}")
    rows.unlink()
    result = subprocess.run([binary, "--nanopore", "--tag", "--cpu", "--input", "-", "--barcodes", panel,
                             "--tag-reads", rows], input=reads.read_text(), capture_output=True, text=True)
    check(result.returncode == 0 and rows.read_text() == table(), f"standard input: {result.stderr}")

    # The default mode still assigns one barcode per read: the reads carrying
    # two different barcodes stay unclassified there.
    out = root / "tag_demux"
    result = run(binary, reads, panel, out, "--timing")
    check(result.returncode == 0 and result.stderr.count("Timing (s):") == 2, result.stderr)
    unclassified = (out / "unclassified.fastq").read_text()
    check("@both " in unclassified and "@near " in unclassified, "two barcodes assigned by default mode")
    check("@outside " in (out / "short.fastq").read_text(), "window= applied outside --tag")

    for options, error in [(("--output", root / "unused"), "--tag writes no reads"),
                           (("--gzip",), "--tag writes no reads")]:
        result = tag(*options)
        check(result.returncode != 0 and error in result.stderr, result.stderr)
    result = run(binary, reads, panel, root / "unused", "--forward-only")
    check(result.returncode != 0 and "require --nanopore --tag" in result.stderr, result.stderr)
    for header, error in [("short window=0", "window="), ("short window=151", "window="),
                          ("short window=1x", "window="), ("short window=20", "shorter than the barcode")]:
        panel.write_text(f">{header}\n{short}\n")
        result = tag()
        check(result.returncode != 0 and error in result.stderr, result.stderr)
    check(not (root / "unused").exists(), "rejected options created output")


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as directory:
        root = Path(directory)
        if "--validate" in sys.argv:
            invalid_panels(sys.argv[1], root)
        else:
            gpu_tests(sys.argv[1], root, "--allow-no-gpu" in sys.argv)
            tag_tests(sys.argv[1], root)
