"""Run the real GPU POD5 acceptance test and measure genomic reference agreement."""
import argparse
import gzip
import hashlib
import shutil
import subprocess
import tempfile
import urllib.request
from dataclasses import replace
from pathlib import Path
from uuid import UUID

import edlib
import pod5
import pysam

BONITO = "https://cdn.oxfordnanoportal.com/software/analysis/bonito"
REMORA = "https://raw.githubusercontent.com/nanoporetech/remora/0787dae2da818c49a3aaade10515b1e6df88e6bd/tests/data"
ONT_TEST = "https://raw.githubusercontent.com/nanoporetech/dorado/651980f48c21eb93a5c46c65e1f004136f02c07a/tests/data"
ONT_FASTQ = ("https://raw.githubusercontent.com/nanoporetech/dorado/651980f48c21eb93a5c46c65e1f004136f02c07a"
             "/tetra/test/data/input/rebase_test_data/barcoding_tests/FLO-MIN114_SQK-NBD114-96_fast")
ASSETS = {
    "unclassified.fastq": (f"{ONT_FASTQ}/unclassified/fastq_runid_9bf51088-8205-4cfa-9c95-98867d24702e_0_0.fastq",
                           "e322cffd46a8643e6521adffc92aabb59642a35940b05262ae2203cc2f304ef6"),
    "4khz.zip": (f"{BONITO}/dna_r10.4.1_e8.2_400bps_hac@v4.1.0.zip",
                 "604c9847371be7be5eaf50d8edf07b8b3ffec3709fbbdfad8e52e78cff803286"),
    "model.zip": (f"{BONITO}/dna_r10.4.1_e8.2_400bps_hac@v4.3.0.zip",
                  "8c9c7f1da3fe09481f2bde3442cba3c550c7bb8d306aa7854b06739c8987de20"),
    "raw.pod5": (f"{ONT_TEST}/barcode_demux/read_group_test/SQK-NBD114-96.pod5",
                 "bd31e817b4f1610cf57a031202d0f360647674d0193b3f80c28e9f202c2ae8fa"),
    "can_reads.pod5": (f"{REMORA}/can_reads.pod5",
                       "81a955f9c23d1820a4a0831e1d831746302a8ef42b3a67b98a9250f8a53b3d52"),
    "can_mappings.bam": (f"{REMORA}/can_mappings.bam",
                         "291e89b75c72d7bcbebf988f32933745e68638c1bd75eda64a7bc9e78eade94c"),
}


def check(condition, message):
    if not condition:
        raise AssertionError(message)


def fixtures(cache):
    cache.mkdir(parents=True, exist_ok=True)
    for name, (url, expected) in ASSETS.items():
        dest = cache / name
        if dest.is_file():
            check(hashlib.sha256(dest.read_bytes()).hexdigest() == expected, f"Invalid cached {dest}")
            continue
        with tempfile.TemporaryDirectory(dir=cache) as staging:
            download = Path(staging) / name
            with urllib.request.urlopen(url, timeout=90) as response, download.open("wb") as stream:
                shutil.copyfileobj(response, stream)
            check(hashlib.sha256(download.read_bytes()).hexdigest() == expected, url)
            download.replace(dest)


def read_outputs(output):
    reads, bins = {}, {}
    for path in output.glob("*.fastq.gz"):
        name = path.name.split(".")[0]
        bins[name] = set()
        with gzip.open(path, "rt") as stream:
            for header in stream:
                seq, plus, quality = (stream.readline().rstrip("\n") for _ in range(3))
                check(header.startswith("@") and plus == "+" and seq and len(seq) == len(quality), header)
                check(set(seq) <= set("ACGT") and all(33 <= ord(q) <= 73 for q in quality), header)
                read_id = header[1:].split()[0]
                check(read_id not in reads, f"Duplicate read {read_id}")
                bins[name].add(read_id)
                reads[read_id] = seq
    return reads, bins


def reference_check(reads, bam):
    compared = set()
    errors, bases = 0, 0
    agreements = []
    with pysam.AlignmentFile(bam) as mappings:
        for row in mappings:
            if row.is_unmapped or row.is_secondary or row.is_supplementary:
                continue
            ref = row.get_reference_sequence().upper()  # CIGAR and MD reconstruct the genomic reference
            if row.is_reverse:
                ref = ref.translate(str.maketrans("ACGT", "TGCA"))[::-1]
            check(row.query_name not in compared, f"Duplicate primary mapping {row.query_name}")
            seq = reads[row.query_name]
            distance = edlib.align(ref, seq, mode="HW")["editDistance"]
            fraction = 1 - distance / len(ref)
            print(f"{row.query_name}  {len(ref):6d} reference bases  {fraction:.2%}")
            agreements.append(fraction)
            errors += distance
            bases += len(ref)
            compared.add(row.query_name)
    check(compared == set(reads) and len(compared) == 14, "Reference/read ID mismatch")
    agreement = 1 - errors / bases
    print(f"{len(compared)} reads, {bases} reference bases, {errors} edits, "
          f"{agreement:.2%} aggregate agreement (per read {min(agreements):.2%}–{max(agreements):.2%})")
    check(errors <= 4200, f"Genomic fixture exceeded 4,200 edits: {errors}")


def check_recovery(command, source, work, expected):
    inputs = work / "recovery"
    inputs.mkdir()
    damaged_file = inputs / "b.pod5"
    damaged_file.write_bytes(b"truncated")
    damaged_id = UUID("a521ff7e-e926-40d8-bde0-978456ac080c")
    with pod5.Reader(source) as reader, pod5.Writer(inputs / "a.pod5") as first, pod5.Writer(inputs / "c.pod5") as last:
        records = (r.to_read() for r in reader.reads())
        good = next(records)
        first.add_read(good)
        first.add_read(replace(good, read_id=damaged_id, calibration=pod5.Calibration(offset=float("nan"), scale=1)))
        first.add_read(next(records))
        for good in records:
            last.add_read(good)

    out = work / "recovered"
    result = subprocess.run(command(inputs, "model.zip", out), capture_output=True, text=True)
    check(result.returncode == 0, result.stderr)
    for diagnostic in (str(damaged_file), str(damaged_id), "non-finite calibrated signal", "files=1 reads=1"):
        check(diagnostic in result.stderr, result.stderr)
    for path in expected.glob("*.fastq.gz"):
        check(gzip.decompress((out / path.name).read_bytes()) == gzip.decompress(path.read_bytes()),
              f"Recovery changed FASTQ records in {path.name}")

    # Both strict failures follow at least one good read. Failures must clean
    # up files created by this invocation and preserve existing output.
    out = work / "strict"
    out.mkdir()
    keep = out / "keep.txt"
    keep.write_text("previous output")

    def expect_failure(input_path, options, diagnostic):
        result = subprocess.run(command(input_path, "model.zip", out) + options, capture_output=True, text=True)
        check(result.returncode and diagnostic in result.stderr, result.stderr)
        check(list(out.iterdir()) == [keep] and keep.read_text() == "previous output", "Partial output on failure")

    expect_failure(inputs, ["--strict", "--call-batch", "1"], f"Unreadable POD5 read {damaged_id}")
    # With the damaged read removed, the corrupt file is the first failure.
    (inputs / "a.pod5").unlink()
    (inputs / "a.pod5").symlink_to(source)
    expect_failure(inputs, ["--strict", "--call-batch", "1"], f"Unreadable POD5 file {damaged_file}")
    expect_failure(damaged_file, [], "No callable signal reads")
    print("POD5 recovery preserved all six FASTQ records and their bins. Strict and all-corrupt inputs failed cleanly.")


def run(binary, cache, work):
    panel = Path(__file__).resolve().parents[1] / "barcodes" / "SQK-NBD114-96.fa"

    def command(raw, model, output):
        return [binary, "--nanopore", "--input", raw, "--model", cache / model,
                "--barcodes", panel, "--output", output, "--batch-size", "1", "--gzip"]

    out = work / "barcoded"
    subprocess.run(command(cache / "raw.pod5", "model.zip", out), check=True)
    reads, bins = read_outputs(out)
    with pod5.Reader(cache / "raw.pod5") as signal:
        check(set(signal.read_ids) == set(reads), "POD5 read IDs lost in output")
    check(len(bins) == 97, "Expected all 96 native barcodes plus unclassified")
    check({name: ids for name, ids in bins.items() if ids} == {
        "NB37": {"00050699-88b8-4d5d-a00f-f7dcd1640091", "0006350d-a561-4a95-806a-bb8d97ab91bc"},
        "NB42": {"73269e5f-6439-4f0a-8f8d-58ac0eb1c6e8", "00033bd4-a863-4040-9d83-21be12e624c0"},
        "unclassified": {"0004fb3a-eeed-402f-a7b7-4b03b1ed6caf", "0007ad6e-c62e-40df-b55c-8236e367b7b5"},
    }, "Unexpected 5 kHz barcode assignments")

    # One UUID in this signal fixture also has a published, independently
    # called FASTQ. Score the entire read, including both ends.
    lines = (cache / "unclassified.fastq").read_text().splitlines()
    published = {h.split()[0][1:]: seq for h, seq in zip(lines[::4], lines[1::4])}
    shared = published.keys() & reads.keys()
    check(len(shared) == 1, "Expected one paired 5 kHz reference call")
    ident, = shared
    ref = published[ident]
    edits = edlib.align(ref, reads[ident], mode="NW")["editDistance"]
    agreement = 1 - edits / len(ref)
    print(f"5 kHz published FASTQ: {ident}, {len(ref)} reference bases, {edits} edits, {agreement:.2%}")
    check(agreement >= 0.90, "5 kHz call differs substantially from published sequence")

    check_recovery(command, cache / "raw.pod5", work, out)

    out = work / "canonical"
    subprocess.run(command(cache / "can_reads.pod5", "4khz.zip", out), check=True)
    reads, bins = read_outputs(out)
    check(bins["unclassified"] == set(reads), "Barcodes assigned to an unbarcoded library")
    reference_check(reads, cache / "can_mappings.bam")

    mixed = work / "mixed"
    mixed.mkdir()
    (mixed / "a.pod5").symlink_to(cache / "raw.pod5")
    (mixed / "b.pod5").symlink_to(cache / "can_reads.pod5")
    out = work / "failed"
    result = subprocess.run(command(mixed, "model.zip", out), capture_output=True, text=True)
    check(result.returncode and "Unsupported POD5 chemistry" in result.stderr, result.stderr)
    check(not list(out.iterdir()), "Failed producer left partial FASTQ files")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument("--cache", type=Path, required=True, help="cache for pinned public models and fixtures")
    args = parser.parse_args()
    cache = args.cache.resolve()
    fixtures(cache)
    with tempfile.TemporaryDirectory() as tmp:
        run(args.binary.resolve(), cache, Path(tmp))
