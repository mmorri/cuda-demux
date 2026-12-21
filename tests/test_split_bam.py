"""Check CLI routing and lossless BAM partitioning using metadata-only records."""
import csv
import os
import subprocess
import sys
import tempfile
from array import array
from pathlib import Path

try:
    import pysam
except ImportError:
    print("pysam unavailable")
    sys.exit(77)

binary = Path(sys.argv[1]).resolve()
header = {"SQ": [], "HD": {"VN": "1.6"}, "RG": [
    {"ID": "run1.group", "SM": "shared"},
    {"ID": "run2.group", "SM": "shared"},
    {"ID": "run2.other", "SM": "second"},
]}


def fixture(path, tags):
    with pysam.AlignmentFile(str(path), "wb", header=header) as out:
        for i, values in enumerate(tags):
            record = pysam.AlignedSegment()
            record.query_name = f"record{i}"
            record.flag = 4
            record.set_tag("ZZ", f"keep{i}")
            for key, value in values.items():
                record.set_tag(key, value)
            out.write(record)


def read(path):
    with pysam.AlignmentFile(str(path), "rb", check_sq=False) as stream:
        assert stream.header.to_dict() == header
        return [record.to_string() for record in stream.fetch(until_eof=True)]


def run(mode, source, dest, *extra, error=None):
    proc = subprocess.run([str(binary), "--output", str(dest), "--split-bam", mode,
                           "--input", str(source), *extra], capture_output=True, text=True,
                          env={**os.environ, "CUDA_DEMUX_PYTHON": sys.executable})
    if error:
        assert proc.returncode != 0 and error in proc.stderr, (proc, error)
    else:
        assert proc.returncode == 0, proc.stderr


def check(mode, expected):
    out = root / mode
    run(mode, source, out)
    with (out / "groups.tsv").open() as manifest:
        rows = list(csv.DictReader(manifest, delimiter="\t"))
    assert len(rows) == len(expected)
    original = read(source)
    for row in rows:
        path = out / row["file"]
        assert path.resolve().parent == out
        ids = expected[row["group"]]
        assert int(row["records"]) == len(ids)
        assert read(path) == [original[i] for i in ids]
    assert len(list(out.glob("*.bam"))) == len(expected)
    run(mode, source, out, error="already exists")


with tempfile.TemporaryDirectory() as tmp:
    root = Path(tmp).resolve()
    source = root / "metadata only.bam"
    fixture(source, [
        {"BC": "../A", "bc": array("H", [0, 4]), "RG": "run1.group"},
        {"BC": ".._A", "bc": array("H", [4, 0]), "RG": "run2.group"},
        {"BC": "../A", "bc": array("H", [0, 4]), "RG": "run2.other"},
        {"BC": "unclassified", "RG": "unlisted"}, {},
    ])
    check("pacbio", {"0-4": [0, 2], "4-0": [1], "": [3, 4]})
    check("nanopore", {"../A": [0, 2], ".._A": [1], "": [3, 4]})
    check("iontorrent", {"run1.group": [0], "run2.group": [1], "run2.other": [2], "": [3, 4]})
    check("sample", {"shared": [0, 1], "second": [2], "": [3, 4]})

    dest = root / "failed"
    run("unknown", source, dest, error="--split-bam")
    run("pacbio", source, dest, "--nanopore", error="--split-bam")
    fixture(source, [{"bc": array("H", [2, 3])}, {"bc": "bad"}])
    run("pacbio", source, dest, error="bc:B:S")
    run("nanopore", source, dest, error="no assigned records")
    fixture(source, [])
    run("sample", source, dest, error="no records")
    fixture(source, [{"BC": "group"}, {"BC": 5}])
    run("nanopore", source, dest, error="BC:Z")
    source.write_bytes(source.read_bytes()[:-28])
    run("sample", source, dest, error="BAM split failed")
    assert not dest.exists() and not list(root.glob(".split-*"))
print("BAM metadata checks passed")
