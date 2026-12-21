"""Partition a local BAM by existing vendor assignments, preserving all records."""
import csv
import os
import re
import sys
from collections import Counter
from contextlib import ExitStack
from pathlib import Path
from tempfile import TemporaryDirectory

try:
    import pysam
except ImportError as error:
    sys.exit("--split-bam requires pysam in the selected Python environment "
             "(set CUDA_DEMUX_PYTHON to its interpreter): " + str(error))


def text_tag(record, tag):
    if not record.has_tag(tag):
        return None
    value, kind = record.get_tag(tag, with_value_type=True)
    if kind != "Z":
        raise ValueError(f"expected {tag}:Z on record {record.query_name}")
    return value or None


def classifier(mode, header):
    if mode == "nanopore":
        def dorado(record):
            value = text_tag(record, "BC")
            return None if value == "unclassified" else value
        return dorado

    if mode == "pacbio":
        def pacbio(record):
            if not record.has_tag("bc"):
                return None
            pair = record.get_tag("bc")
            if getattr(pair, "typecode", None) != "H" or len(pair) != 2:
                raise ValueError(f"expected two bc:B:S indices on record {record.query_name}")
            return f"{pair[0]}-{pair[1]}"
        return pacbio

    if mode not in ("iontorrent", "sample"):
        raise ValueError("expected nanopore, pacbio, iontorrent or sample")
    groups = {}
    for entry in header.to_dict().get("RG", []):
        key = entry.get("ID")
        if not key or key in groups:
            raise ValueError("missing or duplicate @RG ID in the BAM header")
        # Keep the run identifier in Torrent Suite IDs to avoid merging runs.
        groups[key] = key if mode == "iontorrent" else entry.get("SM") or None
    return lambda record: groups.get(text_tag(record, "RG"))


def split(mode, source, output):
    if not source.is_file():
        raise ValueError("expected a local BAM file")
    if output.exists() or output.is_symlink():
        raise ValueError(f"output already exists: {output}")
    output.parent.mkdir(parents=True, exist_ok=True)
    counts, paths, streams = Counter(), {}, {}
    with TemporaryDirectory(dir=output.parent, prefix=".split-") as tmp:
        with pysam.AlignmentFile(str(source), "rb", check_sq=False) as bam, ExitStack() as writers:
            if not bam.is_bam:
                raise ValueError("expected BAM input")
            group_for = classifier(mode, bam.header)
            for record in bam.fetch(until_eof=True):
                key = group_for(record)
                if key not in streams:
                    # Never trust a tag as a path. The ordinal disambiguates even
                    # case-insensitive filesystems and truncated or sanitized labels.
                    if key is None:
                        name = "unclassified.bam"
                    else:
                        label = re.sub(r"[^a-zA-Z0-9_.-]", "_", key)[:100]
                        name = f"{len(paths) + 1:04d}-{label}.bam"
                    paths[key] = name
                    streams[key] = writers.enter_context(
                        pysam.AlignmentFile(str(Path(tmp) / name), "wb", template=bam))
                streams[key].write(record)
                counts[key] += 1
        if not counts:
            raise ValueError("input BAM has no records")
        if not any(key is not None for key in counts):
            raise ValueError(f"no assigned records for {mode}, check the input tags and mode")
        with (Path(tmp) / "groups.tsv").open("w", encoding="utf-8", newline="") as handle:
            table = csv.writer(handle, delimiter="\t", lineterminator="\n")
            table.writerow(("group", "records", "file"))
            for key, name in paths.items():
                table.writerow((key, counts[key], name))
        # Reserve the destination exclusively, including against concurrent runs.
        output.mkdir()
        moved = []
        try:
            for name in [*paths.values(), "groups.tsv"]:
                dest = output / name
                os.link(Path(tmp) / name, dest)
                moved.append(dest)
        except BaseException:
            for dest in moved:
                dest.unlink()
            output.rmdir()
            raise
    print(f"Split {sum(counts.values())} records into {len(paths)} BAM files. "
          f"Unclassified records: {counts[None]}")


if __name__ == "__main__":
    if len(sys.argv) != 4:
        sys.exit("Usage: split_bam.py {nanopore,pacbio,iontorrent,sample} INPUT.bam NEW_DIRECTORY")
    try:
        split(sys.argv[1], Path(sys.argv[2]), Path(sys.argv[3]))
    except (OSError, ValueError) as error:
        sys.exit(f"BAM split failed: {error}")
