#!/usr/bin/env python3
"""
Count raw and clean FASTQ reads and calculate read-retention statistics.

This script is intended for the HPC/Slurm environment where raw reads and
MetaWRAP/clean FASTQs are available. It uses only Python standard library.
"""

from __future__ import annotations

import argparse
import csv
import gzip
from pathlib import Path
from statistics import mean, median


def open_text(path: Path):
    if path.suffix == ".gz":
        return gzip.open(path, "rt", encoding="utf-8", errors="ignore")
    return open(path, "rt", encoding="utf-8", errors="ignore")


def count_fastq_reads(path: Path) -> int:
    with open_text(path) as handle:
        return sum(1 for _ in handle) // 4


def sample_from_path(path: Path, r1_suffix: str) -> str:
    name = path.name
    for suffix in [r1_suffix, r1_suffix + ".gz"]:
        if name.endswith(suffix):
            return name[: -len(suffix)]
    return path.stem


def collect_r1_files(root: Path, pattern: str) -> dict[str, Path]:
    files = {}
    for path in sorted(root.glob(pattern)):
        if path.is_file():
            sample = path.parent.name if path.parent != root else path.stem.split("_")[0]
            files[str(sample)] = path
    return files


def write_summary(rows: list[dict[str, object]], outdir: Path) -> None:
    clean = [float(r["clean_reads"]) for r in rows if r["clean_reads"] != ""]
    raw = [float(r["raw_reads"]) for r in rows if r["raw_reads"] != ""]
    retained = [float(r["retained_percent"]) for r in rows if r["retained_percent"] != ""]

    with (outdir / "read_filtering_summary.txt").open("w") as handle:
        handle.write(f"n_samples: {len(rows)}\n")
        if raw:
            handle.write(f"median_raw_reads: {median(raw):.0f}\n")
            handle.write(f"mean_raw_reads: {mean(raw):.0f}\n")
        if clean:
            handle.write(f"median_clean_reads: {median(clean):.0f}\n")
            handle.write(f"mean_clean_reads: {mean(clean):.0f}\n")
        if retained:
            handle.write(f"median_retained_percent: {median(retained):.2f}\n")
            handle.write(f"mean_retained_percent: {mean(retained):.2f}\n")
            handle.write(
                f"n_samples_retained_below_85_percent: {sum(1 for x in retained if x < 85.0)}\n"
            )


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw-dir", required=True, type=Path)
    parser.add_argument("--clean-dir", required=True, type=Path)
    parser.add_argument("--raw-r1-pattern", default="*/*_1.fastq*")
    parser.add_argument("--clean-r1-pattern", default="*/*_1.fastq*")
    parser.add_argument("--outdir", required=True, type=Path)
    args = parser.parse_args()

    args.outdir.mkdir(parents=True, exist_ok=True)
    raw_files = collect_r1_files(args.raw_dir, args.raw_r1_pattern)
    clean_files = collect_r1_files(args.clean_dir, args.clean_r1_pattern)
    samples = sorted(set(raw_files) | set(clean_files))

    rows = []
    for sample in samples:
        raw_reads = count_fastq_reads(raw_files[sample]) if sample in raw_files else ""
        clean_reads = count_fastq_reads(clean_files[sample]) if sample in clean_files else ""
        retained = ""
        if raw_reads != "" and clean_reads != "" and raw_reads:
            retained = 100.0 * float(clean_reads) / float(raw_reads)
        rows.append(
            {
                "sample": sample,
                "raw_r1_file": raw_files.get(sample, ""),
                "clean_r1_file": clean_files.get(sample, ""),
                "raw_reads": raw_reads,
                "clean_reads": clean_reads,
                "retained_percent": retained,
            }
        )

    fieldnames = [
        "sample",
        "raw_r1_file",
        "clean_r1_file",
        "raw_reads",
        "clean_reads",
        "retained_percent",
    ]
    with (args.outdir / "read_filtering_counts_by_sample.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)
    write_summary(rows, args.outdir)
    print(f"Wrote {args.outdir / 'read_filtering_counts_by_sample.csv'}")
    print(f"Wrote {args.outdir / 'read_filtering_summary.txt'}")


if __name__ == "__main__":
    main()
