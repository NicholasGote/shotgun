#!/usr/bin/env python3
"""Fail CI if private or oversized study inputs are tracked by Git."""

from pathlib import Path
import subprocess
import sys


PRIVATE_DIRS = {
    "inputs_adv_ana",
    "Bins_all",
    "Bins_HQ",
    "Bins_all_tax_gtdbtk",
    "Results",
    "Res_figures",
    "maaslin2",
    "output_tables",
    "logs",
}
PRIVATE_NAMES = {
    "metadata.csv",
    "shot_gun_barcodes.txt",
    "tosamples.txt",
}
PRIVATE_SUFFIXES = {".fastq", ".fq", ".gz", ".xlsx", ".xls", ".rds"}


def tracked_files() -> list[str]:
    try:
        result = subprocess.run(
            ["git", "ls-files"], check=True, capture_output=True, text=True
        )
    except (OSError, subprocess.CalledProcessError) as exc:
        raise SystemExit(f"Unable to inspect tracked files: {exc}") from exc
    return [line for line in result.stdout.splitlines() if line]


def is_private(path: str) -> bool:
    parts = Path(path).parts
    if any(part in PRIVATE_DIRS for part in parts):
        return True
    name = Path(path).name
    if name in PRIVATE_NAMES:
        return True
    if "metadata" in parts and Path(path).suffix.lower() in {".csv", ".tsv", ".txt", ".xlsx", ".xls"}:
        return True
    return Path(path).suffix.lower() in PRIVATE_SUFFIXES


bad = [path for path in tracked_files() if is_private(path)]
if bad:
    print("Private or oversized files are tracked by Git:", file=sys.stderr)
    print("\n".join(f"- {path}" for path in bad), file=sys.stderr)
    sys.exit(1)

print("Public release check passed: no private input patterns are tracked.")
