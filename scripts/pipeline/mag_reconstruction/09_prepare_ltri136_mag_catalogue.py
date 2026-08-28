#!/usr/bin/env python3
"""Create a non-destructive LRTI136 MAG catalogue from sample-specific HQ bins."""

import argparse
import csv
import re
import shutil
from pathlib import Path


def source_library(bin_id: str) -> str:
    match = re.match(r"(.+)_bin\d+$", bin_id)
    if not match:
        raise ValueError(f"Cannot extract source library from MAG ID: {bin_id}")
    return match.group(1)


def read_csv(path: Path):
    with path.open(encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle))


def write_csv(path: Path, rows, fields):
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--bins-hq", required=True, type=Path)
    parser.add_argument("--bin-summary", required=True, type=Path)
    parser.add_argument("--arg-summary", required=True, type=Path)
    parser.add_argument("--excluded-libraries", required=True, type=Path)
    parser.add_argument("--output-root", required=True, type=Path)
    args = parser.parse_args()

    excluded = {line.strip() for line in args.excluded_libraries.read_text().splitlines() if line.strip()}
    fasta_files = sorted(args.bins_hq.glob("*.fa"))
    if not fasta_files:
        raise FileNotFoundError(f"No .fa MAG files found in {args.bins_hq}")

    output_bins = args.output_root / "Bins_HQ_LRTI136"
    output_bins.mkdir(parents=True, exist_ok=True)
    manifest = []
    retained_ids = set()
    for fasta in fasta_files:
        bin_id = fasta.stem
        library = source_library(bin_id)
        keep = library not in excluded
        manifest.append({
            "bin_id": bin_id,
            "source_library": library,
            "included_ltri136": str(keep).lower(),
            "reason": "LRTI sample retained" if keep else "non-LRTI sample or duplicate library excluded",
        })
        if keep:
            shutil.copy2(fasta, output_bins / fasta.name)
            retained_ids.add(bin_id)

    output_tables = args.output_root / "tables"
    output_tables.mkdir(parents=True, exist_ok=True)
    write_csv(output_tables / "mag_ltri136_manifest.csv", manifest, list(manifest[0]))

    bin_rows = read_csv(args.bin_summary)
    bin_id_column = "bin_name" if bin_rows and "bin_name" in bin_rows[0] else "Bin"
    kept_bin_rows = [row for row in bin_rows if row.get(bin_id_column, "") in retained_ids]
    if len(kept_bin_rows) != len(retained_ids):
        missing = sorted(retained_ids - {row.get(bin_id_column, "") for row in kept_bin_rows})
        raise ValueError(f"MAGs missing from bin summary: {', '.join(missing)}")
    write_csv(output_tables / "bin_sum_tax_LRTI136.csv", kept_bin_rows, list(bin_rows[0]))

    arg_rows = read_csv(args.arg_summary)
    kept_arg_rows = [row for row in arg_rows if row.get("Bin", "") in retained_ids]
    write_csv(output_tables / "bin_ARG_species_summary_LRTI136.csv", kept_arg_rows, list(arg_rows[0]))

    report = [
        {"metric": "HQ MAGs before filtering", "value": len(fasta_files)},
        {"metric": "HQ MAGs excluded", "value": len(fasta_files) - len(retained_ids)},
        {"metric": "HQ MAGs retained (LRTI136 catalogue)", "value": len(retained_ids)},
        {"metric": "ARG annotation rows retained", "value": len(kept_arg_rows)},
    ]
    write_csv(output_tables / "mag_ltri136_filtering_report.csv", report, ["metric", "value"])
    print(f"Created {len(retained_ids)}-MAG LRTI136 catalogue: {output_bins}")


if __name__ == "__main__":
    main()
