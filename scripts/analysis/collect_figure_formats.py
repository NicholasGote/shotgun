#!/usr/bin/env python3
"""Collect final LRTI136 PNG and TIFF figures into separate user-facing folders."""

import csv
import shutil
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
RESULTS = ROOT / "results_LRTI136"
OUT = RESULTS / "figure_exports"
PNG_OUT = OUT / "png"
TIFF_OUT = OUT / "tiff"


def main():
    source_dirs = [
        RESULTS / "final_manuscript_figures",
        RESULTS / "species",
        RESULTS / "functional",
        RESULTS / "mag" / "figures",
    ]
    for path in (PNG_OUT, TIFF_OUT):
        path.mkdir(parents=True, exist_ok=True)

    manifest = []
    for source_dir in source_dirs:
        if not source_dir.exists():
            continue
        for source in sorted(source_dir.rglob("*")):
            if source.suffix.lower() not in {".png", ".tiff", ".tif"} or not source.is_file():
                continue
            rel = source.relative_to(RESULTS).with_suffix(source.suffix.lower())
            safe_name = "__".join(rel.parts)
            target_dir = PNG_OUT if source.suffix.lower() == ".png" else TIFF_OUT
            target = target_dir / safe_name
            shutil.copy2(source, target)
            manifest.append({
                "source": str(source.relative_to(ROOT)),
                "format": source.suffix.lower().lstrip("."),
                "collected_file": str(target.relative_to(ROOT)),
            })

    manifest_path = OUT / "figure_export_manifest.tsv"
    with manifest_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(manifest[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(manifest)
    n_png = sum(row["format"] == "png" for row in manifest)
    n_tiff = sum(row["format"] == "tiff" for row in manifest)
    print(f"Collected {n_png} PNG figures in {PNG_OUT}")
    print(f"Collected {n_tiff} TIFF figures in {TIFF_OUT}")
    print(f"Manifest: {manifest_path}")


if __name__ == "__main__":
    main()
