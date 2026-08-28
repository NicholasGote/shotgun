#!/usr/bin/env python3
"""Download genus reference genomes and annotate MAGs by their best fastANI hit."""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import os
import re
import signal
import shutil
import subprocess
import sys
import zipfile
from pathlib import Path
from typing import Iterable


FASTA_SUFFIXES = (".fa", ".fna", ".fasta")


def log(message: str) -> None:
    print(f"[ani-annotator] {message}", file=sys.stderr, flush=True)


def run(command: list[str]) -> None:
    log("Running: " + " ".join(command))
    try:
        subprocess.run(command, check=True)
    except subprocess.CalledProcessError as error:
        if error.returncode == -signal.SIGKILL:
            raise SystemExit(
                "fastANI was killed by the operating system (SIGKILL), usually because the job "
                "exceeded its memory limit. Retry with fewer --threads and a smaller "
                "--fastani-batch-size."
            ) from error
        raise


def require_program(name: str) -> None:
    if shutil.which(name) is None:
        raise SystemExit(
            f"Required program '{name}' was not found in PATH. "
            "Install the dependencies described in README.md."
        )


def is_fasta(path: Path) -> bool:
    name = path.name.lower()
    return any(name.endswith(suffix) for suffix in FASTA_SUFFIXES)


def fasta_files(directory: Path) -> list[Path]:
    if not directory.is_dir():
        return []
    return sorted(path.resolve() for path in directory.rglob("*") if path.is_file() and is_fasta(path))


def fasta_sequence_digest(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if not line or line.startswith(b">"):
                continue
            digest.update(line.upper())
    return digest.hexdigest()


def representative_mags(mags: list[Path]) -> tuple[list[Path], dict[str, Path], dict[str, list[Path]]]:
    groups: dict[str, list[Path]] = {}
    for mag in mags:
        groups.setdefault(fasta_sequence_digest(mag), []).append(mag)

    representatives = []
    duplicate_to_representative = {}
    for digest, paths in groups.items():
        paths = sorted(paths)
        representative = paths[0]
        representatives.append(representative)
        for path in paths:
            duplicate_to_representative[str(path)] = representative
        groups[digest] = paths
    return sorted(representatives), duplicate_to_representative, groups


def write_mag_inventory(
    mags: list[Path],
    duplicate_to_representative: dict[str, Path],
    duplicate_groups: dict[str, list[Path]],
    output: Path,
) -> None:
    duplicate_counts = {
        str(path): len(paths)
        for paths in duplicate_groups.values()
        for path in paths
    }
    with output.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=["mag_path", "representative_mag_path", "identical_sequence_count"],
            delimiter="\t",
        )
        writer.writeheader()
        for mag in mags:
            writer.writerow({
                "mag_path": str(mag),
                "representative_mag_path": str(duplicate_to_representative[str(mag)]),
                "identical_sequence_count": duplicate_counts[str(mag)],
            })


def safe_name(name: str) -> str:
    return re.sub(r"[^A-Za-z0-9_.-]+", "_", name).strip("_") or "taxon"


def discover_mag_groups(
    mags_dir: Path, requested: list[str] | None, excluded_dirs: set[Path]
) -> list[tuple[str, Path]]:
    children = {
        child.name.casefold(): child
        for child in mags_dir.iterdir()
        if child.is_dir() and child.resolve() not in excluded_dirs
    }
    if requested:
        groups = []
        for group in requested:
            group_dir = children.get(group.casefold())
            if group_dir is None:
                raise SystemExit(f"No MAG subfolder found for group '{group}' under {mags_dir}")
            groups.append((group, group_dir))
        return groups

    groups = [(child.name, child) for child in sorted(children.values()) if fasta_files(child)]
    if not groups:
        raise SystemExit(f"No subfolders containing MAG FASTA files found under {mags_dir}")
    return groups


def parse_reference_genus_map(values: list[str] | None) -> dict[str, str]:
    mapping = {}
    for value in values or []:
        if "=" not in value:
            raise SystemExit(f"Invalid --reference-genus-map value '{value}'; expected MAG_GROUP=NCBI_GENUS")
        group, reference_genus = (part.strip() for part in value.split("=", 1))
        if not group or not reference_genus:
            raise SystemExit(f"Invalid --reference-genus-map value '{value}'; expected MAG_GROUP=NCBI_GENUS")
        mapping[group.casefold()] = reference_genus
    return mapping


def download_references(genus: str, ref_root: Path, args: argparse.Namespace) -> Path:
    require_program("datasets")
    genus_root = ref_root / safe_name(genus)
    package_dir = genus_root / "package"
    zip_path = genus_root / "ncbi_dataset.zip"
    done_path = genus_root / ".download_complete"

    if done_path.exists() and not args.force:
        log(f"{genus}: reference download already complete; skipping")
        return package_dir

    if args.force and genus_root.exists():
        shutil.rmtree(genus_root)
    genus_root.mkdir(parents=True, exist_ok=True)

    command = [
        "datasets", "download", "genome", "taxon", genus,
        "--include", "genome",
        "--dehydrated",
        "--assembly-version", "latest",
        "--filename", str(zip_path),
        "--no-progressbar",
    ]
    if args.assembly_source != "all":
        command.extend(["--assembly-source", args.assembly_source])
    if args.assembly_level:
        command.extend(["--assembly-level", args.assembly_level])
    if args.exclude_atypical:
        command.append("--exclude-atypical")
    if args.reference_mag_policy != "all":
        command.extend(["--mag", args.reference_mag_policy])
    if args.api_key:
        command.extend(["--api-key", args.api_key])

    run(command)
    package_dir.mkdir(parents=True, exist_ok=True)
    with zipfile.ZipFile(zip_path) as archive:
        archive.extractall(package_dir)

    rehydrate = [
        "datasets", "rehydrate",
        "--directory", str(package_dir),
        "--max-workers", str(args.download_workers),
        "--no-progressbar",
    ]
    if args.api_key:
        rehydrate.extend(["--api-key", args.api_key])
    run(rehydrate)

    refs = fasta_files(package_dir / "ncbi_dataset" / "data")
    if not refs:
        raise SystemExit(f"{genus}: NCBI returned no genome FASTA files")
    done_path.write_text(f"{len(refs)} reference genomes\n", encoding="utf-8")
    log(f"{genus}: downloaded {len(refs)} reference genomes")
    return package_dir


def write_path_list(paths: Iterable[Path], output: Path) -> None:
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text("".join(f"{path}\n" for path in paths), encoding="utf-8")


def chunks(paths: list[Path], size: int) -> Iterable[list[Path]]:
    for start in range(0, len(paths), size):
        yield paths[start:start + size]


def run_fastani_batched(
    query_paths: list[Path],
    reference_paths: list[Path],
    output: Path,
    batch_root: Path,
    args: argparse.Namespace,
) -> None:
    if batch_root.exists():
        shutil.rmtree(batch_root)
    batch_root.mkdir(parents=True)
    output.unlink(missing_ok=True)

    query_batches = list(chunks(query_paths, args.fastani_batch_size))
    reference_batches = list(chunks(reference_paths, args.fastani_batch_size))
    total_batches = len(query_batches) * len(reference_batches)
    completed = 0

    with output.open("w", encoding="utf-8") as combined:
        for query_number, query_batch in enumerate(query_batches, start=1):
            query_list = batch_root / f"queries_{query_number:05d}.txt"
            write_path_list(query_batch, query_list)
            for reference_number, reference_batch in enumerate(reference_batches, start=1):
                completed += 1
                reference_list = batch_root / f"references_{reference_number:05d}.txt"
                batch_output = batch_root / f"output_q{query_number:05d}_r{reference_number:05d}.tsv"
                write_path_list(reference_batch, reference_list)
                command = [
                    "fastANI",
                    "--ql", str(query_list),
                    "--rl", str(reference_list),
                    "-t", str(args.threads),
                    "-o", str(batch_output),
                ]
                if args.fastani_extra:
                    command.extend(args.fastani_extra)
                log(f"fastANI batch {completed}/{total_batches}")
                run(command)
                if batch_output.exists():
                    with batch_output.open(encoding="utf-8") as batch_handle:
                        shutil.copyfileobj(batch_handle, combined)

    shutil.rmtree(batch_root)


def run_fastani(
    mag_group: str,
    reference_genus: str,
    mag_dir: Path,
    ref_root: Path,
    results_root: Path,
    args: argparse.Namespace,
) -> Path:
    require_program("fastANI")
    genus_ref_root = ref_root / safe_name(reference_genus)
    package_dir = genus_ref_root / "package"
    refs = fasta_files(package_dir / "ncbi_dataset" / "data")
    mags = fasta_files(mag_dir)
    representative_mag_paths, duplicate_to_representative, duplicate_groups = representative_mags(mags)
    if not refs:
        raise SystemExit(f"{mag_group}: no {reference_genus} references found; run the download stage first")
    if not mags:
        raise SystemExit(f"{mag_group}: no MAG FASTA files found under {mag_dir}")

    genus_results = results_root / safe_name(mag_group)
    genus_results.mkdir(parents=True, exist_ok=True)
    query_list = genus_results / "mags.txt"
    reference_list = genus_results / "references.txt"
    forward_output = genus_results / "fastani_mag_to_reference.tsv"
    reverse_output = genus_results / "fastani_reference_to_mag.tsv"
    inventory_output = genus_results / "mag_inventory.tsv"
    write_path_list(representative_mag_paths, query_list)
    write_path_list(refs, reference_list)
    write_mag_inventory(mags, duplicate_to_representative, duplicate_groups, inventory_output)
    log(
        f"{mag_group}: discovered {len(mags)} MAG FASTA files; "
        f"{len(representative_mag_paths)} unique sequence(s) will be compared"
    )

    if forward_output.exists() and reverse_output.exists() and not args.force:
        log(f"{mag_group}: reciprocal fastANI outputs already exist; skipping")
        return forward_output
    if args.force:
        forward_output.unlink(missing_ok=True)
        reverse_output.unlink(missing_ok=True)

    run_fastani_batched(
        representative_mag_paths,
        refs,
        forward_output,
        genus_results / ".fastani_batches_mag_to_reference",
        args,
    )
    run_fastani_batched(
        refs,
        representative_mag_paths,
        reverse_output,
        genus_results / ".fastani_batches_reference_to_mag",
        args,
    )
    log(
        f"{mag_group}: completed reciprocal fastANI for {len(representative_mag_paths)} unique MAG sequence(s) and "
        f"{len(refs)} {reference_genus} references"
    )
    return forward_output


def nested_get(record: dict, *paths: tuple[str, ...]) -> object | None:
    for keys in paths:
        value: object = record
        for key in keys:
            if not isinstance(value, dict) or key not in value:
                break
            value = value[key]
        else:
            return value
    return None


def load_metadata(package_dir: Path) -> dict[str, dict[str, str]]:
    report = package_dir / "ncbi_dataset" / "data" / "assembly_data_report.jsonl"
    metadata: dict[str, dict[str, str]] = {}
    if not report.exists():
        return metadata

    with report.open(encoding="utf-8") as handle:
        for line in handle:
            record = json.loads(line)
            accession = nested_get(record, ("accession",), ("assemblyAccession",), ("currentAccession",))
            if not accession:
                continue
            organism = nested_get(record, ("organism", "organismName"), ("organismName",))
            taxid = nested_get(record, ("organism", "taxId"), ("taxId",))
            strain = nested_get(
                record,
                ("organism", "infraspecificNames", "strain"),
                ("infraspecificNames", "strain"),
            )
            metadata[str(accession)] = {
                "organism_name": str(organism or ""),
                "taxid": str(taxid or ""),
                "strain": str(strain or ""),
            }
    return metadata


def accession_from_reference(path: str) -> str:
    for part in Path(path).parts:
        if re.fullmatch(r"GC[AF]_\d+\.\d+", part):
            return part
    match = re.search(r"(GC[AF]_\d+\.\d+)", path)
    return match.group(1) if match else ""


def species_from_organism(organism: str) -> str:
    words = organism.split()
    if len(words) >= 3 and words[0].lower() == "candidatus" and words[2].lower() != "sp.":
        return " ".join(words[:3])
    if len(words) >= 2 and words[1].lower() not in {"sp.", "bacterium", "archaeon", "spp."}:
        return " ".join(words[:2])
    return ""


def read_hits(ani_output: Path) -> dict[str, list[dict[str, object]]]:
    hits: dict[str, list[dict[str, object]]] = {}
    if not ani_output.exists():
        return hits
    with ani_output.open(encoding="utf-8") as handle:
        for line_number, line in enumerate(handle, start=1):
            fields = line.rstrip("\n").split("\t")
            if len(fields) != 5:
                raise SystemExit(f"Unexpected fastANI output at {ani_output}:{line_number}")
            query, reference, ani_text, matched_text, total_text = fields
            ani = float(ani_text)
            matched, total = int(matched_text), int(total_text)
            alignment_fraction = matched / total if total else 0.0
            candidate = {
                "reference": reference,
                "ani": ani,
                "matched_fragments": matched,
                "total_fragments": total,
                "alignment_fraction": alignment_fraction,
            }
            hits.setdefault(query, []).append(candidate)
    for query_hits in hits.values():
        query_hits.sort(
            key=lambda hit: (float(hit["ani"]), float(hit["alignment_fraction"])),
            reverse=True,
        )
    return hits


def add_reciprocal_hits(
    forward_hits: dict[str, list[dict[str, object]]],
    reverse_hits: dict[str, list[dict[str, object]]],
) -> None:
    reverse_by_pair = {
        (str(hit["reference"]), reverse_query): hit
        for reverse_query, hits in reverse_hits.items()
        for hit in hits
    }
    for mag, hits in forward_hits.items():
        for hit in hits:
            reverse = reverse_by_pair.get((mag, str(hit["reference"])))
            hit["reverse_ani"] = float(reverse["ani"]) if reverse else None
            hit["reverse_alignment_fraction"] = (
                float(reverse["alignment_fraction"]) if reverse else None
            )
            hit["reciprocal_ani"] = (
                (float(hit["ani"]) + float(reverse["ani"])) / 2 if reverse else None
            )
        hits.sort(
            key=lambda hit: (
                float(hit["reciprocal_ani"]) if hit["reciprocal_ani"] is not None else -1.0,
                float(hit["ani"]),
                float(hit["alignment_fraction"]),
            ),
            reverse=True,
        )


def closest_named_species(
    hits: list[dict[str, object]], metadata: dict[str, dict[str, str]], limit: int
) -> list[dict[str, object]]:
    closest: list[dict[str, object]] = []
    seen_species = set()
    for hit in hits:
        accession = accession_from_reference(str(hit["reference"]))
        ref_meta = metadata.get(accession, {})
        species = species_from_organism(ref_meta.get("organism_name", ""))
        if not species or species in seen_species:
            continue
        closest.append({
            **hit,
            **ref_meta,
            "species": species,
            "accession": accession,
        })
        seen_species.add(species)
        if len(closest) >= limit:
            break
    return closest


RESULT_FIELDS = [
    "mag_group", "reference_genus", "mag", "mag_path", "status", "assigned_species", "best_reference_organism",
    "reference_accession", "reference_path", "reciprocal_ani", "mag_to_reference_ani",
    "reference_to_mag_ani", "mag_to_reference_alignment_fraction",
    "reference_to_mag_alignment_fraction",
    "matched_fragments", "total_fragments", "reference_taxid", "reference_strain",
    "closest_species_list",
]

CLOSEST_FIELDS = [
    "mag_group", "reference_genus", "mag", "mag_path", "rank", "species", "reference_organism",
    "reference_accession", "reciprocal_ani", "mag_to_reference_ani", "reference_to_mag_ani",
    "mag_to_reference_alignment_fraction", "reference_to_mag_alignment_fraction",
    "matched_fragments", "total_fragments", "reference_taxid", "reference_strain", "reference_path",
]


def summarize_genus(
    mag_group: str,
    reference_genus: str,
    mag_dir: Path,
    ref_root: Path,
    results_root: Path,
    args: argparse.Namespace,
) -> tuple[Path, Path]:
    genus_results = results_root / safe_name(mag_group)
    forward_output = genus_results / "fastani_mag_to_reference.tsv"
    reverse_output = genus_results / "fastani_reference_to_mag.tsv"
    output = genus_results / "species_assignments.tsv"
    closest_output = genus_results / "closest_species.tsv"
    metadata = load_metadata(ref_root / safe_name(reference_genus) / "package")
    hits_by_query = read_hits(forward_output)
    reverse_hits = read_hits(reverse_output)
    add_reciprocal_hits(hits_by_query, reverse_hits)
    mags = fasta_files(mag_dir)
    _, duplicate_to_representative, duplicate_groups = representative_mags(mags)
    write_mag_inventory(
        mags,
        duplicate_to_representative,
        duplicate_groups,
        genus_results / "mag_inventory.tsv",
    )
    log(
        f"{mag_group}: summarizing {len(mags)} MAG FASTA files "
        f"from {len(duplicate_groups)} unique sequence group(s)"
    )
    rows = []
    closest_rows = []

    for mag in mags:
        representative = duplicate_to_representative[str(mag)]
        query_hits = hits_by_query.get(str(mag), hits_by_query.get(str(representative), []))
        hit = query_hits[0] if query_hits else None
        closest = closest_named_species(query_hits, metadata, args.closest_species_count)
        row: dict[str, object] = {
            "mag_group": mag_group,
            "reference_genus": reference_genus,
            "mag": mag.name,
            "mag_path": str(mag),
        }
        compact_candidates = []
        for candidate in closest:
            if candidate["reciprocal_ani"] is None:
                ani_label = f"MAG_to_ref_ANI={float(candidate['ani']):.5f}|no_reverse_hit"
            else:
                ani_label = f"reciprocal_ANI={float(candidate['reciprocal_ani']):.5f}"
            compact_candidates.append(
                f"{candidate['species']}|{ani_label}"
                f"|MAG_to_ref_AF={float(candidate['alignment_fraction']):.5f}"
            )
        row["closest_species_list"] = "; ".join(compact_candidates)
        for rank, candidate in enumerate(closest, start=1):
            closest_rows.append({
                "mag_group": mag_group,
                "reference_genus": reference_genus,
                "mag": mag.name,
                "mag_path": str(mag),
                "rank": rank,
                "species": candidate["species"],
                "reference_organism": candidate.get("organism_name", ""),
                "reference_accession": candidate["accession"],
                "reciprocal_ani": (
                    f"{float(candidate['reciprocal_ani']):.5f}"
                    if candidate["reciprocal_ani"] is not None else ""
                ),
                "mag_to_reference_ani": f"{float(candidate['ani']):.5f}",
                "reference_to_mag_ani": (
                    f"{float(candidate['reverse_ani']):.5f}"
                    if candidate["reverse_ani"] is not None else ""
                ),
                "mag_to_reference_alignment_fraction": f"{float(candidate['alignment_fraction']):.5f}",
                "reference_to_mag_alignment_fraction": (
                    f"{float(candidate['reverse_alignment_fraction']):.5f}"
                    if candidate["reverse_alignment_fraction"] is not None else ""
                ),
                "matched_fragments": candidate["matched_fragments"],
                "total_fragments": candidate["total_fragments"],
                "reference_taxid": candidate.get("taxid", ""),
                "reference_strain": candidate.get("strain", ""),
                "reference_path": candidate["reference"],
            })
        if hit is None:
            row.update({"status": "no_fastani_hit", "assigned_species": ""})
        else:
            accession = accession_from_reference(str(hit["reference"]))
            ref_meta = metadata.get(accession, {})
            organism = ref_meta.get("organism_name", "")
            passes = (
                hit["reciprocal_ani"] is not None
                and float(hit["reciprocal_ani"]) >= args.ani_threshold
                and float(hit["alignment_fraction"]) >= args.min_alignment_fraction
            )
            species = species_from_organism(organism) if passes else ""
            if hit["reciprocal_ani"] is None:
                status = "no_reciprocal_fastani_hit"
            elif not passes:
                status = "below_species_threshold"
            elif not organism:
                status = "reference_metadata_missing"
            elif not species:
                status = "reference_without_species_name"
            else:
                status = "species_assigned"
            row.update({
                "status": status,
                "assigned_species": species,
                "best_reference_organism": organism,
                "reference_accession": accession,
                "reference_path": hit["reference"],
                "reciprocal_ani": (
                    f"{float(hit['reciprocal_ani']):.5f}" if hit["reciprocal_ani"] is not None else ""
                ),
                "mag_to_reference_ani": f"{float(hit['ani']):.5f}",
                "reference_to_mag_ani": (
                    f"{float(hit['reverse_ani']):.5f}" if hit["reverse_ani"] is not None else ""
                ),
                "mag_to_reference_alignment_fraction": f"{float(hit['alignment_fraction']):.5f}",
                "reference_to_mag_alignment_fraction": (
                    f"{float(hit['reverse_alignment_fraction']):.5f}"
                    if hit["reverse_alignment_fraction"] is not None else ""
                ),
                "matched_fragments": hit["matched_fragments"],
                "total_fragments": hit["total_fragments"],
                "reference_taxid": ref_meta.get("taxid", ""),
                "reference_strain": ref_meta.get("strain", ""),
            })
        rows.append(row)

    genus_results.mkdir(parents=True, exist_ok=True)
    with output.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=RESULT_FIELDS, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)
    with closest_output.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=CLOSEST_FIELDS, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(closest_rows)
    log(f"{mag_group}: wrote {len(rows)} assignments to {output}")
    log(f"{mag_group}: wrote {len(closest_rows)} ranked closest-species records to {closest_output}")
    return output, closest_output


def combine_tables(outputs: list[Path], destination: Path, fields: list[str]) -> None:
    rows = []
    for output in outputs:
        with output.open(encoding="utf-8", newline="") as handle:
            rows.extend(csv.DictReader(handle, delimiter="\t"))
    with destination.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)
    log(f"Wrote combined table to {destination}")


def count_lines(path: Path) -> int:
    if not path.exists():
        return 0
    with path.open(encoding="utf-8") as handle:
        return sum(1 for _ in handle)


def check_genus(
    mag_group: str,
    reference_genus: str,
    mag_dir: Path,
    ref_root: Path,
    results_root: Path,
) -> None:
    genus_results = results_root / safe_name(mag_group)
    refs = fasta_files(ref_root / safe_name(reference_genus) / "package" / "ncbi_dataset" / "data")
    mags = fasta_files(mag_dir)
    representatives, _, duplicate_groups = representative_mags(mags)
    forward_output = genus_results / "fastani_mag_to_reference.tsv"
    reverse_output = genus_results / "fastani_reference_to_mag.tsv"
    assignment_output = genus_results / "species_assignments.tsv"

    log(f"{mag_group}: MAG FASTA files discovered: {len(mags)}")
    for mag in mags:
        log(f"{mag_group}: MAG: {mag}")
    log(f"{mag_group}: unique MAG sequence groups: {len(duplicate_groups)}")
    log(f"{mag_group}: representative MAGs to compare: {len(representatives)}")
    log(f"{mag_group}: {reference_genus} reference FASTA files: {len(refs)}")
    log(f"{mag_group}: forward fastANI rows: {count_lines(forward_output)} at {forward_output}")
    log(f"{mag_group}: reverse fastANI rows: {count_lines(reverse_output)} at {reverse_output}")
    log(f"{mag_group}: assignment rows including header: {count_lines(assignment_output)} at {assignment_output}")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Download NCBI genus genomes and assign MAG species using best fastANI hits."
    )
    parser.add_argument("--mags-dir", type=Path, required=True, help="Folder containing one subfolder per genus")
    parser.add_argument("--work-dir", type=Path, default=Path("ani_annotation_work"))
    parser.add_argument("--genera", nargs="+", help="Only process these genus subfolders (default: all)")
    parser.add_argument(
        "--reference-genus-map",
        action="append",
        metavar="MAG_GROUP=NCBI_GENUS",
        help="Use another NCBI genus as references for a MAG folder; may be repeated",
    )
    parser.add_argument("--step", choices=("all", "download", "ani", "summarize", "check"), default="all")
    parser.add_argument("--threads", type=int, default=max(1, os.cpu_count() or 1))
    parser.add_argument(
        "--fastani-batch-size",
        type=int,
        default=50,
        help="Maximum genomes per fastANI query/reference list to limit memory usage",
    )
    parser.add_argument("--download-workers", type=int, default=10)
    parser.add_argument("--ani-threshold", type=float, default=95.0)
    parser.add_argument("--min-alignment-fraction", type=float, default=0.50)
    parser.add_argument(
        "--closest-species-count",
        type=int,
        default=10,
        help="Number of distinct closest named species to report for each MAG",
    )
    parser.add_argument("--assembly-source", choices=("RefSeq", "GenBank", "all"), default="RefSeq")
    parser.add_argument(
        "--assembly-level",
        default="",
        help="Comma-separated NCBI assembly levels; blank means all levels",
    )
    parser.add_argument(
        "--reference-mag-policy",
        choices=("exclude", "only", "all"),
        default="exclude",
        help="Whether NCBI-labeled MAGs are allowed as references",
    )
    parser.add_argument("--include-atypical", dest="exclude_atypical", action="store_false")
    parser.set_defaults(exclude_atypical=True)
    parser.add_argument("--api-key", default=os.environ.get("NCBI_API_KEY"))
    parser.add_argument("--fastani-extra", nargs=argparse.REMAINDER, help="Extra options passed to fastANI")
    parser.add_argument("--force", action="store_true", help="Redo the selected stage and overwrite its output")
    args = parser.parse_args()
    if not args.mags_dir.is_dir():
        parser.error(f"--mags-dir is not a directory: {args.mags_dir}")
    if not 0 <= args.min_alignment_fraction <= 1:
        parser.error("--min-alignment-fraction must be between 0 and 1")
    if args.closest_species_count < 1:
        parser.error("--closest-species-count must be at least 1")
    if args.fastani_batch_size < 1:
        parser.error("--fastani-batch-size must be at least 1")
    return args


def main() -> None:
    args = parse_args()
    args.mags_dir = args.mags_dir.resolve()
    args.work_dir = args.work_dir.resolve()
    ref_root = args.work_dir / "references"
    results_root = args.work_dir / "results"
    excluded_dirs = {ref_root.resolve(), results_root.resolve()}
    groups = discover_mag_groups(args.mags_dir, args.genera, excluded_dirs)
    reference_map = parse_reference_genus_map(args.reference_genus_map)
    tasks = [
        (mag_group, mag_dir, reference_map.get(mag_group.casefold(), mag_group))
        for mag_group, mag_dir in groups
    ]
    ref_root.mkdir(parents=True, exist_ok=True)
    results_root.mkdir(parents=True, exist_ok=True)

    summaries = []
    closest_tables = []
    downloaded = set()
    for mag_group, mag_dir, reference_genus in tasks:
        log(f"Processing MAG group {mag_group} using {reference_genus} references")
        if args.step in {"all", "download"} and reference_genus.casefold() not in downloaded:
            download_references(reference_genus, ref_root, args)
            downloaded.add(reference_genus.casefold())
        if args.step == "check":
            check_genus(mag_group, reference_genus, mag_dir, ref_root, results_root)
        if args.step in {"all", "ani"}:
            run_fastani(mag_group, reference_genus, mag_dir, ref_root, results_root, args)
        if args.step in {"all", "summarize"}:
            summary, closest = summarize_genus(
                mag_group, reference_genus, mag_dir, ref_root, results_root, args
            )
            summaries.append(summary)
            closest_tables.append(closest)

    if summaries:
        combine_tables(summaries, results_root / "all_species_assignments.tsv", RESULT_FIELDS)
        combine_tables(closest_tables, results_root / "all_closest_species.tsv", CLOSEST_FIELDS)


if __name__ == "__main__":
    main()
