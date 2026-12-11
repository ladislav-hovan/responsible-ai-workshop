#!/usr/bin/env python3
"""Merge lifted CAS BED coordinates back into the original GWAS table."""

from __future__ import annotations

import argparse
import csv
from pathlib import Path

from liftover_gwas import from_ucsc_chromosome, open_text, row_index_from_bed_name

REPO_ROOT = Path(__file__).resolve().parents[1]
DEFAULT_INPUT = REPO_ROOT / "OBiWoW-2026-responsible-ai" / "data" / "gwas" / "CAS.tsv.gz"
DEFAULT_MAPPED_BED = REPO_ROOT / "task3" / "tmp" / "CAS_GRCh38_raw.bed"
DEFAULT_UNMAPPED_RAW = REPO_ROOT / "task3" / "tmp" / "CAS_unmapped_raw.bed"
DEFAULT_OUTPUT = REPO_ROOT / "task3" / "CAS_GRCh38.tsv.gz"
DEFAULT_UNMAPPED_OUT = REPO_ROOT / "task3" / "CAS_unmapped.bed"


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument("--input", type=Path, default=DEFAULT_INPUT)
    parser.add_argument("--mapped-bed", type=Path, default=DEFAULT_MAPPED_BED)
    parser.add_argument("--unmapped-raw", type=Path, default=DEFAULT_UNMAPPED_RAW)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
    parser.add_argument("--unmapped-output", type=Path, default=DEFAULT_UNMAPPED_OUT)
    return parser.parse_args()


def load_mapped_positions(path: Path) -> dict[int, tuple[str, int]]:
    mapped: dict[int, tuple[str, int]] = {}
    with path.open() as handle:
        for line in handle:
            if not line.strip() or line.startswith("#"):
                continue
            chrom, start0, end0, name, *_ = line.rstrip("\n").split("\t")
            row_index = row_index_from_bed_name(name)
            if row_index in mapped:
                raise ValueError(f"duplicate mapping for input row {row_index}")
            if int(end0) - int(start0) != 1:
                raise ValueError(
                    f"expected a single-base interval for row {row_index}, got {chrom}:{start0}-{end0}"
                )
            mapped[row_index] = (from_ucsc_chromosome(chrom), int(start0) + 1)
    return mapped


def clean_unmapped_bed(raw_path: Path, clean_path: Path) -> set[int]:
    clean_path.parent.mkdir(parents=True, exist_ok=True)
    row_indexes: set[int] = set()
    with raw_path.open() as src, clean_path.open("w", newline="") as dst:
        for line in src:
            if not line.strip() or line.startswith("#"):
                continue
            dst.write(line)
            fields = line.rstrip("\n").split("\t")
            if len(fields) >= 4:
                row_indexes.add(row_index_from_bed_name(fields[3]))
    return row_indexes


def main() -> None:
    args = parse_args()
    args.output.parent.mkdir(parents=True, exist_ok=True)

    mapped_positions = load_mapped_positions(args.mapped_bed)
    unmapped_rows = clean_unmapped_bed(args.unmapped_raw, args.unmapped_output)

    total = 0
    mapped = 0
    with open_text(args.input, "rt") as src, open_text(args.output, "wt") as dst:
        reader = csv.DictReader(src, delimiter="\t")
        writer = csv.DictWriter(dst, fieldnames=reader.fieldnames, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for total, row in enumerate(reader, start=1):
            if total not in mapped_positions:
                continue
            chrom, pos1 = mapped_positions[total]
            row["chromosome"] = chrom
            row["base_pair_location"] = str(pos1)
            writer.writerow(row)
            mapped += 1

    if mapped != len(mapped_positions):
        raise ValueError(f"wrote {mapped} mapped rows but loaded {len(mapped_positions)} mappings")
    if total != mapped + len(unmapped_rows):
        raise ValueError(
            f"record accounting mismatch: total={total}, mapped={mapped}, unmapped={len(unmapped_rows)}"
        )

    print(f"Total CAS records:   {total:,}")
    print(f"Mapped to GRCh38:    {mapped:,}")
    print(f"Unmapped by liftOver:{len(unmapped_rows):,}")
    print(f"Mapped GWAS output:  {args.output}")
    print(f"Unmapped BED output: {args.unmapped_output}")


if __name__ == "__main__":
    main()