#!/usr/bin/env python3
"""Prepare CAS GWAS positions for UCSC liftOver.

The input GWAS file stores 1-based single-position coordinates in the
`base_pair_location` column. UCSC BED uses 0-based half-open intervals, so a
single position `pos` becomes `[pos - 1, pos)`.
"""

from __future__ import annotations

import argparse
import csv
from pathlib import Path

from liftover_gwas import bed_name, open_text, to_ucsc_chromosome

REPO_ROOT = Path(__file__).resolve().parents[1]
DEFAULT_INPUT = REPO_ROOT / "OBiWoW-2026-responsible-ai" / "data" / "gwas" / "CAS.tsv.gz"
DEFAULT_OUTPUT = REPO_ROOT / "task3" / "tmp" / "CAS_GRCh37_for_liftOver.bed"


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument("--input", type=Path, default=DEFAULT_INPUT)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    args.output.parent.mkdir(parents=True, exist_ok=True)

    count = 0
    with open_text(args.input, "rt") as handle, args.output.open("w", newline="") as out:
        reader = csv.DictReader(handle, delimiter="\t")
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        for count, row in enumerate(reader, start=1):
            pos1 = int(row["base_pair_location"])
            writer.writerow(
                [
                    to_ucsc_chromosome(row["chromosome"]),
                    pos1 - 1,
                    pos1,
                    bed_name(count, row.get("variant_id", "")),
                ]
            )

    print(f"Prepared {count:,} CAS records for liftOver")
    print(f"BED input: {args.output}")


if __name__ == "__main__":
    main()