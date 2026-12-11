#!/usr/bin/env python3
"""Generate Task 3 Miami plots using CAS lifted to GRCh38 and the original IHD GWAS.

Inputs (defaults, relative to the repository root):
    task3/CAS_GRCh38.tsv.gz                              -> top panel
    OBiWoW-2026-responsible-ai/data/gwas/IHD.tsv.gz     -> bottom panel

Outputs:
    task3/miami_grch38.png         all chromosomes
    task3/miami_grch38_chr19.png   chromosome 19 only

Usage (from anywhere; paths are resolved from this file's location):
    python code/make_miami_grch38.py
"""

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")  # headless-safe rendering; must be set before pyplot

import matplotlib.pyplot as plt  # noqa: E402

from miami import (  # noqa: E402
    CHROM,
    chrom_label,
    load_gwas,
    plot_miami_chromosome,
    plot_miami_genome,
)

REPO_ROOT = Path(__file__).resolve().parents[1]
DEFAULT_CAS = REPO_ROOT / "task3" / "CAS_GRCh38.tsv.gz"
DEFAULT_IHD = REPO_ROOT / "OBiWoW-2026-responsible-ai" / "data" / "gwas" / "IHD.tsv.gz"
DEFAULT_OUT_DIR = REPO_ROOT / "task3"

TOP_LABEL = "Coronary atherosclerosis (CAS, lifted to GRCh38)"
BOTTOM_LABEL = "Chronic ischaemic heart disease (IHD, original GRCh38)"
DEFAULT_CHROMOSOME = 19
DEFAULT_DPI = 300


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument(
        "--cas", type=Path, default=DEFAULT_CAS,
        help="lifted CAS GWAS file in GRCh38 coordinates",
    )
    parser.add_argument(
        "--ihd", type=Path, default=DEFAULT_IHD,
        help="IHD GWAS file already in GRCh38 coordinates",
    )
    parser.add_argument(
        "--out-dir", type=Path, default=DEFAULT_OUT_DIR,
        help="directory for the output figures",
    )
    parser.add_argument(
        "--chromosome", type=int, default=DEFAULT_CHROMOSOME,
        help="chromosome to zoom in on in the second figure",
    )
    parser.add_argument(
        "--dpi", type=int, default=DEFAULT_DPI,
        help="resolution of the saved figures",
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()

    cas = load_gwas(args.cas)
    ihd = load_gwas(args.ihd)
    print(f"CAS (lifted): {len(cas):,} variants ({args.cas})")
    print(f"IHD:          {len(ihd):,} variants ({args.ihd})")

    args.out_dir.mkdir(parents=True, exist_ok=True)

    fig, _ = plot_miami_genome(
        cas,
        ihd,
        top_label=f"{TOP_LABEL} — {len(cas):,} variants",
        bottom_label=f"{BOTTOM_LABEL} — {len(ihd):,} variants",
        suptitle="Miami plot of GWAS summary statistics (GRCh38)",
    )
    genome_png = args.out_dir / "miami_grch38.png"
    fig.savefig(genome_png, dpi=args.dpi)
    plt.close(fig)
    print(f"Saved {genome_png}")

    chrom = args.chromosome
    cas_c = cas[cas[CHROM] == chrom]
    ihd_c = ihd[ihd[CHROM] == chrom]
    fig, _ = plot_miami_chromosome(
        cas,
        ihd,
        chrom,
        top_label=f"{TOP_LABEL} — {len(cas_c):,} variants",
        bottom_label=f"{BOTTOM_LABEL} — {len(ihd_c):,} variants",
        suptitle=f"Miami plot — chromosome {chrom_label(chrom)} (GRCh38)",
    )
    chrom_png = args.out_dir / f"miami_grch38_chr{chrom_label(chrom)}.png"
    fig.savefig(chrom_png, dpi=args.dpi)
    plt.close(fig)
    print(f"Saved {chrom_png}")


if __name__ == "__main__":
    main()