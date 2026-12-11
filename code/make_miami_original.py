#!/usr/bin/env python3
"""Generate the Task 2 Miami plots for the CAS and IHD GWAS summaries.

Inputs (defaults, relative to the repository root):
    OBiWoW-2026-responsible-ai/data/gwas/CAS.tsv.gz   -> top panel
    OBiWoW-2026-responsible-ai/data/gwas/IHD.tsv.gz   -> bottom panel

Outputs:
    task2/miami_original.png         all chromosomes
    task2/miami_original_chr19.png   chromosome 19 only

Usage (from anywhere; paths are resolved from this file's location):
    python code/make_miami_original.py
"""

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")  # headless-safe rendering; must be set before pyplot

import matplotlib.pyplot as plt  # noqa: E402

from miami import (  # noqa: E402  (import after the backend is set)
    CHROM,
    chrom_label,
    load_gwas,
    plot_miami_chromosome,
    plot_miami_genome,
)

REPO_ROOT = Path(__file__).resolve().parents[1]
DEFAULT_DATA_DIR = REPO_ROOT / "OBiWoW-2026-responsible-ai" / "data" / "gwas"
DEFAULT_OUT_DIR = REPO_ROOT / "task2"

TOP_FILE = "CAS.tsv.gz"
BOTTOM_FILE = "IHD.tsv.gz"
TOP_LABEL = "Coronary atherosclerosis (CAS)"
BOTTOM_LABEL = "Chronic ischaemic heart disease (IHD)"
DEFAULT_CHROMOSOME = 19
DEFAULT_DPI = 300


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument(
        "--data-dir", type=Path, default=DEFAULT_DATA_DIR,
        help="directory that holds the GWAS .tsv.gz files",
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

    cas = load_gwas(args.data_dir / TOP_FILE)
    ihd = load_gwas(args.data_dir / BOTTOM_FILE)
    print(f"CAS: {len(cas):,} variants ({args.data_dir / TOP_FILE})")
    print(f"IHD: {len(ihd):,} variants ({args.data_dir / BOTTOM_FILE})")

    args.out_dir.mkdir(parents=True, exist_ok=True)

    # Figure 1: whole genome.
    fig, _ = plot_miami_genome(
        cas,
        ihd,
        top_label=f"{TOP_LABEL} — {len(cas):,} variants",
        bottom_label=f"{BOTTOM_LABEL} — {len(ihd):,} variants",
        suptitle="Miami plot of GWAS summary statistics (GRCh37)",
    )
    genome_png = args.out_dir / "miami_original.png"
    fig.savefig(genome_png, dpi=args.dpi)
    plt.close(fig)
    print(f"Saved {genome_png}")

    # Figure 2: single-chromosome zoom-in.
    chrom = args.chromosome
    cas_c = cas[cas[CHROM] == chrom]
    ihd_c = ihd[ihd[CHROM] == chrom]
    fig, _ = plot_miami_chromosome(
        cas,
        ihd,
        chrom,
        top_label=f"{TOP_LABEL} — {len(cas_c):,} variants",
        bottom_label=f"{BOTTOM_LABEL} — {len(ihd_c):,} variants",
        suptitle=f"Miami plot — chromosome {chrom_label(chrom)} (GRCh37)",
    )
    chrom_png = args.out_dir / f"miami_original_chr{chrom_label(chrom)}.png"
    fig.savefig(chrom_png, dpi=args.dpi)
    plt.close(fig)
    print(f"Saved {chrom_png}")


if __name__ == "__main__":
    main()