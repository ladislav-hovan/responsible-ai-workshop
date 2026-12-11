#!/usr/bin/env python3
"""Generate a genome-wide GRCh38 Miami plot with labelled lead peaks.

Inputs (defaults, relative to the repository root):
    task3/CAS_GRCh38.tsv.gz                                            -> top panel
    OBiWoW-2026-responsible-ai/data/gwas/IHD.tsv.gz                    -> bottom panel
    OBiWoW-2026-responsible-ai/data/annotation/
        gencode.v50.primary_assembly.genes.gtf.gz                      -> gene labels

Output:
    task4/miami_grch38_annotated.png

Usage (from anywhere; paths are resolved from this file's location):
    python code/make_miami_grch38_annotated.py
"""

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")  # headless-safe rendering; must be set before pyplot

import matplotlib.pyplot as plt  # noqa: E402

from miami import (  # noqa: E402
    DEFAULT_BOTTOM_PALETTE,
    DEFAULT_TOP_PALETTE,
    GENE_DISTANCE_COLUMN,
    GENE_LABEL_COLUMN,
    add_genome_x,
    assign_nearest_genes,
    build_genome_layout,
    load_gwas,
    load_protein_coding_genes,
    plot_miami_genome,
    select_spaced_lead_variants,
    annotate_miami_peaks,
)

REPO_ROOT = Path(__file__).resolve().parents[1]
DEFAULT_CAS = REPO_ROOT / "task3" / "CAS_GRCh38.tsv.gz"
DEFAULT_IHD = REPO_ROOT / "OBiWoW-2026-responsible-ai" / "data" / "gwas" / "IHD.tsv.gz"
DEFAULT_GTF = (
    REPO_ROOT
    / "OBiWoW-2026-responsible-ai"
    / "data"
    / "annotation"
    / "gencode.v50.primary_assembly.genes.gtf.gz"
)
DEFAULT_OUT = REPO_ROOT / "task4" / "miami_grch38_annotated.png"
DEFAULT_DPI = 300
DEFAULT_MAX_LABELS = 6
DEFAULT_MIN_DISTANCE_BP = 1_000_000

TOP_LABEL = "Coronary atherosclerosis (CAS, lifted to GRCh38)"
BOTTOM_LABEL = "Chronic ischaemic heart disease (IHD, original GRCh38)"


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument("--cas", type=Path, default=DEFAULT_CAS)
    parser.add_argument("--ihd", type=Path, default=DEFAULT_IHD)
    parser.add_argument("--gtf", type=Path, default=DEFAULT_GTF)
    parser.add_argument("--out", type=Path, default=DEFAULT_OUT)
    parser.add_argument("--dpi", type=int, default=DEFAULT_DPI)
    parser.add_argument("--max-labels", type=int, default=DEFAULT_MAX_LABELS)
    parser.add_argument(
        "--min-distance-bp",
        type=int,
        default=DEFAULT_MIN_DISTANCE_BP,
        help="minimum separation between labelled variants on the same chromosome",
    )
    return parser.parse_args()


def prepare_labelled_peaks(
    study: str,
    gwas,
    genes,
    layout,
    *,
    max_labels: int,
    min_distance_bp: int,
):
    selected = select_spaced_lead_variants(
        gwas,
        max_variants=max_labels,
        min_distance_bp=min_distance_bp,
    )
    labelled = assign_nearest_genes(selected, genes)
    labelled = add_genome_x(labelled, layout)
    labelled["study"] = study
    labelled["distance_mb"] = labelled[GENE_DISTANCE_COLUMN] / 1_000_000.0
    return labelled


def print_peak_summary(labelled) -> None:
    if len(labelled) == 0:
        print("  No peaks selected")
        return
    for row in labelled.sort_values("selection_rank").to_dict("records"):
        print(
            "  "
            f"{int(row['selection_rank'])}. chr{int(row['chrom'])}:{int(row['pos']):,} "
            f"p={row['p']:.3g} -> {row[GENE_LABEL_COLUMN]} "
            f"({int(row[GENE_DISTANCE_COLUMN]):,} bp)"
        )


def main() -> None:
    args = parse_args()

    cas = load_gwas(args.cas)
    ihd = load_gwas(args.ihd)
    genes = load_protein_coding_genes(args.gtf)
    layout = build_genome_layout([cas, ihd])

    print(f"CAS (lifted): {len(cas):,} variants ({args.cas})")
    print(f"IHD:          {len(ihd):,} variants ({args.ihd})")
    print(f"Genes:        {len(genes):,} protein-coding genes ({args.gtf})")

    cas_peaks = prepare_labelled_peaks(
        "CAS",
        cas,
        genes,
        layout,
        max_labels=args.max_labels,
        min_distance_bp=args.min_distance_bp,
    )
    ihd_peaks = prepare_labelled_peaks(
        "IHD",
        ihd,
        genes,
        layout,
        max_labels=args.max_labels,
        min_distance_bp=args.min_distance_bp,
    )

    print("Selected CAS peaks:")
    print_peak_summary(cas_peaks)
    print("Selected IHD peaks:")
    print_peak_summary(ihd_peaks)

    args.out.parent.mkdir(parents=True, exist_ok=True)
    fig, (ax_top, ax_bottom) = plot_miami_genome(
        cas,
        ihd,
        layout=layout,
        top_label=f"{TOP_LABEL} — {len(cas):,} variants",
        bottom_label=f"{BOTTOM_LABEL} — {len(ihd):,} variants",
        suptitle="Annotated Miami plot of GWAS summary statistics (GRCh38)",
        figsize=(14, 9),
    )

    annotate_miami_peaks(
        ax_top,
        cas_peaks,
        panel="top",
        point_color=DEFAULT_TOP_PALETTE[0],
        box_color=DEFAULT_TOP_PALETTE[0],
    )
    annotate_miami_peaks(
        ax_bottom,
        ihd_peaks,
        panel="bottom",
        point_color=DEFAULT_BOTTOM_PALETTE[0],
        box_color=DEFAULT_BOTTOM_PALETTE[0],
    )

    fig.savefig(args.out, dpi=args.dpi)
    plt.close(fig)
    print(f"Saved {args.out}")


if __name__ == "__main__":
    main()