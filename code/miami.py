"""Reusable utilities for GWAS Miami plots drawn with Matplotlib.

A Miami plot stacks two genome-wide association (Manhattan) panels around a
shared x-axis: the top panel points up and the bottom panel is mirrored so
that it points down.  The module has no dependencies beyond NumPy, pandas
and Matplotlib, so it can be reused and extended easily (for example with
gene annotations in a later stage of the analysis).

Typical use
-----------
    from miami import load_gwas, plot_miami_genome

    cas = load_gwas("CAS.tsv.gz")
    ihd = load_gwas("IHD.tsv.gz")
    fig, (ax_top, ax_bottom) = plot_miami_genome(
        cas,
        ihd,
        top_label="Coronary atherosclerosis (CAS)",
        bottom_label="Chronic ischaemic heart disease (IHD)",
    )
    fig.savefig("miami.png", dpi=300)
"""

from __future__ import annotations

from pathlib import Path
from typing import Sequence

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.axes import Axes
from matplotlib.figure import Figure

# Standardised column names used internally.
CHROM = "chrom"
POS = "pos"
P = "p"

# Standardised name -> column name in the input files.
DEFAULT_COLUMNS = {CHROM: "chromosome", POS: "base_pair_location", P: "p_value"}

# Colour families: one per Miami panel, alternating shades by chromosome.
DEFAULT_TOP_PALETTE = ("#2166ac", "#92c5de")  # blues
DEFAULT_BOTTOM_PALETTE = ("#b2182b", "#f4a582")  # reds

SIGNIFICANCE_COLOR = "#404040"
GRID_COLOR = "#d9d9d9"
YLABEL = r"$-\log_{10}(p)$"

_CHROM_LABELS = {23: "X", 24: "Y", 25: "MT", 26: "M"}


def chrom_label(chrom: int) -> str:
    """Human-readable chromosome label (23 -> "X", 24 -> "Y", ...)."""
    chrom = int(chrom)
    return _CHROM_LABELS.get(chrom, str(chrom))


def load_gwas(path: str | Path, columns: dict[str, str] | None = None) -> pd.DataFrame:
    """Read GWAS summary statistics and keep only the columns a plot needs.

    Parameters
    ----------
    path:
        Tab-separated summary-statistics file, plain or gzip-compressed.
    columns:
        Mapping of standardised name -> column name in the file.  The
        default matches the GWAS Catalog format used in this project
        (``chromosome``, ``base_pair_location``, ``p_value``).

    Returns
    -------
    pandas.DataFrame with columns ``chrom`` (int64), ``pos`` (int64) and
    ``p`` (float).  Rows with missing or implausible values (``pos <= 0``,
    ``p <= 0`` or ``p > 1``) are dropped.
    """
    columns = dict(DEFAULT_COLUMNS if columns is None else columns)
    df = pd.read_csv(Path(path), sep="\t", usecols=list(columns.values()))
    df = df.rename(columns={name: std for std, name in columns.items()})
    for col in (CHROM, POS, P):
        df[col] = pd.to_numeric(df[col], errors="coerce")
    df = df.dropna()
    df = df[(df[POS] > 0) & (df[P] > 0) & (df[P] <= 1)]
    df[CHROM] = df[CHROM].astype(np.int64)
    df[POS] = df[POS].astype(np.int64)
    return df.reset_index(drop=True)


def _neg_log10(p: pd.Series | np.ndarray) -> np.ndarray:
    """``-log10(p)`` protected against ``p == 0`` (floating underflow)."""
    p = np.clip(np.asarray(p, dtype=float), np.finfo(float).tiny, 1.0)
    return -np.log10(p)


def build_genome_layout(
    frames: Sequence[pd.DataFrame], gap: int = 2_000_000
) -> pd.DataFrame:
    """Build the shared cumulative x-axis layout for one or more datasets.

    The layout is derived from the data itself: every chromosome found in
    any of ``frames`` is placed after the previous one, separated by ``gap``
    base pairs.  Reusing one layout for all panels guarantees that identical
    base-pair positions line up vertically in the figure.

    Returns a DataFrame with one row per chromosome and the columns
    ``chrom``, ``length`` (bp) and ``start``, ``end``, ``mid`` (plot
    coordinates).
    """
    maxima: dict[int, int] = {}
    for df in frames:
        if len(df) == 0:
            continue
        for chrom, xmax in df.groupby(CHROM)[POS].max().items():
            chrom, xmax = int(chrom), int(xmax)
            maxima[chrom] = max(maxima.get(chrom, 0), xmax)
    rows: list[dict] = []
    offset = 0
    for chrom in sorted(maxima):
        length = maxima[chrom]
        rows.append(
            {
                CHROM: chrom,
                "length": length,
                "start": offset,
                "end": offset + length,
                "mid": offset + length / 2,
            }
        )
        offset += length + gap
    return pd.DataFrame(rows)


def add_genome_x(df: pd.DataFrame, layout: pd.DataFrame) -> pd.DataFrame:
    """Return a copy of ``df`` with cumulative plot coordinates in column ``x``."""
    starts = layout.set_index(CHROM)["start"]
    out = df.copy()
    out["x"] = out[CHROM].map(starts).astype(float) + out[POS]
    return out


# --------------------------------------------------------------------------- #
# Panel helpers
# --------------------------------------------------------------------------- #


def _sig_label(significance: float) -> str:
    """Mathtext label such as ``$p = 5 \\times 10^{-8}$`` for a threshold."""
    exponent = int(np.floor(np.log10(significance)))
    mantissa = significance / 10.0**exponent
    return rf"$p = {mantissa:g} \times 10^{{{exponent}}}$"


def _draw_variants(
    ax: Axes,
    df: pd.DataFrame,
    x_col: str,
    palette: Sequence[str],
    point_size: float,
    alpha: float,
) -> None:
    """Scatter the variants of one panel, alternating colours by chromosome."""
    for i, (_, group) in enumerate(df.groupby(CHROM, sort=True)):
        ax.scatter(
            group[x_col],
            _neg_log10(group[P]),
            s=point_size,
            color=palette[i % len(palette)],
            alpha=alpha,
            linewidths=0,
            rasterized=True,
        )


def _draw_significance(
    ax: Axes, significance: float, xmax: float, label: str
) -> None:
    """Dashed significance line with a small label at the right edge."""
    y = -np.log10(significance)
    ax.axhline(y, color=SIGNIFICANCE_COLOR, linestyle="--", linewidth=0.8, alpha=0.7)
    ax.annotate(
        label,
        xy=(xmax, y),
        xytext=(-3, 3),
        textcoords="offset points",
        ha="right",
        va="bottom",
        fontsize=8,
        color=SIGNIFICANCE_COLOR,
    )


def _panel_ylim(ax: Axes, y: np.ndarray, significance: float | None) -> None:
    """Set y-limits with headroom for the significance line and its label."""
    ymax = float(y.max()) if len(y) else 1.0
    hi = ymax * 1.05
    if significance is not None:
        hi = max(hi, -np.log10(significance) + 1.2)
    ax.set_ylim(0, hi)


def _style_panel(ax: Axes, title: str) -> None:
    """Common panel styling: title, y label, grid and spare spines."""
    ax.set_title(title, fontsize=11)
    ax.set_ylabel(YLABEL, fontsize=10)
    ax.tick_params(labelsize=9)
    ax.set_axisbelow(True)
    ax.grid(axis="y", color=GRID_COLOR, linewidth=0.5)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)


def _draw_panel(
    ax: Axes,
    df: pd.DataFrame,
    x: np.ndarray,
    palette: Sequence[str],
    title: str,
    point_size: float,
    alpha: float,
    significance: float | None,
    xmax: float,
) -> None:
    """Draw and style a single-colour Miami panel (single-chromosome mode)."""
    y = _neg_log10(df[P])
    ax.scatter(
        x,
        y,
        s=point_size,
        color=palette[0],
        alpha=alpha,
        linewidths=0,
        rasterized=True,
    )
    _panel_ylim(ax, y, significance)
    if significance is not None:
        _draw_significance(ax, significance, xmax, _sig_label(significance))
    _style_panel(ax, title)


# --------------------------------------------------------------------------- #
# Public plotting functions
# --------------------------------------------------------------------------- #


def plot_miami_genome(
    top: pd.DataFrame,
    bottom: pd.DataFrame,
    *,
    top_label: str = "Top panel",
    bottom_label: str = "Bottom panel",
    layout: pd.DataFrame | None = None,
    gap: int = 2_000_000,
    top_palette: Sequence[str] = DEFAULT_TOP_PALETTE,
    bottom_palette: Sequence[str] = DEFAULT_BOTTOM_PALETTE,
    point_size: float = 4,
    alpha: float = 0.8,
    significance: float | None = 5e-8,
    suptitle: str | None = None,
    figsize: tuple[float, float] = (12, 8),
) -> tuple[Figure, tuple[Axes, Axes]]:
    """Draw a Miami plot across all chromosomes.

    ``top`` and ``bottom`` are DataFrames as returned by :func:`load_gwas`
    and must come from the same genome build.  The x-axis shows cumulative
    base-pair positions with one tick label per chromosome; the bottom panel
    is mirrored around the shared axis.  Returns ``(figure, (ax_top,
    ax_bottom))`` so callers can add further annotations.
    """
    if layout is None:
        layout = build_genome_layout([top, bottom], gap=gap)
    top_x = add_genome_x(top, layout)
    bottom_x = add_genome_x(bottom, layout)
    xmax = float(layout["end"].max())

    fig, (ax_top, ax_bottom) = plt.subplots(
        2, 1, sharex=True, figsize=figsize, constrained_layout=True
    )

    for ax, df, palette, title in (
        (ax_top, top_x, top_palette, top_label),
        (ax_bottom, bottom_x, bottom_palette, bottom_label),
    ):
        _draw_variants(ax, df, "x", palette, point_size, alpha)
        _panel_ylim(ax, _neg_log10(df[P]), significance)
        if significance is not None:
            _draw_significance(ax, significance, xmax, _sig_label(significance))
        _style_panel(ax, title)

    ax_bottom.invert_yaxis()
    ax_bottom.set_xlim(0, xmax)
    ax_bottom.set_xticks(layout["mid"])
    ax_bottom.set_xticklabels(
        [chrom_label(c) for c in layout[CHROM]], fontsize=8.5
    )
    ax_bottom.set_xlabel("Chromosome", fontsize=10)
    if suptitle:
        fig.suptitle(suptitle, fontsize=13, fontweight="bold")
    return fig, (ax_top, ax_bottom)


def plot_miami_chromosome(
    top: pd.DataFrame,
    bottom: pd.DataFrame,
    chrom: int,
    *,
    top_label: str = "Top panel",
    bottom_label: str = "Bottom panel",
    top_palette: Sequence[str] = DEFAULT_TOP_PALETTE,
    bottom_palette: Sequence[str] = DEFAULT_BOTTOM_PALETTE,
    point_size: float = 12,
    alpha: float = 0.7,
    significance: float | None = 5e-8,
    tick_mb: float = 10,
    suptitle: str | None = None,
    figsize: tuple[float, float] = (12, 7),
) -> tuple[Figure, tuple[Axes, Axes]]:
    """Draw a Miami plot restricted to a single chromosome (x-axis in Mb)."""
    top_c = top[top[CHROM] == chrom]
    bottom_c = bottom[bottom[CHROM] == chrom]
    if len(top_c) == 0 or len(bottom_c) == 0:
        raise ValueError(
            f"Chromosome {chrom_label(chrom)} is missing from one of the datasets"
        )
    mb = 1_000_000
    xmax = max(float(top_c[POS].max()), float(bottom_c[POS].max())) / mb

    fig, (ax_top, ax_bottom) = plt.subplots(
        2, 1, sharex=True, figsize=figsize, constrained_layout=True
    )

    for ax, df, palette, title in (
        (ax_top, top_c, top_palette, top_label),
        (ax_bottom, bottom_c, bottom_palette, bottom_label),
    ):
        _draw_panel(
            ax, df, df[POS].to_numpy() / mb, palette, title,
            point_size, alpha, significance, xmax,
        )

    ax_bottom.invert_yaxis()
    ax_bottom.set_xlim(0, xmax)
    ticks = np.arange(0, xmax + tick_mb, tick_mb)
    ticks = ticks[ticks <= xmax]
    ax_bottom.set_xticks(ticks)
    ax_bottom.set_xticklabels([f"{t:.0f}" for t in ticks])
    ax_bottom.set_xlabel(
        f"Chromosome {chrom_label(chrom)} position (Mb)", fontsize=10
    )
    if suptitle:
        fig.suptitle(suptitle, fontsize=13, fontweight="bold")
    return fig, (ax_top, ax_bottom)