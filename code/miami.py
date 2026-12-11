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
GENE_LABEL_COLUMN = "gene_name"
GENE_DISTANCE_COLUMN = "gene_distance_bp"

_CHROM_LABELS = {23: "X", 24: "Y", 25: "MT", 26: "M"}


def chrom_label(chrom: int) -> str:
    """Human-readable chromosome label (23 -> "X", 24 -> "Y", ...)."""
    chrom = int(chrom)
    return _CHROM_LABELS.get(chrom, str(chrom))


def parse_chromosome(value: object) -> int | None:
    """Normalise common chromosome representations to integer codes.

    Supports bare chromosome numbers, `chr`-prefixed names and the common human
    sex/mitochondrial names (`X`, `Y`, `M`, `MT`). Returns ``None`` when the
    value cannot be interpreted as one of the standard human chromosomes used
    for plotting (`1`-`22`, `X`, `Y`, `MT`).
    """
    if pd.isna(value):
        return None
    text = str(value).strip()
    if not text:
        return None
    if text.lower().startswith("chr"):
        text = text[3:]
    text = text.upper()
    if text == "X":
        return 23
    if text == "Y":
        return 24
    if text in {"M", "MT"}:
        return 25
    try:
        chrom = int(float(text))
    except ValueError:
        return None
    return chrom if 1 <= chrom <= 25 else None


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
    ``p`` (float). Rows on non-standard chromosomes/contigs are dropped, as are
    rows with missing or implausible values (``pos <= 0``, ``p <= 0`` or
    ``p > 1``).
    """
    columns = dict(DEFAULT_COLUMNS if columns is None else columns)
    df = pd.read_csv(
        Path(path),
        sep="\t",
        usecols=list(columns.values()),
        dtype={columns[CHROM]: "string"},
    )
    df = df.rename(columns={name: std for std, name in columns.items()})
    df[CHROM] = df[CHROM].map(parse_chromosome)
    for col in (POS, P):
        df[col] = pd.to_numeric(df[col], errors="coerce")
    df = df.dropna(subset=[CHROM, POS, P])
    df = df[(df[POS] > 0) & (df[P] > 0) & (df[P] <= 1)]
    df[CHROM] = df[CHROM].astype(np.int64)
    df[POS] = df[POS].astype(np.int64)
    return df.reset_index(drop=True)


def load_protein_coding_genes(path: str | Path) -> pd.DataFrame:
    """Load protein-coding `gene` records from a GENCODE-style GRCh38 GTF.

    The returned DataFrame contains one row per eligible gene with the columns
    ``chrom`` (integer chromosome code), ``start``, ``end`` and ``gene_name``.
    Chromosome names are normalised from the GTF `chr` form to the plotting
    convention used in this repository.
    """
    columns = [
        "chromosome",
        "source",
        "feature",
        "start",
        "end",
        "score",
        "strand",
        "frame",
        "attributes",
    ]
    genes = pd.read_csv(
        Path(path),
        sep="\t",
        comment="#",
        names=columns,
        usecols=[0, 2, 3, 4, 8],
        compression="infer",
        dtype={"chromosome": "string", "feature": "string", "attributes": "string"},
    )
    genes = genes[genes["feature"] == "gene"].copy()
    genes[GENE_LABEL_COLUMN] = genes["attributes"].str.extract(
        r'gene_name "([^"]+)"', expand=False
    )
    genes["gene_type"] = genes["attributes"].str.extract(
        r'gene_type "([^"]+)"', expand=False
    )
    genes = genes[
        (genes["gene_type"] == "protein_coding") & genes[GENE_LABEL_COLUMN].notna()
    ].copy()
    genes[CHROM] = genes["chromosome"].map(parse_chromosome)
    genes["start"] = pd.to_numeric(genes["start"], errors="coerce")
    genes["end"] = pd.to_numeric(genes["end"], errors="coerce")
    genes = genes.dropna(subset=[CHROM, "start", "end"])
    genes[CHROM] = genes[CHROM].astype(np.int64)
    genes["start"] = genes["start"].astype(np.int64)
    genes["end"] = genes["end"].astype(np.int64)
    genes = genes[genes["start"] <= genes["end"]]
    return genes[[CHROM, "start", "end", GENE_LABEL_COLUMN]].sort_values(
        [CHROM, "start", "end", GENE_LABEL_COLUMN], kind="mergesort"
    ).reset_index(drop=True)


def select_spaced_lead_variants(
    df: pd.DataFrame,
    *,
    max_variants: int = 6,
    min_distance_bp: int = 1_000_000,
) -> pd.DataFrame:
    """Select up to `max_variants` lead variants, spaced within each chromosome.

    Variants are ranked by ascending p-value, then chromosome and position to
    make ties deterministic. A candidate is kept only when every already
    selected variant on the same chromosome is at least `min_distance_bp` away.
    """
    ordered = df.sort_values([P, CHROM, POS], kind="mergesort")
    selected_index: list[int] = []
    chosen_positions: dict[int, list[int]] = {}

    for idx, row in ordered.iterrows():
        chrom = int(row[CHROM])
        pos = int(row[POS])
        prev_positions = chosen_positions.setdefault(chrom, [])
        if all(abs(pos - prev_pos) >= min_distance_bp for prev_pos in prev_positions):
            selected_index.append(idx)
            prev_positions.append(pos)
            if len(selected_index) >= max_variants:
                break

    selected = df.loc[selected_index].copy()
    selected = selected.sort_values([P, CHROM, POS], kind="mergesort").reset_index(drop=True)
    selected["selection_rank"] = np.arange(1, len(selected) + 1, dtype=int)
    return selected


def assign_nearest_genes(
    variants: pd.DataFrame,
    genes: pd.DataFrame,
) -> pd.DataFrame:
    """Annotate selected variants with the nearest protein-coding gene.

    Distance is zero for overlaps with the inclusive GTF gene interval. Ties are
    resolved deterministically by gene name, then interval coordinates.
    """
    if len(variants) == 0:
        out = variants.copy()
        out[GENE_LABEL_COLUMN] = pd.Series(dtype="string")
        out[GENE_DISTANCE_COLUMN] = pd.Series(dtype="int64")
        return out

    genes_by_chrom = {
        int(chrom): group[["start", "end", GENE_LABEL_COLUMN]].reset_index(drop=True)
        for chrom, group in genes.groupby(CHROM, sort=False)
    }

    annotated_rows: list[dict[str, object]] = []
    for row in variants.to_dict("records"):
        chrom = int(row[CHROM])
        pos = int(row[POS])
        chrom_genes = genes_by_chrom.get(chrom)
        if chrom_genes is None or chrom_genes.empty:
            raise ValueError(
                f"No protein-coding genes available on chromosome {chrom_label(chrom)}"
            )

        starts = chrom_genes["start"].to_numpy(dtype=np.int64)
        ends = chrom_genes["end"].to_numpy(dtype=np.int64)
        distances = np.where(pos < starts, starts - pos, np.where(pos > ends, pos - ends, 0))
        min_distance = int(distances.min())
        nearest = chrom_genes.loc[distances == min_distance].sort_values(
            [GENE_LABEL_COLUMN, "start", "end"], kind="mergesort"
        ).iloc[0]

        annotated = dict(row)
        annotated[GENE_LABEL_COLUMN] = str(nearest[GENE_LABEL_COLUMN])
        annotated[GENE_DISTANCE_COLUMN] = min_distance
        annotated_rows.append(annotated)

    return pd.DataFrame(annotated_rows)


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


def _set_panel_ylim(ax: Axes, low: float, high: float) -> None:
    """Set axis limits in data order while preserving any existing inversion."""
    inverted = ax.yaxis_inverted()
    ax.set_ylim(low, high)
    if inverted:
        ax.invert_yaxis()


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


def annotate_miami_peaks(
    ax: Axes,
    peaks: pd.DataFrame,
    *,
    panel: str,
    x_col: str = "x",
    point_color: str,
    box_color: str,
    text_size: float = 8.5,
) -> None:
    """Highlight selected peaks and annotate them with boxed gene labels.

    Parameters
    ----------
    ax:
        Axis of the panel to annotate.
    peaks:
        DataFrame containing at least ``x_col``, ``p``, ``selection_rank`` and
        ``gene_name``.
    panel:
        Either ``"top"`` or ``"bottom"`` to control label placement.
    """
    if len(peaks) == 0:
        return
    if panel not in {"top", "bottom"}:
        raise ValueError("panel must be 'top' or 'bottom'")

    ordered = peaks.sort_values(x_col, kind="mergesort").reset_index(drop=True)
    y = _neg_log10(ordered[P])
    ordered = ordered.assign(_y=y)

    y_low, y_high = sorted(float(v) for v in ax.get_ylim())
    y_span = max(y_high - y_low, 1.0)
    required_high = max(y_high, float(ordered["_y"].max()) + max(1.2, 0.3 * y_span))
    if required_high > y_high:
        _set_panel_ylim(ax, y_low, required_high)
        y_high = required_high
        y_span = max(y_high - y_low, 1.0)

    x_low, x_high = sorted(float(v) for v in ax.get_xlim())
    x_span = max(x_high - x_low, 1.0)

    ax.scatter(
        ordered[x_col],
        ordered["_y"],
        s=34,
        facecolors=point_color,
        edgecolors="black",
        linewidths=0.6,
        zorder=4,
    )

    label_x_margin = 0.035 * x_span
    label_y_min = y_low + 0.58 * y_span
    label_y_max = y_high - 0.08 * y_span
    label_levels = (
        np.linspace(label_y_max, label_y_min, num=len(ordered))
        if len(ordered) > 1
        else np.array([(label_y_min + label_y_max) / 2.0])
    )
    x_offsets = (
        np.linspace(-0.075 * x_span, 0.075 * x_span, num=len(ordered))
        if len(ordered) > 1
        else np.array([0.0])
    )

    for i, (_, row) in enumerate(ordered.iterrows()):
        label_x = float(np.clip(row[x_col] + x_offsets[i], x_low + label_x_margin, x_high - label_x_margin))
        preferred_y = max(float(row["_y"]) + 0.08 * y_span, float(label_levels[i]))
        label_y = float(np.clip(preferred_y, label_y_min, label_y_max))
        ha = "center" if abs(label_x - float(row[x_col])) < 0.01 * x_span else (
            "left" if label_x > float(row[x_col]) else "right"
        )
        ax.annotate(
            f"{int(row['selection_rank'])}. {row[GENE_LABEL_COLUMN]}",
            xy=(float(row[x_col]), float(row["_y"])),
            xytext=(label_x, label_y),
            textcoords="data",
            ha=ha,
            va="center",
            fontsize=text_size,
            color="black",
            bbox={
                "boxstyle": "round,pad=0.25",
                "facecolor": "white",
                "edgecolor": box_color,
                "linewidth": 0.9,
                "alpha": 0.96,
            },
            arrowprops={
                "arrowstyle": "-",
                "color": box_color,
                "linewidth": 0.9,
                "shrinkA": 4,
                "shrinkB": 4,
                "connectionstyle": "arc3,rad=0.0",
            },
            zorder=5,
            clip_on=True,
            annotation_clip=True,
        )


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