#!/usr/bin/env python3
"""Small helpers for point-based GWAS coordinate liftover."""

from __future__ import annotations

import gzip
from pathlib import Path
from typing import TextIO


def open_text(path: Path, mode: str) -> TextIO:
    """Open plain text or gzip-compressed text based on the file suffix."""
    if path.suffix == ".gz":
        return gzip.open(path, mode, newline="")
    return path.open(mode, newline="")


def to_ucsc_chromosome(chromosome: str) -> str:
    """Convert GWAS-style chromosome names like '1' or 'MT' to UCSC style."""
    chrom = chromosome.removeprefix("chr")
    if chrom == "MT":
        chrom = "M"
    return f"chr{chrom}"


def from_ucsc_chromosome(chromosome: str) -> str:
    """Convert UCSC chromosome names like 'chr1' or 'chrM' to GWAS style."""
    chrom = chromosome.removeprefix("chr")
    if chrom == "M":
        chrom = "MT"
    return chrom


def bed_name(row_index: int, variant_id: str) -> str:
    """Build a BED name field that keeps the row index and variant id together."""
    label = variant_id or "."
    return f"{row_index}|{label}"


def row_index_from_bed_name(name: str) -> int:
    """Recover the original 1-based input row index from a BED name field."""
    return int(name.split("|", 1)[0])