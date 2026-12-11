#!/usr/bin/env python3
"""Check the stated genome builds of the Task 2 GWAS records (chromosome 21).

The GWAS Catalog metadata states a genome assembly for each study's full
summary statistics:

* ``CAS.tsv.gz`` (coronary atherosclerosis, GCST90043957) states
  ``genome_assembly: GRCh37`` -- see
  https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90043001-GCST90044000/GCST90043957/GCST90043957_buildGRCh37.tsv.gz-meta.yaml
* ``IHD.tsv.gz`` (chronic ischaemic heart disease, GCST90473543) states
  ``genome_assembly: GRCh38`` -- see
  https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90473001-GCST90474000/GCST90473543/GCST90473543.tsv.gz-meta.yaml

This script tests whether the chromosome 21 records in the two files are
consistent with those statements.  For every chromosome 21 record whose
effect and other alleles are both a single, unambiguous DNA base (A, C, G or
T), the base at the record's own reported position is fetched with pysam from
each reference sequence:

* ``data/reference/hg19-chr21.fa.gz`` (UCSC hg19, the GRCh37 assembly)
* ``data/reference/hg38-chr21.fa.gz`` (UCSC hg38, the GRCh38 assembly)

A record is a HIT in a reference when the base at that position is either of
the record's two alleles, and a MISS otherwise.  The SAME eligible records
are compared in BOTH references.  Records that fail the allele criterion
(indels, multi-base alleles, missing or ambiguous alleles, invalid
positions) are excluded from both comparisons and reported separately.
Positions beyond the end of a reference contig have no base to match, so
they count as misses and are broken out in the miss breakdown.

Coordinates
* GWAS Catalog ``base_pair_location`` is 1-based.
* pysam ``FastaFile.fetch()`` is 0-based half-open, so 1-based position p is
  fetched as ``fetch(contig, p - 1, p)``.
* UCSC chromosome FASTA files are soft-masked (lowercase = repeat), so all
  fetched bases and alleles are upper-cased before comparison.

Outputs
* stdout: summary tables, miss breakdown and supporting observations.
* ``build_check_records.tsv``: every eligible record with the reference base
  and hit/miss verdict in both references.
* ``excluded_chr21_records.tsv``: every excluded chromosome 21 record with
  the reason for exclusion.

Usage:
    python task2/check_genome_builds.py [--data-dir DIR] [--out-dir DIR] [--cross-check N]
"""

from __future__ import annotations

import argparse
import csv
import gzip
import math
import random
import subprocess
import sys
from collections import Counter
from dataclasses import dataclass
from pathlib import Path

import pysam

REPO_ROOT = Path(__file__).resolve().parents[1]
DEFAULT_DATA_DIR = REPO_ROOT / "OBiWoW-2026-responsible-ai" / "data"
DEFAULT_OUT_DIR = Path(__file__).resolve().parent

DNA_BASES = frozenset("ACGT")
TARGET_CHROM_NUMBER = "21"

STUDIES = {
    "CAS": {
        "file": "gwas/CAS.tsv.gz",
        "accession": "GCST90043957",
        "stated_build": "GRCh37 (hg19)",
    },
    "IHD": {
        "file": "gwas/IHD.tsv.gz",
        "accession": "GCST90473543",
        "stated_build": "GRCh38 (hg38)",
    },
}
REFERENCE_FASTAS = {
    "hg19": "reference/hg19-chr21.fa.gz",
    "hg38": "reference/hg38-chr21.fa.gz",
}


@dataclass
class Record:
    """One chromosome 21 row from a GWAS summary-statistics file."""

    study: str
    variant_id: str
    position: int | None          # 1-based; None when missing or not an integer
    effect_allele: str
    other_allele: str
    exclusion_reason: str = ""    # empty when the record is eligible


@dataclass
class Tally:
    """Hit/miss counts for one study against one reference."""

    eligible: int = 0
    hits: int = 0
    misses: int = 0
    miss_allele_mismatch: int = 0  # a real reference base, neither allele matched
    miss_reference_n: int = 0      # the reference base is N (unsequenced gap)
    miss_out_of_range: int = 0     # position beyond the end of the contig


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--data-dir", type=Path, default=DEFAULT_DATA_DIR,
                        help="directory holding gwas/ and reference/ (default: %(default)s)")
    parser.add_argument("--out-dir", type=Path, default=DEFAULT_OUT_DIR,
                        help="directory for the TSV outputs (default: %(default)s)")
    parser.add_argument("--cross-check", type=int, default=5, metavar="N",
                        help="re-fetch N eligible records per study with samtools faidx "
                             "as an independent check (default: %(default)s, 0 disables)")
    return parser.parse_args()


def normalise_chromosome(value: str) -> str:
    """'chr21' -> '21' and '21' -> '21'."""
    value = value.strip()
    if value.lower().startswith("chr"):
        value = value[3:]
    return value


def classify_record(study: str, row: dict[str, str], id_column: str | None) -> Record:
    """Turn a TSV row into a Record, with an exclusion reason when not eligible."""
    variant_id = (row.get(id_column) or "").strip() if id_column else ""
    position_text = (row.get("base_pair_location") or "").strip()
    position = int(position_text) if position_text.isdigit() else None
    effect = (row.get("effect_allele") or "").strip().upper()
    other = (row.get("other_allele") or "").strip().upper()

    if position is None or position < 1:
        reason = "base_pair_location is not a positive integer"
    elif not effect or not other:
        reason = "an allele is missing"
    elif len(effect) != 1 or len(other) != 1:
        reason = "multi-base allele (indel or multi-nucleotide allele)"
    elif effect not in DNA_BASES or other not in DNA_BASES:
        reason = "ambiguous or non-DNA allele"
    else:
        reason = ""
    return Record(study, variant_id, position, effect, other, reason)


def load_chr21_records(path: Path, study: str) -> tuple[list[Record], list[Record], int]:
    """Read a GWAS TSV; split its chromosome 21 rows into eligible and excluded."""
    eligible: list[Record] = []
    excluded: list[Record] = []
    chr21_rows = 0
    with gzip.open(path, "rt", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        fieldnames = set(reader.fieldnames or [])
        id_column = next((c for c in ("variant_id", "ID") if c in fieldnames), None)
        for row in reader:
            if normalise_chromosome(row.get("chromosome", "")) != TARGET_CHROM_NUMBER:
                continue
            chr21_rows += 1
            record = classify_record(study, row, id_column)
            (excluded if record.exclusion_reason else eligible).append(record)
    return eligible, excluded, chr21_rows


def resolve_contig(fasta: pysam.FastaFile) -> str:
    """Return the FASTA contig name for the target chromosome."""
    for name in fasta.references:
        if normalise_chromosome(name) == TARGET_CHROM_NUMBER:
            return name
    sys.exit(f"error: no contig for chromosome {TARGET_CHROM_NUMBER} in "
             f"{fasta.references}")


def wilson_interval(successes: int, n: int,
                    z: float = 1.959964) -> tuple[float, float] | None:
    """Wilson score interval for a binomial proportion; None when n == 0."""
    if n == 0:
        return None
    p = successes / n
    z2 = z * z
    denom = 1 + z2 / n
    centre = (p + z2 / (2 * n)) / denom
    half = z * math.sqrt(p * (1 - p) / n + z2 / (4 * n * n)) / denom
    return centre - half, centre + half


def compare_against_reference(
        records: list[Record],
        fasta_path: Path) -> tuple[Tally, list[tuple[Record, str, str]]]:
    """Compare every eligible record's position with one reference sequence."""
    tally = Tally()
    details: list[tuple[Record, str, str]] = []
    with pysam.FastaFile(str(fasta_path)) as fasta:
        contig = resolve_contig(fasta)
        contig_length = fasta.get_reference_length(contig)
        for record in records:
            tally.eligible += 1
            if record.position > contig_length:
                tally.misses += 1
                tally.miss_out_of_range += 1
                details.append((record, ".", "no base (position beyond contig end)"))
                continue
            base = fasta.fetch(contig, record.position - 1, record.position).upper()
            alleles = {record.effect_allele, record.other_allele}
            if base in alleles:
                tally.hits += 1
                verdict = "hit"
            else:
                tally.misses += 1
                if base == "N":
                    tally.miss_reference_n += 1
                    verdict = "miss (reference base is N)"
                else:
                    tally.miss_allele_mismatch += 1
                    verdict = "miss (neither allele matches the reference base)"
            details.append((record, base, verdict))
    return tally, details


def cross_check_with_samtools(study_records: dict, references: dict,
                              n_per_study: int, seed: int = 0) -> None:
    """Independently re-fetch a few positions with `samtools faidx` (1-based)."""
    if n_per_study <= 0:
        return
    rng = random.Random(seed)
    open_fastas = {name: pysam.FastaFile(str(path))
                   for name, (path, _, _) in references.items()}
    failures = 0
    print(f"Independent cross-check: samtools faidx vs pysam "
          f"({n_per_study} eligible record(s) per study)")
    try:
        for study, (eligible, _, _) in study_records.items():
            if not eligible:
                continue
            for record in rng.sample(eligible, min(n_per_study, len(eligible))):
                for ref_name, (_, contig, length) in references.items():
                    if record.position > length:
                        print(f"  {study} chr21:{record.position} {ref_name}: "
                              "beyond the contig end; nothing to fetch")
                        continue
                    region = f"{contig}:{record.position}-{record.position}"
                    result = subprocess.run(
                        ["samtools", "faidx", str(references[ref_name][0]), region],
                        check=True, capture_output=True, text=True)
                    samtools_base = "".join(result.stdout.splitlines()[1:]).upper()
                    pysam_base = open_fastas[ref_name].fetch(
                        contig, record.position - 1, record.position).upper()
                    ok = samtools_base == pysam_base
                    failures += 0 if ok else 1
                    print(f"  {study} chr21:{record.position} {ref_name}: "
                          f"pysam={pysam_base} samtools={samtools_base} "
                          f"{'OK' if ok else 'MISMATCH'}")
    finally:
        for fasta in open_fastas.values():
            fasta.close()
    if failures:
        sys.exit(f"error: {failures} cross-check mismatch(es) between samtools and pysam")
    print()


def write_record_outputs(out_dir: Path, study_records: dict, references: dict,
                         details: dict) -> tuple[Path, Path]:
    """Write the per-record TSV and the excluded-records TSV."""
    ref_names = list(references)
    records_path = out_dir / "build_check_records.tsv"
    with records_path.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        header = ["study", "variant_id", "position", "effect_allele", "other_allele"]
        for ref_name in ref_names:
            header += [f"{ref_name}_base", f"{ref_name}_verdict"]
        writer.writerow(header)
        for study in STUDIES:
            per_ref = [details[study][name] for name in ref_names]
            for entry in zip(*per_ref):
                record = entry[0][0]
                row = [study, record.variant_id, record.position,
                       record.effect_allele, record.other_allele]
                for (_, base, verdict) in entry:
                    row += [base, verdict]
                writer.writerow(row)

    excluded_path = out_dir / "excluded_chr21_records.tsv"
    with excluded_path.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["study", "variant_id", "position", "effect_allele",
                         "other_allele", "exclusion_reason"])
        for study in STUDIES:
            for record in study_records[study][1]:
                writer.writerow([study, record.variant_id, record.position,
                                 record.effect_allele, record.other_allele,
                                 record.exclusion_reason])
    return records_path, excluded_path


def main() -> None:
    args = parse_args()
    out_dir: Path = args.out_dir
    out_dir.mkdir(parents=True, exist_ok=True)

    print("Genome build consistency check for the Task 2 GWAS records")
    print("=" * 72)
    print("Stated builds (GWAS Catalog full summary statistics metadata):")
    for study, meta in STUDIES.items():
        print(f"  {study} ({meta['accession']}), {meta['file']}: {meta['stated_build']}")
    print()

    references: dict[str, tuple[Path, str, int]] = {}
    for name, relative in REFERENCE_FASTAS.items():
        path = args.data_dir / relative
        with pysam.FastaFile(str(path)) as fasta:
            contig = resolve_contig(fasta)
            references[name] = (path, contig, fasta.get_reference_length(contig))
    print("Reference sequences:")
    for name, (_, contig, length) in references.items():
        print(f"  {name}: {contig}, {length:,} bases")
    print()

    study_records: dict[str, tuple[list[Record], list[Record], int]] = {}
    for study, meta in STUDIES.items():
        study_records[study] = load_chr21_records(args.data_dir / meta["file"], study)

    print("Chromosome 21 records (excluded records reported separately):")
    for study, (eligible, excluded, rows) in study_records.items():
        meta = STUDIES[study]
        print(f"  {study} ({meta['accession']}): {rows:,} chr21 rows, "
              f"{len(eligible):,} eligible, {len(excluded):,} excluded")
        if excluded:
            for reason, count in Counter(r.exclusion_reason
                                        for r in excluded).most_common():
                print(f"      {count:,} x {reason}")
    print()

    results: dict[str, dict[str, Tally]] = {}
    details: dict[str, dict[str, list]] = {}
    for study, (eligible, _, _) in study_records.items():
        for ref_name, (path, _, _) in references.items():
            tally, detail = compare_against_reference(eligible, path)
            results.setdefault(study, {})[ref_name] = tally
            details.setdefault(study, {})[ref_name] = detail

    print("The SAME eligible records compared in BOTH references:")
    header = (f"{'Study':<6}{'Stated build':<15}{'Reference':<10}"
              f"{'Eligible':>9}{'Hits':>9}{'Misses':>9}  {'Hit fraction (95% CI)':<26}")
    print(header)
    print("-" * len(header))
    for study in STUDIES:
        for ref_name in references:
            tally = results[study][ref_name]
            n = tally.eligible
            fraction = tally.hits / n if n else float("nan")
            interval = wilson_interval(tally.hits, n)
            ci = "" if interval is None else f" [{interval[0]:.4f}, {interval[1]:.4f}]"
            print(f"{study:<6}{STUDIES[study]['stated_build']:<15}{ref_name:<10}"
                  f"{n:>9,}{tally.hits:>9,}{tally.misses:>9,}  {fraction:.4f}{ci}")
    print()

    print("What the misses are:")
    for study in STUDIES:
        for ref_name in references:
            t = results[study][ref_name]
            print(f"  {study} vs {ref_name}: allele mismatch {t.miss_allele_mismatch:,}, "
                  f"reference N {t.miss_reference_n:,}, beyond contig end "
                  f"{t.miss_out_of_range:,}")
    print()

    print("Supporting observations:")
    for study, (eligible, _, _) in study_records.items():
        if eligible:
            positions = [r.position for r in eligible]
            print(f"  {study}: eligible positions span chr21:{min(positions):,}"
                  f"-{max(positions):,}")
        for ref_name, (_, _, length) in references.items():
            over = results[study][ref_name].miss_out_of_range
            if over:
                print(f"    {over:,} {study} position(s) lie beyond the {ref_name} "
                      f"chr21 length ({length:,}); no base exists there in {ref_name}")
    print()

    print("Consistency with the stated build:")
    for study in STUDIES:
        n = results[study]["hg19"].eligible
        if n == 0:
            print(f"  {study}: no eligible records; cannot assess")
            continue
        fractions = {ref: results[study][ref].hits / n for ref in references}
        stated_ref = "hg19" if "GRCh37" in STUDIES[study]["stated_build"] else "hg38"
        best = max(fractions, key=fractions.get)
        verdict = "consistent" if best == stated_ref else "NOT consistent"
        print(f"  {study}: stated {stated_ref}; best-matching reference {best} "
              f"(hit fraction {fractions[best]:.4f}) -> {verdict}")
    print()

    cross_check_with_samtools(study_records, references, args.cross_check)

    records_path, excluded_path = write_record_outputs(
        out_dir, study_records, references, details)
    print("Full outputs written:")
    print(f"  {records_path}")
    print(f"  {excluded_path}")


if __name__ == "__main__":
    main()



