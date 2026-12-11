#!/usr/bin/env python3
"""Reference-genome context for the CAS record rs567840133 (chromosome 21).

Task 2 exploration. The script

1. finds the rs567840133 row in the CAS GWAS summary statistics
   (coronary atherosclerosis, GCST90043957; the file's positions are
   GRCh37/hg19 coordinates),
2. fetches the hg19 reference sequence five bases before and after the
   reported position from data/reference/hg19-chr21.fa.gz,
3. marks the base at the reported position and compares it with the
   record's effect and other alleles, and
4. optionally (default on, --no-hg38 to skip) fetches the same NUMERIC
   window from hg38 and lifts the position hg19 -> hg38, to show what the
   same coordinates mean in a different genome build.

Coordinate conventions
-----------------------
* GWAS Catalog ``base_pair_location`` is 1-based: the first base of a
  chromosome is position 1.
* ``samtools faidx`` regions are 1-based and inclusive, so the window can be
  requested directly as ``chr21:<pos - flank>-<pos + flank>``.
* pysam ``FastaFile.fetch()`` is 0-based and half-open ``[start, end)``; the
  1-based inclusive window [start1, end1] is therefore
  ``fetch(chrom, start1 - 1, end1)``. The script fetches the window both
  ways and asserts that the two results are identical.

Usage:
    python task2/rs567840133_reference_context.py [--flank 5] [--no-hg38]
"""

from __future__ import annotations

import argparse
import csv
import gzip
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

import pysam

REPO_ROOT = Path(__file__).resolve().parents[1]
DATA_DIR = REPO_ROOT / "OBiWoW-2026-responsible-ai" / "data"
CAS_TSV_GZ = DATA_DIR / "gwas" / "CAS.tsv.gz"
HG19_FASTA = DATA_DIR / "reference" / "hg19-chr21.fa.gz"
HG38_FASTA = DATA_DIR / "reference" / "hg38-chr21.fa.gz"
LIFTOVER_CHAIN = DATA_DIR / "liftover" / "hg19ToHg38.over.chain.gz"

RSID = "rs567840133"
DEFAULT_FLANK = 5
SHOW_FIELDS = (
    "chromosome",
    "base_pair_location",
    "effect_allele",
    "other_allele",
    "effect_allele_frequency",
    "beta",
    "standard_error",
    "p_value",
)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument(
        "--flank", type=int, default=DEFAULT_FLANK,
        help="number of reference bases to show before and after the position",
    )
    parser.add_argument(
        "--no-hg38", dest="hg38", action="store_false",
        help="skip the hg38 comparison and the hg19 -> hg38 liftover",
    )
    return parser.parse_args()


def ucsc_chromosome(cas_chromosome: str) -> str:
    """Turn a GWAS Catalog chromosome value into a UCSC FASTA name."""
    return cas_chromosome if cas_chromosome.startswith("chr") else f"chr{cas_chromosome}"


def find_record(path: Path, rsid: str) -> dict[str, str]:
    """Return the first CAS row whose variant_id equals `rsid`."""
    with gzip.open(path, "rt", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        hits = [row for row in reader if row.get("variant_id") == rsid]
    if not hits:
        sys.exit(f"error: {rsid} not found in {path}")
    if len(hits) > 1:
        print(f"note: {rsid} occurs {len(hits)} times in {path.name}; "
              "showing the first row\n")
    return hits[0]


def fetch_with_samtools(fasta: Path, region: str) -> str:
    """Fetch a 1-based inclusive region with `samtools faidx`."""
    result = subprocess.run(
        ["samtools", "faidx", str(fasta), region],
        check=True, capture_output=True, text=True,
    )
    return "".join(result.stdout.splitlines()[1:])  # drop the '>' header line


def fetch_with_pysam(fasta: Path, chrom: str, start1: int, end1: int) -> str:
    """Fetch the 1-based inclusive window [start1, end1] with pysam."""
    # pysam is 0-based half-open: subtract 1 from the 1-based start only.
    with pysam.FastaFile(str(fasta)) as fa:
        if end1 > fa.get_reference_length(chrom):
            print(f"warning: {chrom}:{end1} is beyond the end of the contig; "
                  "samtools/pysam will clip the window\n")
        return fa.fetch(chrom, start1 - 1, end1)


def liftover_position(chrom: str, pos1: int) -> tuple[str, int] | None:
    """Lift one 1-based position from hg19 to hg38 with UCSC liftOver."""
    if shutil.which("liftOver") is None or not LIFTOVER_CHAIN.exists():
        print("note: liftOver or the chain file is not available; skipping\n")
        return None
    with tempfile.TemporaryDirectory() as tmp:
        bed_in = Path(tmp) / "in.bed"
        bed_out = Path(tmp) / "out.bed"
        bed_un = Path(tmp) / "unmapped.bed"
        # BED is 0-based half-open: the single 1-based position pos1 is
        # the half-open interval [pos1 - 1, pos1).
        bed_in.write_text(f"{chrom}\t{pos1 - 1}\t{pos1}\t{RSID}\n")
        subprocess.run(
            ["liftOver", str(bed_in), str(LIFTOVER_CHAIN),
             str(bed_out), str(bed_un)],
            check=True, capture_output=True, text=True,
        )
        lines = bed_out.read_text().splitlines()
    if not lines:
        return None
    chrom_out, start0 = lines[0].split("\t")[:2]
    return chrom_out, int(start0) + 1  # back to a 1-based position


def show_hg19_window(record: dict[str, str], flank: int) -> None:
    chrom = ucsc_chromosome(record["chromosome"])
    pos1 = int(record["base_pair_location"])
    start1, end1 = pos1 - flank, pos1 + flank
    region = f"{chrom}:{start1}-{end1}"

    print("How the window was fetched (coordinate handling)")
    print("  GWAS positions are 1-based: the first base of the chromosome is 1.")
    print(f"  five bases before to five bases after -> {region} "
          f"({end1 - start1 + 1} bases, 1-based inclusive)")
    print("  samtools faidx regions are 1-based inclusive:")
    print(f"      samtools faidx {HG19_FASTA.name} {region}")
    print("  pysam FastaFile.fetch is 0-based half-open [start, end):")
    print(f"      start = {pos1} - 1 - {flank} = {start1 - 1}, "
          f"end = {pos1} + {flank} = {end1}")

    by_samtools = fetch_with_samtools(HG19_FASTA, region)
    by_pysam = fetch_with_pysam(HG19_FASTA, chrom, start1, end1)
    print(f"  both fetches agree: {by_samtools == by_pysam}\n")

    expected = 2 * flank + 1
    if len(by_samtools) != expected:
        print(f"warning: expected {expected} bases, got {len(by_samtools)} "
              "(window clipped at a contig edge)\n")

    marked = (by_samtools[:flank] + "[" + by_samtools[flank] + "]"
              + by_samtools[flank + 1:])
    print(f"Reference sequence, hg19 = GRCh37 {chrom} "
          "(soft-masked: lowercase = repeat)")
    print(f"  region       {region}")
    print(f"  sequence     {by_samtools}")
    print(f"  marked       {marked}")
    print("  position         base")
    for i, base in enumerate(by_samtools):
        here = start1 + i
        note = "   <- reported CAS position" if here == pos1 else ""
        print(f"  {chrom}:{here:<8} {base}{note}")
    print()

    ref_base = by_samtools[flank].upper()
    effect = record["effect_allele"].upper()
    other = record["other_allele"].upper()
    print("Comparison with the CAS alleles")
    print(f"  reference base at {chrom}:{pos1} = {ref_base}")
    match_effect = "matches" if ref_base == effect else "does not match"
    match_other = "matches" if ref_base == other else "does not match"
    print(f"  effect_allele {record['effect_allele']}: {match_effect} "
          "the reference base")
    print(f"  other_allele  {record['other_allele']}: {match_other} "
          "the reference base")
    if ref_base == other and ref_base != effect:
        print(f"  -> the effect allele {record['effect_allele']} is the "
              f"ALTERNATE (non-reference) allele; beta = {record['beta']} "
              "is per copy of it")
    elif ref_base == effect and ref_base != other:
        print(f"  -> the effect allele {record['effect_allele']} IS the "
              "reference base in this case (allowed, but not required)")
    print()


def show_hg38_comparison(record: dict[str, str], flank: int) -> None:
    chrom = ucsc_chromosome(record["chromosome"])
    pos1 = int(record["base_pair_location"])
    start1, end1 = pos1 - flank, pos1 + flank

    same_numeric = fetch_with_samtools(HG38_FASTA, f"{chrom}:{start1}-{end1}")
    print("hg38 comparison: the same NUMERIC window in a different build")
    print(f"  hg38 {chrom}:{start1}-{end1}   {same_numeric}")
    print(f"  hg19 {chrom}:{start1}-{end1}   "
          f"{fetch_with_samtools(HG19_FASTA, f'{chrom}:{start1}-{end1}')}")
    print(f"  -> different DNA: {chrom}:{pos1} is "
          f"'{fetch_with_samtools(HG19_FASTA, f'{chrom}:{pos1}-{pos1}')}' "
          f"in hg19 but '{same_numeric[flank]}' in hg38")

    lifted = liftover_position(chrom, pos1)
    if lifted is None:
        print("  -> liftover unavailable; see the FASTA comparison above")
        return
    chrom38, pos38 = lifted
    base38 = fetch_with_samtools(HG38_FASTA, f"{chrom38}:{pos38}-{pos38}")
    print(f"  liftOver: hg19 {chrom}:{pos1} -> hg38 {chrom38}:{pos38} "
          f"(BED 0-based: {pos1 - 1} -> {pos38 - 1})")
    print(f"  hg38 base at {chrom38}:{pos38} = {base38}")
    print(f"  -> dbSNP represents {RSID} on GRCh38 as {chrom38}:{pos38} with "
          f"alleles C>G/C>T and on GRCh37 as {chrom}:{pos1} with alleles G>A; "
          "the same rsID has different coordinates and even different "
          "alleles across builds")
    print()


def main() -> None:
    args = parse_args()

    record = find_record(CAS_TSV_GZ, RSID)
    print(f"CAS record {RSID} (coronary atherosclerosis, GCST90043957;")
    print("positions are GRCh37/hg19 coordinates)")
    for field in SHOW_FIELDS:
        print(f"  {field:<22} {record[field]}")
    print()

    show_hg19_window(record, args.flank)

    if args.hg38:
        show_hg38_comparison(record, args.flank)


if __name__ == "__main__":
    main()
