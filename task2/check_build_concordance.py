#!/usr/bin/env python3
"""Check which genome build the workshop GWAS studies' chromosome-21 records are on.

``code/make_miami_original.py`` stacks the two studies on a single shared
base-pair x-axis and titles the resulting Miami plot "(GRCh37)".  This script
tests that stated build empirically with the two chromosome-21 reference
FASTAs shipped with the workshop: UCSC hg19 (= GRCh37) and hg38 (= GRCh38).

Method
------
1.  Stream each study's summary statistics and keep its chromosome-21
    records.  A record is *eligible* when ``effect_allele`` and
    ``other_allele`` are each a single unambiguous DNA base (A, C, G or T,
    case-insensitive) and ``base_pair_location`` is a positive integer.
    All other records (indel/multiallelic alleles, IUPAC ambiguity codes,
    missing values, unusable positions, malformed rows) are excluded and
    reported separately, with counts by reason and examples.
2.  For every eligible record, fetch the reference base at the recorded
    position from both indexed FASTAs with pysam.  GWAS positions are
    1-based inclusive while ``pysam.FastaFile.fetch`` uses 0-based
    half-open coordinates, so the base at position ``p`` is
    ``fetch(contig, p - 1, p)``.  The FASTAs are soft-masked (lowercase in
    repeats), so fetched bases are upper-cased before comparison.
3.  Score the identical set of eligible records against each reference: a
    *hit* when the fetched base equals the effect or the other allele, a
    *miss* otherwise.  Positions beyond a contig's end (hg38 chr21 is
    ~1.4 Mb shorter than hg19's) cannot match anything; they are counted
    as misses and also reported separately.

How to read the numbers: against the build the coordinates actually belong
to, nearly every eligible record should hit (fraction close to 1.0).
Against the other build the fetched base is effectively a random draw that
matches one of the two alleles with probability about 0.5, so the hit
fraction there should sit near the 0.5 chance level.  Because either allele
counts, the criterion is invariant to which strand a study reports.

Usage:
    python task2/check_build_concordance.py [--chromosome 21]
                                           [--max-examples 5]
                                           [--save-summary results.csv]

Inputs (relative to the repository root):
    OBiWoW-2026-responsible-ai/data/gwas/{CAS,IHD}.tsv.gz
    OBiWoW-2026-responsible-ai/data/reference/{hg19,hg38}-chr21.fa.gz
"""

from __future__ import annotations

import argparse
import csv
import gzip
from collections import Counter
from pathlib import Path

import pysam

REPO_ROOT = Path(__file__).resolve().parents[1]
DATA_DIR = REPO_ROOT / "OBiWoW-2026-responsible-ai" / "data"

# Study label -> (summary-statistics file, description with Catalog accession).
STUDIES = {
    "CAS": (DATA_DIR / "gwas" / "CAS.tsv.gz",
            "coronary atherosclerosis (GCST90043957)"),
    "IHD": (DATA_DIR / "gwas" / "IHD.tsv.gz",
            "chronic ischaemic heart disease (GCST90473543)"),
}

# Reference label -> indexed FASTA.  Both files hold chromosome 21 only.
REFERENCES = {
    "hg19 (GRCh37)": DATA_DIR / "reference" / "hg19-chr21.fa.gz",
    "hg38 (GRCh38)": DATA_DIR / "reference" / "hg38-chr21.fa.gz",
}

DNA_BASES = frozenset("ACGT")
DEFAULT_MAX_EXAMPLES = 5

def normalise_chromosome(raw: str) -> str:
    """Map '21', 'chr21', 'CHR21', ... to a common token ('21')."""
    token = raw.strip().lower()
    return token[3:] if token.startswith("chr") else token


def find_contig(fasta: "pysam.FastaFile", chromosome: str) -> str:
    """Contig name for ``chromosome`` in ``fasta`` ('21' or 'chr21')."""
    wanted = {chromosome.lower(), "chr" + chromosome.lower()}
    for name in fasta.references:
        if name.lower() in wanted:
            return name
    raise KeyError(
        f"no contig for chromosome {chromosome!r} in {fasta.filename!r}; "
        f"contigs available: {list(fasta.references)}"
    )


def classify_record(pos_raw, ea_raw, oa_raw):
    """Classify one chromosome-21 row.

    Returns ``(pos, effect, other, reason)``: ``reason`` is ``None`` for an
    eligible record, otherwise a short exclusion reason.  Alleles are
    returned as upper-cased text so callers can show what was rejected.
    """
    try:
        pos = int(str(pos_raw).strip())
        if pos < 1:
            raise ValueError
    except ValueError:
        return None, None, None, "position missing or not a positive integer"

    effect = str(ea_raw).strip().upper()
    if effect not in DNA_BASES:
        return pos, effect, None, "effect_allele not a single unambiguous A/C/G/T base"

    other = str(oa_raw).strip().upper()
    if other not in DNA_BASES:
        return pos, effect, other, "other_allele not a single unambiguous A/C/G/T base"

    return pos, effect, other, None


def fmt_frac(numerator: int, denominator: int) -> str:
    """Fraction as a string, avoiding division by zero."""
    return "n/a" if denominator == 0 else f"{numerator / denominator:.3f}"


def evaluate_study(label, path, description, chromosome, refs, max_examples):
    """Score one study's chromosome-21 records against both references.

    ``refs`` maps reference label -> {"fasta", "contig", "length"}.  Both
    references are scored with the identical set of eligible records.
    Returns a summary dict used by the reporting functions.
    """
    summary = {
        "label": label,
        "file": path.name,
        "description": description,
        "chrom_values": Counter(),
        "total_rows": 0,
        "other_chrom_rows": 0,
        "chr21_rows": 0,
        "eligible": 0,
        "unique_variants": 0,
        "duplicate_rows": 0,
        "identical_alleles": 0,
        "excluded": Counter(),
        "excluded_examples": {},
        "first_examples": [],
        "refs": {
            name: {
                "contig": info["contig"],
                "length": info["length"],
                "hits": 0,
                "misses": 0,
                "beyond_end": 0,
                "hit_effect": 0,
                "hit_other": 0,
                "miss_examples": [],
            }
            for name, info in refs.items()
        },
    }

    with gzip.open(path, "rt", newline="") as handle:
        reader = csv.reader(handle, delimiter="\t")
        header = next(reader)
        col = {name: i for i, name in enumerate(header)}
        required = ("chromosome", "base_pair_location", "effect_allele", "other_allele")
        missing = [name for name in required if name not in col]
        if missing:
            raise SystemExit(f"{path.name}: missing required columns {missing}")
        id_name = next((c for c in ("variant_id", "ID") if c in col), None)
        needed_width = max(col[name] for name in required) + 1
        seen = set()

        for row in reader:
            summary["total_rows"] += 1
            if normalise_chromosome(row[col["chromosome"]]) != chromosome.lower():
                summary["other_chrom_rows"] += 1
                continue
            summary["chr21_rows"] += 1
            summary["chrom_values"][row[col["chromosome"]]] += 1
            if len(row) < needed_width:
                summary["excluded"]["malformed row (fewer fields than header)"] += 1
                continue

            pos, effect, other, reason = classify_record(
                row[col["base_pair_location"]],
                row[col["effect_allele"]],
                row[col["other_allele"]],
            )
            if reason is not None:
                summary["excluded"][reason] += 1
                examples = summary["excluded_examples"].setdefault(reason, [])
                if len(examples) < max_examples:
                    examples.append((
                        row[col[id_name]] if id_name else "",
                        row[col["base_pair_location"]].strip(),
                        row[col["effect_allele"]].strip(),
                        row[col["other_allele"]].strip(),
                    ))
                continue

            key = (pos, effect, other)
            if key in seen:
                summary["duplicate_rows"] += 1
            seen.add(key)
            if effect == other:
                summary["identical_alleles"] += 1
            summary["eligible"] += 1

            ident = row[col[id_name]] if id_name else ""
            bases = {}
            for name, info in refs.items():
                if pos <= info["length"]:
                    bases[name] = info["fasta"].fetch(info["contig"], pos - 1, pos).upper()
                else:
                    bases[name] = ""  # position beyond this contig's end
            if len(summary["first_examples"]) < 3:
                summary["first_examples"].append(
                    (ident, pos, effect, other, tuple(bases.values()))
                )
            for name, base in bases.items():
                stats = summary["refs"][name]
                if not base:
                    stats["misses"] += 1
                    stats["beyond_end"] += 1
                elif base == effect:
                    stats["hits"] += 1
                    stats["hit_effect"] += 1
                elif base == other:
                    stats["hits"] += 1
                    stats["hit_other"] += 1
                else:
                    stats["misses"] += 1
                    if len(stats["miss_examples"]) < max_examples:
                        stats["miss_examples"].append((ident, pos, effect, other, base))

        summary["unique_variants"] = len(seen)

    return summary


def print_study_detail(s):
    """Print one study's eligibility counts and per-reference scores."""
    line = "-" * 78
    print()
    print(line)
    print(f"Study {s['label']} — {s['description']}  [{s['file']}]")
    print(line)
    print(f"rows read: {s['total_rows']:,} | chromosome-21 rows: {s['chr21_rows']:,} "
          f"| rows on other chromosomes: {s['other_chrom_rows']:,}")
    if s["chr21_rows"] == 0:
        print("  WARNING: no chromosome-21 rows found; check the chromosome column/format.")
        return
    print(f"chromosome value(s) in the file for the target: {dict(s['chrom_values'])}")
    print(f"eligible records: {s['eligible']:,} "
          f"(unique position+allele sets: {s['unique_variants']:,}; "
          f"duplicate rows: {s['duplicate_rows']:,}; "
          f"rows with effect_allele == other_allele: {s['identical_alleles']:,})")
    print(f"excluded chromosome-21 records: {sum(s['excluded'].values()):,}")
    for reason, count in s["excluded"].most_common():
        print(f"  {count:>9,}  {reason}")
        for ident, pos, ea, oa in s["excluded_examples"].get(reason, []):
            id_text = f" id={ident!r}" if ident else ""
            print(f"            example:{id_text} position={pos!r} "
                  f"effect_allele={ea!r} other_allele={oa!r}")
    if s["first_examples"]:
        print("  first eligible records (id, position, effect/other alleles, then "
              f"the fetched base for each reference in {list(s['refs'])} order):")
        for ident, pos, effect, other, bases in s["first_examples"]:
            joined = "/".join(b or "(beyond contig end)" for b in bases)
            id_text = f" id={ident!r}" if ident else ""
            print(f"    {id_text} position={pos} alleles {effect}/{other} -> {joined}")
    for name, stats in s["refs"].items():
        eligible = s["eligible"]
        print(f"vs reference {name} (contig {stats['contig']!r}, "
              f"length {stats['length']:,}):")
        if eligible == 0:
            print("  no eligible records to score")
            continue
        print(f"  hits:   {stats['hits']:>10,}   hit fraction: "
              f"{fmt_frac(stats['hits'], eligible)}")
        print(f"          (fetched base equals effect_allele in {stats['hit_effect']:,}; "
              f"equals other_allele in {stats['hit_other']:,})")
        print(f"  misses: {stats['misses']:>10,}   "
              f"(of which beyond the contig end: {stats['beyond_end']:,})")
        for ident, pos, effect, other, base in stats["miss_examples"]:
            id_text = f" id={ident!r}" if ident else ""
            print(f"          example miss:{id_text} position={pos} "
                  f"alleles {effect}/{other} -> reference base {base}")


def print_summary(summaries, chromosome):
    """Print the cross-study, cross-reference result table."""
    print()
    print("=" * 78)
    print(f"Summary — identical eligible chromosome-{chromosome} record sets "
          "scored against both references")
    print("=" * 78)
    print(f"{'study':<6}{'reference':<16}{'eligible':>10}{'hits':>10}"
          f"{'misses':>10}{'hit fraction':>14}")
    for s in summaries:
        for name, stats in s["refs"].items():
            print(f"{s['label']:<6}{name:<16}{s['eligible']:>10,}"
                  f"{stats['hits']:>10,}{stats['misses']:>10,}"
                  f"{fmt_frac(stats['hits'], s['eligible']):>14}")
    print()
    print("Reading guide: the build the coordinates belong to should give a hit")
    print("fraction close to 1.0.  On the other build the fetched base is a random")
    print("draw that matches one of the two alleles ~50% of the time, so ~0.5 is")
    print("the chance level.  Scoring either allele also makes the criterion")
    print("strand-invariant (complementing both alleles just swaps the pair).")


def save_summary_csv(summaries, path):
    """Write per-study, per-reference results to a small CSV file."""
    with open(path, "w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["study", "reference", "eligible_records", "hits", "misses",
                         "misses_beyond_contig_end", "hit_fraction",
                         "excluded_records", "duplicate_rows"])
        for s in summaries:
            excluded = sum(s["excluded"].values())
            for name, stats in s["refs"].items():
                fraction = (f"{stats['hits'] / s['eligible']:.6f}"
                            if s["eligible"] else "")
                writer.writerow([s["label"], name, s["eligible"], stats["hits"],
                                 stats["misses"], stats["beyond_end"], fraction,
                                 excluded, s["duplicate_rows"]])


def main(argv=None):
    parser = argparse.ArgumentParser(
        description="Check which genome build the workshop GWAS studies' "
                    "chromosome-21 records are on, by scoring them against "
                    "the hg19 and hg38 reference FASTAs with pysam."
    )
    parser.add_argument("--chromosome", default="21",
                        help="chromosome to check (default: 21)")
    parser.add_argument("--max-examples", type=int, default=DEFAULT_MAX_EXAMPLES,
                        help="examples shown per exclusion/miss category "
                             f"(default: {DEFAULT_MAX_EXAMPLES})")
    parser.add_argument("--save-summary", type=Path, default=None,
                        help="optional path for a CSV of per-study, "
                             "per-reference results")
    args = parser.parse_args(argv)

    refs = {}
    for name, path in REFERENCES.items():
        if not path.exists():
            raise SystemExit(f"reference FASTA not found: {path}")
        fasta = pysam.FastaFile(str(path))
        contig = find_contig(fasta, args.chromosome)
        length = fasta.get_reference_length(contig)
        refs[name] = {"fasta": fasta, "contig": contig, "length": length}
        print(f"reference {name}: {path.name} -> contig {contig!r} "
              f"(length {length:,})", flush=True)

    summaries = []
    try:
        for label, (path, description) in STUDIES.items():
            if not path.exists():
                raise SystemExit(f"summary statistics not found: {path}")
            print(f"scoring {label} ({path.name}) ...", flush=True)
            summaries.append(evaluate_study(label, path, description, args.chromosome,
                                            refs, args.max_examples))
    finally:
        for info in refs.values():
            info["fasta"].close()

    for summary in summaries:
        print_study_detail(summary)
    print_summary(summaries, args.chromosome)
    if args.save_summary:
        save_summary_csv(summaries, args.save_summary)
        print(f"\nsummary table written to {args.save_summary}")


if __name__ == "__main__":
    main()