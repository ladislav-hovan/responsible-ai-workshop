# Task 2 — code and results

Code and outputs for the Task 2 analyses live in this directory.

| File | Purpose |
| --- | --- |
| `check_genome_builds.py` | Check that the genome builds stated for the two GWAS studies are consistent with their chromosome 21 records (details below). |
| `check_build_concordance.py` | A second, independent implementation of the same check (kept as a cross-validation; it reproduces the same tallies — see "Results"). |
| `build_check_records.tsv` | Per-record output of the check: every eligible chr21 record with the reference base and hit/miss verdict in both references. |
| `excluded_chr21_records.tsv` | Every excluded chr21 record with the reason for exclusion. |
| `rs567840133_reference_context.py` | Earlier stage: reference-context walkthrough for one CAS record (rs567840133), including an hg19 → hg38 liftover of its position. |
| `miami_original.png`, `miami_original_chr19.png` | Figures from the Miami-plot stage (code in `code/`). |

Run the build check from the repository root:

```sh
python task2/check_genome_builds.py          # full check + samtools cross-check
python task2/check_genome_builds.py --help   # options: --data-dir, --out-dir, --cross-check
python task2/check_build_concordance.py      # independent second implementation (console report)
```

## The genome build check

### Stated builds

The GWAS Catalog metadata for each study's full summary statistics states a
genome assembly:

| Study | Accession | Stated build | Source |
| --- | --- | --- | --- |
| CAS — coronary atherosclerosis | GCST90043957 | `genome_assembly: GRCh37` | [metadata YAML](https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90043001-GCST90044000/GCST90043957/GCST90043957_buildGRCh37.tsv.gz-meta.yaml) (the data file itself is named `GCST90043957_buildGRCh37.tsv.gz`) |
| IHD — chronic ischaemic heart disease | GCST90473543 | `genome_assembly: GRCh38` | [metadata YAML](https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90473001-GCST90474000/GCST90473543/GCST90473543.tsv.gz-meta.yaml) |

The references are the UCSC chr21 FASTA files in `data/reference/`. For the
primary chromosomes, UCSC hg19 is the GRCh37 sequence and UCSC hg38 is the
GRCh38 sequence, so they are valid stand-ins for the stated builds:
hg19 chr21 = 48,129,895 bases, hg38 chr21 = 46,709,983 bases.

There is also a statement inside this repository: `code/make_miami_original.py`
labels the Task 2 Miami plots "(GRCh37)", and `code/miami.py` documents that
datasets stacked on its shared x-axis "must come from the same genome build".
The plotting stage therefore states/assumes GRCh37 for **both** studies, while
the per-study Catalog metadata states GRCh37 for CAS and GRCh38 for IHD. The
check below tests the records against both references, which settles the
question for each study.

### Method

1. Read every chromosome 21 row of `CAS.tsv.gz` and `IHD.tsv.gz`.
2. A record is **eligible** when `effect_allele` and `other_allele` are both a
   single, unambiguous DNA base (A, C, G or T). Everything else — indels and
   other multi-base alleles, missing or ambiguous alleles, invalid
   positions — is **excluded** and reported separately (counts on stdout; full
   list in `excluded_chr21_records.tsv`).
3. For each eligible record, fetch the base at the record's own reported
   position from each reference with pysam. GWAS Catalog
   `base_pair_location` is 1-based and `pysam.FastaFile.fetch()` is 0-based
   half-open, so position *p* is fetched as `fetch(contig, p - 1, p)`. The
   FASTA files are soft-masked (lowercase = repeat), so fetched bases and
   alleles are upper-cased before comparison.
4. The record is a **hit** in a reference when the base at that position is
   either of its two alleles, and a **miss** otherwise. The **same eligible
   records** are compared in **both** references. A position beyond the end
   of a contig has no base to match, so it counts as a miss and is broken out
   separately in the miss breakdown.

As an independent check, the script re-fetches a few positions with
`samtools faidx` (a separate implementation over the same `.fai`/`.gzi`
indexes). All cross-checked fetches agreed with pysam.

### Results

Chromosome 21 record counts: CAS has 9,847 rows, **all eligible, 0 excluded**;
IHD has 13,404 rows, **11,483 eligible, 1,921 excluded** (all exclusions are
"multi-base allele (indel or multi-nucleotide allele)", i.e. indels — 14.3% of
its chr21 rows).

The same eligible records compared in both references (95% CI: Wilson):

| Study | Stated build | Reference | Eligible | Hits | Misses | Hit fraction (95% CI) |
| --- | --- | --- | ---: | ---: | ---: | --- |
| CAS | GRCh37 (hg19) | **hg19** | 9,847 | 9,847 | 0 | **1.0000** [0.9996, 1.0000] |
| CAS | GRCh37 (hg19) | hg38 | 9,847 | 4,519 | 5,328 | 0.4589 [0.4491, 0.4688] |
| IHD | GRCh38 (hg38) | hg19 | 11,483 | 5,199 | 6,284 | 0.4528 [0.4437, 0.4619] |
| IHD | GRCh38 (hg38) | **hg38** | 11,483 | 11,483 | 0 | **1.0000** [0.9997, 1.0000] |

Miss breakdown (none of the misses fall in the stated build):

| Study vs reference | Allele mismatch | Reference base N | Position beyond contig end |
| --- | ---: | ---: | ---: |
| CAS vs hg19 | 0 | 0 | 0 |
| CAS vs hg38 | 4,471 | 58 | 799 |
| IHD vs hg19 | 5,215 | 1,069 | 0 |
| IHD vs hg38 | 0 | 0 | 0 |

Supporting observations:

- CAS positions reach chr21:48,097,906; **799 of them lie beyond the hg38
  chr21 length (46,709,983)**, where no base exists. Coordinates that overrun
  a GRCh38 contig cannot be GRCh38 coordinates.
- Against the wrong build the hit fraction sits at chance level: a biallelic
  record carries 2 of the 4 bases, so a random position matches ~50% of the
  time. Restricting to positions with a real base in the wrong reference:
  CAS vs hg38 4,519/8,990 = 50.3%; IHD vs hg19 5,199/10,414 = 49.9%.
- The first row of `build_check_records.tsv` is the variant from the earlier
  stage (`rs567840133`, chr21:10,972,500 A>G): it hits in hg19 (base G) and
  misses in hg38 (base T), matching the liftover discussion in
  `rs567840133_reference_context.py`.

Cross-validation: the two independent implementations of this check
(`check_genome_builds.py` and `check_build_concordance.py`) reproduce every
count above exactly — eligible, hits, misses and beyond-contig misses, and
the 1,921 IHD exclusions (which the second script splits as 1,061
"other_allele" + 860 "effect_allele" not a single base). The second script
adds two supporting details: every IHD hit in hg38 matches the *other* allele
(11,483 of 11,483; in its `chr:pos:REF:ALT` variant IDs the other allele is
the REF base), and neither file has duplicate or homozygous allele rows.

### What this suggests about the builds

- **CAS is consistent with its stated build GRCh37/hg19**: 9,847 of 9,847
  eligible records (100%) carry one of their alleles at their own position in
  hg19, while hg38 gives only 45.9% (≈ chance) and 799 positions do not even
  exist on hg38 chr21.
- **IHD is consistent with its stated build GRCh38/hg38**: 11,483 of 11,483
  eligible records (100%) hit in hg38, while hg19 gives only 45.3% (≈ chance).
- So the per-study Catalog metadata is confirmed. But the two studies are **on
  different builds**, which contradicts the plotting stage's assumption:
  the "(GRCh37)" label on the Miami plots is right for the CAS panel and
  wrong for the IHD panel, whose raw `base_pair_location` values are GRCh38
  coordinates. Their positions are not directly comparable, and the two
  panels of the Task 2 Miami plots (drawn on one shared position axis from
  raw positions) mix GRCh37 and GRCh38 coordinates.

### Limitations of this approach

1. **The "either allele" rule is weak on its own.** Two distinct alleles cover
   2 of 4 bases, so even against the wrong build ~50% of records hit by
   chance (observed: 45–50%). The evidence is the *contrast* between the two
   references (100% vs ~50%), not an absolute fraction; with few records, or
   with only one reference available, the test would be far less decisive.
2. **It detects the dominant build, not per-record correctness.** A small
   subset of mis-mapped or wrong records would be diluted by the majority;
   conversely, a 100% hit rate does not certify every record or its rsID.
3. **Strand flips are invisible (partly).** Palindromic A/T and C/G records
   hit regardless of strand; a systematic minus-strand reporting would show
   as misses on non-palindromic records only. The observed 100% hit rates
   argue against a systematic strand problem, but A/T and C/G records carry
   no strand information.
4. **Indels are excluded.** 1,921 IHD chr21 records (14.3%) are multi-base
   alleles; their build information is discarded, and checking them would
   need REF-anchor-aware handling (VCF conventions).
5. **Reference gaps confound misses.** Records landing on N bases (58 CAS
   positions in hg38; 1,069 IHD positions in hg19) or beyond a contig end
   (799 CAS positions in hg38) miss for reasons unrelated to build
   correctness; they are reported separately for exactly this reason.
6. **Scope.** Only chromosome 21 was tested, only rows are counted
   (duplicated rows would count twice), and the test says nothing about
   which allele is REF vs ALT (either allele matches), so it cannot replace
   dbSNP/REF-based allele alignment for downstream use.
7. **hg19 ≡ GRCh37 and hg38 ≡ GRCh38 holds for chr21** (UCSC and GRC primary
   chromosome sequences are identical here), but naming and sequence
   differences do exist for some other contigs and patches.

### Implications and suggestion

**Implications.** The per-study Catalog metadata is consistent with the
records, but the two studies are on *different* builds: CAS is GRCh37, IHD is
GRCh38. Any joint analysis that uses raw positions from both files — the
Miami plots and their "(GRCh37)" title, lead-variant overlap, annotation with
the GRCh38-based GENCODE v50 file in `data/annotation/` — therefore mixes
coordinates: the same locus sits at different positions in the two studies,
IHD points are misplaced relative to CAS points (and relative to GRCh38 gene
models), and the figure label is wrong for the bottom panel. Errors of this
kind are silent: nothing crashes, the results are just wrong.

**Suggestion.** Harmonise both datasets onto a single build before any joint
analysis — **GRCh38**, because it is the current standard, IHD is already on
it, and the workshop's gene annotation (GENCODE v50) and the GWAS Catalog
harmonised dataset are on it. Lift CAS GRCh37 → GRCh38 with the chain already
in `data/liftover/hg19ToHg38.over.chain.gz` (UCSC liftOver or CrossMap; the
bcftools liftover plugin is also available), or map via rsIDs, then re-run
`check_genome_builds.py` against hg38 to verify the lifted records (expect
~100% hits; drop or flag failures), and keep provenance columns (original
build and coordinates). Keep this check as a standing validation step after
any coordinate transformation, and record the build of every dataset in its
metadata.

