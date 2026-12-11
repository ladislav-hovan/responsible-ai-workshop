# Task 3 — CAS liftover to GRCh38

This task lifts the CAS GWAS summary statistics from GRCh37/hg19 to GRCh38/hg38
with UCSC `liftOver` and the chain file
`OBiWoW-2026-responsible-ai/data/liftover/hg19ToHg38.over.chain.gz`.

## Run

From the repository root:

```sh
sh task3/run_cas_liftover.sh
```

## Outputs

- `CAS_GRCh38.tsv.gz` — mapped CAS records with the original GWAS columns kept
  and the `chromosome` and `base_pair_location` columns updated to GRCh38.
- `CAS_unmapped.bed` — input loci that UCSC `liftOver` could not map.
- `miami_grch38.png` — genome-wide Miami plot using lifted CAS and original IHD.
- `miami_grch38_chr19.png` — chromosome 19 Miami plot using lifted CAS and original IHD.

## Plotting

After creating `CAS_GRCh38.tsv.gz`, generate the updated GRCh38 Miami plots with:

```sh
python code/make_miami_grch38.py
```

## Coordinate conventions

- GWAS `base_pair_location` is treated as a **1-based single-base position**.
- UCSC BED and `liftOver` use **0-based half-open** intervals, so a position
  `pos` is converted to `[pos - 1, pos)` before liftover.
- A mapped single-base BED interval `[start, end)` is converted back to the
  GWAS convention as `base_pair_location = start + 1`.

## Limitations

- This converts the reported **locus position only**; it does not re-harmonise
  alleles or validate the lifted position against the GRCh38 reference genome.
- Indels and other multi-base variants are still treated as single anchored
  positions because the GWAS table stores one coordinate, not REF/ALT-anchored
  VCF alleles.
- Records that fall in chain gaps or otherwise fail UCSC mapping are written to
  `CAS_unmapped.bed` and omitted from `CAS_GRCh38.tsv.gz`.