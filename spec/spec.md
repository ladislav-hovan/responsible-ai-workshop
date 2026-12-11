# Final analysis spec: harmonise CAS to GRCh38 and redraw the Miami plots

## Goal

Produce a final, build-consistent comparison of the CAS and IHD GWAS summary
statistics on **GRCh38**.

The analysis must:

1. convert the CAS summary-statistics coordinates from **GRCh37/hg19** to
   **GRCh38/hg38** with UCSC `liftOver`,
2. keep the original IHD summary statistics unchanged because they are already
   on **GRCh38**, and
3. generate updated genome-wide and chromosome 19 Miami plots using the lifted
   CAS data and the original IHD data.

This spec describes the required final behaviour only.

## Required inputs

- `/workspaces/responsible-ai-workshop/OBiWoW-2026-responsible-ai/data/gwas/CAS.tsv.gz`
  - GWAS summary statistics for coronary atherosclerosis (CAS)
  - assembly: **GRCh37 / hg19**
- `/workspaces/responsible-ai-workshop/OBiWoW-2026-responsible-ai/data/gwas/IHD.tsv.gz`
  - GWAS summary statistics for chronic ischaemic heart disease (IHD)
  - assembly: **GRCh38 / hg38**
- `/workspaces/responsible-ai-workshop/OBiWoW-2026-responsible-ai/data/liftover/hg19ToHg38.over.chain.gz`
  - UCSC chain file for hg19/GRCh37 → hg38/GRCh38 coordinate conversion
- UCSC `liftOver` executable available in the environment

## Required coordinate conversion behaviour

- Treat the CAS `base_pair_location` column as a **1-based single-base genomic
  coordinate**.
- Convert CAS positions to UCSC BED form before liftover:
  - BED is **0-based, half-open**
  - a GWAS position `pos` must be represented as `[pos - 1, pos)`
- Run UCSC `liftOver` with the provided chain file.
- For mapped CAS records:
  - retain the original GWAS columns,
  - update only `chromosome` and `base_pair_location` to the mapped GRCh38
    coordinate,
  - convert mapped BED coordinates back to GWAS-style coordinates as
    `base_pair_location = start + 1`
- For unmapped CAS records:
  - write them to a BED file,
  - omit them from the lifted CAS GWAS output
- Report mapped and unmapped record counts.

## Required lifted-data outputs

- `/workspaces/responsible-ai-workshop/task3/CAS_GRCh38.tsv.gz`
  - lifted CAS summary statistics on GRCh38
  - same GWAS columns as the input CAS file, except `chromosome` and
    `base_pair_location` must contain the mapped GRCh38 values
- `/workspaces/responsible-ai-workshop/task3/CAS_unmapped.bed`
  - unmapped CAS loci in BED format

## Required plotting behaviour

Generate two Miami plots using:

- top panel: lifted CAS from
  `/workspaces/responsible-ai-workshop/task3/CAS_GRCh38.tsv.gz`
- bottom panel: original IHD from
  `/workspaces/responsible-ai-workshop/OBiWoW-2026-responsible-ai/data/gwas/IHD.tsv.gz`

Both panels must be treated as **GRCh38** data.

### Genome-wide plot

- Output path:
  `/workspaces/responsible-ai-workshop/task3/miami_grch38.png`
- Show all chromosomes on a shared genome-wide x-axis.
- Use a standard Miami layout:
  - CAS on top
  - IHD mirrored below
- Chromosome positions must line up correctly between the two panels.
- Include a genome-wide significance reference line at **p = 5e-8**.

### Chromosome 19 plot

- Output path:
  `/workspaces/responsible-ai-workshop/task3/miami_grch38_chr19.png`
- Restrict both datasets to chromosome 19.
- Plot chromosome 19 positions on the x-axis in megabases or another clearly
  readable chromosome-position scale.
- Include the same **p = 5e-8** reference line.

## Preservation requirements

- Do **not** overwrite or delete the original GWAS input files.
- Do **not** overwrite or delete the original Task 2 figures.
- Save reusable conversion and plotting code in:
  - `/workspaces/responsible-ai-workshop/code/`

## Important limitations to document

- This is a **position-only** coordinate conversion.
  It does not re-harmonise alleles or validate lifted loci against a GRCh38
  reference sequence.
- Variants represented in the GWAS table by a single coordinate are lifted using
  that anchor position only; this is especially important for indels or other
  multi-base variants.
- Records that fail chain-based mapping must be excluded from the lifted GWAS
  file and captured in the unmapped BED output.

## Expected outcome

An independent agent following this spec should recreate:

- a GRCh38-harmonised CAS GWAS file,
- a BED file of unmapped CAS loci,
- a genome-wide GRCh38 Miami plot, and
- a chromosome 19 GRCh38 Miami plot,

all at the output locations listed above.