# Task 3 summary — CAS lifted from GRCh37 to GRCh38

## Inputs

- GWAS file: `/workspaces/responsible-ai-workshop/OBiWoW-2026-responsible-ai/data/gwas/CAS.tsv.gz`
- Chain file: `/workspaces/responsible-ai-workshop/OBiWoW-2026-responsible-ai/data/liftover/hg19ToHg38.over.chain.gz`
- Tool: UCSC `liftOver`

## Outputs

- `/workspaces/responsible-ai-workshop/task3/CAS_GRCh38.tsv.gz`
- `/workspaces/responsible-ai-workshop/task3/CAS_unmapped.bed`

## Counts

- Total CAS records: **789,729**
- Mapped to GRCh38: **789,357**
- Unmapped: **372**

## Coordinate conventions

- The GWAS `base_pair_location` column is interpreted as a **1-based** single-base coordinate.
- UCSC BED and `liftOver` use **0-based, half-open** intervals.
- Each input locus was therefore converted from `pos` to BED interval `[pos - 1, pos)` before liftover.
- Mapped BED intervals were converted back to GWAS coordinates as `base_pair_location = start + 1`.

## Limitations

- This updates genomic positions only; it does **not** re-harmonise alleles.
- Multi-base variants remain represented by their single reported anchor position from the GWAS table.
- Records that fall into chain gaps or otherwise fail mapping are omitted from the lifted GWAS file and written to `CAS_unmapped.bed`.