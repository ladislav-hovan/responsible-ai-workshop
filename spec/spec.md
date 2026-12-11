# Final analysis spec: harmonise CAS to GRCh38, redraw the Miami plots, and add gene labels

## Goal

Produce a final, build-consistent comparison of the CAS and IHD GWAS summary
statistics on **GRCh38**.

The analysis must:

1. convert the CAS summary-statistics coordinates from **GRCh37/hg19** to
   **GRCh38/hg38** with UCSC `liftOver`,
2. keep the original IHD summary statistics unchanged because they are already
   on **GRCh38**, and
3. generate updated genome-wide and chromosome 19 Miami plots using the lifted
   CAS data and the original IHD data, and
4. generate an annotated genome-wide GRCh38 Miami plot with labelled lead peaks
   and nearest protein-coding genes.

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
- `/workspaces/responsible-ai-workshop/OBiWoW-2026-responsible-ai/data/annotation/gencode.v50.primary_assembly.genes.gtf.gz`
  - GENCODE v50 gene annotation on **GRCh38**
  - tab-separated GTF with chromosome names prefixed by `chr`
  - `gene` records include `gene_name` and `gene_type`
  - only `gene_type "protein_coding"` records are eligible for peak labels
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

Before plotting, filter the lifted CAS data to the **standard human chromosomes**
only:

- `1` through `22`, `X`, `Y`, and `MT`
- drop any lifted CAS records on non-standard chromosomes or contigs returned by
  `liftOver` (for example alternative contigs, patches, or other non-primary
  sequences)
- apply this filtering step **after** creating
  `/workspaces/responsible-ai-workshop/task3/CAS_GRCh38.tsv.gz` and **before**
  generating any Miami plot or selecting annotated peaks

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

### Annotated genome-wide plot

- Output path:
  `/workspaces/responsible-ai-workshop/task4/miami_grch38_annotated.png`
- Start from the same GRCh38-aligned GWAS inputs as the Task 3 genome-wide plot:
  - top panel: `/workspaces/responsible-ai-workshop/task3/CAS_GRCh38.tsv.gz`
  - bottom panel:
    `/workspaces/responsible-ai-workshop/OBiWoW-2026-responsible-ai/data/gwas/IHD.tsv.gz`
- Use the same standard-chromosome filtering rule as the Task 3 plots, so peak
  selection and labelling exclude lifted CAS records on non-standard liftOver
  contigs.
- Read gene annotations from:
  `/workspaces/responsible-ai-workshop/OBiWoW-2026-responsible-ai/data/annotation/gencode.v50.primary_assembly.genes.gtf.gz`
- Use only GTF rows where:
  - `feature == "gene"`
  - `gene_type == "protein_coding"`
- Strip the GTF `chr` prefix so gene annotations and GWAS chromosomes are
  compared on the same chromosome naming scheme.
- For each study independently, select up to **six** variants to label by:
  1. ranking variants by ascending `p_value` (lowest p-values first), and
  2. keeping a candidate only if every previously selected variant on the same
     chromosome is at least **1 Mb** away.
- For each selected variant, assign the nearest protein-coding gene on the same
  chromosome.
  - Distance is **0** if the variant lies within a gene interval.
  - GTF coordinates are **1-based and inclusive** and must be interpreted that
    way when testing overlap and distance.
- The annotated figure must still be a readable Miami plot:
  - highlight each selected peak,
  - add a readable text label containing the selected gene name,
  - and visually connect every label to its corresponding peak so the mapping is
    unambiguous.
- The existing Task 3 outputs (`task3/miami_grch38.png` and
  `task3/miami_grch38_chr19.png`) must remain available; the annotated figure is
  an additional deliverable.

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

## Assumptions and implementation decisions to make explicit

The prompt leaves some presentation details unspecified. Any implementation must
state the decisions it uses. The reference implementation in `code/` uses these
defaults:

- The new gene labels are added to the **genome-wide GRCh38 plot** only; the
  chromosome 19 zoom remains unlabelled.
- For plotting and annotation, “standard chromosomes” means `1`-`22`, `X`, `Y`
  and `MT`; lifted CAS records on other GRCh38 contigs are dropped before any
  plotting or peak selection.
- The 1 Mb spacing rule is interpreted as **absolute distance >= 1,000,000 bp**
  between selected variants on the same chromosome.
- Variant ranking is made deterministic by sorting by `p_value`, then
  `chromosome`, then `base_pair_location`.
- If more than one protein-coding gene is tied for the minimum distance to a
  selected variant, the tie is broken deterministically by the gene name in
  lexicographic order.
- If fewer than six variants satisfy the spacing rule in a study, label only the
  variants that do satisfy it.

## Expected outcome

An independent agent following this spec should recreate:

- a GRCh38-harmonised CAS GWAS file,
- a BED file of unmapped CAS loci,
- a genome-wide GRCh38 Miami plot, and
- a chromosome 19 GRCh38 Miami plot, and
- an annotated genome-wide GRCh38 Miami plot with labelled peaks,

all at the output locations listed above.