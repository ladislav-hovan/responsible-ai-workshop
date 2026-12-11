# Task code

Custom code for the workshop tasks.

## Files

| File | Purpose |
| --- | --- |
| `miami.py` | Reusable library: `load_gwas()` (reads `chromosome`, `base_pair_location`, `p_value`), `build_genome_layout()` (shared cumulative x-axis), and the plotting functions `plot_miami_genome()` and `plot_miami_chromosome()`. |
| `make_miami_original.py` | Entry point that builds the two Task 2 figures from `CAS.tsv.gz` (top panel) and `IHD.tsv.gz` (bottom panel). |
| `make_miami_grch38.py` | Entry point that builds the Task 3 figures from lifted `task3/CAS_GRCh38.tsv.gz` (top panel) and the original `IHD.tsv.gz` (bottom panel), both on GRCh38. |
| `liftover_gwas.py` | Small reusable helpers for point-based GWAS liftover: chromosome-name conversion, gzip/plain-text opening, and BED name handling. |
| `cas_to_bed_for_liftover.py` | Task 3 preparation step: convert CAS GWAS rows into single-base UCSC BED intervals for `liftOver`. |
| `cas_liftover_postprocess.py` | Task 3 post-processing step: merge lifted BED coordinates back into the original GWAS table and clean the unmapped BED output. |

## Usage

### Task 2

From the repository root:

```sh
python code/make_miami_original.py
```

Options: `--data-dir`, `--out-dir`, `--chromosome` (default 19), `--dpi`
(default 300). Paths are resolved from this file's location, so the script
works from any working directory.

## Outputs

- `task2/miami_original.png` — all chromosomes, CAS on top, IHD mirrored below
- `task2/miami_original_chr19.png` — the same comparison restricted to chromosome 19

Both panels share one x-axis built from a common genome layout, so identical
base-pair positions line up vertically. The dashed line marks the standard
genome-wide significance threshold p = 5e-8.

### Task 3

From the repository root:

```sh
sh task3/run_cas_liftover.sh
```

This runs the CAS GRCh37 → GRCh38 conversion with UCSC `liftOver` and writes:

- `task3/CAS_GRCh38.tsv.gz`
- `task3/CAS_unmapped.bed`

To draw the updated Miami plots on GRCh38:

```sh
python code/make_miami_grch38.py
```

This writes:

- `task3/miami_grch38.png`
- `task3/miami_grch38_chr19.png`

## Extending

`plot_miami_genome()` and `plot_miami_chromosome()` return the figure and both
axes, so extra annotations (e.g. genes or lead variants in a later stage) can
be added before saving.
