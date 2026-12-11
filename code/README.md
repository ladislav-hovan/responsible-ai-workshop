# Task 2 code — Miami plots

Custom Matplotlib code for Miami (mirrored Manhattan) plots of GWAS summary
statistics. Gene annotation is not included at this stage.

## Files

| File | Purpose |
| --- | --- |
| `miami.py` | Reusable library: `load_gwas()` (reads `chromosome`, `base_pair_location`, `p_value`), `build_genome_layout()` (shared cumulative x-axis), and the plotting functions `plot_miami_genome()` and `plot_miami_chromosome()`. |
| `make_miami_original.py` | Entry point that builds the two Task 2 figures from `CAS.tsv.gz` (top panel) and `IHD.tsv.gz` (bottom panel). |

## Usage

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

## Extending

`plot_miami_genome()` and `plot_miami_chromosome()` return the figure and both
axes, so extra annotations (e.g. genes or lead variants in a later stage) can
be added before saving.
