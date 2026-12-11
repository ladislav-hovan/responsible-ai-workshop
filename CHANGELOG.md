# Changelog

All notable changes to this repository will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/).

This repository does not yet use tagged releases, so the entries below summarize
the main workshop changes currently present in the Git history and working tree.

## [Unreleased]

### Added
- Task 2 analysis code for original-build Miami plots and genome-build checking,
  including `code/make_miami_original.py`, `code/miami.py`,
  `task2/check_genome_builds.py`, `task2/check_build_concordance.py`, and
  `task2/rs567840133_reference_context.py`.
- Task 3 liftover workflow for CAS GRCh37 → GRCh38 conversion, including
  `code/cas_to_bed_for_liftover.py`, `code/cas_liftover_postprocess.py`,
  `code/liftover_gwas.py`, and `task3/run_cas_liftover.sh`.
- Task 3 and Task 4 plotting entry points for GRCh38 analysis:
  `code/make_miami_grch38.py` and `code/make_miami_grch38_annotated.py`.
- A formal final-analysis specification in `spec/spec.md`.
- Small fictional-data unit tests in `tests/test_miami_loading.py` and a GitHub
  Actions workflow to run them on pushes and pull requests.
- Repository guidance in `AGENTS.md` establishing `spec/spec.md` as the source
  of truth for intended behaviour.

### Changed
- Expanded `code/miami.py` from basic Miami plotting utilities into a reusable
  analysis library that also loads protein-coding genes, selects spaced lead
  variants, assigns nearest genes, and supports annotated peak labelling.
- Updated the GRCh38 plotting behavior to follow the final spec by filtering
  lifted CAS plotting inputs to standard chromosomes only before plotting and
  peak annotation.

### Fixed
- Preserved valid `X`, `Y`, and mitochondrial chromosomes in `load_gwas()` while
  excluding non-standard liftOver contigs such as alternative or patch
  sequences.
- Removed a pandas mixed-type chromosome warning by reading the GWAS chromosome
  column as string data before normalization.