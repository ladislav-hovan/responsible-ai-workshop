#!/bin/sh
set -eu

repo_root=$(CDPATH= cd -- "$(dirname -- "$0")/.." && pwd)
data_dir="$repo_root/OBiWoW-2026-responsible-ai/data"
task_dir="$repo_root/task3"
tmp_dir="$task_dir/tmp"

mkdir -p "$tmp_dir"

python "$repo_root/code/cas_to_bed_for_liftover.py" \
  --input "$data_dir/gwas/CAS.tsv.gz" \
  --output "$tmp_dir/CAS_GRCh37_for_liftOver.bed"

liftOver \
  "$tmp_dir/CAS_GRCh37_for_liftOver.bed" \
  "$data_dir/liftover/hg19ToHg38.over.chain.gz" \
  "$tmp_dir/CAS_GRCh38_raw.bed" \
  "$tmp_dir/CAS_unmapped_raw.bed"

python "$repo_root/code/cas_liftover_postprocess.py" \
  --input "$data_dir/gwas/CAS.tsv.gz" \
  --mapped-bed "$tmp_dir/CAS_GRCh38_raw.bed" \
  --unmapped-raw "$tmp_dir/CAS_unmapped_raw.bed" \
  --output "$task_dir/CAS_GRCh38.tsv.gz" \
  --unmapped-output "$task_dir/CAS_unmapped.bed"