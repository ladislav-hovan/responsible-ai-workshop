from __future__ import annotations

import sys
from pathlib import Path

import pandas as pd


REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "code"))

from miami import load_gwas, load_protein_coding_genes  # noqa: E402


def test_load_gwas_keeps_only_standard_chromosomes_and_valid_rows(tmp_path: Path) -> None:
    """`load_gwas()` should implement the plotting filter from the spec."""
    input_path = tmp_path / "fictional_gwas.tsv"
    pd.DataFrame(
        [
            {"chromosome": "1", "base_pair_location": 101, "p_value": 0.05},
            {"chromosome": "chrX", "base_pair_location": 202, "p_value": 1e-8},
            {"chromosome": "MT", "base_pair_location": 303, "p_value": 0.5},
            {"chromosome": "7_KI270803v1_alt", "base_pair_location": 404, "p_value": 1e-6},
            {"chromosome": "2", "base_pair_location": 0, "p_value": 0.1},
            {"chromosome": "3", "base_pair_location": 505, "p_value": 1.5},
        ]
    ).to_csv(input_path, sep="\t", index=False)

    observed = load_gwas(input_path)

    expected = pd.DataFrame(
        {
            "chrom": [1, 23, 25],
            "pos": [101, 202, 303],
            "p": [0.05, 1e-8, 0.5],
        }
    )

    pd.testing.assert_frame_equal(observed, expected)


def test_load_protein_coding_genes_filters_gtf_rows_and_normalises_chromosomes(
    tmp_path: Path,
) -> None:
    """Only protein-coding `gene` features on standard chromosomes should remain."""
    gtf_path = tmp_path / "fictional.gtf"
    gtf_path.write_text(
        "\n".join(
            [
                '##gff-version 3',
                'chr1\tsrc\tgene\t100\t200\t.\t+\t.\tgene_id "g1"; gene_name "GENE1"; gene_type "protein_coding";',
                'chrX\tsrc\tgene\t300\t350\t.\t-\t.\tgene_id "g2"; gene_name "GENEX"; gene_type "protein_coding";',
                'chr2\tsrc\texon\t400\t500\t.\t+\t.\tgene_id "g3"; gene_name "EXONONLY"; gene_type "protein_coding";',
                'chr3\tsrc\tgene\t600\t700\t.\t+\t.\tgene_id "g4"; gene_name "NONPC"; gene_type "lncRNA";',
                'chr7_KI270803v1_alt\tsrc\tgene\t800\t900\t.\t+\t.\tgene_id "g5"; gene_name "ALTGENE"; gene_type "protein_coding";',
            ]
        )
        + "\n",
        encoding="utf-8",
    )

    observed = load_protein_coding_genes(gtf_path)

    expected = pd.DataFrame(
        {
            "chrom": [1, 23],
            "start": [100, 300],
            "end": [200, 350],
            "gene_name": pd.Series(["GENE1", "GENEX"], dtype="string"),
        }
    )

    pd.testing.assert_frame_equal(observed, expected)