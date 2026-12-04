"""Detección de factores sigma desde el navegador."""
from __future__ import annotations

from pathlib import Path

import pytest

import browser

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"


@pytest.mark.skipif(not (DATA / "regulation/ecoli_k12/genes.tsv").exists(),
                    reason="sin datos de K-12")
def test_sigma_gene_resolves_structure_and_pockets():
    tables = browser.load_tables(DATA, "ecoli_k12")
    gene = {"gene_id": "NP_416432.3", "locus_tag": "b1922",
            "gene_name": "fliA"}
    sigma = browser.sigma_for_gene(tables, gene, DATA, "ecoli_k12")
    assert sigma is not None
    assert sigma["sigma_type"] == "sigma28"
    assert sigma["accession"]
    assert sigma["pdb"].endswith(".pdb")
    assert sigma["pockets"]


@pytest.mark.skipif(not (DATA / "regulation/ecoli_k12/genes.tsv").exists(),
                    reason="sin datos de K-12")
def test_non_sigma_gene_returns_none():
    tables = browser.load_tables(DATA, "ecoli_k12")
    gene = {"gene_id": "NP_414542.1", "locus_tag": "b0001",
            "gene_name": "thrL"}
    assert browser.sigma_for_gene(tables, gene, DATA, "ecoli_k12") is None
