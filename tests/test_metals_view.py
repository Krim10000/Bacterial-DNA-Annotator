"""Pruebas de la vista de metales (138)."""
from __future__ import annotations

from pathlib import Path

import pandas as pd

from webapp import metals_view


def _write(tmp_path: Path, rows: list[dict]) -> Path:
    path = tmp_path / "sigma" / "structures" / "candidate_decision_matrix.tsv"
    path.parent.mkdir(parents=True)
    pd.DataFrame(rows).to_csv(path, sep="\t", index=False)
    return tmp_path


def test_missing_matrix(tmp_path: Path):
    assert metals_view.load_matrix(tmp_path).empty


def test_filter_and_load(tmp_path: Path):
    root = _write(tmp_path, [
        {"accession": "P1", "pocket_rank": "1", "genome": "G1",
         "organism": "Org", "candidate_priority": "P2",
         "functional_class": "metal_enzyme", "context_class": "metal_gene_in_operon",
         "coordination_priority": "A", "conservation_mean": "0.9",
         "culture_status": "cultivable", "risk_flag": "low", "bsl": "1",
         "decision_bucket": "ready", "hypothesis": "h"},
        {"accession": "P2", "pocket_rank": "1", "genome": "G2",
         "organism": "Org2", "candidate_priority": "P3",
         "functional_class": "hypothetical", "context_class": "no_metal_context",
         "coordination_priority": "B", "conservation_mean": "0.4",
         "culture_status": "unknown", "risk_flag": "review", "bsl": "unknown",
         "decision_bucket": "review_risk", "hypothesis": "h2"},
    ])
    df = metals_view.load_matrix(root)
    assert len(df) == 2
    assert len(metals_view.filter_matrix(df, genome="G1")) == 1
    assert len(metals_view.filter_matrix(df, buckets=["ready"])) == 1
    assert len(metals_view.filter_matrix(df, risks=["review"])) == 1
    assert len(metals_view.filter_matrix(df, query="metal_enzyme")) == 1
