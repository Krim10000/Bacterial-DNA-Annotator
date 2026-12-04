"""Tabla TF→gen sigma y su efecto en el grafo de control."""
from __future__ import annotations

import importlib.util
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location(
    "tf_sigma", ROOT / "scripts/regulatory/03_build_tf_sigma_edges.py")
MOD = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
SPEC.loader.exec_module(MOD)


def test_build_has_edges_and_signs():
    res = MOD.build(ROOT / "data")
    rows = res["rows"]
    assert len(rows) >= 40
    assert all(r["sigma_gene"] for r in rows)
    assert all(r["sign"] in {"+", "-", "unknown", "conflict", "dual", "bend"}
               for r in rows)
    assert any(r["sign"] == "+" for r in rows)
    assert any(r["sign"] == "-" for r in rows)


def test_conflicts_are_explicit():
    rows = MOD.build(ROOT / "data")["rows"]
    conflicts = [r for r in rows if r["sign"] == "conflict"]
    # Puede haber 0; si hay, deben conservar las fuentes.
    for r in conflicts:
        assert r["sign_status"] == "conflict"
        assert r["n_sources"] >= 2


def test_control_graph_sees_tf_sigma_edges():
    path = ROOT / "data/sigma/control/ecoli_k12/control_edges.tsv"
    if not path.exists():
        return
    import csv
    rows = list(csv.DictReader(path.open(), delimiter="\t"))
    tf_sigma = [r for r in rows if r["type"] == "tf_to_sigma_gene"]
    assert tf_sigma
    assert any(r["source"].startswith("tf:") and r["target"].startswith("sigma:")
               for r in tf_sigma)
