"""Filtro post-hoc de PredicTF (sin tocar pesos)."""
from __future__ import annotations

import importlib.util
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location(
    "predic_filter", ROOT / "scripts/regulatory/19_filter_predicTF.py")
MOD = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
SPEC.loader.exec_module(MOD)


def test_filter_non_tf_class():
    row = {"protein_id": "p1", "tf": "true", "score": "0.9",
           "source": "PredicTF", "tf_class": "peptidase"}
    out = MOD.filter_row(row)
    assert out["tf"] == "false"
    assert out["filtered_by"] == "non_tf_class"
    assert out["source"] == "PredicTF_filtered"


def test_keep_tf_family():
    row = {"protein_id": "p2", "tf": "true", "score": "0.9",
           "source": "PredicTF", "tf_class": "LysR"}
    out = MOD.filter_row(row)
    assert out["tf"] == "true"
    assert out["filtered_by"] == ""
