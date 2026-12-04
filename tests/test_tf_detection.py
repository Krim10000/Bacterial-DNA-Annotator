"""Conjuntos positivo/negativo para detección de TF."""
from __future__ import annotations

import importlib.util
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location(
    "tf_detection", ROOT / "scripts/regulatory/05_benchmark_tf_detection.py")
MOD = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
SPEC.loader.exec_module(MOD)


def test_sets_are_disjoint_and_labeled():
    sets = MOD.build_sets()
    pos = {r["protein_id"] for r in sets["positives"]}
    neg = {r["protein_id"] for r in sets["negatives"]}
    hard = {r["protein_id"] for r in sets["hard"]}
    assert len(pos) >= 200
    assert len(neg) >= 200
    assert len(hard) >= 50
    assert not (pos & neg)
    assert not (pos & hard)
    assert all(r["label"] == "positive" for r in sets["positives"])
    assert all(r["label"] == "negative" for r in sets["negatives"])
    assert all(r["label"] == "hard_negative" for r in sets["hard"])


def test_negatives_are_not_tf_products():
    sets = MOD.build_sets()
    for r in sets["negatives"]:
        assert "transcription" not in r["product"].lower()
        assert "regulator" not in r["product"].lower()
