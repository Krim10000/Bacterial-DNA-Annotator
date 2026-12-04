"""Benchmark de TF en la segunda especie (B. subtilis)."""
from __future__ import annotations

import importlib.util
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location(
    "tf_bsu", ROOT / "scripts/regulatory/08_benchmark_tf_bsu.py")
MOD = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
SPEC.loader.exec_module(MOD)


def test_bsu_sets_are_disjoint():
    MOD.ensure_proteins()
    sets = MOD.build()
    pos = {r["protein_id"] for r in sets["positives"]}
    neg = {r["protein_id"] for r in sets["negatives"]}
    hard = {r["protein_id"] for r in sets["hard"]}
    assert len(pos) >= 50
    assert len(neg) >= 50
    assert len(hard) >= 10
    assert not (pos & neg)
    assert not (pos & hard)
