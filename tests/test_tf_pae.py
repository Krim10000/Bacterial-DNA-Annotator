"""Tercera especie: conjuntos de P. aeruginosa."""
from __future__ import annotations

import importlib.util
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location(
    "tf_pae", ROOT / "scripts/regulatory/16_benchmark_tf_paeruginosa.py")
MOD = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
SPEC.loader.exec_module(MOD)


def test_pae_sets_are_disjoint():
    sets = MOD.build()
    pos = {r["protein_id"] for r in sets["positives"]}
    neg = {r["protein_id"] for r in sets["negatives"]}
    hard = {r["protein_id"] for r in sets["hard"]}
    assert len(pos) >= 30
    assert len(neg) >= 30
    assert len(hard) >= 20
    assert not (pos & neg)
    assert not (pos & hard)
