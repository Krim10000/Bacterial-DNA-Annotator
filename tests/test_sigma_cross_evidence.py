"""Pruebas del cruce de evidencia sigma/TF."""
from __future__ import annotations

import importlib.util
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location(
    "sigma_cross", ROOT / "scripts" / "sigma" / "94_cross_evidence.py")
MOD = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
SPEC.loader.exec_module(MOD)


def test_selftest():
    assert "OK" in MOD.selftest()


def test_score_monotone():
    assert MOD.score(1.0, 3.0, 1.0, 1.0) > MOD.score(0.5, 1.0, 0.0, 0.0)


def test_evaluate_top1():
    rows = [
        {"tf": "A", "operon_id": "o1", "cross_score": 0.9, "curated_pair": "yes"},
        {"tf": "A", "operon_id": "o2", "cross_score": 0.8, "curated_pair": "no"},
    ]
    m = MOD.evaluate(rows, k=1)
    assert m["per_tf"]["tp"] == 1
    assert m["per_tf"]["precision"] == 1.0
