"""Pruebas del escaneo 140."""
from __future__ import annotations

import importlib.util
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location(
    "substrate_scan", ROOT / "scripts" / "sigma" / "140_substrate_scan.py")
MOD = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
SPEC.loader.exec_module(MOD)


def test_selftest():
    assert "OK" in MOD.selftest()


def test_profile_and_score():
    p = MOD.profile("CHHEH")
    assert p["n"] == 5
    score = MOD.score_window("AAAFAAA", p)
    assert 0 <= score["score"] <= 1
    assert score["center"] == "F"
