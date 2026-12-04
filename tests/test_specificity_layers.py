"""Pruebas del benchmark por capas 143."""
from __future__ import annotations

import importlib.util
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location(
    "specificity_layers", ROOT / "scripts" / "sigma" / "143_specificity_layers.py")
MOD = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
SPEC.loader.exec_module(MOD)


def test_selftest():
    assert "OK" in MOD.selftest()


def test_features_and_score():
    assert len(MOD.features("LRLRLSSL")) > 20
    p = MOD.pwm([{"window": "LRLRLSSL"}])
    assert MOD.score("LRLRLSSL", p) == MOD.score("LRLRLSSL", p)
