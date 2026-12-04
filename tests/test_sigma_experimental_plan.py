"""Pruebas del plan experimental sigma."""
from __future__ import annotations

import importlib.util
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location(
    "sigma_experimental_plan", ROOT / "scripts" / "sigma" / "84_design_experimental_plan.py")
MOD = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
SPEC.loader.exec_module(MOD)


def test_selftest():
    assert "OK" in MOD.selftest()


def test_promoter_plus_and_minus():
    seq = "A" * 10 + "C" * 10
    plus, s, e = MOD.promoter(seq, 8, 12, "+", up=5, down=2)
    assert plus and s == 3 and e == 9
    minus, s2, e2 = MOD.promoter(seq, 8, 12, "-", up=5, down=2)
    assert minus and s2 > 0 and e2 > 0


def test_reporter_primers_have_good_tm():
    seq = ("ACGT" * 100)
    f, r, tf, tr = MOD.reporter_primers(seq)
    assert f and r
    assert tf is None or 50 <= tf <= 70
    assert tr is None or 50 <= tr <= 70
