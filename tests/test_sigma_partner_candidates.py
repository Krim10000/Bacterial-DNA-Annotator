"""Pruebas del inventario de partners de reguladores."""
from __future__ import annotations

import importlib.util
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location(
    "sigma_partners", ROOT / "scripts" / "sigma" / "98_partner_candidates.py")
MOD = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
SPEC.loader.exec_module(MOD)


def test_selftest():
    assert "OK" in MOD.selftest()


def test_known_anti_sigma_pairs():
    res = MOD.build(ROOT / "data", "ecoli_k12")
    pairs = {(p["regulator"], p["partner"]) for p in res["pairs"]}
    assert ("flia", "flgm") in pairs
    assert ("rpoe", "rsea") in pairs
    assert ("rpoe", "rseb") in pairs


def test_partner_kind():
    res = MOD.build(ROOT / "data", "ecoli_k12")
    kinds = {p["partner_kind"] for p in res["pairs"]}
    assert "anti_sigma" in kinds
