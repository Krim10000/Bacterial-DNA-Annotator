"""Pruebas de pLDDT local por pocket."""
from __future__ import annotations

import importlib.util
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location(
    "local_plddt", ROOT / "scripts" / "sigma" / "108_local_plddt.py")
MOD = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
SPEC.loader.exec_module(MOD)


def test_selftest():
    assert "OK" in MOD.selftest()


def test_scale():
    assert MOD.classify([0.85, 0.80]) == "high"
    assert MOD.classify([0.75, 0.70]) == "medium"
    assert MOD.classify([0.60, 0.50]) == "low"


def test_parse_pdb():
    pdb = "ATOM      1  CA  ALA A   1      0.000   0.000   0.000  1.00  0.50\n"
    assert MOD.parse_ca_bfactors(pdb)[("A", 1)] == 0.5
