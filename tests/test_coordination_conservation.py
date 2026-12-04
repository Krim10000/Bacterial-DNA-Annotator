"""Pruebas del módulo de coordinación + conservación (136)."""
from __future__ import annotations

import importlib.util
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location(
    "coordination_conservation",
    ROOT / "scripts" / "sigma" / "136_coordination_conservation.py")
MOD = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
SPEC.loader.exec_module(MOD)


def test_selftest():
    assert "OK" in MOD.selftest()


def test_coordination_features():
    feat = MOD.coordination_features("CHCH")
    assert feat["counts"]["C"] == 2
    assert feat["counts"]["H"] == 2
    assert feat["strong"] == 4
    assert feat["class"].startswith("Cys/His")
    assert MOD.coordination_features("DDEDDD")["class"].startswith("O-rich")


def test_support_requires_three_homologs():
    assert MOD.support(2, 0, 0.90, 3)[0] == "strong"
    assert MOD.support(2, 0, 0.90, 1)[0] == "partial"
    assert MOD.support(0, 0, None, 0)[0] == "none"


def test_conservation_for_synthetic_hit():
    hit = {"sid": "x", "pident": 50.0, "qlen": 8, "slen": 8,
           "qstart": 1, "qend": 8, "evalue": 1e-9, "bits": 50.0,
           "qseq": "ACHDEHHC", "sseq": "ACHDEHHC"}
    cons = MOD.conservation_for("ACHDEHHC", [hit], {1, 2, 8})
    assert cons["n_homologs"] == 1
    assert cons["mean"] == 1.0
    assert cons["conserved_frac"] == 1.0
