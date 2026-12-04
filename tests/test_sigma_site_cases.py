"""Pruebas del segundo cruce: CASES posicionados desde TF-RISet."""
from __future__ import annotations

import importlib.util
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location(
    "sigma_site_cases", ROOT / "scripts" / "sigma" / "95_site_cases.py")
MOD = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
SPEC.loader.exec_module(MOD)


def test_selftest():
    assert "OK" in MOD.selftest()


def test_classify():
    assert MOD.classify("activator", -150) == "activator_class_I_candidate"
    assert MOD.classify("activator", -50) == "activator_class_II_candidate"
    assert MOD.classify("repressor", -40) == "repressor_steric_candidate"
    assert MOD.classify("repressor", -120) == "repressor_upstream_candidate"
    assert MOD.classify("", -50) == "unknown_sign"


def test_family():
    assert MOD._family("LYSR-type") == "LysR"
    assert MOD._family("TETR family") == "TetR"
