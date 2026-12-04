"""Pruebas del anotador de CASES curados RegulonDB."""
from __future__ import annotations

import importlib.util
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location(
    "sigma_regulon_cases", ROOT / "scripts" / "sigma" / "92_regulon_cases.py")
MOD = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
SPEC.loader.exec_module(MOD)


def test_selftest():
    assert "OK" in MOD.selftest()


def test_sign_and_family():
    assert MOD._sign({"-"}) == "-"
    assert MOD._sign({"+", "-"}) == "dual"
    assert MOD._sign({"-+"}) == "unknown"
    assert MOD._family("LYSR-type") == "LysR"
    assert MOD._family("TETR family") == "TetR"
    assert MOD._family("") == "not_available"
