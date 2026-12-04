"""Pruebas del dossier de validación sigma."""
from __future__ import annotations

import importlib.util
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location(
    "sigma_validation_dossier", ROOT / "scripts" / "sigma" / "83_build_validation_dossier.py")
MOD = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
SPEC.loader.exec_module(MOD)


def test_selftest():
    assert "OK" in MOD.selftest()


def test_curated_has_ten_and_controls():
    assert len(MOD.CURATED) == 10
    roles = {c["role"] for c in MOD.CURATED}
    assert "control_positivo" in roles
    assert "candidato_nuevo" in roles
    assert "control_tf" in roles


def test_parse_examples():
    assert MOD._parse_examples("dnaKJ(dnaK,dnaJ); htpG(htpG)") == [
        ("dnaKJ", "dnaK,dnaJ"), ("htpG", "htpG")]
