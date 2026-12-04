"""Pruebas del set negativo de metales (128)."""
from __future__ import annotations

import importlib.util
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location(
    "metal_negative_set",
    ROOT / "scripts" / "sigma" / "128_metal_negative_set.py")
MOD = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
SPEC.loader.exec_module(MOD)


def test_selftest():
    assert "OK" in MOD.selftest()


def test_tiers():
    assert MOD.classify_negative(False, False, False, False, "positional")["tier"] == "strict"
    assert MOD.classify_negative(False, False, False, False, "none")["tier"] == "clean"
    assert MOD.classify_negative(False, False, True, False, "positional")["tier"] == "broad"
    assert MOD.classify_negative(True, False, False, False, "none")["tier"] == "excluded"
    assert MOD.classify_negative(False, True, False, False, "none")["tier"] == "excluded"
    assert MOD.classify_negative(False, False, False, True, "none")["tier"] == "excluded"


def test_keyword_regex():
    assert MOD.KEYWORD.search("Zinc-binding protein")
    assert MOD.KEYWORD.search("putative metalloprotein")
    assert not MOD.KEYWORD.search("Methyltransferase")
