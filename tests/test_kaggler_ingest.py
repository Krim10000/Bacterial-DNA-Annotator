"""Pruebas de la ingesta incremental de Kaggler."""
from __future__ import annotations

import importlib.util
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location(
    "kaggler_ingest", ROOT / "scripts" / "sigma" / "99_ingest_kaggler.py")
MOD = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
SPEC.loader.exec_module(MOD)


def test_selftest():
    assert "OK" in MOD.selftest()


def test_tiers():
    assert MOD.tier(0.85, 0.8) == "A"
    assert MOD.tier(0.72, 0.5) == "B"
    assert MOD.tier(0.5, 0.9) == "C"


def test_real_catalog_partial():
    res = MOD.build(ROOT / "data", ROOT / "data" / "Kaggler")
    assert res["n_unique"] >= 1
    assert res["n_union"] >= res["n_unique"]
    assert res["n_missing"] >= 0
