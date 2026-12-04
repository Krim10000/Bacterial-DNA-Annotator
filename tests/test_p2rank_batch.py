"""Pruebas del lote P2Rank."""
from __future__ import annotations

import importlib.util
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location(
    "p2rank_batch", ROOT / "scripts" / "sigma" / "102_p2rank_batch.py")
MOD = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
SPEC.loader.exec_module(MOD)


def test_selftest():
    assert "OK" in MOD.selftest()


def test_parse_missing(tmp_path: Path):
    assert MOD._parse_predictions(tmp_path / "no.csv") == []
