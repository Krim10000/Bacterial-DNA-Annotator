"""Mapeo gapseq EC→Rhea."""
from __future__ import annotations

import importlib.util
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location(
    "gapseq_map", ROOT / "scripts/validation/116_compare_gapseq_gaps.py")
M = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
SPEC.loader.exec_module(M)


def test_rhea_id():
    assert M._rhea_id("RHEA:12345") == "12345"
    assert M._rhea_id("12345") == "12345"
    assert M._rhea_id("x") == ""
