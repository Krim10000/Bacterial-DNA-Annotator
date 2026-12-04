"""Normalización de accesiones del mapeo brecha→gen."""
from __future__ import annotations

import importlib.util
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location(
    "gap_target", ROOT / "scripts/metabolism/53_gap_target_gene.py")
MOD = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
SPEC.loader.exec_module(MOD)


def test_accs():
    assert MOD.accs("sp|P0A840|XYZ") == ["P0A840"]
    assert MOD.accs("P0A840;Q74CZ6") == ["P0A840", "Q74CZ6"]
    assert MOD.accs("") == []
