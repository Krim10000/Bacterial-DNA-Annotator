"""Contexto de brecha: normalización de accesiones."""
from __future__ import annotations

import importlib.util
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location(
    "gapctx", ROOT / "scripts/metabolism/52_gap_operon_complex_context.py")
MOD = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
SPEC.loader.exec_module(MOD)


def test_acc_tokens():
    assert MOD.acc_tokens("sp|P0A840|XYZ") == ["P0A840"]
    assert MOD.acc_tokens("P0A840;Q74CZ6") == ["P0A840", "Q74CZ6"]
    assert MOD.acc_tokens("") == []
