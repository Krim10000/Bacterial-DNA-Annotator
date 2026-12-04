"""Clasificación autopoiética de brechas."""
from __future__ import annotations

import importlib.util
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location(
    "autopoietic", ROOT / "scripts/metabolism/50_autopoietic_gap_score.py")
MOD = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
SPEC.loader.exec_module(MOD)


def test_layers():
    assert MOD.layer("phosphatidylethanolamine") == "boundary"
    assert MOD.layer("biotin") == "cofactor"
    assert MOD.layer("ATP") == "energy"
    assert MOD.layer("L-alanine") == "information"
    assert MOD.layer("succinate") == "central"


def test_closure_hint():
    assert MOD.hint({"transport_status": "t1_bacterial"}, "cofactor") == "transport_or_import"
    assert MOD.hint({"homolog_status": "homolog_strong"}, "information") == "enzyme_homolog"
    assert MOD.hint({"direction_status": "direction_unspecified"}, "energy") == "thermo_direction"
