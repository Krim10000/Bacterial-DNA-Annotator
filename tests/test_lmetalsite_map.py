"""Pruebas del mapeo LMetalSite→pocket (129)."""
from __future__ import annotations

import importlib.util
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location(
    "lmetalsite_map", ROOT / "scripts" / "sigma" / "129_lmetalsite_map.py")
MOD = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
SPEC.loader.exec_module(MOD)


def test_selftest():
    assert "OK" in MOD.selftest()


def test_parsers():
    assert MOD.parse_preds("0,1,0,1") == {2, 4}
    assert MOD.parse_probs("0.1,0.9") == {1: 0.1, 2: 0.9}
    assert MOD.pocket_positions("A_12 B_3") == {12, 3}


def test_map_missing_and_hit():
    cross = [
        {"accession": "P1", "tier": "A", "pocket_rank": "1",
         "pocket_type": "unknown", "catalytic_overlap": "0",
         "residues": "A_1 A_2 A_3"},
        {"accession": "P2", "tier": "A", "pocket_rank": "1",
         "pocket_type": "unknown", "catalytic_overlap": "0",
         "residues": "A_1 A_2"},
    ]
    preds = {"P1": {"length": 10,
                    "pred": {"ZN": {2}, "CA": set(), "MG": set(), "MN": set()},
                    "prob": {"ZN": {2: 0.9}, "CA": {}, "MG": {}, "MN": {}}}}
    rows, summary = MOD.map_pockets(cross, preds)
    assert rows[0]["has_lmetalsite_site"] is True
    assert rows[1]["has_lmetalsite_site"] is False
    assert rows[1]["n_lmetalsite_residues"] == 0
    assert summary["n_structures_with_predictions"] == 1
