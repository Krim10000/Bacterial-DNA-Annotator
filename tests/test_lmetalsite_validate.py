"""Pruebas del analizador de validación LMetalSite (127)."""
from __future__ import annotations

import importlib.util
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location(
    "lmetalsite_validate",
    ROOT / "scripts" / "sigma" / "127_lmetalsite_validate.py")
MOD = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
SPEC.loader.exec_module(MOD)


def test_selftest():
    assert "OK" in MOD.selftest()


def test_parse_preds_and_positions():
    assert MOD.parse_preds("0,1,0,1") == {2, 4}
    assert MOD.parse_preds("1,1,0") == {1, 2}
    assert MOD.parse_preds("") == set()
    assert MOD.pocket_positions("A_12 A_14 B_3") == {12, 14, 3}
    assert MOD.pocket_positions("") == set()


def test_summarize_metal_vs_control():
    preds = {
        "P1": {"length": 10, "positions": {2, 4},
               "by_metal": {"ZN": {2}, "CA": set(), "MG": set(), "MN": set()}},
        "P2": {"length": 10, "positions": set(),
               "by_metal": {m: set() for m in MOD.METALS}},
    }
    roles = {"P1": "metal", "P2": "control_no_metal"}
    cross = {"P1": [{"pocket_rank": "1", "residues": "A_1 A_2 A_3"}],
             "P2": [{"pocket_rank": "1", "residues": "A_1 A_2 A_3"}]}
    rows, summary = MOD.summarize(preds, roles, cross, {"P1": {2, 4}})
    assert [r["has_site"] for r in rows] == [True, False]
    assert summary["pockets"]["metal_with_site"] == 1
    assert summary["pockets"]["control_with_site"] == 0
    assert summary["residues_vs_curated"]["tp"] == 2
    assert summary["residues_vs_curated"]["recall"] == 1.0
    assert summary["residues_vs_curated"]["precision"] == 1.0


def test_summarize_no_predictions_is_safe():
    rows, summary = MOD.summarize({}, {"P1": "metal"}, {}, {})
    assert rows == []
    assert summary["n_structures"] == 0
    assert summary["pockets"]["fisher_p"] is not None


def test_reference_filter_excludes_non_positional():
    preds = {"P1": {"length": 10, "positions": {2},
                    "by_metal": {m: set() for m in MOD.METALS}}}
    rows, summary = MOD.summarize(
        preds, {"P1": "metal"},
        {"P1": [{"pocket_rank": "1", "residues": "A_1 A_2"}]},
        {"P1": {2}}, allowed_ref={"OTRA"})
    assert summary["residues_vs_curated"]["n_structures_with_ref"] == 0
    assert summary["residues_vs_curated"]["recall"] is None
    assert summary["residues_vs_curated"]["n_excluded_not_positional"] == 1
