"""Pruebas de controles negativos."""
from __future__ import annotations

import importlib.util
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location(
    "negative_controls", ROOT / "scripts" / "sigma" / "106_prepare_negative_controls.py")
MOD = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
SPEC.loader.exec_module(MOD)


def test_selftest():
    assert "OK" in MOD.selftest()


def test_nine_negatives():
    res = MOD.build(ROOT / "data")
    assert res["n"] == 9
    assert res["n_by_control"] == {
        "control_flia_flgm": 3, "control_rpoe_rsea": 3, "control_rpoe_rseb": 3}
    for r in res["rows"]:
        assert Path(r["fasta"]).exists()
        assert r["expected"] == "no_interaction"
