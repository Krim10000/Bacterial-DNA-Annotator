"""Pruebas de la vista mecánica."""
from __future__ import annotations

import importlib.util
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location(
    "mechanistic_view", ROOT / "webapp" / "mechanistic_view.py")
MOD = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
SPEC.loader.exec_module(MOD)


def test_states():
    df = MOD.load_states(ROOT / "data")
    assert len(df) == 51
    assert set(df.columns) == set(MOD.TF_COLS)
    s = MOD.resumen(df)
    assert s["n"] == 51
    assert s["represor"] + s["activador"] + s["dual"] + s["sin_rol"] == 51
