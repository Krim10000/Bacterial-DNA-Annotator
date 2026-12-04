"""Pruebas del visor 3D mecánico."""
from __future__ import annotations

import importlib.util
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location(
    "mechanistic_3d", ROOT / "webapp" / "mechanistic_3d_view.py")
MOD = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
SPEC.loader.exec_module(MOD)


def test_models():
    models = MOD.load_models(ROOT / "data")
    assert len(models) >= 30
    names = {m["name"] for m in models}
    assert {"LacI", "PurR", "TreR", "BirA"} <= names


def test_holo_examples():
    models = {m["name"]: m for m in MOD.load_models(ROOT / "data")}
    assert models["LacI"]["holo"]
    assert models["PurR"]["holo"]
    assert Path(models["LacI"]["holo"]["receptor"]).exists()
    assert Path(models["LacI"]["holo"]["ligand"]).exists()


def test_state_notes():
    assert "sin ligando" in MOD.STATE_NOTES["AF apo"]
    assert "docking" in MOD.STATE_NOTES["Holo candidato"]
