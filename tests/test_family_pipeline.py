"""Reglas del pipeline por familia de TF."""
from __future__ import annotations

import importlib.util
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location(
    "tf_family", ROOT / "scripts/regulatory/12_family_pipeline.py")
MOD = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
SPEC.loader.exec_module(MOD)


def test_family_assignment():
    assert MOD._family("rpoN", "RNA polymerase sigma-54 factor") == "sigma"
    assert MOD._family("sigB", "RNA polymerase sigma-B factor") == "sigma"
    assert MOD._family("uvrY", "Response regulator UvrY") == "response_regulator"
    assert MOD._family("yefM", "Antitoxin YefM") == "antitoxin"
    assert MOD._family("hns", "DNA-binding protein H-NS") == "architectural"
    assert MOD._family("thrA", "aspartate kinase") == "other"


def test_metrics_shape():
    m = MOD._metrics([True, True, False, False], [True, False, True, False])
    assert m["tp"] == 1 and m["fn"] == 1 and m["fp"] == 1 and m["tn"] == 1
