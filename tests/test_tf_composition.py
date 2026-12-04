"""Features de longitud/composición para detección de TF."""
from __future__ import annotations

import pytest

pytest.importorskip("Bio")

import importlib.util
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location(
    "tf_comp", ROOT / "scripts/regulatory/09_benchmark_tf_composition.py")
MOD = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
SPEC.loader.exec_module(MOD)


def test_features_are_fractions():
    f = MOD._features("MKKLLLLAA")
    assert f["length"] == 9
    assert 0 <= f["basic"] <= 1
    assert abs(sum(f[f"aa_{a}"] for a in MOD.AA) - 1) < 1e-6
    assert f["hydrophobic"] > 0.5
