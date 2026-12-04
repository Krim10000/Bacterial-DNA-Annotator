"""Pruebas del refinamiento 142."""
from __future__ import annotations

import importlib.util
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location(
    "substrate_refine", ROOT / "scripts" / "sigma" / "142_substrate_refine.py")
MOD = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
SPEC.loader.exec_module(MOD)


def test_selftest():
    assert "OK" in MOD.selftest()


def test_localization_and_exposure():
    loc, _ = MOD.localization("MKTAYIAKQRQISFVKSHFSRQ")
    assert loc in ("cytosolic_candidate", "secreted_candidate",
                   "membrane_candidate")
    exp, score, _ = MOD.exposure("LRLRLSSL", "MLRLRLSSLA", 1)
    assert exp in ("exposed_candidate", "buried_candidate", "unknown")
    assert 0 <= score <= 1
