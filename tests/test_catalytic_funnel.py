"""Pruebas del embudo catalítico 141."""
from __future__ import annotations

import importlib.util
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location(
    "catalytic_funnel", ROOT / "scripts" / "sigma" / "141_catalytic_funnel.py")
MOD = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
SPEC.loader.exec_module(MOD)


def test_selftest():
    assert "OK" in MOD.selftest()


def test_motifs_and_metrics():
    assert MOD.motif_hits("MHEAAH")[0]["motif"] == "HExxH"
    m = MOD.metrics([1, 1, 0, 0], [1, 0, 1, 0])
    assert (m["tp"], m["fp"], m["fn"], m["tn"]) == (1, 1, 1, 1)


def test_adapter_registry():
    assert MOD.ADAPTERS["protease"]["implemented"] is True
    assert MOD.ADAPTERS["glycosidase"]["implemented"] is False
