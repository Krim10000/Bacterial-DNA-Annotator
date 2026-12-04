"""Pruebas de la fusión de curación (139)."""
from __future__ import annotations

import importlib.util
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location(
    "curation_merge", ROOT / "scripts" / "sigma" / "139_curation_merge.py")
MOD = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
SPEC.loader.exec_module(MOD)


def test_selftest():
    assert "OK" in MOD.selftest()


def test_risk_and_feasibility():
    assert MOD.risk_flag("2") == "bsl_ge_2"
    assert MOD.risk_flag("1", "1") == "low"
    assert MOD.risk_flag("unknown") == "review"
    assert MOD.feasibility("cultivable", "bsl_ge_2") == "bsl_required"
    assert MOD.feasibility("cultivable", "low") == "direct"
    assert MOD.feasibility("not_cultivable", "low") == "heterologous"
