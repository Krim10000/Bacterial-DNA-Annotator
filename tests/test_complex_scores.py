"""Pruebas del ingestor de scores de complejos."""
from __future__ import annotations

import importlib.util
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location(
    "complex_scores", ROOT / "scripts" / "sigma" / "104_ingest_complex_scores.py")
MOD = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
SPEC.loader.exec_module(MOD)


def test_selftest():
    assert "OK" in MOD.selftest()


def test_parse_boltz_like():
    rows = MOD.parse_obj({"iptm": 0.7, "ptm": 0.8, "pae": [[1, 2], [3, 4]]})
    assert rows[-1]["iptm"] == 0.7
    assert rows[-1]["mean_pae"] == 2.5


def test_parse_af_ranking():
    rows = MOD.parse_obj({"iptm+ptm": {"model_1": 0.8, "model_2": 0.7}})
    assert len(rows) == 2
    assert rows[0]["model"] == "model_1"
