"""Pruebas de inputs para complejos."""
from __future__ import annotations

import importlib.util
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location(
    "complex_inputs", ROOT / "scripts" / "sigma" / "103_prepare_complex_inputs.py")
MOD = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
SPEC.loader.exec_module(MOD)


def test_selftest():
    assert "OK" in MOD.selftest()


def test_controls_ready():
    res = MOD.build(ROOT / "data")
    by = {r["complex_id"]: r for r in res["rows"]}
    for cid in ("control_flia_flgm", "control_rpoe_rsea", "control_rpoe_rseb"):
        assert by[cid]["status"] == "ready_for_modeler"
        text = Path(by[cid]["fasta"]).read_text()
        assert text.count(">") == 2
