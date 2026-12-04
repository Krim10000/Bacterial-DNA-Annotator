"""Módulo gap_context: contrato y ejecución."""
from __future__ import annotations

from pathlib import Path

from modules import get
from modules.base import RunContext


def test_gap_context_discovered():
    mod = get("gap_context")
    assert mod is not None
    assert mod.input_kind == "genome"
    assert mod.status(Path("data")).available


def test_gap_context_runs(tmp_path: Path):
    mod = get("gap_context")
    g = "GCF_000007985.2_ASM798v2"
    ctx = RunContext(Path("data"), tmp_path, mod.defaults())
    r = mod.run(ctx, g)
    assert r.ok, r.error
    assert r.metrics["gaps"] > 0
    assert r.outputs["summary"].exists()
    assert r.outputs["table"].exists()
