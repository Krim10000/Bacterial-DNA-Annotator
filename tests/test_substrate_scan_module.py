"""Pruebas de substrate_scan y tarjeta de candidato."""
from __future__ import annotations

from pathlib import Path

from modules import get
from modules.base import RunContext


def test_candidate_card_selftest():
    import importlib.util
    root = Path(__file__).resolve().parents[1]
    spec = importlib.util.spec_from_file_location(
        "candidate_card", root / "scripts/sigma/144_candidate_card.py")
    mod = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(mod)
    assert "OK" in mod.selftest()


def test_substrate_scan_selftest():
    mod = get("substrate_scan")
    assert mod is not None
    assert "OK" in mod.selftest()


def test_substrate_scan_q68xf0(tmp_path: Path):
    mod = get("substrate_scan")
    ctx = RunContext(Path("data"), tmp_path,
                     mod.config({"accession": "Q68XF0", "pocket_rank": "4",
                                 "top": 10}), results={})
    res = mod.run(ctx, "GCF_000021565.1_ASM2156v1")
    assert res.ok, res.error
    assert "card" in res.outputs and "funnel" in res.outputs
    assert res.metrics["identity_class"] == "none"
    assert any("remota" in w for w in res.warnings)
