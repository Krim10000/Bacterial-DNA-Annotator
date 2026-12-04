"""Pruebas del buscador general de sustratos."""
from __future__ import annotations

import importlib.util
from pathlib import Path

from modules import get
from modules.base import RunContext
from modules.substrate_search.adapters import choose_adapter


def test_adapter_selection():
    assert choose_adapter({"candidate": {"catalytic_ecs": "3.4.24.-",
                                         "motifs": "HxH"}})[0] == "protease/m16"
    assert choose_adapter({"candidate": {"catalytic_ecs": "3.4.21.1",
                                         "motifs": ""}})[0] == "protease/s1"
    assert choose_adapter({"candidate": {"catalytic_ecs": "3.4.17.1",
                                         "motifs": ""}})[0] == "protease/m20"
    assert choose_adapter({"candidate": {"catalytic_ecs": "3.4.24.11",
                                         "motifs": "HExxH"}})[0] == "protease/m13"
    assert choose_adapter({"candidate": {"catalytic_ecs": "1.1.1.25",
                                         "motifs": ""}})[0] == "small_molecule"
    assert choose_adapter({"candidate": {"catalytic_ecs": "3.2.1.17",
                                         "motifs": ""}})[0] == "glycan"
    assert choose_adapter({"candidate": {"catalytic_ecs": "",
                                         "motifs": ""}})[0] is None


def test_substrate_search_selftest():
    mod = get("substrate_search")
    assert mod is not None
    assert "OK" in mod.selftest()


def test_substrate_search_q68xf0(tmp_path: Path):
    mod = get("substrate_search")
    ctx = RunContext(Path("data"), tmp_path,
                     mod.config({"accession": "Q68XF0", "pocket_rank": "4",
                                 "top": 10}), results={})
    res = mod.run(ctx, "GCF_000021565.1_ASM2156v1")
    assert res.ok, res.error
    assert res.metrics["adapter"] == "protease/m16"
    assert "summary" in res.outputs
    assert "result" in res.outputs and "hypotheses" in res.outputs


def test_benchmark_selftest():
    root = Path(__file__).resolve().parents[1]
    spec = importlib.util.spec_from_file_location(
        "sub_bench", root / "scripts/sigma/146_substrate_search_benchmark.py")
    mod = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(mod)
    assert "OK" in mod.selftest()


def test_substrate_search_s1_cross_only(tmp_path: Path):
    mod = get("substrate_search")
    ctx = RunContext(Path("data"), tmp_path,
                     mod.config({"accession": "O07937", "pocket_rank": "1",
                                 "top": 5}), results={})
    res = mod.run(ctx, "GCF_026965555.1_ASM2696555v1")
    assert res.ok, res.error
    assert res.metrics["adapter"] == "protease/s1"
    assert any("fuera de candidate_decision_matrix" in w for w in res.warnings)


def test_substrate_search_m20_cterm(tmp_path: Path):
    mod = get("substrate_search")
    ctx = RunContext(Path("data"), tmp_path,
                     mod.config({"accession": "P43941", "pocket_rank": "1",
                                 "top": 5}), results={})
    res = mod.run(ctx, "GCF_009002475.1_ASM900247v1")
    assert res.ok, res.error
    assert res.metrics["adapter"] == "protease/m20"
    assert "cterm" in res.outputs
    assert "result" in res.outputs and "hypotheses" in res.outputs


def test_substrate_search_small_molecule(tmp_path: Path):
    mod = get("substrate_search")
    ctx = RunContext(Path("data"), tmp_path,
                     mod.config({"accession": "B3DUF9", "pocket_rank": "1",
                                 "top": 5}), results={})
    res = mod.run(ctx, "GCF_033547035.1_ASM3354703v1")
    assert res.ok, res.error
    assert res.metrics["adapter"] == "small_molecule"
    assert "candidates" in res.outputs
    assert "result" in res.outputs and "hypotheses" in res.outputs
