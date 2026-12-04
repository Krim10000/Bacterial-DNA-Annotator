"""Módulos pequeños de estructura, oriC, rRNA y complejos."""
from __future__ import annotations

from pathlib import Path

import pytest

from modules import discover, get
from modules.base import RunContext

ROOT = Path(__file__).resolve().parents[1]


def test_small_modules_are_registered():
    ids = {m.id for m in discover()}
    assert {"pockets", "pocket_metals", "pocket_allostery", "complexes",
            "evidence", "protein_cost", "oric", "rrna"} <= ids


@pytest.mark.parametrize("mid", ["pockets", "pocket_metals", "pocket_allostery",
                                 "complexes", "evidence", "protein_cost",
                                 "oric", "rrna"])
def test_small_module_selftest(mid):
    mod = get(mid)
    assert mod is not None
    assert mod.selftest()


def test_pocket_metal_rules():
    from modules.pocket_metals.module import _classify
    assert _classify(None, [])["metal_label"] == "no_data"
    assert _classify({"n_metal_overlap": "2", "n_sources": "1"},
                     [])["metal_label"] == "metal"
    assert _classify({}, [{"n_sites": "3", "tool": "biometall"}])[
        "metal_label"] == "metal_weak"


def test_pocket_allostery_rules():
    from modules.pocket_allostery.module import _label
    assert _label("high", "high", "ok") == "allosteric"
    assert _label("high", "low", "") == "allosteric_candidate"
    assert _label("", "", "") == "no_data"


def test_protein_cost_runs_on_a_genome(tmp_path):
    mod = get("protein_cost")
    assert mod is not None
    genome = "GCF_000006685.1_ASM668v1"
    if not (ROOT / "data/annotations_ab_initio" / genome / "proteins.faa").exists():
        pytest.skip("sin proteoma de prueba")
    ctx = RunContext(data_root=ROOT / "data", out_root=tmp_path,
                     config={**mod.defaults(), "detail": False})
    res = mod.run(ctx, genome)
    assert res.ok, res.error
    assert res.metrics["proteins"] > 100
    assert res.outputs["summary"].exists()


def test_pocket_metals_runs_on_project_table(tmp_path):
    mod = get("pocket_metals")
    assert mod is not None
    if not (ROOT / "data/sigma/structures/pocket_metal_curated.tsv").exists():
        pytest.skip("sin tabla de metales curados")
    ctx = RunContext(data_root=ROOT / "data", out_root=tmp_path,
                     config={**mod.defaults(), "mode": "catalog"})
    res = mod.run(ctx, None)
    assert res.ok, res.error
    assert res.metrics["rows"] > 0
    assert res.outputs["labels"].exists()


def test_evidence_runs_on_project_table(tmp_path):
    mod = get("evidence")
    assert mod is not None
    if not (ROOT / "data/metabolism/evidence/gap_evidence.tsv").exists():
        pytest.skip("sin tabla de evidencia")
    ctx = RunContext(data_root=ROOT / "data", out_root=tmp_path,
                     config=mod.defaults())
    res = mod.run(ctx, None)
    assert res.ok, res.error
    assert res.metrics["rows"] > 0
