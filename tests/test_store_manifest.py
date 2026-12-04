"""Contrato de almacenamiento: carpetas de salida y manifiestos de ejecución.

Ver ``modules/store.py`` y ``docs/DATA_LAYOUT.md``.
"""
from __future__ import annotations

import json
from pathlib import Path

import pytest

from modules import store
from modules.base import Module, ModuleResult, RunContext


def test_module_dir_validates_ids(tmp_path: Path):
    assert store.module_dir(tmp_path, "genome_ir", "ecoli_k12") == \
        tmp_path / "genome_ir" / "ecoli_k12"
    for bad in ("", ".", "..", "a/b", "a\\b"):
        with pytest.raises(ValueError):
            store.module_dir(tmp_path, bad)


def test_output_dir_uses_common_parent_inside_out_root(tmp_path: Path):
    outputs = {"nodes": tmp_path / "genome_ir" / "g" / "ir_nodes.tsv",
               "edges": tmp_path / "genome_ir" / "g" / "ir_edges.tsv"}
    assert store.output_dir(tmp_path, "genome_ir", outputs, "g") == \
        tmp_path / "genome_ir" / "g"
    # Una salida fuera de out_root no se usa como carpeta del manifiesto.
    outside = {"/otro/sitio/x.tsv": Path("/otro/sitio/x.tsv")}
    assert store.output_dir(tmp_path, "genome_ir", outside, "g") == \
        tmp_path / "genome_ir" / "g"


def test_write_manifest_roundtrip_and_ledger(tmp_path: Path):
    out = tmp_path / "out"
    path = store.write_manifest(
        out_root=out, module_id="demo", version="1.2", ok=True, elapsed=1.5,
        config={"include": True}, inputs={"kind": "genome", "value": "g"},
        outputs={"table": out / "demo" / "g" / "table.tsv"},
        metrics={"n": 3}, warnings=["ojo"], genome="g",
        contract={"produces": ["demo_table"]}, credits=[{"source": "SRC:x"}])
    assert path is not None and path.name == store.MANIFEST_NAME
    data = store.load_manifest(path)
    assert data is not None
    assert data["module"] == "demo" and data["ok"] is True
    assert data["outputs"] == {"table": "demo/g/table.tsv"}
    assert data["schema"] == store.MANIFEST_SCHEMA
    ledger = (out / store.LEDGER_NAME).read_text(encoding="utf-8").splitlines()
    assert len(ledger) == 1
    assert json.loads(ledger[0])["module"] == "demo"


def test_write_manifest_never_raises(tmp_path: Path):
    # module_id inválido: devuelve None en vez de lanzar.
    assert store.write_manifest(out_root=tmp_path, module_id="../x",
                                ok=True) is None


def test_module_run_writes_manifest(tmp_path: Path):
    def run_fn(ctx: RunContext, genome):
        target = Path(ctx.out_root) / "demo" / str(genome) / "table.tsv"
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_text("x\n", encoding="utf-8")
        return ModuleResult("demo", True, outputs={"table": target},
                            metrics={"n": 1})

    module = Module(id="demo", name="Demo", summary="demo", run_fn=run_fn)
    ctx = RunContext(data_root=tmp_path / "data", out_root=tmp_path / "out",
                     config={})
    res = module.run(ctx, "g1")
    assert res.ok
    manifest = store.load_manifest(
        tmp_path / "out" / "demo" / "g1" / store.MANIFEST_NAME)
    assert manifest is not None
    assert manifest["genome"] == "g1"
    assert manifest["contract"]["id"] == "demo"
    assert manifest["outputs"] == {"table": "demo/g1/table.tsv"}


def test_module_run_skips_manifest_on_early_error(tmp_path: Path):
    """Un fallo sin salidas no crea ``out/`` ni manifiesto (error al llamador)."""
    def run_fn(ctx, genome):
        raise RuntimeError("boom")

    module = Module(id="demo2", name="Demo2", summary="demo", run_fn=run_fn)
    ctx = RunContext(data_root=tmp_path / "data", out_root=tmp_path / "out",
                     config={})
    res = module.run(ctx, None)
    assert not res.ok
    assert not (tmp_path / "out" / "demo2").exists()


def test_module_run_writes_manifest_on_error_with_outputs(tmp_path: Path):
    """Si alcanzó a escribir salidas, el manifiesto deja el error trazable."""
    def run_fn(ctx, genome):
        target = Path(ctx.out_root) / "demo3" / "partial.tsv"
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_text("x\n", encoding="utf-8")
        return ModuleResult("demo3", False,
                            outputs={"partial": target}, error="boom")

    module = Module(id="demo3", name="Demo3", summary="demo", run_fn=run_fn)
    ctx = RunContext(data_root=tmp_path / "data", out_root=tmp_path / "out",
                     config={})
    res = module.run(ctx, None)
    assert not res.ok
    manifest = store.load_manifest(
        tmp_path / "out" / "demo3" / store.MANIFEST_NAME)
    assert manifest is not None and manifest["ok"] is False
    assert "boom" in manifest["error"]


def test_deliverable_must_belong_to_produces():
    with pytest.raises(ValueError):
        Module(id="x", name="x", summary="x", produces=("a",),
               deliverable="b")
    ok = Module(id="x", name="x", summary="x", produces=("a",), deliverable="a")
    assert ok.contract()["deliverable"] == "a"
