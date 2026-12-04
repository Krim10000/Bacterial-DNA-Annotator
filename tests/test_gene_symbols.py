"""Módulo de recuperación de símbolos desde GFF local."""
from __future__ import annotations

import csv
from pathlib import Path

from modules import get
from modules.base import RunContext

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"


def test_module_registered_and_scope():
    mod = get("gene_symbols")
    assert mod is not None
    assert mod.name == "Símbolos de genes desde GFF local"
    assert mod.scope == "species"
    assert mod.modes == ("species",)
    assert mod.input_kind == "genome"
    assert (ROOT / mod.docs).exists()


def test_selftest_and_status():
    mod = get("gene_symbols")
    assert "gyrB" in mod.selftest()
    status = mod.status(DATA)
    assert status.available
    assert status.detail["genomes_with_gff"] > 0


def test_recover_symbols_spneumoniae(tmp_path: Path):
    mod = get("gene_symbols")
    ctx = RunContext(
        data_root=DATA, out_root=tmp_path,
        config=mod.config({"max_genes": 300}),
    )
    result = mod.run(ctx, "spneumoniae")
    assert result.ok, result.error
    assert result.outputs["symbols"].exists()
    with result.outputs["symbols"].open(encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    assert rows
    assert all("gene_name_before" in row for row in rows)
    assert any(row["status"] == "recovered" for row in rows)


def test_ecoli_without_gff_keeps_existing(tmp_path: Path):
    mod = get("gene_symbols")
    ctx = RunContext(
        data_root=DATA, out_root=tmp_path,
        config=mod.config({"max_genes": 20}),
    )
    result = mod.run(ctx, "ecoli_k12")
    assert result.ok, result.error
    with result.outputs["symbols"].open(encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    assert rows
    assert all(row["status"] == "kept" for row in rows)
    assert all(row["gene_name_before"] == row["gene_name_after"] for row in rows)
