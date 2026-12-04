"""Contexto único de la GUI: Mi genoma / catálogo, origen y URLs."""
from __future__ import annotations

from pathlib import Path

import pytest

import context


@pytest.fixture(autouse=True)
def _reset(monkeypatch):
    monkeypatch.setattr(context, "_state", lambda: None)
    context._FALLBACK = None
    yield
    context._FALLBACK = None


def test_set_open_close_and_origin(tmp_path: Path):
    ctx = context.set_context("mi_cepa", origin="subida",
                              data_root=tmp_path, label="mi_cepa.fna",
                              run_id="run-1")
    assert ctx.is_open and ctx.is_uploaded
    assert context.context_genome() == "mi_cepa"
    assert context.context_data_root() == tmp_path
    assert context.origin_label() == "FASTA subido"
    assert context.is_uploaded() is True
    closed = context.close_context()
    assert closed.kind == context.KIND_CATALOG
    assert context.context_genome() == ""
    assert context.origin_label() == "sin contexto"


def test_catalog_and_demo_origins(tmp_path: Path):
    context.open_catalog_genome("ecoli_k12", tmp_path)
    assert context.get_context().origin == "catalogo"
    assert context.origin_label() == "Catálogo"
    context.open_demo(tmp_path)
    assert context.get_context().origin == "demo"
    assert context.origin_label() == "Demo"


def test_context_from_query_roundtrip():
    parsed = context.context_from_query("mi_genoma:abc")
    assert parsed is not None
    assert parsed.genome == "abc"
    assert context.context_from_query("catalogo") is None
    assert context.context_from_query("") is None
    assert context.context_from_query("no-existe") is None
    context.set_context("abc", origin="catalogo")
    assert context.go_query() == {"contexto": "mi_genoma:abc"}


def test_catalog_genomes_reads_regulation(tmp_path: Path):
    reg = tmp_path / "regulation" / "g1"
    reg.mkdir(parents=True)
    (reg / "genes.tsv").write_text("gene_id\nx\n", encoding="utf-8")
    empty = tmp_path / "regulation" / "g2"
    empty.mkdir(parents=True)
    assert context.catalog_genomes(tmp_path) == ["g1"]


def test_ensure_context_opens_demo_when_available(tmp_path: Path):
    # La demo del paquete existe en este repositorio.
    ctx = context.ensure_context(tmp_path)
    assert ctx.is_open
    assert ctx.genome in {"demo", "ecoli_k12", "g1"} or ctx.origin == "demo"
