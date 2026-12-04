"""Tabla canónica id→organismo del catálogo y su consumo por la GUI.

Cubre el generador ``tools/catalog/build_id_table.py`` (catalog 400 + 42
referencia + desconocidos) y el lector de ``webapp/catalog.py``, incluida la
derivación al vuelo si la tabla no existe.
"""
from __future__ import annotations

import importlib.util
import json
from pathlib import Path

import pytest

import catalog

ROOT = Path(__file__).resolve().parents[1]
TOOL = ROOT / "tools" / "catalog" / "build_id_table.py"


def _load_tool():
    spec = importlib.util.spec_from_file_location("build_id_table", TOOL)
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(module)
    return module


@pytest.fixture(scope="module")
def tool():
    return _load_tool()


@pytest.fixture
def data_root(tmp_path: Path) -> Path:
    data = tmp_path / "data"
    for genome in ("legacy", "GCF_1", "sin_meta"):
        folder = data / "regulation" / genome
        folder.mkdir(parents=True)
        (folder / "genes.tsv").write_text("genome\tgene_id\n"
                                          f"{genome}\t{genome}_1\n",
                                          encoding="utf-8")
    (data / "reference_genomes.json").write_text(json.dumps([
        {"id": "legacy", "species": "Escherichia coli", "strain": "K-12"},
    ]), encoding="utf-8")
    curation = data / "curation"
    curation.mkdir()
    (curation / "organism_curation.tsv").write_text(
        "genome\torganism\tstrain\tphylum\tgenome_size_mb\tgc\n"
        "GCF_1\tEscherichia coli\tK-12\tPseudomonadota\t4.6\t50.8\n",
        encoding="utf-8")
    return data


def test_build_rows_classifies_catalog_reference_and_unknown(tool, data_root):
    rows = tool.build_rows(data_root)
    by_genome = {row["genome"]: row for row in rows}
    assert set(by_genome) == {"legacy", "GCF_1", "sin_meta"}
    assert by_genome["legacy"]["kind"] == "reference"
    assert by_genome["legacy"]["organism"] == "Escherichia coli"
    assert by_genome["GCF_1"]["kind"] == "catalog"
    assert by_genome["GCF_1"]["accession"] == "GCF_1"
    assert by_genome["GCF_1"]["phylum"] == "Pseudomonadota"
    assert by_genome["sin_meta"]["kind"] == "unknown"
    assert by_genome["sin_meta"]["organism"] == ""


def test_coverage_and_tsv_contract(tool, data_root):
    rows = tool.build_rows(data_root)
    cov = tool.coverage(rows)
    assert cov == {"n_genomes": 3, "n_catalog": 1, "n_reference": 1,
                   "n_unknown": 1, "with_organism": 2, "with_phylum": 1}
    tsv = tool.render_tsv(rows)
    header = tsv.splitlines()[0].split("\t")
    assert header == list(tool.FIELDS)
    assert "genome\tkind\taccession\torganism" in tsv


def test_write_and_check_detect_changes(tool, data_root):
    path = tool.write_table(data_root)
    assert path.is_file()
    assert tool.check_table(data_root) == []
    path.write_text(path.read_text(encoding="utf-8") + "fantasma\tunknown\n",
                    encoding="utf-8")
    problems = tool.check_table(data_root)
    assert problems and "desactualizada" in problems[0]


def test_catalog_reads_metadata_and_searches_organism(data_root):
    catalog.clear_cache()
    meta = catalog.genome_metadata(data_root)
    assert meta["GCF_1"]["organism"] == "Escherichia coli"
    assert meta["GCF_1"]["phylum"] == "Pseudomonadota"
    metrics = catalog.genome_metrics(data_root, "GCF_1")
    assert metrics["kind"] == "catalog"
    assert metrics["organism"] == "Escherichia coli"
    assert metrics["phylum"] == "Pseudomonadota"
    assert metrics["size_mb"] == pytest.approx(4.6)
    assert metrics["gc"] == pytest.approx(50.8)
    matches = catalog.catalog_table(data_root, search="escherichia")
    assert {row["genome"] for row in matches} == {"legacy", "GCF_1"}
    catalog.clear_cache()


def test_catalog_falls_back_to_sources_without_table(tool, data_root):
    catalog.clear_cache()
    assert not (data_root / catalog.ID_TABLE_REL).exists()
    meta = catalog.genome_metadata(data_root)
    assert meta["GCF_1"]["organism"] == "Escherichia coli"
    assert meta["legacy"]["organism"] == "Escherichia coli"
    assert catalog.genome_metrics(data_root, "legacy")["kind"] == "reference"
    catalog.clear_cache()


@pytest.mark.skipif(not (ROOT / "data" / "regulation").is_dir(),
                    reason="sin datos del catálogo en este checkout")
def test_real_catalog_id_table_is_current(tool):
    data_root = ROOT / "data"
    assert tool.check_table(data_root) == [], (
        "regenera con python3 tools/catalog/build_id_table.py --write")
    rows = tool.build_rows(data_root)
    cov = tool.coverage(rows)
    assert cov["n_genomes"] == 442
    assert cov["n_catalog"] == 400
    assert cov["n_reference"] == 42
    assert cov["with_organism"] == cov["n_genomes"]
    assert cov["with_phylum"] == 400
