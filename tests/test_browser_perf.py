"""Rendimiento/corrección de los loaders del navegador (Fase 4)."""
from __future__ import annotations

from pathlib import Path

import pandas as pd

import browser
import data_cache


def _write(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")


def test_go_mf_cc_aggregates_without_iterrows(tmp_path):
    data = tmp_path / "data"
    _write(data / "labels" / "go_mf_cc" / "g" / "gene_go.tsv",
           "gene_id\taspect\tgo_name\tsource\n"
           "a\tF\tkinase activity\tGOA\n"
           "a\tF\tATP binding\tGOA\n"
           "a\tC\tmembrane\tUniProt\n"
           "b\tF\tkinase activity\tGOA\n")
    frame = browser.load_go_mf_cc(data, "g")
    by_gene = frame.set_index("gene_id")
    assert by_gene.loc["a", "n_mf"] == 2
    assert by_gene.loc["a", "n_cc"] == 1
    assert "kinase activity" in by_gene.loc["a", "mf"]
    assert by_gene.loc["b", "n_cc"] == 0
    # Segunda llamada: memo, no reprocesa.
    data_cache.clear()
    browser.load_go_mf_cc(data, "g")
    hits_before = data_cache.stats()["hits"]
    browser.load_go_mf_cc(data, "g")
    assert data_cache.stats()["hits"] > hits_before


def test_go_bp_aggregates(tmp_path):
    data = tmp_path / "data"
    _write(data / "labels" / "go_bp" / "g" / "gene_bp.tsv",
           "gene_id\tbp_go_name\tsource\n"
           "a\tDNA repair\tGOA\n"
           "a\treplication\tGOA\n")
    frame = browser.load_go_bp(data, "g")
    assert frame.loc[0, "n_bp"] == 2
    assert "DNA repair" in frame.loc[0, "bp"]


def test_sigma_indexes_accept_dataframes():
    operons = pd.DataFrame([
        {"operon_id": "op1", "start": "10", "end": "20"},
        {"operon_id": "op2", "start": "30", "end": "40"},
    ])
    genes = pd.DataFrame([
        {"gene_id": "g1", "locus_tag": "L1", "gene_name": "abc", "start": "1"},
    ])
    idx = browser._sigma_index(operons)
    assert set(idx) == {"op1", "op2"} and idx["op1"]["start"] == "10"
    gene_idx = browser._sigma_gene_index(genes)
    assert set(gene_idx) == {"g1", "L1", "abc"}
    assert browser._sigma_index(pd.DataFrame()) == {}


def test_load_tables_is_cached_for_reruns(tmp_path):
    data = tmp_path / "data"
    _write(data / "regulation" / "g" / "genes.tsv",
           "genome\tcontig\tstart\tend\tstrand\tgene_id\n"
           "g\tc1\t1\t100\t+\tg1\n")
    data_cache.clear()
    browser.load_tables(data, "g")
    hits_before = data_cache.stats()["hits"]
    browser.load_tables(data, "g")
    assert data_cache.stats()["hits"] > hits_before
