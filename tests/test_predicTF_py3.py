"""Tests del port de PredicTF a Python 3 (forward numpy + contrato TSV)."""
from __future__ import annotations

import csv
import importlib.util
import pickle
from pathlib import Path

import numpy as np
import pytest
from sklearn.preprocessing import MinMaxScaler

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "regulatory" / "18_run_predicTF_py3.py"
MODEL_DIR = ROOT / "data" / "Modelo_TF"
FEATURES = (ROOT / ".scratch" / "external" / "PredicTF" / "BacTFDB" /
            "database" / "v2" / "features.fasta")

SPEC = importlib.util.spec_from_file_location("predicTF_py3", SCRIPT)
assert SPEC is not None and SPEC.loader is not None
P = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(P)


# ---------------------------------------------------------------------------
# Forward pass
# ---------------------------------------------------------------------------
def _identity_hidden(n: int) -> list:
    return [np.eye(n), np.zeros(n)]


def test_forward_relu_and_softmax():
    """Una unidad negativa debe quedar a cero (ReLU) antes del softmax."""
    model = {
        # 1 -> 2: la segunda unidad es -1, ReLU la anula.
        "dense1": [np.array([[1.0, -1.0]]), np.array([0.0, 0.0])],
        "dense3": _identity_hidden(2),
        "dense5": _identity_hidden(2),
        "dense7": _identity_hidden(2),
        # logits = [h1, h2]
        "dense8": [np.eye(2), np.array([0.0, 0.0])],
    }
    X = np.array([[1.0]])
    p = P.forward(X, model)
    assert p.shape == (1, 2)
    assert np.isclose(p.sum(), 1.0)
    # Con ReLU: h=[1,0] -> softmax([1,0]).
    expected = np.exp([1.0, 0.0]) / np.exp([1.0, 0.0]).sum()
    assert np.allclose(p[0], expected)
    assert p[0, 0] > 0.7  # sin ReLU el sesgo sería [1,-1] y bajaría a ~0.88
    assert np.allclose(P.forward(np.zeros((3, 1)), model).sum(axis=1), 1.0)


def test_forward_shapes_and_batch():
    model = {
        "dense1": [np.ones((4, 3)), np.zeros(3)],
        "dense3": [np.ones((3, 2)), np.zeros(2)],
        "dense5": [np.ones((2, 2)), np.zeros(2)],
        "dense7": [np.ones((2, 2)), np.zeros(2)],
        "dense8": [np.ones((2, 5)), np.zeros(5)],
    }
    p = P.forward(np.ones((7, 4)), model)
    assert p.shape == (7, 5)
    assert np.all(p >= 0)
    assert np.allclose(p.sum(axis=1), 1.0)


def test_single_query_minmax_collapses_to_zero():
    """El original normaliza por lote; con 1 query todo queda en cero."""
    X = MinMaxScaler().fit_transform(np.array([[607.0, 0.0, 42.0]]))
    assert np.allclose(X, 0.0)


# ---------------------------------------------------------------------------
# FASTA / metadata / features
# ---------------------------------------------------------------------------
def test_read_fasta_truncates_and_dedupes(tmp_path: Path):
    fa = tmp_path / "x.faa"
    fa.write_text(">a|FEATURES|UniProt|LysR|X desc\nMKV\n"
                  ">a|FEATURES|UniProt|LysR|X desc\nMKV\n"
                  ">b\nAAA\n", encoding="utf-8")
    seqs = P.read_fasta(fa)
    assert list(seqs) == ["a|FEATURES|UniProt|LysR|X", "b"]
    assert seqs["a|FEATURES|UniProt|LysR|X"] == "MKV"
    assert seqs["b"] == "AAA"


def test_load_metadata_synthetic(tmp_path: Path):
    feats = [f"p{i}|FEATURES|UniProt|F{i}" for i in range(5)]
    model = {
        "dense1": [np.zeros((5, 4)), np.zeros(4)],
        "dense3": [np.zeros((4, 3)), np.zeros(3)],
        "dense5": [np.zeros((3, 2)), np.zeros(2)],
        "dense7": [np.zeros((2, 100)), np.zeros(100)],
        "dense8": [np.zeros((100, 3)), np.zeros(3)],
    }
    meta = {"input_nodes": 5, "output_nodes": 3, "features": feats,
            "Y_rev": {0: "A", 1: "B", 2: "C"}}
    with (tmp_path / "metadata_LS.pkl").open("wb") as fh:
        pickle.dump(meta, fh)
    with (tmp_path / "model_LS.pkl").open("wb") as fh:
        pickle.dump(model, fh)
    bundle = P.load_metadata(tmp_path)
    P.validate_model(bundle["metadata"], bundle["model"])
    assert bundle["metadata"]["features"] == feats
    ref = {f: "M" for f in feats}
    idx = P.feature_index(bundle["metadata"], ref)
    assert idx[feats[0]] == 0 and len(idx) == 5


@pytest.mark.skipif(not (MODEL_DIR / "model_LS.pkl").exists() or
                    not FEATURES.exists(),
                    reason="modelo/features locales no disponibles")
def test_real_metadata_features_and_order():
    bundle = P.load_metadata(MODEL_DIR)
    meta, model = bundle["metadata"], bundle["model"]
    P.validate_model(meta, model)
    features = list(meta["features"])
    assert len(features) == 11952
    assert int(meta["output_nodes"]) == 755
    assert features == sorted(features)  # orden de DictVectorizer
    ref = P.read_fasta(FEATURES)
    idx = P.feature_index(meta, ref)
    assert len(idx) == len(features)
    assert idx[features[0]] == 0
    lengths = P.load_gene_lengths(
        FEATURES.parent / "features.gene.length", ref)
    assert all(lengths.get(f) for f in features)


# ---------------------------------------------------------------------------
# Alineamientos y contrato de salida
# ---------------------------------------------------------------------------
def test_read_alignments_filters_and_best(tmp_path: Path):
    m8 = tmp_path / "x.m8"
    m8.write_text(
        "q1\ts1\t100\t100\t1\t100\t1\t100\t1e-50\t200\t100\t100\n"
        "q1\ts1\t90\t100\t1\t100\t1\t100\t1e-40\t150\t100\t100\n"
        "q1\ts2\t20\t100\t1\t100\t1\t100\t1e-50\t200\t100\t100\n"
        "q1\ts3\t100\t100\t1\t100\t1\t100\t1e-05\t200\t100\t100\n"
        "q1\ts4\t100\t50\t1\t50\t1\t50\t1e-50\t100\t100\t100\n"
        "q2\ts1\t100\t100\t1\t100\t1\t100\t1e-50\t300\t100\t100\n"
        "q1\tx\t100\t100\t1\t100\t1\t100\t1e-50\t999\t100\t100\n",
        encoding="utf-8")
    cols = {"s1": 0, "s2": 1, "s3": 2, "s4": 3}
    lens = {k: 100 for k in cols}
    hits, best, stats = P.read_alignments(m8, cols, lens)
    assert hits["q1"] == {"s1": 200.0}
    assert hits["q2"] == {"s1": 300.0}
    assert best["q1"]["bitscore"] == 200.0
    assert best["q2"]["bitscore"] == 300.0
    assert stats["rows"] == 7
    assert stats["ignored_subject"] == 1
    assert stats["bad_identity"] == 1
    assert stats["bad_evalue"] == 1
    assert stats["bad_coverage"] == 1


def test_output_columns_and_unclassified(tmp_path: Path):
    y_rev = {0: "LysR", 1: "peptidase", 2: "other"}
    hits = {"p1": {"f1": 100.0}, "p2": {"f2": 80.0}}
    best = {"p1": {"hit": "f1", "pident": 100.0, "bitscore": 100.0,
                   "evalue": 1e-50},
            "p2": {"hit": "f2", "pident": 90.0, "bitscore": 80.0,
                   "evalue": 1e-30}}
    probas = {"p1": np.array([0.90, 0.05, 0.05]),
              "p2": np.array([0.10, 0.85, 0.05])}
    rows = P.rows_for_output(["p1", "p2", "p3"], hits, best, probas, y_rev)
    out = tmp_path / "out.tsv"
    P.write_tsv(out, rows)
    with out.open(encoding="utf-8", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        assert reader.fieldnames == list(P.COLUMNS)
        got = list(reader)
    assert len(got) == 3
    assert got[0]["protein_id"] == "p1"
    assert got[0]["tf"] == "true" and got[0]["tf_class"] == "LysR"
    assert got[0]["source"] == "PredicTF"
    assert float(got[0]["score"]) == pytest.approx(0.90)
    assert got[1]["tf"] == "true" and got[1]["tf_class"] == "peptidase"
    assert got[2]["tf"] == "false" and got[2]["tf_class"] == "unclassified"
    assert got[2]["score"] == "0"
    # el no-hit no debe llamar al modelo ni tener best hit
    assert got[2]["n_features_hit"] == "0"
    assert got[2]["best_hit"] == ""


def test_feature_index_rejects_missing():
    meta = {"features": ["f1", "f2"]}
    with pytest.raises(ValueError):
        P.feature_index(meta, {"f1": "M"})
