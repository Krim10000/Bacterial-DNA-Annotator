"""Tests de ``scripts/sigma/93_scan_tf_sites.py``.

Cubren el scorer (contra una implementación simple), la geometría de las
ventanas, la estadística contra el null, el mapeo de verdad curada, las
métricas y el formato de ``tf_sites.tsv``. Los tests de datos reales se
saltan si el checkout no tiene los TSV/FASTA.
"""
from __future__ import annotations

import csv
import importlib.util
import json
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "sigma" / "93_scan_tf_sites.py"
DATA = ROOT / "data"


def _load_module():
    name = "sigma_tf_scan"
    if name in sys.modules:
        return sys.modules[name]
    spec = importlib.util.spec_from_file_location(name, SCRIPT)
    assert spec and spec.loader
    module = importlib.util.module_from_spec(spec)
    # dataclasses necesita el módulo registrado antes de exec_module.
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


scan = _load_module()


# ---------------------------------------------------------------------------
# Scorer
# ---------------------------------------------------------------------------


def test_score_windows_matches_naive_python():
    rng = np.random.default_rng(7)
    seqs = ["".join(rng.choice(list("ACGT"), size=80)) for _ in range(5)]
    matrix = rng.normal(size=(17, 5)).astype(np.float32)
    matrix[:, 4] = 0.0
    codes = scan.encode_windows(seqs)
    fast = scan.score_windows(codes, matrix)
    assert fast.shape == (len(seqs), 80 - 17 + 1)
    for i, seq in enumerate(seqs):
        for pos in range(0, 80 - 17 + 1, 7):
            naive = sum(
                float(matrix[k, scan._TABLE[ord(ch)]])
                for k, ch in enumerate(seq[pos:pos + 17])
            )
            assert fast[i, pos] == pytest.approx(naive, abs=1e-3)


def test_naive_best_score_and_offset():
    rng = np.random.default_rng(8)
    matrix = rng.normal(size=(11, 5)).astype(np.float32)
    matrix[:, 4] = 0.0
    seq = "".join(rng.choice(list("ACGT"), size=90))
    up = 25
    score, offset = scan.naive_best_score(seq, matrix, up)
    assert -up <= offset <= len(seq) - 11 - up
    # El score debe ser el máximo de las posiciones.
    assert score >= scan.naive_best_score(seq[:60], matrix, up)[0]


def test_n_bases_contribute_zero():
    matrix = np.zeros((4, 5), dtype=np.float32)
    matrix[:, 0] = 5.0  # premia A
    matrix[:, 4] = 0.0  # N neutro
    codes = scan.encode_windows(["AAAA", "NNNN"])
    scores = scan.score_windows(codes, matrix)
    assert scores[0, 0] == pytest.approx(20.0)
    assert scores[1, 0] == pytest.approx(0.0)


# ---------------------------------------------------------------------------
# Ventanas y orientación
# ---------------------------------------------------------------------------


def test_build_regions_plus_minus_geometry():
    rng = np.random.default_rng(9)
    genome = "".join(rng.choice(list("ACGT"), size=500))
    ops = [
        {"operon_id": "plus", "label": "p", "contig": "chr", "strand": "1",
         "start": "100", "end": "180"},
        {"operon_id": "minus", "label": "m", "contig": "chr", "strand": "-1",
         "start": "200", "end": "280"},
    ]
    regions = scan.build_regions(ops, {"chr": genome}, up=30, down=10)
    plus, minus = regions
    assert plus.tss == 100 and minus.tss == 280
    assert plus.seq == genome[99 - 30:99 + 10]
    # tss0 = 279; ventana genómica ascendente [279-9, 279+30] = [270, 310].
    assert minus.seq == scan.revcomp(genome[270:310])
    assert len(plus.seq) == len(minus.seq) == 40
    assert not plus.wrapped and not minus.wrapped


def test_build_regions_wraps_circular_genome():
    rng = np.random.default_rng(10)
    genome = "".join(rng.choice(list("ACGT"), size=200))
    ops = [{"operon_id": "p", "label": "p", "contig": "chr", "strand": "1",
            "start": "5", "end": "50"}]
    region = scan.build_regions(ops, {"chr": genome}, up=10, down=10)[0]
    assert region.wrapped
    expected = "".join(genome[(4 - 10 + i) % len(genome)] for i in range(20))
    assert region.seq == expected


def test_tss_rule():
    assert scan.tss_of({"strand": "1", "start": "10", "end": "99"}) == 10
    assert scan.tss_of({"strand": "-1", "start": "10", "end": "99"}) == 99


# ---------------------------------------------------------------------------
# Null, signo y verdad curada
# ---------------------------------------------------------------------------


def test_null_stats_percentile_pvalue_z():
    z, p, pct = scan.null_stats(
        np.array([5.0, 0.0, -2.0]),
        np.array([0.0, 1.0, 2.0, 3.0, 4.0]),
    )
    assert pct.tolist() == [1.0, 0.0, 0.0]
    assert p.tolist() == pytest.approx([1 / 6, 1.0, 1.0])
    assert z[0] > 0 and z[2] < 0


def test_null_stats_ties():
    z, p, pct = scan.null_stats(np.array([2.0]), np.array([1.0, 2.0, 2.0, 3.0]))
    assert pct[0] == pytest.approx(0.25)
    assert p[0] == pytest.approx(4 / 5)


def test_aggregate_sign():
    assert scan.aggregate_sign({"-"}) == "-"
    assert scan.aggregate_sign({"+", "-"}) == "dual"
    assert scan.aggregate_sign({"-+"}) == "dual"
    assert scan.aggregate_sign({""}) == "unknown"
    assert scan.aggregate_sign(set()) == "unknown"


def test_build_truth_coverage_and_signs():
    network = [
        {"2)regulatorName": "A", "5)regulatedGeneName": "g1", "6)function": "+"},
        {"2)regulatorName": "A", "5)regulatedGeneName": "g2", "6)function": "-"},
        {"2)regulatorName": "A", "5)regulatedGeneName": "missing", "6)function": "+"},
        {"2)regulatorName": "B", "5)regulatedGeneName": "g2", "6)function": "+"},
    ]
    gene_map = {"g1": {"op1", "op2"}, "g2": {"op2"}}
    bundle = scan.build_truth(network, {"A"}, gene_map)
    cov = bundle["coverage"]
    assert cov["n_edges_total"] == 4
    assert cov["n_edges_tf_with_pwm"] == 3
    assert cov["n_edges_target_mapped_to_operon"] == 3
    assert cov["n_edges_covered"] == 2
    assert cov["n_pairs_covered"] == 2
    assert bundle["tf_truth"]["A"] == {"op1", "op2"}
    assert bundle["pair_signs"][("A", "op2")] == "dual"  # g1(+)+g2(-)


# ---------------------------------------------------------------------------
# Métricas
# ---------------------------------------------------------------------------


def _synthetic_scores():
    tf_names = ["A", "B", "C"]
    operon_ids = ["o1", "o2", "o3"]
    scores = np.array([
        [10.0, 5.0, 0.0],   # A rankea o1 > o2 > o3
        [0.0, 10.0, 5.0],   # B rankea o2 > o3 > o1
        [1.0, 1.0, 9.0],    # C rankea o3
    ], dtype=np.float32)
    pct = np.array([
        [0.99, 0.90, 0.50],
        [0.50, 0.99, 0.90],
        [0.10, 0.10, 0.99],
    ])
    truth = {"A": {"o1", "o2"}, "B": {"o3"}}
    return tf_names, operon_ids, scores, pct, truth


def test_topk_per_tf_metrics():
    tf_names, operon_ids, scores, _pct, truth = _synthetic_scores()
    out = scan.evaluate_topk_per_tf(tf_names, operon_ids, scores, truth, [1, 3])
    assert out["1"]["n_predictions"] == 2
    assert out["1"]["tp"] == 1  # A->o1 acierta; B->o2 no (B solo tiene o3)
    assert out["1"]["precision"] == pytest.approx(0.5)
    assert out["1"]["recall"] == pytest.approx(1 / 3)
    assert out["1"]["baseline_precision_random"] == pytest.approx(0.5)
    assert out["3"]["tp"] == 3  # A top3: o1,o2,o3 (2 TP); B: o2,o3,o1 (1 TP)
    assert out["3"]["precision"] == pytest.approx(3 / 6)


def test_threshold_metrics():
    tf_names, operon_ids, _scores, pct, truth = _synthetic_scores()
    out = scan.evaluate_threshold(tf_names, operon_ids, pct, truth, 0.95)
    assert out["n_predictions"] == 2  # A(o1), B(o2)
    assert out["tp"] == 1
    assert out["precision"] == pytest.approx(0.5)
    assert out["recall"] == pytest.approx(1 / 3)
    assert out["per_tf"]["A"]["tp"] == 1
    assert out["per_tf"]["B"]["tp"] == 0


def test_topk_per_operon_metrics():
    tf_names, operon_ids, scores, _pct, truth = _synthetic_scores()
    out = scan.evaluate_topk_per_operon(tf_names, operon_ids, scores, truth, [1])
    # o1 -> A (TP), o2 -> B (no), o3 -> C (no; la verdad es B)
    assert out["1"]["n_eval_operons"] == 3
    assert out["1"]["tp"] == 1
    assert out["1"]["precision"] == pytest.approx(1 / 3)
    assert out["1"]["baseline_precision_random"] == pytest.approx(1 / 3)
    assert out["1"]["per_tf"]["A"] == {
        "n_predictions": 1, "n_truth": 2, "tp": 1,
        "precision": 1.0, "recall": 0.5, "f1": pytest.approx(2 / 3),
    }


def test_build_metrics_serializable():
    tf_names, operon_ids, scores, pct, truth = _synthetic_scores()
    bundle = {
        "tf_truth": truth,
        "pair_signs": {("A", "o1"): "+", ("A", "o2"): "-",
                       ("B", "o3"): "+"},
    }
    metrics = scan.build_metrics(tf_names, operon_ids, scores, pct, bundle,
                                 0.95, [1, 3])
    assert metrics["sign"]["threshold_true_positive_counts"]["+"] == 1
    assert "threshold_sensitivity" in metrics
    json.dumps(metrics, default=scan._json_default)


# ---------------------------------------------------------------------------
# Salida TSV
# ---------------------------------------------------------------------------


def test_write_sites_header_and_consistency(tmp_path):
    rng = np.random.default_rng(11)
    matrix = rng.normal(size=(5, 5)).astype(np.float32)
    matrix[:, 4] = 0.0
    pwm = scan.PWM("A", 5, matrix, "ACGTA", 5.0, 10)
    regions = [
        scan.Region("op1", "l1", "chr", 1, 50, "".join(rng.choice(list("ACGT"), 15)), False),
        scan.Region("op2", "l2", "chr", -1, 80, "".join(rng.choice(list("ACGT"), 15)), False),
    ]
    results = [{
        "score": np.array([5.0, 1.0], dtype=np.float32),
        "offset": np.array([0, -3]),
        "z": np.array([2.0, 0.0], dtype=np.float32),
        "pvalue": np.array([0.01, 0.5], dtype=np.float32),
        "percentile": np.array([0.99, 0.50]),
    }]
    path = tmp_path / "tf_sites.tsv"
    scan.write_sites(path, "g", [pwm], results, regions, threshold=0.95, up=10)
    rows = list(csv.DictReader(path.open(), delimiter="\t"))
    assert list(rows[0].keys()) == scan.SITE_COLS
    assert [r["operon_id"] for r in rows] == ["op1", "op2"]
    assert [int(r["rank"]) for r in rows] == [1, 2]
    assert rows[0]["threshold_pass"] == "1"
    assert rows[1]["threshold_pass"] == "0"
    for row, region in zip(rows, regions):
        assert len(row["site_seq"]) == 5
        start = int(row["site_offset"]) + 10
        assert row["site_seq"] == region.seq[start:start + 5]


def test_parse_top_k():
    assert scan._parse_top_k("3,1,3") == [1, 3]
    with pytest.raises(Exception):
        scan._parse_top_k("0,2")


def test_selftest():
    assert scan.selftest() == "TF scan OK"


# ---------------------------------------------------------------------------
# Integración con datos reales (se salta si faltan)
# ---------------------------------------------------------------------------

needs_data = pytest.mark.skipif(
    not (DATA / "allostery" / "work" / "ecoli_k12.fna").exists()
    or not (DATA / "regulondb" / "gt" / "tf_pwms.tsv").exists()
    or not (DATA / "regulation" / "ecoli_k12" / "operons.tsv").exists(),
    reason="faltan datos de K-12",
)


@needs_data
def test_real_small_scan_and_naive_agreement():
    genome = scan.load_genome(DATA / "allostery" / "work" / "ecoli_k12.fna")
    operons = scan.read_tsv(DATA / "regulation" / "ecoli_k12" / "operons.tsv")[:20]
    pwms = scan.load_pwms(DATA / "regulondb" / "gt" / "tf_pwms.tsv")[:2]
    regions = scan.build_regions(operons, genome, up=250, down=20)
    assert len(regions) == 20
    codes = scan.encode_windows([r.seq for r in regions])
    null_codes = scan.sample_null_codes(
        next(iter(genome.values())), 30, 270, np.random.default_rng(0))
    for pwm in pwms:
        res = scan.scan_tf(pwm, codes, null_codes, up=250)
        assert res["score"].shape == (20,)
        assert np.all(res["offset"] >= -250)
        assert np.all(res["offset"] <= 20 - pwm.width)
        # El máximo vectorizado coincide con la referencia en algunas ventanas.
        for j in (0, 5, 19):
            naive, offset = scan.naive_best_score(regions[j].seq, pwm.matrix, 250)
            assert res["score"][j] == pytest.approx(naive, abs=2e-3)
            assert int(res["offset"][j]) == offset
