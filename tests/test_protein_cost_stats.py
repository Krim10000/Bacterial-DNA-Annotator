"""Pruebas del perfil de coste de aminoácidos por proteína y especie.

Sintéticas: construyen FASTA en ``tmp_path`` y comprueban la tabla de costes,
el parseo, las clases de longitud, los flags y el cuadro longitud x coste.
"""
from __future__ import annotations

import gzip
import importlib.util
import json
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location(
    "protein_cost", ROOT / "scripts" / "genome" / "123_protein_cost_stats.py")
MOD = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
sys.modules[SPEC.name] = MOD
SPEC.loader.exec_module(MOD)


def _fasta(tmp: Path, records: dict[str, str], gz: bool = False) -> Path:
    path = tmp / ("p.faa.gz" if gz else "p.faa")
    text = "".join(f">{pid}\n{seq}\n" for pid, seq in records.items())
    if gz:
        with gzip.open(path, "wt", encoding="utf-8") as fh:
            fh.write(text)
    else:
        path.write_text(text, encoding="utf-8")
    return path


def test_tabla_de_costes_completa():
    assert len(MOD.COST_AG) == 20
    assert set(MOD.COST_AG) == set(MOD.N_ATOMS) == set(MOD.C_ATOMS)
    assert MOD.COST_AG["W"] == 74.3
    assert MOD.COST_AG["A"] == 11.7
    # Los caros y baratos salen de la propia tabla, no de una lista aparte.
    assert set(MOD.EXPENSIVE) == {a for a, c in MOD.COST_AG.items() if c >= 34.3}
    assert set(MOD.CHEAP) == {"A", "G", "S", "D", "N", "E"}
    assert max(MOD.COST_AG.values()) / min(MOD.COST_AG.values()) == pytest.approx(6.35, abs=0.01)


def test_metricas_de_una_secuencia_simple():
    m = MOD.protein_metrics("p1", "AAAA")
    assert m["length"] == 4
    assert m["cost_sum"] == pytest.approx(46.8)
    assert m["cost_mean"] == pytest.approx(11.7)
    assert m["n_per_res"] == pytest.approx(1.0)
    assert m["c_per_res"] == pytest.approx(3.0)
    assert m["expensive_frac"] == 0.0


def test_ambiguos_no_cuentan():
    m = MOD.protein_metrics("p2", "AAXX*B")
    assert m["length"] == 2
    assert m["n_ambig"] == 4
    assert m["cost_mean"] == pytest.approx(11.7)


def test_clases_de_longitud():
    assert MOD.len_class(1) == "1-50"
    assert MOD.len_class(50) == "1-50"
    assert MOD.len_class(51) == "51-100"
    assert MOD.len_class(500) == "301-500"
    assert MOD.len_class(501) == "501+"
    assert MOD.len_class(10_000) == "501+"


def test_parse_fasta_multilinea_y_gzip(tmp_path: Path):
    plain = _fasta(tmp_path, {"a": "MKV", "b": "GGG"})
    assert list(MOD.parse_fasta(plain)) == [("a", "MKV"), ("b", "GGG")]
    gz = _fasta(tmp_path, {"a": "MKV"}, gz=True)
    assert list(MOD.parse_fasta(gz)) == [("a", "MKV")]


def test_characterize_flags_y_terciles(tmp_path: Path):
    # 4 proteínas de 100 residuos: barata, media, media-alta y caríssima.
    recs = {
        "cheap": "A" * 100,
        "mid": "L" * 100,          # 27.3 ~P
        "rich": "F" * 100,         # 52.0 ~P
        "tiny_rich": "W" * 20,     # 74.3 ~P y sólo 20 aa
    }
    faa = _fasta(tmp_path, recs)
    rows, stats = MOD.characterize("g1", faa, {"cheap": True})
    by = {r["protein_id"]: r for r in rows}
    assert stats["n_proteins"] == 4
    assert stats["n_known"] == 1 and stats["n_unknown"] == 3
    assert by["cheap"]["cost_mean"] == pytest.approx(11.7)
    assert by["rich"]["cost_mean"] == pytest.approx(52.0)
    # 100 aa de Phe: caro y pequeño a la vez -> sí es flag
    assert by["rich"]["flag_small_expensive"] == 1
    # cheap es el mínimo: z negativo; rich el máximo: z positivo.
    assert by["cheap"]["cost_z"] < 0 < by["rich"]["cost_z"]
    assert by["rich"]["cost_class"] == "alto"
    assert by["cheap"]["cost_class"] == "bajo"
    # 20 aa < MIN_LEN_STATS => clase 'na' y sin flags
    assert by["tiny_rich"]["cost_class"] == "na"
    assert by["tiny_rich"]["flag_small_expensive"] == 0
    assert stats["tercile_low"] < stats["tercile_high"]
    assert stats["median_len"] == pytest.approx(100.0)


def test_flag_pequena_cara_y_grande_barata(tmp_path: Path):
    recs = {
        # 100 residuos, mitad Trp mitad Ala: coste alto para su tamaño
        "small_expensive": "W" * 50 + "A" * 50,
        # 400 residuos casi todos Ala: coste bajo y grande
        "large_cheap": "A" * 400,
        "typical": "L" * 300,
        "typical2": "E" * 300,
    }
    faa = _fasta(tmp_path, recs)
    rows, _ = MOD.characterize("g2", faa, {})
    by = {r["protein_id"]: r for r in rows}
    assert by["small_expensive"]["length"] == 100
    assert by["small_expensive"]["cost_z"] > 0
    assert by["small_expensive"]["cost_index"] > 1
    assert by["large_cheap"]["length"] == 400
    assert by["large_cheap"]["cost_class"] == "bajo"


def test_desconocidas_frente_a_conocidas(tmp_path: Path):
    recs = {"k1": "L" * 300, "k2": "L" * 300, "u1": "W" * 60, "u2": "A" * 60}
    faa = _fasta(tmp_path, recs)
    rows, _ = MOD.characterize("g3", faa, {"k1": True, "k2": True})
    cmp = MOD.unknown_vs_known("g3", rows)
    assert cmp["n_unknown"] == 2 and cmp["n_known"] == 2
    assert cmp["median_len_unknown"] < cmp["median_len_known"]
    assert cmp["median_cost_unknown"] > cmp["median_cost_known"]
    assert cmp["delta_len"] < 0


def test_cuadro_suma_todo(tmp_path: Path):
    recs = {"a": "A" * 100, "b": "W" * 100, "c": "L" * 20, "d": "F" * 400}
    faa = _fasta(tmp_path, recs)
    rows, _ = MOD.characterize("g4", faa, {})
    grid = MOD.grid_rows("g4", rows)
    assert sum(g["n"] for g in grid) == len(rows)
    assert {g["len_bin"] for g in grid} == {b[2] for b in MOD.LEN_BINS}
    # 'c' (20 aa < MIN_LEN_STATS) cae en la columna 'na'
    assert [g for g in grid if g["len_bin"] == "1-50" and g["cost_class"] == "na"][0]["n"] == 1


def test_spearman_monotono():
    assert MOD._spearman([1, 2, 3, 4], [10, 20, 30, 40]) == pytest.approx(1.0)
    assert MOD._spearman([1, 2, 3, 4], [40, 30, 20, 10]) == pytest.approx(-1.0)
    assert MOD._spearman([1, 2], [1, 2]) == 0.0  # muestra insuficiente


def test_etiquetas_de_ecoli():
    genes = ROOT / "data" / "regulation" / "ecoli_k12" / "genes.tsv"
    if not genes.is_file():
        pytest.skip("sin genes.tsv de ecoli")
    labels = MOD._ecoli_labels(genes)
    assert labels, "las etiquetas no deberían estar vacías"
    assert all(isinstance(v, bool) for v in labels.values())
    assert 0.5 < sum(labels.values()) / len(labels) < 1.0
