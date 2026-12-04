"""Pruebas de la cola de complejos cuaternarios."""
from __future__ import annotations

import importlib.util
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location(
    "quaternary_queue", ROOT / "scripts" / "sigma" / "101_quaternary_queue.py")
MOD = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
SPEC.loader.exec_module(MOD)


def _write(p: Path, text: str) -> None:
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(text, encoding="utf-8")


def test_selftest():
    assert "OK" in MOD.selftest()


def test_ready_both(tmp_path: Path):
    d = tmp_path / "data"
    _write(d / "sigma" / "partners" / "partners_all.tsv",
           "genome\tregulator\tpartner\tpartner_kind\tevidence\n"
           "g\tr\tp\tanti_sigma\ttest\n")
    _write(d / "sigma" / "structures" / "structure_features.tsv",
           "accession\ttier\nA1\tA\nA2\tB\n")
    _write(d / "regulation" / "g" / "genes.tsv",
           "gene_name\tacc\nr\tA1\np\tA2\n")
    res = MOD.build(d)
    assert res["n_pairs"] == 1
    assert res["n_by_status"] == {"ready_both": 1}
    assert res["rows"][0]["priority"] == 1


def test_no_structure(tmp_path: Path):
    d = tmp_path / "data"
    _write(d / "sigma" / "partners" / "partners_all.tsv",
           "genome\tregulator\tpartner\tpartner_kind\tevidence\n"
           "g\tr\tp\tother\ttest\n")
    _write(d / "sigma" / "structures" / "structure_features.tsv", "accession\ttier\n")
    _write(d / "regulation" / "g" / "genes.tsv", "gene_name\tacc\nr\tA1\np\tA2\n")
    res = MOD.build(d)
    assert res["n_by_status"] == {"no_structure": 1}
