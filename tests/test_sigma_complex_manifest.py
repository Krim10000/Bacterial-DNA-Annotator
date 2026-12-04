"""Pruebas del manifest de complejos sigma."""
from __future__ import annotations

import csv
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def _read():
    return list(csv.DictReader(
        open(ROOT / "data/sigma/complexes/sigma_complex_manifest.tsv"),
        delimiter="\t"))


def test_manifest():
    rows = _read()
    assert len(rows) == 6
    assert sum(1 for r in rows if r["has_dna"] == "yes") == 3
    assert sum(1 for r in rows if r["has_rna"] == "yes") == 1
    assert {r["pdb_id"] for r in rows} == {
        "4YG2", "5NWT", "8REA", "6N4C", "4JK1", "1KU7"}
    assert all(r["species"] for r in rows)
    assert all(r["reference"] for r in rows)
