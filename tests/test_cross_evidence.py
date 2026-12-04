"""Pruebas del cruce de evidencia."""
from __future__ import annotations

import csv
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def _read(name):
    return list(csv.DictReader(open(ROOT / "data/sigma/structures" / name),
                               delimiter="\t"))


def test_protein_cross():
    rows = _read("protein_context_cross.tsv")
    assert len(rows) == 2436
    assert sum(1 for r in rows if r["cross_status"] == "pocket_context") == 2187


def test_sigma_cross():
    rows = _read("sigma_context_cross.tsv")
    assert len(rows) == 5993
    assert sum(1 for r in rows if r["cross_status"] == "pocket_context") == 2790
    assert sum(1 for r in rows if r["countable"] == "yes"
               and r["cross_status"] == "pocket_context") == 1439
