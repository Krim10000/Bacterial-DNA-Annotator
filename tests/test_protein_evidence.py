"""Pruebas de tablas de evidencia por proteína."""
from __future__ import annotations

import csv
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def _read(name):
    return list(csv.DictReader(open(ROOT / "data/sigma/structures" / name),
                               delimiter="\t"))


def test_protein_evidence():
    rows = _read("protein_evidence.tsv")
    assert len(rows) == 2436
    assert sum(1 for r in rows if int(r["n_pockets"]) > 0) == 2187
    assert all("missing_reason" in r for r in rows)


def test_sigma_evidence():
    rows = _read("sigma_protein_evidence.tsv")
    assert len(rows) == 5993
    assert sum(1 for r in rows if int(r["n_pockets"]) > 0) == 2790
