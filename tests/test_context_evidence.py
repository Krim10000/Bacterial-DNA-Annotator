"""Pruebas de contexto."""
from __future__ import annotations

import csv
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def _read(name):
    return list(csv.DictReader(open(ROOT / "data/sigma/structures" / name),
                               delimiter="\t"))


def test_protein_context():
    rows = _read("protein_context_evidence.tsv")
    assert len(rows) == 2436
    assert all(r["operon_id"] for r in rows)
    assert all("missing_reason" in r for r in rows)


def test_sigma_context():
    rows = _read("sigma_context_evidence.tsv")
    assert len(rows) == 5993
    assert sum(1 for r in rows if r["partner_count"] != "0") == 1363
