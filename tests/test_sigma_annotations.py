"""Pruebas de anotación de sigma."""
from __future__ import annotations

import csv
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def _read():
    return list(csv.DictReader(
        open(ROOT / "data/sigma/structures/sigma_annotations.tsv"),
        delimiter="\t"))


def test_counts():
    rows = _read()
    assert len(rows) == 5993
    assert len({r["species"] for r in rows}) == 401
    assert sum(1 for r in rows if r["species"] == "not_available") == 0
    assert sum(1 for r in rows if r["has_structure"] == "yes") == 3901
    assert sum(1 for r in rows if int(r["n_pockets"] or 0) > 0) == 2790


def test_sources():
    rows = _read()
    assert all(r["inventory_source"] for r in rows)
    assert all(r["species_source"] for r in rows)
    assert all(r["reference_scope"] in {"family-level", "none"} for r in rows)
