"""Tablas curadas de PRODORIC y GapMind."""
from __future__ import annotations

import csv
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def test_gap_gold_table_if_present():
    p = ROOT / "data/metabolism/gap_gold_gapmind.tsv"
    if not p.exists():
        return
    rows = list(csv.DictReader(p.open(), delimiter="\t"))
    assert len(rows) == 186
    assert sum(1 for r in rows if r["label"] == "gap") == 145
    assert sum(1 for r in rows if r["label"] == "spurious") == 41


def test_prodoric_effectors_if_present():
    p = ROOT / "data/metabolism/effectors_prodoric.tsv"
    if not p.exists():
        return
    rows = list(csv.DictReader(p.open(), delimiter="\t"))
    assert len(rows) == 208
    assert {r["effector_type"] for r in rows} <= {"metabolite", "condition", "protein"}
