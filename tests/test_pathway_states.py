"""Validación mínima del piloto de estados de ruta."""
from __future__ import annotations

import csv
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
PATH = ROOT / "data" / "sigma" / "pathways" / "pathways.tsv"
REQUIRED = {
    "pathway_id", "pathway_name", "genes", "default_state",
    "input_metabolite", "direct_signal", "sensor_regulator",
    "regulator_role", "sigma", "logic", "evidence", "status",
}


def test_pathway_pilot_schema():
    rows = list(csv.DictReader(PATH.open(encoding="utf-8"), delimiter="\t"))
    assert len(rows) >= 4
    assert REQUIRED <= set(rows[0])
    for r in rows:
        assert r["pathway_id"]
        assert r["default_state"] in {"off", "on", "on_if_no_trp", "conditional"}
        assert r["logic"]
        assert r["status"] == "curated_textbook"


def test_lactose_logic():
    rows = {r["pathway_id"]: r for r in csv.DictReader(
        PATH.open(encoding="utf-8"), delimiter="\t")}
    lac = rows["lactose_catabolism"]
    assert lac["default_state"] == "off"
    assert "LacI" in lac["logic"]
    assert "CRP" in lac["logic"]
