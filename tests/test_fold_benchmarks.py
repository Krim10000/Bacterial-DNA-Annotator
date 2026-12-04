"""Benchmark de plegado: longitud y tiempo real."""
from __future__ import annotations

import csv

from webapp import fold_benchmarks as FB


def test_record_y_estadisticas(tmp_path):
    result = {"ok": True, "length": 98, "seconds": 765.0, "plddt": 57.8,
              "ptm": 0.34, "cached": False, "model": "ESMFold1"}
    row = FB.record(tmp_path, result, protein_id="P1", genome="G1",
                    source="manual")
    assert row is not None
    assert row["seconds_per_aa"] == round(765.0 / 98, 4)
    rows = FB.load(tmp_path)
    assert len(rows) == 1
    data = FB.stats(rows)
    assert data["n"] == 1
    assert data["median_seconds_per_aa"] == round(765.0 / 98, 4)
    estimate = FB.estimate_minutes(100, tmp_path)
    assert estimate is not None and 12 < estimate < 14


def test_no_registra_fallos_ni_tiempo_ausente(tmp_path):
    assert FB.record(tmp_path, {"ok": False, "length": 98,
                                "seconds": 5}) is None
    assert FB.record(tmp_path, {"ok": True, "length": 98}) is None
    assert FB.load(tmp_path) == []


def test_archivo_tsv_tiene_cabecera(tmp_path):
    FB.record(tmp_path, {"ok": True, "length": 50, "seconds": 100})
    with FB.path(tmp_path).open(encoding="utf-8") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        assert reader.fieldnames == list(FB.FIELDS)
        assert len(list(reader)) == 1
