"""Pruebas del validador de pockets publicados."""
from __future__ import annotations

import importlib.util
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location(
    "litpocket", ROOT / "scripts" / "allostery"
    / "115_validate_pocket_literature.py")
MOD = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
SPEC.loader.exec_module(MOD)


def test_selftest():
    assert "OK" in MOD.selftest()


def test_real_results():
    import csv
    rows = list(csv.DictReader(
        open(ROOT / "data/allostery/literature_validation.tsv"),
        delimiter="\t"))
    assert len(rows) == 2
    by = {r["tf"]: r for r in rows}
    assert by["LacI"]["best_rank"] == "4"
    assert int(by["LacI"]["best_overlap"]) >= 15
    assert by["PurR"]["best_rank"] == "1"
    assert int(by["PurR"]["best_overlap"]) >= 7
