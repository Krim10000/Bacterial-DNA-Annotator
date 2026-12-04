"""Pruebas de revisión de pockets con ligando."""
from __future__ import annotations

import importlib.util
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location(
    "ligand_review", ROOT / "scripts" / "sigma" / "113_review_ligand_pockets.py")
MOD = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
SPEC.loader.exec_module(MOD)


def test_selftest():
    assert "OK" in MOD.selftest()


def test_real_counts():
    rows = list(__import__("csv").DictReader(
        open(ROOT / "data/sigma/structures/ligand_pocket_review.tsv"),
        delimiter="\t"))
    assert len(rows) == 26
    assert sum(1 for r in rows if r["review_class"] == "prioritario_cofactor") == 5
