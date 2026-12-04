"""Pruebas de mapeo UniProt/PDB."""
from __future__ import annotations

import pytest

pytest.importorskip("Bio")

import importlib.util
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location(
    "mapping", ROOT / "scripts" / "sigma" / "114_map_uniprot_pdb.py")
MOD = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
SPEC.loader.exec_module(MOD)


def test_selftest():
    assert "OK" in MOD.selftest()


def test_low_identity_rows():
    rows = list(__import__("csv").DictReader(
        open(ROOT / "data/sigma/mapping/mapping_rows.tsv"), delimiter="\t"))
    assert len(rows) == 54
    assert sum(1 for r in rows if r["status"] == "low_alignment") == 40
