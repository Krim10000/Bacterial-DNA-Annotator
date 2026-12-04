"""Pruebas del ensamblaje multi-ruta."""
from __future__ import annotations

import importlib.util
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location(
    "sigma_multipathway", ROOT / "scripts" / "sigma" / "97_assemble_pathways.py")
MOD = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
SPEC.loader.exec_module(MOD)


def test_selftest():
    assert "OK" in MOD.selftest()


def test_k12_all_pathways_complete():
    res = MOD.build(ROOT / "data", "ecoli_k12")
    assert len(res["pathways"]) == 5
    assert all(p["loop_status"] == "complete_parts_candidate"
               for p in res["pathways"])


def test_unannotated_not_complete():
    res = MOD.build(ROOT / "data", "GCF_007990505.1_ASM799050v1")
    assert all(p["loop_status"] != "complete_parts_candidate"
               for p in res["pathways"])
