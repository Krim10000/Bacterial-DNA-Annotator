"""Pruebas del ensamblaje de lazos por piezas."""
from __future__ import annotations

import importlib.util
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location(
    "sigma_loop_assembly", ROOT / "scripts" / "sigma" / "96_assemble_loops.py")
MOD = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
SPEC.loader.exec_module(MOD)


def test_selftest():
    assert "OK" in MOD.selftest()


def test_matches_roles():
    assert MOD._matches("beta-galactosidase", "lacZ", MOD.PIECES["lacZ"]["patterns"])
    assert MOD._matches("lactose permease", "lacY", MOD.PIECES["lacY"]["patterns"])
    assert not MOD._matches("DNA polymerase", "polA", MOD.PIECES["lacZ"]["patterns"])


def test_known_genome_partial_or_complete():
    res = MOD.build(ROOT / "data", "ecoli_k12")
    assert res["loop_status"] in {"complete_parts_candidate", "partial_missing_"}
    assert res["status"] == "candidate_not_confirmed"
