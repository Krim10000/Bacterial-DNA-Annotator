"""Pruebas de las reglas v3 (134)."""
from __future__ import annotations

import importlib.util
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location(
    "pocket_metal_v3", ROOT / "scripts" / "sigma" / "134_pocket_metal_v3.py")
MOD = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
SPEC.loader.exec_module(MOD)


def test_selftest():
    assert "OK" in MOD.selftest()


def test_levels_and_priorities():
    base = {"curated_join_allowed": "True", "metal_curated_overlap": "0",
            "lmetalsite_n_residues": "2", "lmetalsite_max_prob": "0.95",
            "catalytic_overlap": "2", "allosteric_consensus": "True",
            "passer_prior": "low", "allopred_prior": "low",
            "evidence_tier": "A"}
    assert MOD.evidence_level(base) == "strong"
    assert MOD.classify(base)[3] == "P2"
    assert MOD.evidence_level({**base, "lmetalsite_n_residues": "1",
                               "lmetalsite_max_prob": "0.95"}) == "moderate"
    assert MOD.evidence_level({**base, "lmetalsite_max_prob": "0.80"}) == "moderate"
    assert MOD.evidence_level({**base, "lmetalsite_max_prob": "0.50"}) == "weak"
    assert MOD.classify({**base, "metal_curated_overlap": "3"})[3] == "P1"
    assert MOD.classify({**base, "catalytic_overlap": "1",
                         "allosteric_consensus": "False",
                         "passer_prior": "high"})[3] == "P3"
    assert MOD.classify({**base, "catalytic_overlap": "0",
                         "allosteric_consensus": "False",
                         "passer_prior": "low"})[3] == "P4"


def test_no_mib2_field_changes_priority():
    row = {"curated_join_allowed": "True", "metal_curated_overlap": "0",
           "lmetalsite_n_residues": "2", "lmetalsite_max_prob": "0.95",
           "catalytic_overlap": "0", "allosteric_consensus": "False",
           "passer_prior": "low", "allopred_prior": "low",
           "evidence_tier": "A", "mib2_sites": "999"}
    assert MOD.classify(row)[3] == "P4"
