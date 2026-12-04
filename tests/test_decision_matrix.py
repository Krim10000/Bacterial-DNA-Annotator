"""Pruebas de la matriz de decisión (138)."""
from __future__ import annotations

import importlib.util
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location(
    "decision_matrix", ROOT / "scripts" / "sigma" / "138_decision_matrix.py")
MOD = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
SPEC.loader.exec_module(MOD)


def test_selftest():
    assert "OK" in MOD.selftest()


def test_buckets():
    base = {"risk_flag": "low", "culture_status": "cultivable",
            "culture_feasibility": "direct", "candidate_priority": "P2",
            "coordination_priority": "A", "functional_class": "metal_enzyme",
            "context_class": "metal_gene_in_operon"}
    assert MOD.bucket(base) == "ready"
    assert MOD.bucket({**base, "functional_class": "ribosomal",
                       "context_class": "no_metal_context"}) == "exploratory"
    assert MOD.bucket({**base, "risk_flag": "review"}) == "review_risk"
    assert MOD.bucket({**base, "risk_flag": "bsl_ge_2"}) == "exclude_risk"
