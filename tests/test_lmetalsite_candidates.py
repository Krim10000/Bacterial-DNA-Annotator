"""Pruebas del cruce de candidatos LMetalSite (130)."""
from __future__ import annotations

import importlib.util
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location(
    "lmetalsite_candidates",
    ROOT / "scripts" / "sigma" / "130_lmetalsite_candidates.py")
MOD = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
SPEC.loader.exec_module(MOD)


def test_selftest():
    assert "OK" in MOD.selftest()


def test_classify_categories():
    base = {"catalytic_overlap": "0", "pocket_class": "unknown",
            "passer_prior": "", "allopred_prior": "",
            "lmetalsite_max_prob": "0.3", "n_lmetalsite_residues": "1"}
    assert MOD.classify(dict(base)) == ("solo_metal", "low")
    assert MOD.classify({**base, "catalytic_overlap": "2"})[0] == "catalitico"
    assert MOD.classify({**base, "passer_prior": "high"})[0] == "alosterico"
    assert MOD.classify({**base, "catalytic_overlap": "2",
                         "pocket_class": "allosteric"})[0] == "catalitico+alosterico"
    assert MOD.classify({**base, "catalytic_overlap": "2",
                         "lmetalsite_max_prob": "0.95",
                         "n_lmetalsite_residues": "2"})[1] == "high"


def test_build_skips_non_site():
    lm = [{"accession": "P1", "pocket_rank": "1", "has_lmetalsite_site": "False"}]
    rows, summary = MOD.build(lm, [])
    assert rows == []
    assert summary["n_candidates"] == 0
