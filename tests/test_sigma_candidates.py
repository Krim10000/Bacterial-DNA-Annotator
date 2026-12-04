"""Pruebas del selector de candidatos sigma."""
from __future__ import annotations

import importlib.util
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location(
    "sigma_candidates", ROOT / "scripts" / "sigma" / "82_select_candidates.py")
MOD = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
SPEC.loader.exec_module(MOD)


def test_selftest():
    assert "OK" in MOD.selftest()


def test_score_prefers_small_enriched():
    small = {"confidence_tier": "alta", "enrich_direction": "enriched_fdr",
             "n_operons": "3", "mean_confidence": "0.9", "tf_overlap": "1",
             "genomes_support": "2", "sigma": "sigma32"}
    big = {"confidence_tier": "media", "enrich_direction": "not_significant",
           "n_operons": "25", "mean_confidence": "0.5", "tf_overlap": "0",
           "genomes_support": "1", "sigma": "sigma70"}
    assert MOD._score(small) > MOD._score(big)


def test_experiment_mentions_assay():
    txt = MOD._experiment({"sigma": "sigma32", "confidence_tier": "alta",
                           "n_operons": "3", "tf_names": "none"})
    assert "TSS" in txt or "reportero" in txt
