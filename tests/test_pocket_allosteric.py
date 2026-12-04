"""Pruebas de los priors alostéricos (PASSer 118 y AlloPred 119)."""
from __future__ import annotations

import pytest

pytest.importorskip("prody")

import importlib.util
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def _load(name: str, relative: str):
    spec = importlib.util.spec_from_file_location(name, ROOT / relative)
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(module)
    return module


PASSER = _load("pocket_passer", "scripts/sigma/118_pocket_allosteric_passer.py")
ALLOPRED = _load("pocket_allopred", "scripts/sigma/119_pocket_allosteric_allopred.py")


def test_passer_payload_parsing():
    payload = {"1": {"prob": "89.65%",
                     "residues": "chain A and resid 333 329 303"},
               "2": {"prob": "20.22%",
                     "residues": "chain A and resid 270 321"}}
    pockets = PASSER.parse_passer_payload(payload)
    assert [p["rank"] for p in pockets] == [1, 2]
    assert abs(pockets[0]["prob"] - 0.8965) < 1e-9
    assert pockets[0]["residues"] == {("A", 333), ("A", 329), ("A", 303)}
    assert PASSER.parse_passer_payload({}) == []
    assert PASSER.parse_prob("0%") == 0.0
    assert PASSER.prob_tier(0.5) == "high"
    assert PASSER.prob_tier(0.25) == "medium"
    assert PASSER.prob_tier(0.01) == "low"


def test_passer_prior_flags_catalytic_overlap():
    cross = [
        {"accession": "P1", "pocket_rank": "1", "residues": "A_1 A_2 A_3",
         "catalytic_overlap": "2", "catalytic_residues": "A_1;A_2",
         "tier": "A", "genome": "g", "protein_id": "p", "score": "9",
         "local_class": "high", "pocket_type": "catalytic"},
    ]
    payloads = {"P1": {"status": "ok", "payload": {
        "1": {"prob": "90%", "residues": "chain A and resid 1 2 3"}}}}
    passer, prior, structs, summary = PASSER.build_outputs(cross, payloads)
    assert len(passer) == 1
    assert prior[0]["passer_jaccard"] == "1.0000"
    assert prior[0]["allosteric_prior"] == "high"
    assert prior[0]["passer_overlaps_catalytic"] is True
    assert prior[0]["passer_distinct_from_catalytic"] is False
    assert structs[0]["top_overlaps_catalytic"] is True
    assert summary["n_prior_high"] == 1
    assert summary["n_prior_high_distinct"] == 0


def test_passer_error_is_not_a_prior():
    cross = [{"accession": "P1", "pocket_rank": "1", "residues": "A_1",
              "catalytic_overlap": "1", "catalytic_residues": "A_1",
              "tier": "A", "genome": "g", "protein_id": "p", "score": "9",
              "local_class": "high", "pocket_type": "catalytic"}]
    _p, prior, _s, summary = PASSER.build_outputs(
        cross, {"P1": {"status": "error", "payload": None, "error": "boom"}})
    assert prior[0]["allosteric_prior"] == "no_prediction"
    assert summary["n_structures_error"] == 1


def test_allopred_rank_prior_and_residues():
    assert ALLOPRED.parse_allopred_residues(["14:A", "81:A"]) == {("A", 14), ("A", 81)}
    assert ALLOPRED.parse_allopred_residues([]) == set()
    assert ALLOPRED.rank_prior(True, 0, "ok") == "high"
    assert ALLOPRED.rank_prior(True, 2, "ok") == "medium"
    assert ALLOPRED.rank_prior(True, 3, "ok") == "low"
    assert ALLOPRED.rank_prior(False, None, "ok") == "none"
    assert ALLOPRED.rank_prior(True, 0, "error") == "no_prediction"


def test_allopred_build_marks_distinct_pocket():
    cross = [
        {"accession": "P1", "pocket_rank": "1", "residues": "A_1 A_2 A_3",
         "catalytic_overlap": "2", "catalytic_residues": "A_1;A_2",
         "tier": "A", "genome": "g", "protein_id": "p", "score": "9",
         "local_class": "high", "pocket_type": "catalytic"},
        {"accession": "P1", "pocket_rank": "2", "residues": "A_50 A_51",
         "catalytic_overlap": "0", "catalytic_residues": "",
         "tier": "A", "genome": "g", "protein_id": "p", "score": "2",
         "local_class": "high", "pocket_type": "unknown"},
    ]
    results = {"P1": {"error": "", "pockets": [
        {"allopred_rank": 0, "allopred_score": -0.9,
         "residues": ["50:A", "51:A"], "fpocket_rank": 0, "pocket_size": 2,
         "dist_to_active": 20.0, "C_200": 0.1, "E_200": 0.05,
         "C_all": 0.2, "E_all": 0.1},
        {"allopred_rank": 1, "allopred_score": -0.95,
         "residues": ["1:A", "2:A", "3:A"], "fpocket_rank": 1,
         "pocket_size": 3, "dist_to_active": 5.0, "C_200": 0.05,
         "E_200": 0.02, "C_all": 0.1, "E_all": 0.03},
    ]}}
    _pockets, prior, structs, summary = ALLOPRED.build(cross, results)
    top = [r for r in prior if r["pocket_rank"] == "2"][0]
    assert top["allosteric_prior"] == "high"
    assert top["allopred_distinct_from_catalytic"] is True
    assert structs[0]["top_overlaps_catalytic"] is False
    assert structs[0]["best_distinct_rank"] == 0
    assert summary["structures_top_distinct"] == 1


def test_allosteric_adapter_classification():
    from webapp.allosteric_adapter import classify_response
    assert classify_response("allopred", 404).status == "retired"
    assert classify_response("allosite", 200).status == "web_only"
    assert classify_response("passer", 200).status == "available_api"
    assert classify_response("allosite", None, error="timeout").status == "unreachable"
