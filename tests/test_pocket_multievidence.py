"""Pruebas de la integración multi-evidencia (126_pocket_multievidence)."""
from __future__ import annotations

import importlib.util
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location(
    "pocket_multievidence",
    ROOT / "scripts" / "sigma" / "126_pocket_multievidence.py")
MOD = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
SPEC.loader.exec_module(MOD)


def _cross(acc: str, catalytic: str = "0", ligand: str = "not_available",
           local: str = "high", rank: str = "1") -> dict:
    return {"accession": acc, "pocket_rank": rank, "tier": "A", "genome": "g",
            "protein_id": "p", "score": "9", "local_class": local,
            "pocket_type": "unknown", "catalytic_overlap": catalytic,
            "catalytic_ecs": "", "evidence_strength": "none",
            "ligand": ligand}


def _identity(curated: bool = False) -> dict:
    return {"identity_class": "positional" if curated else "none",
            "curated_join_allowed": "True" if curated else "False"}


def test_selftest():
    assert "OK" in MOD.selftest()


def test_biometall_alone_is_weak_not_metal():
    rows = MOD.integrate([_cross("P1")], {}, {("P1", "1"): {"n_sites": "1"}},
                         {}, {}, {}, {("P1",): _identity(False)})
    row = rows[0]
    assert "metal_weak" in row["pocket_class"]
    assert "metal" not in row["pocket_class"].split(";")
    assert row["primary_class"] == "metal_weak"
    assert row["evidence_tier"] == "C"


def test_curated_metal_requires_identity():
    metal = {("P1", "1"): {"n_metal_overlap": "2", "ions": "Zn"}}
    no_identity = MOD.integrate([_cross("P1")], metal, {}, {}, {}, {},
                                {("P1",): _identity(False)})[0]
    assert no_identity["primary_class"] != "metal"
    assert no_identity["metal_curated_overlap"] == 2
    assert "identidad no válida" in no_identity["notes"]
    with_identity = MOD.integrate([_cross("P1")], metal, {}, {}, {}, {},
                                  {("P1",): _identity(True)})[0]
    assert with_identity["primary_class"] == "metal"
    assert with_identity["evidence_tier"] == "A"


def test_allosteric_needs_consensus_and_both_high():
    passer = {("P1", "1"): {"allosteric_prior": "high"}}
    allopred = {("P1", "1"): {"allosteric_prior": "high", "allopred_rank": "0"}}
    no_consensus = MOD.integrate([_cross("P1")], {}, {}, passer, allopred, {},
                                 {("P1",): _identity(False)})[0]
    assert no_consensus["primary_class"] == "allosteric_candidate"
    assert no_consensus["evidence_tier"] == "B"
    consensus = {("P1",): {"agreement_top": "True",
                           "passer_top_overlaps_catalytic": "False",
                           "allopred_top_overlaps_catalytic": "False"}}
    with_consensus = MOD.integrate([_cross("P1")], {}, {}, passer, allopred,
                                   consensus, {("P1",): _identity(False)})[0]
    assert with_consensus["primary_class"] == "allosteric"
    assert with_consensus["evidence_tier"] == "A"
    assert with_consensus["allosteric_consensus"] == "yes"


def test_low_quality_forces_tier_d():
    row = MOD.integrate([_cross("P1", local="low")], {}, {}, {}, {}, {},
                        {("P1",): _identity(False)})[0]
    assert row["evidence_tier"] == "D"
    assert row["primary_class"] == "unknown"


def test_ligand_is_protein_level_note():
    row = MOD.integrate([_cross("P1", ligand="ZN(1abc)")], {}, {}, {}, {}, {},
                        {("P1",): _identity(False)})[0]
    assert "ligand" in row["pocket_class"]
    assert "nivel proteína" in row["notes"]


def test_priority_metal_over_catalytic():
    metal = {("P1", "1"): {"n_metal_overlap": "2", "ions": "Zn"}}
    row = MOD.integrate([_cross("P1", catalytic="3")], metal, {}, {}, {}, {},
                        {("P1",): _identity(True)})[0]
    assert row["primary_class"] == "metal"
    assert "catalytic" in row["pocket_class"]


def test_lmetalsite_alone_is_weak_not_metal():
    rows = MOD.integrate(
        [_cross("P1")], {}, {}, {}, {}, {}, {("P1",): _identity(False)},
        {("P1", "1"): {"has_lmetalsite_site": "True",
                       "n_lmetalsite_residues": "2",
                       "lmetalsite_metals": "ZN",
                       "lmetalsite_max_prob": "0.9"}})
    row = rows[0]
    assert "metal_weak" in row["pocket_class"]
    assert row["primary_class"] == "metal_weak"
    assert row["lmetalsite_site"] is True
    assert row["evidence_tier"] == "C"
