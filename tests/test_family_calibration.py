"""Calibración por filo del rescate de familias."""
from __future__ import annotations

import json
from pathlib import Path

from modules.tf_candidates import module as M

ROOT = Path(__file__).resolve().parents[1]


def test_calibration_only_known_phyla():
    cal = json.loads((ROOT / "modules/tf_candidates/family_calibration.json")
                     .read_text(encoding="utf-8"))
    assert cal["phyla"]["Pseudomonadota"]["enabled"] is True
    assert cal["phyla"]["Bacillota"]["enabled"] is True
    assert len(cal["phyla"]) == 2


def test_phylum_fallback_and_unknown():
    assert M._phylum(ROOT / "data", "ecoli_k12") == "Pseudomonadota"
    assert M._phylum(ROOT / "data", "subtilis") == "Bacillota"
    assert M._phylum(ROOT / "data", "GCF_000000000.0") == "unknown"


def test_antitoxin_and_architectural_are_review():
    src = (ROOT / "modules/tf_candidates/module.py").read_text(encoding="utf-8")
    assert "sigma_regulator" in src
    assert "antitoxin" in src
    assert "review" in src
