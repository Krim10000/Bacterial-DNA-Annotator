"""Validación del esquema de estado con incertidumbre."""
from __future__ import annotations

import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
P = ROOT / "data" / "sigma" / "pathways" / "lactose_uncertain.json"


def test_schema():
    d = json.loads(P.read_text(encoding="utf-8"))
    assert d["pathway_id"] == "lactose_catabolism"
    assert set(d["state_space"]) == {"off", "on", "partial", "unknown"}
    assert abs(sum(d["prior"].values()) - 1.0) < 1e-9
    assert abs(sum(d["output"]["state_distribution"].values()) - 1.0) < 1e-9
    assert d["status"] == "illustrative_schema_not_calibrated"


def test_variables_and_edges():
    d = json.loads(P.read_text(encoding="utf-8"))
    assert "lactose_present" in d["variables"]
    assert "laci_bound" in d["variables"]
    assert any(e["relation"] == "releases" for e in d["edges"])
    assert d["logic"]["type"] == "noisy_AND"
