"""Mecanismos M-CSA: resumen y caché, sin red en tests."""
from __future__ import annotations

import json

from webapp import mcsa_mechanism as M


def _entry():
    return {
        "mcsa_id": 1,
        "enzyme_name": "glutamate racemase",
        "description": "desc",
        "reaction": {
            "ec": "5.1.1.3",
            "compounds": [{"name": "L-glutamate", "type": "reactant",
                           "chebi_id": "16015"}],
            "mechanisms": [{
                "mechanism_id": 1, "is_detailed": True, "rating": 3,
                "mechanism_text": "texto",
                "steps": [{"step_id": 1, "description": "paso uno"}],
                "references": [{"title": "ref", "doi": "10.1/x",
                                "pubmed_id": "1"}],
            }],
        },
    }


def test_summarize_extrae_pasos_y_compuestos():
    summary = M.summarize(_entry())
    assert summary["mcsa_id"] == 1
    assert summary["ec"] == "5.1.1.3"
    assert summary["n_detailed"] == 1
    assert summary["steps"][0]["description"] == "paso uno"
    assert summary["compounds"][0]["name"] == "L-glutamate"
    assert "no demuestra" in summary["caveat"]


def test_lookup_usa_cache(tmp_path, monkeypatch):
    monkeypatch.setattr(M, "CACHE_DIR", tmp_path)
    path = tmp_path / "1.json"
    path.write_text(json.dumps(_entry()), encoding="utf-8")
    result = M.lookup(1)
    assert result["ok"] is True
    assert result["cached"] is True
    assert result["summary"]["enzyme_name"] == "glutamate racemase"


def test_lookup_id_invalido():
    assert M.lookup("abc")["ok"] is False
