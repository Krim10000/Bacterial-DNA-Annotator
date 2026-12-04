"""Score P2Rank y umbral piloto, sin binarios ni P2Rank real."""
from __future__ import annotations

from pathlib import Path

import pytest

import webapp.structural_filters as sf


def _fake_cache(monkeypatch):
    store: dict = {}

    def cache(key, value=None):
        if value is None:
            return store.get(key)
        store[key] = value
        return value

    monkeypatch.setattr(sf, "_cache", cache)


def _pdb(tmp_path: Path) -> Path:
    p = tmp_path / "model.pdb"
    p.write_text("ATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00 90.00           C\n")
    return p


def _patch_pipeline(monkeypatch, pockets):
    """Aísla run_filters de red, binarios y caché real."""
    _fake_cache(monkeypatch)
    monkeypatch.setattr(sf, "foldseek_search",
                        lambda p: {"hits": [{"pdb_id": "1abc"}], "error": ""})
    monkeypatch.setattr(sf, "scan_pdbs", lambda *a, **k: {"hits": []})
    monkeypatch.setattr(sf, "summarize_enzymm", lambda h: [])
    monkeypatch.setattr(sf, "p2rank", lambda p: {"pockets": pockets, "error": ""})
    monkeypatch.setattr(sf, "alphafill", lambda u: {"hits": [], "error": ""})


@pytest.mark.parametrize("pockets, expected", [
    ([], None),
    (None, None),
    ({"score": "9.0"}, None),          # no es lista de pockets
    ("14.43", None),                    # string suelto, no iterable de pockets
    ([{"score": "14.43"}, {"score": "9.21"}], 14.43),
    ([{"score": 3}, {"score": 7.5}], 7.5),
    ([{"score": " 4.59 "}, {"score": ""}], 4.59),
    ([{"score": "n/a"}, {}, {"score": None}, "basura"], None),
    ([{"score": float("nan")}, {"score": float("inf")}], None),
    ([{"score": "-1.5"}, {"score": "-3"}], -1.5),
])
def test_max_pocket_score_tolerante(pockets, expected):
    got = sf._max_pocket_score(pockets)
    if expected is None:
        assert got is None
    else:
        assert got == pytest.approx(expected)


def test_max_pocket_score_ignora_pockets_no_dict():
    pockets = [{"score": "2.5"}, ["no", "dict"], {"score": {"anidado": 1}}]
    assert sf._max_pocket_score(pockets) == pytest.approx(2.5)


def test_campos_de_score_en_salida(tmp_path, monkeypatch):
    _patch_pipeline(monkeypatch, [{"score": "14.43"}, {"score": "9.21"}])
    out = sf.run_filters(_pdb(tmp_path), plddt=0.90, ptm=0.80)

    assert sf.P2RANK_MIN_SCORE == pytest.approx(2.0)
    assert out["p2rank_threshold"] == pytest.approx(2.0)
    assert out["p2rank_max_score"] == pytest.approx(14.43)
    assert out["f3_pocket_any"] is True
    assert out["f3_pocket_score"] is True
    assert out["p2rank_pockets"] == 2
    # Compatibilidad: la semántica antigua no cambia en esta tarea.
    assert out["f3_pocket"] is True
    assert out["n_pass"] == 2
    assert out["priority"] == "review"


def test_pocket_bajo_umbral_no_cambia_f3_pocket(tmp_path, monkeypatch):
    _patch_pipeline(monkeypatch, [{"score": "0.9"}, {"score": "0.4"}])
    out = sf.run_filters(_pdb(tmp_path), plddt=0.90, ptm=0.80)

    assert out["p2rank_max_score"] == pytest.approx(0.9)
    assert out["f3_pocket_any"] is True
    assert out["f3_pocket_score"] is False
    assert out["f3_pocket"] is True          # comportamiento actual intacto
    assert out["n_pass"] == 2
    assert out["priority"] == "review"


def test_sin_pockets_los_campos_existen(tmp_path, monkeypatch):
    _patch_pipeline(monkeypatch, [])
    out = sf.run_filters(_pdb(tmp_path), plddt=0.90, ptm=0.80)

    assert out["p2rank_max_score"] is None
    assert out["f3_pocket_any"] is False
    assert out["f3_pocket_score"] is False
    assert out["p2rank_threshold"] == pytest.approx(sf.P2RANK_MIN_SCORE)
    assert out["f3_pocket"] is False
    assert out["n_pass"] == 1
    assert out["priority"] == "low"
