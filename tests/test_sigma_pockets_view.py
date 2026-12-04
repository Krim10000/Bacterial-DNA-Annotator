"""Pruebas de la GUI de sigma pockets."""
from __future__ import annotations

import importlib.util
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location(
    "sigma_pockets_view", ROOT / "webapp" / "sigma_pockets_view.py")
MOD = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
SPEC.loader.exec_module(MOD)


def test_pockets():
    df = MOD.load_pockets(ROOT / "data")
    assert len(df) == 7895
    assert df["accession"].nunique() == 163
    assert "domains" in df.columns
    s = MOD.resumen(df)
    assert s["high"] == 6076


def test_literature():
    lit = MOD.load_literature(ROOT / "data")
    assert len(lit) == 4


def test_app_wires_tab():
    # Fase 2: Regulación consolida sigma y sigma-3D en subvistas.
    app_src = (ROOT / "webapp" / "app.py").read_text(encoding="utf-8")
    assert 'if mode_key == "regulacion"' in app_src
    assert "section_regulation.render(" in app_src
    src = (ROOT / "webapp" / "section_regulation.py").read_text(encoding="utf-8")
    assert "import sigma_pockets_view" in src
    assert 'chosen == "sigma_3d"' in src
    assert "sigma_pockets_view.render(Path(data_root), genome=genome)" in src
    assert "Sigma: 3D y bolsillos" in src
