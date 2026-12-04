"""Datos de la vista de control (sin Streamlit)."""
from __future__ import annotations

from pathlib import Path

from webapp.control_view import _data, _product_category, _sigma_classes


def test_control_view_k12():
    df, res = _data(Path("data"), "ecoli_k12")
    assert not df.empty
    assert {"sigma", "sigma_class", "pathway", "loop"} <= set(df.columns)
    assert len(res["edges"]) > 0
    assert "sigma70" in df["sigma"].values


def test_product_category():
    assert _product_category("ABC transporter") == "transporte"
    assert _product_category("DNA polymerase") == "transcripción"
    assert _product_category("unknown protein") == "otra/sin ruta"
