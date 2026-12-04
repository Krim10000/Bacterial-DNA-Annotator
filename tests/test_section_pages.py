"""Páginas consolidadas de la Fase 2 (Regulación y Estructura).

Comprueban el contrato de subvistas sin arrancar Streamlit. La navegación real
(redirección de modos antiguos y subvista activa) se cubre en
``tests/test_gui_navigation.py``.
"""
from __future__ import annotations

import section_regulation
import section_structure


def _keys(module) -> list[str]:
    return [key for key, _ in module.SUBVIEWS]


def test_regulation_subviews_cover_consolidated_modes():
    keys = _keys(section_regulation)
    assert keys == ["sigma", "sigma_3d", "etiquetas", "regulon", "ciclos"]
    labels = section_regulation.subview_labels()
    assert len(labels) == len(set(labels))
    assert all(label.strip() for label in labels)
    assert section_regulation.DEFAULT_SUBVIEW == "sigma"
    assert section_regulation.normalize_subview("control") == "sigma"
    assert section_regulation.normalize_subview("regulon") == "regulon"


def test_structure_subviews_cover_consolidated_modes():
    keys = _keys(section_structure)
    assert keys == ["pockets", "metales", "mecanico", "3d"]
    assert section_structure.DEFAULT_SUBVIEW == "pockets"
    assert section_structure.normalize_subview("metales") == "metales"
    assert section_structure.normalize_subview("no-existe") == "pockets"


def test_modules_do_not_import_streamlit_at_load():
    # Importar las páginas no debe arrancar Streamlit (helpers puros).
    assert "streamlit" not in getattr(section_regulation, "__dict__", {})
    assert "streamlit" not in getattr(section_structure, "__dict__", {})
