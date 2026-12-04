"""Pruebas de registro de la página de autopoiesis/cierre automático."""
from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
for path in (ROOT, ROOT / "webapp"):
    if str(path) not in sys.path:
        sys.path.insert(0, str(path))

import pages  # noqa: E402
import textos  # noqa: E402
from webapp import autopoiesis_closure_view as view  # noqa: E402


def test_pagina_registrada_en_mi_genoma():
    page = pages.get_page("autopoiesis")
    assert page is not None
    assert page.requirement == "species"
    assert page.section == "mi_genoma"
    assert "autopoiesis" in pages.SECTION_PAGES["mi_genoma"]
    assert pages.requirement_for("autopoiesis") == "species"
    assert pages.mode_from_query("autopoiesis") == "autopoiesis"
    assert textos.T["mode_autopoiesis"]


def test_vista_tiene_un_boton_y_etiqueta():
    assert "Autopoiesis" in view.TITLE
    assert "🦠" in view.RUN_LABEL
    assert view.MODULE_ID == "autopoiesis_closure_workflow"
