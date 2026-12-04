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


def test_pasos_visibles_desde_logs():
    assert view._step_from_log("🔗 [1/4] red", 0) == 1
    assert view._step_from_log("🔄 [4/4] cierre", 2) == 4
    assert view._step_from_log("mensaje sin paso", 2) == 2
    text = view._steps_markdown(2)
    assert "✅ 1." in text
    assert "🔄 2." in text
    assert "⬜ 3." in text
    assert "⬜ 4." in text
    assert "✅ 1." in view._steps_markdown(5)
