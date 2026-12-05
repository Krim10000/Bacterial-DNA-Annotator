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


def test_tabla_de_ciclos_y_lectura(tmp_path):
    source = tmp_path / "new_cycles.tsv"
    source.write_text(
        "cycle_id\tcycle_type\ttf\tstatus\n"
        "c1\tautoregulation\tLexA\ttopological_candidate\n",
        encoding="utf-8")
    rows = view._read_tsv_rows(source)
    assert rows[0]["cycle_id"] == "c1"
    table = view._cycle_table(rows)
    assert table[0]["tf"] == "LexA"
    assert "cycle_type" in table[0]
    assert view._cycles_signature(rows) == "c1"


def test_diagrama_autopoiesis_colores():
    assert view._autopoiesis_color("self_maintaining") == "green"
    assert view._autopoiesis_color("partial") == "yellow"
    assert view._autopoiesis_color("requires_environment") == "orange"
    assert view._autopoiesis_color("unknown") == "red"
    html = view._autopoiesis_html(
        [{"subsystem": "energia", "component": "map1",
          "status": "self_maintaining", "missing": "", "evidence": ""},
         {"subsystem": "energia", "component": "map2",
          "status": "unknown", "missing": "falta", "evidence": ""}],
        [{"subsystem": "energia", "n_present": "1", "n_missing": "1"}])
    assert "auto-green" in html and "auto-red" in html
    assert "map1" in html and "map2" in html


def test_iconos_de_cambio_plegado():
    icon = view._fold_change_icon(
        {"before_color": "rojo", "after_color": "amarillo"})
    assert "🔴" in icon and "🟡" in icon


def test_pasos_visibles_desde_logs():
    assert view._step_from_log("🔗 [1/5] red", 0) == 1
    assert view._step_from_log("🔄 [5/5] ciclos", 2) == 5
    assert view._step_from_log("mensaje sin paso", 2) == 2
    text = view._steps_markdown(2)
    assert "✅ 1." in text
    assert "🔄 2." in text
    assert "⬜ 3." in text
    assert "⬜ 4." in text
    assert "⬜ 5." in text
    assert "✅ 1." in view._steps_markdown(6)
