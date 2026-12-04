"""Tareas de usabilidad automatizadas con Streamlit AppTest (Fase 4).

No sustituyen a las sesiones con personas (docs/USABILITY_TEST.md): comprueban
que los caminos críticos existen y son alcanzables sin callejones sin salida.
"""
from __future__ import annotations

import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
WEBAPP = ROOT / "webapp"
if str(WEBAPP) not in sys.path:
    sys.path.insert(0, str(WEBAPP))

pytest.importorskip("streamlit")
from streamlit.testing.v1 import AppTest  # noqa: E402

APP = WEBAPP / "app.py"


def _state(at, key, default=None):
    """Lee session_state de AppTest de forma compatible con Streamlit >=1.57."""
    try:
        return at.session_state[key]
    except (KeyError, AttributeError):
        return default


@pytest.fixture(autouse=True)
def _isolated_profile(tmp_path, monkeypatch):
    import persona

    monkeypatch.setattr(persona, "UI_CFG", tmp_path / "ui_config.json")
    yield


def _app(mode: str | None = None, profile: str = "investigacion",
         expert: bool = False):
    at = AppTest.from_file(str(APP), default_timeout=180)
    at.session_state["perfil"] = profile
    if expert:
        at.session_state["expert_mode"] = True
    if mode:
        at.session_state["mode_key"] = mode
    at.run()
    return at


def _click(at, label_part: str):
    for button in at.button:
        if label_part in str(button.label):
            button.click()
            at.run()
            return
    raise AssertionError(f"no se encontró un botón con {label_part!r}")


def test_student_task_demo_from_home():
    at = _app(profile="estudiante")
    _click(at, "Probar con la demo")
    assert not list(at.exception)
    assert _state(at, "mode_key") == "resumen"
    context = _state(at, "gui_context") or {}
    assert context.get("origin") == "demo"
    assert any("Demo" in str(m.value) for m in at.markdown)


def test_student_task_reaches_annotation_wizard_in_one_nav_click():
    at = _app(profile="estudiante")
    _click(at, "Anotar FASTA")
    assert not list(at.exception)
    assert any(str(radio.label) == "Origen del FASTA" for radio in at.radio)
    assert any("Continuar" in str(button.label) for button in at.button)


def test_researcher_task_opens_catalog_genome_as_my_genome():
    at = _app("catalogo")
    select = next(box for box in at.selectbox
                  if "Abrir un genoma" in str(box.label))
    assert select.options, "el catálogo no ofrece genomas"
    select.set_value(select.options[0])
    at.run()
    target = next((button for button in at.button
                   if getattr(button, "key", "") == "catalog_open_button"), None)
    assert target is not None, "no se encontró el botón de abrir en el catálogo"
    target.click()
    at.run()
    assert not list(at.exception)
    assert _state(at, "mode_key") == "resumen"
    context = _state(at, "gui_context") or {}
    assert context.get("origin") == "catalogo"
    assert context.get("genome")


def test_researcher_task_reaches_expert_benchmarks():
    at = _app(expert=True)
    _click(at, "Benchmarks")
    assert not list(at.exception)
    assert _state(at, "mode_key") == "benchmarks"
    assert any("Benchmark" in str(m.value) for m in at.markdown)
