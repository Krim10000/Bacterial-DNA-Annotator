"""Pruebas de navegación de la GUI rediseñada (Fase 0/1) con Streamlit AppTest.

Cubren lo que no se puede probar sin arrancar la app:

- Inicio renderiza sin excepciones y muestra tarjetas por perfil.
- El perfil Estudiante oculta la sección *Avanzado*; Investigación la muestra.
- Las páginas nuevas (Estado, Mis análisis, Resumen, Analizar) renderizan.
- Un botón de la barra lateral navega a la página nueva.

Se saltan si Streamlit no está instalado.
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
    """Evita que el perfil persistido real afecte a la navegación del test."""
    import persona

    monkeypatch.setattr(persona, "UI_CFG", tmp_path / "ui_config.json")
    yield


def _run(mode: str | None = None, profile: str = "investigacion",
         expert: bool = False):
    at = AppTest.from_file(str(APP), default_timeout=180)
    at.session_state["perfil"] = profile
    if expert:
        at.session_state["expert_mode"] = True
    if mode:
        at.session_state["mode_key"] = mode
    at.run()
    return at


def _labels(at) -> list[str]:
    return [str(button.label) for button in at.button]


def test_home_renders_for_both_profiles():
    research = _run()
    assert not list(research.exception)
    assert any("Anotar" in label or "FASTA" in label
               for label in _labels(research))
    student = _run(profile="estudiante")
    assert not list(student.exception)
    assert any("demo" in label.lower() or "Demostración" in label
               for label in _labels(student))


def test_advanced_section_only_for_research():
    research = _run()
    sections = [str(m.value) for m in research.sidebar.markdown]
    assert any("Avanzado" in value for value in sections)
    student = _run(profile="estudiante")
    sections = [str(m.value) for m in student.sidebar.markdown]
    assert not any("Avanzado" in value for value in sections)


@pytest.mark.parametrize("page", ["status", "runs", "resumen", "annotate",
                                  "catalogo", "descargas"])
def test_new_pages_render(page: str):
    at = _run(mode=page)
    assert not list(at.exception), page


def test_sidebar_navigation_changes_page():
    at = _run(mode="home")
    target = None
    for button in at.button:
        if str(getattr(button, "key", "")) == "nav_status":
            target = button
            break
    assert target is not None, "no se encontró el botón de Estado"
    target.click()
    at.run()
    assert not list(at.exception)
    assert _state(at, "mode_key") == "status"
    assert any("Estado del sistema" in str(m.value) for m in at.markdown)


def test_legacy_consolidated_modes_redirect():
    # Fase 2: cada modo antiguo abre la página consolidada con su subvista.
    cases = {
        "sigma": ("regulacion", "sigma"),
        "control": ("regulacion", "ciclos"),
        "labels": ("regulacion", "etiquetas"),
        "regulatory": ("regulacion", "regulon"),
        "metals": ("structure", "metales"),
        "references": ("catalogo", "referencia"),
        "reports": ("descargas", "proyecto"),
    }
    for legacy, (target, subview) in cases.items():
        at = _run(mode=legacy)
        assert not list(at.exception), legacy
        assert _state(at, "mode_key") == target, legacy
        assert _state(at, f"subview_{target}") == subview, legacy


def test_consolidated_sections_have_one_nav_entry_each():
    at = _run(mode="regulacion")
    labels = [str(button.label) for button in at.sidebar.button]
    assert sum("Regulación" in label for label in labels) == 1
    assert not any("Sigma" in label or "Etiquetas" in label for label in labels)
    assert _state(at, "mode_key") == "regulacion"

    at = _run(mode="structure")
    labels = [str(button.label) for button in at.sidebar.button]
    assert sum("Estructura" in label for label in labels) == 1
    assert not any("Metales" in label for label in labels)
    assert _state(at, "mode_key") == "structure"


def test_vista_query_selects_subview():
    at = AppTest.from_file(str(APP), default_timeout=180)
    at.session_state["perfil"] = "investigacion"
    at.session_state["mode_key"] = "structure"
    at.session_state["_preferred_subview"] = "metales"
    at.run()
    assert not list(at.exception)
    assert _state(at, "subview_structure") == "metales"


def test_expert_pages_only_appear_in_expert_mode():
    normal = _run(mode="home")
    normal_labels = [str(button.label) for button in normal.sidebar.button]
    assert not any("Benchmarks" in label for label in normal_labels)
    assert not any("API y CLI" in label for label in normal_labels)

    expert = _run(mode="home", expert=True)
    expert_labels = [str(button.label) for button in expert.sidebar.button]
    assert any("Benchmarks" in label for label in expert_labels)
    assert any("API y CLI" in label for label in expert_labels)


def test_expert_page_is_gated_by_url():
    at = _run(mode="benchmarks")
    warnings = [str(w.value) for w in at.warning]
    assert any("modo experto" in text.lower() for text in warnings)
    assert not list(at.exception)


def test_hidden_catalog_and_downloads_pages_redirect():
    cases = {
        "references": ("catalogo", "referencia"),
        "reports": ("descargas", "proyecto"),
    }
    for legacy, (target, subview) in cases.items():
        at = _run(mode=legacy)
        assert not list(at.exception), legacy
        assert _state(at, "mode_key") == target, legacy
        assert _state(at, f"subview_{target}") == subview, legacy


def test_vista_query_selects_catalog_subview():
    at = AppTest.from_file(str(APP), default_timeout=180)
    at.session_state["perfil"] = "investigacion"
    at.session_state["mode_key"] = "catalogo"
    at.session_state["_preferred_subview"] = "comparar"
    at.run()
    assert not list(at.exception)
    assert _state(at, "subview_catalogo") == "comparar"


def test_expert_pages_render_when_enabled():
    for page in ("benchmarks", "api"):
        at = _run(mode=page, expert=True)
        assert not list(at.exception), page
        assert _state(at, "mode_key") == page
