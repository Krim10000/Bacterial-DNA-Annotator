"""Perfil de audiencia: persistencia, presets y visibilidad."""
from __future__ import annotations

from pathlib import Path

import pytest

import persona


@pytest.fixture(autouse=True)
def _isolated(tmp_path: Path, monkeypatch):
    monkeypatch.setattr(persona, "UI_CFG", tmp_path / "ui_config.json")
    monkeypatch.setattr(persona, "_state", lambda: None)
    yield


def test_default_profile_is_research():
    assert persona.get_profile() == "investigacion"
    assert persona.is_research() is True
    assert persona.is_student() is False


def test_set_profile_persists_and_validates():
    assert persona.set_profile("estudiante") == "estudiante"
    assert persona.get_profile() == "estudiante"
    assert persona.is_student() is True
    # Archivo persistido, como el idioma.
    assert persona.UI_CFG.exists()
    # Perfil inválido: no cambia.
    assert persona.set_profile("profesor") == "estudiante"


def test_presets_are_copies_and_differ():
    guided = persona.preset("guiado")
    full = persona.preset("completo")
    assert guided["metabolic"] is False
    assert full["metabolic"] is True
    guided["cds"] = False
    assert persona.PRESETS["guiado"]["cds"] is True
    assert persona.preset("no-existe") == persona.preset("guiado")


def test_audience_and_result_level():
    persona.set_profile("estudiante")
    assert persona.default_result_level() == 1
    assert persona.can_see_audience("all") is True
    assert persona.can_see_audience("investigacion") is False
    assert persona.is_expert() is False
    persona.set_expert(True)  # no se permite en estudiante
    assert persona.is_expert() is False
    persona.set_profile("investigacion")
    assert persona.default_result_level() == 2
    assert persona.can_see_audience("investigacion") is True
    assert persona.can_see_audience("experto") is False
    state: dict = {}
    persona._state = lambda: state  # type: ignore[assignment]
    persona.set_expert(True)
    assert persona.can_see_audience("experto") is True


def test_label_and_ensure_profile():
    persona.set_profile("estudiante")
    assert "Estudiante" in persona.label()
    assert persona.ensure_profile() == "estudiante"
