"""Shell de la GUI: resolución de página y helpers sin Streamlit runtime."""
from __future__ import annotations

import shell


def test_current_page_key_reads_state(monkeypatch):
    monkeypatch.setattr(shell, "_state", lambda: {"mode_key": "status"})
    assert shell.current_page_key() == "status"
    monkeypatch.setattr(shell, "_state", lambda: {"mode_key": "no-existe"})
    assert shell.current_page_key() == "home"
    monkeypatch.setattr(shell, "_state", lambda: None)
    assert shell.current_page_key() == "home"


def test_shell_exports_expected_api():
    for name in ("go_to", "render_header", "render_navigation",
                 "current_page_key"):
        assert callable(getattr(shell, name))


def test_language_selector_tolerates_old_i18n_module(monkeypatch):
    # Servidor arrancado antes del rediseño: language_selector() sin container.
    calls: list[str] = []

    def old_selector(*, container=None):
        if container is not None:
            raise TypeError(
                "language_selector() got an unexpected keyword argument "
                "'container'")
        calls.append("sidebar")

    monkeypatch.setattr(shell, "language_selector", old_selector)
    shell._render_language_selector()
    assert calls == ["sidebar"]


def test_language_selector_uses_container_when_supported(monkeypatch):
    calls: list[str] = []

    def new_selector(*, container=None):
        calls.append("header" if container is not None else "sidebar")

    monkeypatch.setattr(shell, "language_selector", new_selector)
    shell._render_language_selector()
    assert calls == ["header"]
