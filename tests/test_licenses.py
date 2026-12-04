"""Aceptación de términos y descarga de bases con licencia."""
from __future__ import annotations

import json
from pathlib import Path

import pytest

from webapp import licenses, status_view


def test_sources_registry_has_expected_bases():
    ids = {source.id for source in licenses.SOURCES}
    assert {"regulondb", "kegg", "bsgatlas", "string", "prodoric",
            "dbtbs", "batter", "doric", "regprecise"} <= ids
    regulondb = licenses.source("regulondb")
    assert regulondb is not None and regulondb.automated
    assert regulondb.command()[1].endswith("regulondb_gt.py")
    assert "--fetch" in regulondb.command()
    doric = licenses.source("doric")
    assert doric is not None and not doric.automated
    assert doric.portal_url.startswith("http")
    assert licenses.source("no-existe") is None
    for item in licenses.SOURCES:
        assert item.scope, item.id
        assert item.downloads, item.id


def test_acceptance_requires_explicit_record_and_invalidates_on_change(tmp_path):
    source = licenses.source("regulondb")
    assert licenses.accepted(source, tmp_path) is False
    record = licenses.record_acceptance(source, tmp_path)
    assert licenses.accepted(source, tmp_path) is True
    path = licenses.acceptances_path(tmp_path)
    data = json.loads(path.read_text(encoding="utf-8"))
    assert data["regulondb"]["text_hash"] == source.text_hash()
    assert data["regulondb"]["accepted_at"]
    assert len(licenses.acceptance_rows(tmp_path)) == 1
    # Si cambia el texto/hash aceptado, la aceptación deja de valer.
    data["regulondb"]["text_hash"] = "viejo"
    path.write_text(json.dumps(data), encoding="utf-8")
    assert licenses.accepted(source, tmp_path) is False


def test_record_unknown_source_raises(tmp_path):
    with pytest.raises(ValueError):
        licenses.record_acceptance("no-existe", tmp_path)


def test_launch_automated_opens_terminal_and_portal_only_returns_url(
        monkeypatch, tmp_path):
    from webapp import repair

    calls = {}

    def fake_open(action, project_root=None):
        calls["command"] = action.command
        return {"ok": True, "launched": True, "terminal": "xterm",
                "command": ["xterm"], "output": "terminal abierta"}

    monkeypatch.setattr(repair, "open_in_terminal", fake_open)
    outcome = status_view._launch_licensed_source(
        licenses.source("regulondb"), tmp_path)
    assert outcome["launched"] is True
    assert any("regulondb_gt.py" in part for part in calls["command"])

    outcome = status_view._launch_licensed_source(
        licenses.source("doric"), tmp_path)
    assert outcome["ok"] is True and outcome["portal"]
    assert not outcome["command"]


def test_status_page_shows_license_buttons():
    import sys

    pytest.importorskip("streamlit")
    from streamlit.testing.v1 import AppTest

    root = Path(__file__).resolve().parents[1]
    webapp = root / "webapp"
    if str(webapp) not in sys.path:
        sys.path.insert(0, str(webapp))
    at = AppTest.from_file(str(webapp / "app.py"), default_timeout=180)
    at.session_state["perfil"] = "investigacion"
    at.session_state["mode_key"] = "status"
    at.run()
    assert not list(at.exception)
    keys = {getattr(button, "key", "") for button in at.button}
    assert any(key.startswith("license_open_") for key in keys)
    assert any(key == "status_kegg" for key in keys)
    # Abre la ventana modal de términos de una base automatizable.
    dialog_button = next(button for button in at.button
                         if getattr(button, "key", "") ==
                         "license_open_regulondb")
    dialog_button.click()
    at.run()
    assert not list(at.exception)
    dialog_keys = {getattr(button, "key", "") for button in at.button}
    assert "license_confirm_regulondb" in dialog_keys
    assert any("He leído y acepto" in str(box.label) for box in at.checkbox)
