"""Página local de sesiones de usabilidad (Sistema → Usabilidad)."""
from __future__ import annotations

import json
from pathlib import Path

import pytest

import usability_view


def test_sus_score_reference_values():
    assert usability_view.sus_score([5, 1, 5, 1, 5, 1, 5, 1, 5, 1]) == 100.0
    assert usability_view.sus_score([5] * 10) == 50.0
    assert usability_view.sus_score([1] * 10) == 50.0
    with pytest.raises(ValueError):
        usability_view.sus_score([5] * 9)


def test_session_record_and_save_list_csv(tmp_path):
    record = usability_view.session_record(
        profile="estudiante", tasks=["E1", "E2"],
        sus=[5, 1, 5, 1, 5, 1, 5, 1, 5, 1],
        comments="bien", times="E1 40s", errors="ninguno", version="2.7.0")
    assert record["sus"] == 100.0
    assert record["tasks_done"] == ["E1", "E2"]
    path = usability_view.save_session(tmp_path, record)
    assert path.is_file() and path.parent.name == "usability"
    stored = json.loads(path.read_text(encoding="utf-8"))
    assert stored["profile"] == "estudiante"
    rows = usability_view.list_sessions(tmp_path)
    assert len(rows) == 1 and rows[0]["sus"] == 100.0
    csv_text = usability_view.sessions_csv(rows)
    assert "created_at" in csv_text and "E1;E2" in csv_text
    # Corrupto: se ignora.
    (usability_view.sessions_root(tmp_path) / "session_bad.json").write_text(
        "{no-json", encoding="utf-8")
    assert len(usability_view.list_sessions(tmp_path)) == 1


def test_usability_page_renders():
    import sys

    pytest.importorskip("streamlit")
    from streamlit.testing.v1 import AppTest

    root = Path(__file__).resolve().parents[1]
    webapp = root / "webapp"
    if str(webapp) not in sys.path:
        sys.path.insert(0, str(webapp))
    at = AppTest.from_file(str(webapp / "app.py"), default_timeout=180)
    at.session_state["perfil"] = "investigacion"
    at.session_state["mode_key"] = "usabilidad"
    at.run()
    assert not list(at.exception)
    assert any("usabilidad" in str(m.value).lower() for m in at.markdown)
    keys = {getattr(button, "key", "") for button in at.button}
    assert "usab_save" in keys
