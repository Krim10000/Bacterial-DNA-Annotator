"""Módulo y GUI de convergencia catalítica."""
from __future__ import annotations

from pathlib import Path

from webapp import convergence as CV


def test_start_scan_construye_job(monkeypatch, tmp_path):
    calls = {}

    def fake_start(command, folder, **kwargs):
        calls["command"] = command
        calls["kwargs"] = kwargs
        return {"id": "c", "pid": 1, "log": str(tmp_path / "log"),
                "job_json": str(tmp_path / "job.json"),
                "out_root": str(folder)}

    monkeypatch.setattr(CV.fold_jobs, "start_process", fake_start)
    job = CV.start_scan(tmp_path, identity=0.3)
    assert job["id"] == "c"
    assert calls["kwargs"]["label"] == "convergence"
    assert calls["kwargs"]["summary_name"] == "convergence_summary.json"
    assert "--identity" in calls["command"]
    assert "0.3" in calls["command"]


def test_load_results_vacio(tmp_path):
    assert CV.load_results(tmp_path)["rows"] == []


def test_pagina_tiene_boton_convergencia():
    import pytest
    pytest.importorskip("streamlit")
    from streamlit.testing.v1 import AppTest

    root = Path(__file__).resolve().parents[1]
    at = AppTest.from_file(str(root / "webapp" / "app.py"),
                           default_timeout=180)
    at.session_state["perfil"] = "investigacion"
    at.session_state["mode_key"] = "plegado_local"
    at.run()
    assert not list(at.exception)
    keys = {getattr(button, "key", "") for button in at.button}
    assert "fe_convergence_start" in keys


def test_workers_por_defecto_en_serie():
    from pathlib import Path
    from streamlit.testing.v1 import AppTest

    root = Path(__file__).resolve().parents[1]
    at = AppTest.from_file(str(root / "webapp" / "app.py"),
                           default_timeout=180)
    at.session_state["perfil"] = "investigacion"
    at.session_state["mode_key"] = "plegado_local"
    at.run()
    widget = next((w for w in at.number_input
                   if getattr(w, "key", "") == "fe_batch_workers"), None)
    assert widget is not None and int(widget.value) == 1
