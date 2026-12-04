"""Consola/cola de plegado en segundo plano."""
from __future__ import annotations

import json
from pathlib import Path

from webapp import fold_jobs


def test_progress_lee_log_y_summary(tmp_path):
    log = tmp_path / "log.txt"
    log.write_text(
        "cola: 2 proteínas\n"
        "[1/2] A (98 aa)…\n  ✅ 57.8 · /tmp/A.pdb\n"
        "[2/2] B (100 aa)…\n  ✅ 60.0 · /tmp/B.pdb\n"
        "terminado: 2/2 plegadas\n", encoding="utf-8")
    job = {"pid": 999999, "n": 2, "log": str(log),
           "out_root": str(tmp_path / "results")}
    (tmp_path / "results").mkdir()
    (tmp_path / "results" / "batch_summary.json").write_text(
        json.dumps({"n": 2, "done": 2}), encoding="utf-8")
    data = fold_jobs.progress(job)
    assert data["current"] == 2 and data["total"] == 2
    assert data["status"] == "done"
    assert data["final_line"].startswith("terminado: 2/2")


def test_progress_sin_log_es_stopped(tmp_path):
    job = {"pid": 999999, "n": 1, "log": str(tmp_path / "none.log"),
           "out_root": str(tmp_path / "results")}
    data = fold_jobs.progress(job)
    assert data["status"] == "stopped"
    assert data["log"] == []


def test_latest_job_roundtrip(tmp_path):
    folder = tmp_path / "queue"
    folder.mkdir()
    job = {"id": "x", "status": "running"}
    (folder / "latest.json").write_text(json.dumps(job), encoding="utf-8")
    assert fold_jobs.latest_job(folder) == job


def test_start_batch_ejecuta_script_y_deja_log(monkeypatch, tmp_path):
    import sys
    import time

    fake = tmp_path / "fake_fold_batch.py"
    fake.write_text(
        "import json, pathlib, sys\n"
        "out=pathlib.Path(sys.argv[sys.argv.index('--out-root')+1])\n"
        "out.mkdir(parents=True, exist_ok=True)\n"
        "print('cola: 1 proteínas', flush=True)\n"
        "print('[1/1] P1 (98 aa)…', flush=True)\n"
        "print('  ✅ 70.0 · /tmp/P1.pdb', flush=True)\n"
        "print('terminado: 1/1 plegadas', flush=True)\n"
        "(out/'batch_summary.json').write_text(json.dumps({'n':1,'done':1}))\n",
        encoding="utf-8")
    monkeypatch.setattr(fold_jobs, "BATCH_SCRIPT", fake)
    monkeypatch.setattr(fold_jobs, "LOCK_PATH", tmp_path / "heavy.lock")
    rows = [{"protein_id": "P1", "sequence": "M" * 98}]
    job = fold_jobs.start_batch(rows, tmp_path / "queue")
    for _ in range(600):
        status = fold_jobs.progress(job)
        if status["status"] != "running":
            break
        time.sleep(0.05)
    status = fold_jobs.progress(job)
    assert status["status"] == "done"
    assert status["current"] == 1 and status["total"] == 1
    assert any("terminado" in line for line in status["log"])


def test_analysis_job_escribe_spec_y_un_solo_comando(monkeypatch, tmp_path):
    from webapp import analysis_jobs as AJ

    calls = {}

    def fake_start(command, folder, **kwargs):
        calls["command"] = command
        calls["kwargs"] = kwargs
        return {"id": "a", "pid": 1, "log": str(tmp_path / "log"),
                "job_json": str(tmp_path / "job.json"), "out_root": str(folder)}

    monkeypatch.setattr(AJ.fold_jobs, "start_process", fake_start)
    rows = [{"protein_id": "P1", "sequence": "M" * 80, "length": 80,
             "genome": "G"}]
    job = AJ.start_analysis(rows, ["pockets", "function"], workers=4,
                            auto_fold=True, data_root=tmp_path,
                            out_root=tmp_path)
    assert job["tools"] == ["pockets", "function"]
    assert job["workers"] == 4
    spec = json.loads(Path(job["spec"]).read_text(encoding="utf-8"))
    assert spec["proteins"][0]["protein_id"] == "P1"
    assert spec["auto_fold"] is True
    assert calls["command"][0].endswith("python")
    assert calls["kwargs"]["summary_name"] == "analysis_summary.json"


def test_lock_global_bloquea_segundo_trabajo(monkeypatch, tmp_path):
    import os

    import pytest

    monkeypatch.setattr(fold_jobs, "LOCK_PATH", tmp_path / "heavy.lock")
    monkeypatch.setattr(fold_jobs, "_alive", lambda pid: True)
    fold_jobs.LOCK_PATH.write_text(json.dumps({
        "pid": os.getpid(), "label": "analysis",
    }), encoding="utf-8")
    with pytest.raises(RuntimeError, match="trabajo pesado"):
        fold_jobs.start_process(["python", "scripts/analyze_batch.py"],
                                tmp_path / "queue")


def test_lock_obsoleto_se_limpia(monkeypatch, tmp_path):
    monkeypatch.setattr(fold_jobs, "LOCK_PATH", tmp_path / "heavy.lock")
    monkeypatch.setattr(fold_jobs, "_alive", lambda pid: False)
    fold_jobs.LOCK_PATH.write_text(json.dumps({
        "pid": 999999, "label": "analysis",
    }), encoding="utf-8")
    assert fold_jobs.active_job() == {}
    assert not fold_jobs.LOCK_PATH.exists()
