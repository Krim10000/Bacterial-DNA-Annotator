"""Pruebas offline de ``webapp/runs.py`` (corridas de «Mis análisis»).

Todo se ejecuta sobre ``tmp_path`` como ``out_root``: no se toca ``out_fl/``,
no se usa la red y no se importa Streamlit. Se comprueban:

- la raíz de corridas (``<out_root>/runs`` y la variable ``DNA_OUT_ROOT``);
- identificadores únicos y ordenables por fecha;
- guardar/listar con orden, límite y filtro por tipo; esquema 1 de ``run.json``;
- obtener, última, borrar y buscar por genoma;
- ``record_annotation_run`` con un resultado falso de ``run_in_memory``
  (resumen de stats/capas/cadena, manifiesto, informe e ``outputs``);
- tolerancia a ``run.json`` corrupto (``None`` / lista vacía, nunca excepción).
"""
from __future__ import annotations

import json
import os
import subprocess
import sys
import time
from pathlib import Path

import runs

ROOT = Path(__file__).resolve().parents[1]
WEBAPP = ROOT / "webapp"


def _fake_res(**overrides):
    """Resultado mínimo con la forma de ``pipeline_adapter.run_in_memory``."""
    res = {
        "name": "mi_cepa.fna",
        "genome": "mi_cepa",
        "ok": True,
        "status": "ok",
        "elapsed": 12.5,
        "bp": 4_639_675,
        "gc": 0.5078,
        "coverage": 0.873,
        "stats": {"cds": 4300, "trna": 22, "rrna": 7, "ghost_orfs": 3},
        "candidates": [1, 2, 3],
        "deserts": [{"inicio": 10, "fin": 20}],
        "degraded": [{"layer": "esm", "reason": "sin modelo"}],
        "layer_status": {"cds": "ok", "esm": "not_available"},
        "module_chain": {
            "ok": True,
            "branch": "post_anotacion",
            "staging": "/tmp/staging/mi_cepa",
            "steps": [
                {"module": "labels", "status": "done"},
                {"module": "sigma", "status": "skipped"},
            ],
        },
        "outputs": {
            "gff": Path("/tmp/out/mi_cepa.gff"),
            "report": Path("/tmp/out/mi_cepa_report.md"),
        },
        "report_md": "# Informe\n\nContenido de prueba.\n",
        "manifest": {"module": "annotate", "ok": True},
        "options": {"cds": True, "esm": False},
        "data_root": "/tmp/data",
    }
    res.update(overrides)
    return res


# ---------------------------------------------------------------------------
# Raíz y identificadores
# ---------------------------------------------------------------------------
def test_runs_root_usa_env_y_out_root(tmp_path, monkeypatch):
    monkeypatch.setenv("DNA_OUT_ROOT", str(tmp_path / "salidas"))
    assert runs.runs_root() == tmp_path / "salidas" / "runs"
    assert runs.runs_root(tmp_path) == tmp_path / "runs"


def test_ids_unicos_y_ordenables():
    ids = [runs.new_run_id() for _ in range(50)]
    assert len(set(ids)) == 50
    assert all(i.startswith("run-") for i in ids)
    stamps = [i.split("-", 2)[1] for i in ids]
    assert stamps == sorted(stamps)
    assert runs.new_run_id("otro/prefijo").startswith("otro-prefijo-")


# ---------------------------------------------------------------------------
# Guardar / listar
# ---------------------------------------------------------------------------
def test_save_list_orden_limite_y_kind(tmp_path):
    out_root = tmp_path / "out"
    first = runs.save_run(kind="anotacion", genome="g1", label="Uno",
                          profile="investigacion", report_md="# uno\n",
                          outputs={"gff": Path("/tmp/g1.gff")},
                          options={"cds": True}, out_root=out_root)
    time.sleep(0.002)
    second = runs.save_run(kind="anotacion", genome="g2", label="Dos",
                           profile="estudiante", out_root=out_root)
    time.sleep(0.002)
    third = runs.save_run(kind="modulo", genome="g3", label="Tres",
                          profile="investigacion", out_root=out_root)

    # run.json del esquema 1 en <out_root>/runs/<id>/
    run_dir = out_root / "runs" / first["id"]
    data = json.loads((run_dir / "run.json").read_text(encoding="utf-8"))
    assert data["schema"] == runs.SCHEMA == 1
    assert data["id"] == first["id"]
    assert data["kind"] == "anotacion" and data["genome"] == "g1"
    assert data["label"] == "Uno" and data["profile"] == "investigacion"
    assert data["status"] == "done" and data["elapsed"] == 0.0
    assert data["options"] == {"cds": True}
    assert data["outputs"] == {"gff": "/tmp/g1.gff"}
    assert data["source"] == "subida"
    assert data["created_at"]
    assert data["report_path"] == str(run_dir / "report.md")
    assert (run_dir / "report.md").read_text(encoding="utf-8") == "# uno\n"
    # Sin informe, no se escribe report.md.
    assert not (out_root / "runs" / second["id"] / "report.md").exists()
    assert second["report_path"] == ""

    # Orden: más reciente primero.
    listed = runs.list_runs(out_root=out_root, limit=None)
    assert [r["id"] for r in listed] == [third["id"], second["id"], first["id"]]
    assert [r["genome"] for r in runs.list_runs(out_root=out_root)] == \
        ["g3", "g2", "g1"]
    assert [r["id"] for r in runs.list_runs(out_root=out_root, limit=2)] == \
        [third["id"], second["id"]]
    assert runs.list_runs(out_root=out_root, limit=0) == []
    assert [r["id"] for r in runs.list_runs(out_root=out_root, limit=None,
                                            kind="anotacion")] == \
        [second["id"], first["id"]]
    assert runs.list_runs(out_root=out_root, limit=None, kind="otro") == []


def test_list_runs_sin_corridas_es_vacio(tmp_path):
    assert runs.list_runs(out_root=tmp_path) == []
    assert runs.latest_run(out_root=tmp_path) is None


# ---------------------------------------------------------------------------
# Obtener / última / borrar / buscar
# ---------------------------------------------------------------------------
def test_get_latest_delete_y_find(tmp_path):
    out_root = tmp_path / "out"
    old = runs.save_run(kind="anotacion", genome="Ecoli", out_root=out_root)
    time.sleep(0.002)
    new = runs.save_run(kind="anotacion", genome="mi_cepa", out_root=out_root)

    assert runs.get_run(old["id"], out_root=out_root)["genome"] == "Ecoli"
    assert runs.get_run("no-existe", out_root=out_root) is None
    # Un id con separadores no puede escapar de runs/.
    assert runs.get_run("../fuera", out_root=out_root) is None
    assert runs.get_run("", out_root=out_root) is None

    assert runs.latest_run(out_root=out_root)["id"] == new["id"]

    # Búsqueda por genoma: sin distinguir mayúsculas ni espacios.
    assert runs.find_run_for_genome("ecoli", out_root=out_root)["id"] == old["id"]
    assert runs.find_run_for_genome("  mi_cepa ", out_root=out_root)["id"] == \
        new["id"]
    assert runs.find_run_for_genome("no_existe", out_root=out_root) is None
    assert runs.find_run_for_genome("", out_root=out_root) is None

    assert runs.delete_run(old["id"], out_root=out_root) is True
    assert runs.get_run(old["id"], out_root=out_root) is None
    assert runs.delete_run(old["id"], out_root=out_root) is False
    assert runs.delete_run("no-existe", out_root=out_root) is False
    assert runs.delete_run("../fuera", out_root=out_root) is False
    assert [r["id"] for r in runs.list_runs(out_root=out_root)] == [new["id"]]


# ---------------------------------------------------------------------------
# record_annotation_run
# ---------------------------------------------------------------------------
def test_record_annotation_run_resume_el_resultado(tmp_path):
    out_root = tmp_path / "out"
    record = runs.record_annotation_run(
        _fake_res(), profile="estudiante", out_root=out_root)

    assert record["kind"] == "anotacion"
    assert record["genome"] == "mi_cepa"
    assert record["label"] == "mi_cepa.fna"
    assert record["profile"] == "estudiante"
    assert record["status"] == "done"
    assert record["elapsed"] == 12.5  # tomado del resultado si no se pasa
    assert record["source"] == "subida"
    assert record["data_root"] == "/tmp/data"
    assert record["options"] == {"cds": True, "esm": False}
    assert record["outputs"] == {
        "gff": "/tmp/out/mi_cepa.gff",
        "report": "/tmp/out/mi_cepa_report.md",
    }
    assert record["manifest"] == {"module": "annotate", "ok": True}

    summary = record["summary"]
    assert summary["stats"]["cds"] == 4300
    assert summary["bp"] == 4_639_675
    assert summary["gc"] == 0.5078
    assert summary["coverage"] == 0.873
    assert summary["n_candidates"] == 3
    assert summary["n_deserts"] == 1
    assert summary["n_degraded"] == 1
    assert summary["layer_status"] == {"cds": "ok", "esm": "not_available"}
    # La cadena de módulos se resume: pasos y estados, no el payload entero.
    chain = summary["module_chain"]
    assert chain["n_steps"] == 2
    assert chain["states"] == {"done": 1, "skipped": 1}
    assert chain["branch"] == "post_anotacion"
    assert "steps" not in chain

    # El informe se persiste junto al run.json.
    assert record["report_path"]
    assert Path(record["report_path"]).read_text(encoding="utf-8") == \
        "# Informe\n\nContenido de prueba.\n"
    stored = runs.get_run(record["id"], out_root=out_root)
    assert stored is not None
    assert stored["summary"]["stats"]["cds"] == 4300
    assert stored["report_path"] == record["report_path"]


def test_record_annotation_run_opciones_y_estados(tmp_path):
    out_root = tmp_path / "out"
    # elapsed/report_md explícitos mandan sobre los del resultado.
    record = runs.record_annotation_run(
        _fake_res(), profile="investigacion", elapsed=3.0,
        report_md="# informe explícito\n", out_root=out_root)
    assert record["elapsed"] == 3.0
    assert Path(record["report_path"]).read_text(encoding="utf-8") == \
        "# informe explícito\n"

    # Manifiesto anidado en module_chain si no viene en res["manifest"].
    res = _fake_res()
    del res["manifest"]
    res["module_chain"]["manifest"] = {"module": "cadena", "ok": True}
    nested = runs.record_annotation_run(res, profile="investigacion",
                                        out_root=out_root)
    assert nested["manifest"] == {"module": "cadena", "ok": True}

    # La demo se marca como tal; un fallo se guarda como error.
    demo = runs.record_annotation_run(
        _fake_res(genome="demo", name="demo"), profile="estudiante",
        out_root=out_root)
    assert demo["source"] == "demo"
    failed = runs.record_annotation_run(
        _fake_res(ok=False, status="error"), profile="investigacion",
        out_root=out_root)
    assert failed["status"] == "error"


def test_record_annotation_run_sin_informe_ni_manifiesto(tmp_path):
    out_root = tmp_path / "out"
    res = _fake_res(report_md="", manifest={}, module_chain={},
                    outputs={}, stats={})
    record = runs.record_annotation_run(res, profile="investigacion",
                                        out_root=out_root)
    assert record["report_path"] == ""
    assert record["manifest"] == {}
    assert record["outputs"] == {}
    assert record["summary"]["module_chain"] == {}
    assert record["summary"]["stats"] == {}


# ---------------------------------------------------------------------------
# Robustez
# ---------------------------------------------------------------------------
def test_json_corrupto_se_tolera(tmp_path):
    out_root = tmp_path / "out"
    valid = runs.save_run(kind="anotacion", genome="bueno", out_root=out_root)

    corrupt = out_root / "runs" / "run-corrupto"
    corrupt.mkdir(parents=True)
    (corrupt / "run.json").write_text("{esto no es json", encoding="utf-8")

    lista = out_root / "runs" / "run-lista"
    lista.mkdir(parents=True)
    (lista / "run.json").write_text("[]", encoding="utf-8")  # JSON no-dict

    sin_json = out_root / "runs" / "run-sin-json"
    sin_json.mkdir(parents=True)

    assert runs.get_run("run-corrupto", out_root=out_root) is None
    assert runs.get_run("run-lista", out_root=out_root) is None
    assert runs.get_run("run-sin-json", out_root=out_root) is None
    assert [r["id"] for r in runs.list_runs(out_root=out_root, limit=None)] == \
        [valid["id"]]
    assert runs.latest_run(out_root=out_root)["id"] == valid["id"]
    assert runs.find_run_for_genome("bueno", out_root=out_root)["id"] == \
        valid["id"]


def test_falta_run_json_se_respeta(tmp_path):
    out_root = tmp_path / "out"
    (out_root / "runs" / "run-vacio").mkdir(parents=True)
    assert runs.list_runs(out_root=out_root) == []
    assert runs.latest_run(out_root=out_root) is None


# ---------------------------------------------------------------------------
# Sin Streamlit
# ---------------------------------------------------------------------------
def test_runs_no_importa_streamlit():
    code = ("import sys\n"
            "import runs\n"
            "assert 'streamlit' not in sys.modules, "
            "'runs.py no debe importar Streamlit'\n")
    env = dict(os.environ, PYTHONPATH=str(WEBAPP))
    proc = subprocess.run([sys.executable, "-c", code], cwd=str(ROOT),
                          env=env, capture_output=True, text=True)
    assert proc.returncode == 0, proc.stderr
