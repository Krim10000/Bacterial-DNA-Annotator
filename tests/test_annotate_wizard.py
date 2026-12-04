"""Pruebas del wizard de «Analizar FASTA» (``webapp/annotate_wizard.py``).

Cubren, sin ejecutar el pipeline real ni descargar nada:

- los helpers puros ``demo_files``, ``options_for``, ``persist_staged`` y
  ``progress_summary`` (con directorios temporales de verdad);
- el flujo completo de ``render`` en un ``Streamlit AppTest`` con
  ``run_in_memory``/``run_chain``/``runs``/``context`` simulados: subir un
  FASTA, elegir profundidad de Estudiante, anotar, persistir staging, abrir el
  contexto y devolver el resultado;
- el camino de fallo (sin contexto ni corrida falsa) y el botón «Reintentar»;
- el paso 2 de Investigación (presets, casillas, parámetros y «personalizado»);
- el modo demo del paso 1 y el reinicio con «Empezar de nuevo».
"""
from __future__ import annotations

import sys
import tempfile
from pathlib import Path
from types import SimpleNamespace

import pytest

ROOT = Path(__file__).resolve().parents[1]
WEBAPP = ROOT / "webapp"
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
if str(WEBAPP) not in sys.path:
    sys.path.insert(0, str(WEBAPP))

import annotate_wizard  # noqa: E402
import context  # noqa: E402
import module_pipeline  # noqa: E402
import pipeline_adapter  # noqa: E402

try:  # pragma: no cover - Streamlit es dependencia de la GUI
    from streamlit.testing.v1 import AppTest
except Exception:  # pragma: no cover
    AppTest = None

requires_apptest = pytest.mark.skipif(
    AppTest is None, reason="streamlit.testing no disponible")


def _state(at, key, default=None):
    """Lee session_state de AppTest de forma compatible con Streamlit >=1.57."""
    try:
        return at.session_state[key]
    except (KeyError, AttributeError):
        return default

_PRELUDE = (
    "import sys\n"
    f"sys.path.insert(0, {str(WEBAPP)!r})\n"
    "import streamlit as st\n"
    "import annotate_wizard\n"
)


# ---------------------------------------------------------------------------
# demo_files
# ---------------------------------------------------------------------------
def test_demo_files_existen_en_el_repo():
    paths = annotate_wizard.demo_files()
    names = [path.name for path in paths]
    assert names == ["demo.fna", "demo1b.fna"]
    assert all(path.is_file() and path.stat().st_size > 0 for path in paths)
    assert all(path.parent == WEBAPP / "samples" for path in paths)


# ---------------------------------------------------------------------------
# options_for
# ---------------------------------------------------------------------------
def test_options_for_parte_de_default_options_y_preset():
    opts = annotate_wizard.options_for()
    assert opts["cds"] is True
    assert opts["metabolic"] is False
    assert opts["min_region_len"] == 150
    assert opts["min_aa"] == 60
    assert opts["derived_chain"] is True
    for key in pipeline_adapter.DEFAULT_OPTIONS:
        assert key in opts, key


def test_options_for_preset_completo_activa_metabolismo():
    assert annotate_wizard.options_for(
        "investigacion", "completo")["metabolic"] is True
    assert annotate_wizard.options_for(
        "estudiante", "completo")["metabolic"] is True
    assert annotate_wizard.options_for(
        "investigacion", "guiado")["metabolic"] is False


def test_options_for_estudiante_solo_acepta_presets_conocidos():
    # Un preset arbitrario cae a guiado y no inventa claves.
    opts = annotate_wizard.options_for("estudiante", "personalizado")
    assert opts["metabolic"] is False
    assert opts["cds"] is True
    # Investigación sí admite personalizado (= guiado + overrides).
    custom = annotate_wizard.options_for("investigacion", "personalizado")
    assert custom["metabolic"] is False


def test_options_for_overrides_validan_claves_y_tipos():
    opts = annotate_wizard.options_for(
        "investigacion", "guiado",
        {"cds": 0, "min_region_len": "320", "nope": True,
         "derived_chain": False, "esm": False, "esm_top": 50})
    assert opts["cds"] is False
    assert opts["min_region_len"] == 320
    assert "nope" not in opts
    assert opts["derived_chain"] is False
    assert opts["esm_top"] == 0  # ESM apagado => no puntúa nada
    # Valores no numéricos caen al default en lugar de lanzar.
    assert annotate_wizard.options_for(
        "investigacion", "guiado", {"min_aa": "no"})["min_aa"] == 60


def test_options_for_no_muta_los_defaults():
    before_defaults = dict(pipeline_adapter.DEFAULT_OPTIONS)
    before_presets = {name: dict(values)
                      for name, values in annotate_wizard.persona.PRESETS.items()}
    annotate_wizard.options_for("investigacion", "completo",
                                {"cds": False, "min_aa": 1})
    assert pipeline_adapter.DEFAULT_OPTIONS == before_defaults
    assert annotate_wizard.persona.PRESETS == before_presets


# ---------------------------------------------------------------------------
# persist_staged
# ---------------------------------------------------------------------------
def _res_minimo(genome: str = "demo") -> dict:
    return {
        "genome": genome, "gff": "", "sequences": {},
        "proteins_fasta": "", "features": [],
        "regulation": {"rows": [], "promoter_rows": []},
        "functional": {"hits": {}},
    }


def _tmp_stage(out_root: Path, prefix: str = "dna_stage_demo_") -> Path:
    return Path(tempfile.mkdtemp(prefix=prefix, dir=out_root))


def test_persist_staged_mueve_el_temporal_al_destino(tmp_path: Path):
    out_root = tmp_path / "out"
    out_root.mkdir()
    data_root = tmp_path / "data"
    data_root.mkdir()
    source = _tmp_stage(out_root)
    (source / "marca.txt").write_text("hola", encoding="utf-8")

    target = annotate_wizard.persist_staged(
        _res_minimo("demo"), {"staging": str(source)}, data_root, out_root)

    assert target == out_root / "genomas" / "demo" / "data"
    assert (target / "marca.txt").read_text(encoding="utf-8") == "hola"
    assert not source.exists()


def test_persist_staged_conserva_el_destino_existente(tmp_path: Path):
    out_root = tmp_path / "out"
    out_root.mkdir()
    data_root = tmp_path / "data"
    data_root.mkdir()
    target = out_root / "genomas" / "demo" / "data"
    target.mkdir(parents=True)
    (target / "bueno.txt").write_text("no pisar", encoding="utf-8")
    source = _tmp_stage(out_root)
    (source / "nuevo.txt").write_text("temporal", encoding="utf-8")

    result = annotate_wizard.persist_staged(
        _res_minimo("demo"), {"staging": str(source)}, data_root, out_root)

    assert result == target
    assert (target / "bueno.txt").read_text(encoding="utf-8") == "no pisar"
    assert not (target / "nuevo.txt").exists()
    assert not source.exists()


def test_persist_staged_sin_reporte_construye_staging(tmp_path: Path):
    out_root = tmp_path / "out"
    data_root = tmp_path / "data"
    data_root.mkdir()
    res = {
        "genome": "demo", "gff": "##gff-version 3\n",
        "sequences": {"c1": "ATGAAATAA"},
        "proteins_fasta": ">p1\nMK\n",
        "features": [{"id": "p1", "type": "CDS", "contig": "c1", "start": 1,
                      "end": 9, "strand": "+"}],
        "regulation": {"rows": [], "promoter_rows": []},
        "functional": {"hits": {}},
    }
    target = annotate_wizard.persist_staged(res, None, data_root, out_root)

    assert target == out_root / "genomas" / "demo" / "data"
    assert (target / "annotations_ab_initio" / "demo" / "proteins.faa").exists()
    assert (target / "regulation" / "demo" / "genes.tsv").exists()


def test_persist_staged_reporte_inexistente_construye_staging(tmp_path: Path):
    out_root = tmp_path / "out"
    out_root.mkdir()
    data_root = tmp_path / "data"
    data_root.mkdir()
    report = {"staging": str(out_root / "no-existe")}
    target = annotate_wizard.persist_staged(
        _res_minimo("demo"), report, data_root, out_root)
    assert (target / "annotations").is_dir()


def test_persist_staged_sanea_el_nombre_del_genoma(tmp_path: Path):
    out_root = tmp_path / "out"
    out_root.mkdir()
    data_root = tmp_path / "data"
    data_root.mkdir()
    source = _tmp_stage(out_root, prefix="dna_stage_evil_")
    target = annotate_wizard.persist_staged(
        _res_minimo("../../evil"), {"staging": str(source)}, data_root, out_root)
    assert target.resolve().is_relative_to(out_root.resolve())
    assert target.parent.name == "....evil"
    assert target.name == "data"


# ---------------------------------------------------------------------------
# progress_summary
# ---------------------------------------------------------------------------
def _res_con_capas() -> dict:
    return {
        "genome": "demo", "ok": True, "coverage": 0.9, "bp": 5000,
        "contigs": 2, "elapsed": 1.5,
        "layer_status": {
            "ncrna": "ok", "functional": "not_available",
            "regulation": "ok", "tss_tts": "available",
            "metabolic": "disabled",
        },
        "functional": {"ok": False, "status": "not_available",
                       "reason": "falta data/db/swissprot.dmnd"},
        "metabolic_status": {"ok": False, "status": "disabled",
                             "reason": "metabolismo desactivado"},
    }


def test_progress_summary_cuenta_capas_ok_y_omitidas():
    summary = annotate_wizard.progress_summary(_res_con_capas())
    assert summary["layers_ok"] == 3
    assert summary["layers_omitted"] == 2
    assert summary["layers_total"] == 5
    assert set(summary["omitted_layers"]) == {"functional", "metabolic"}
    assert summary["coverage"] == pytest.approx(0.9)
    assert summary["bp"] == 5000
    assert summary["genome"] == "demo"


def test_progress_summary_cuenta_pasos_de_la_cadena():
    chain = {"ok": False, "steps": [
        {"module": "protein_cost", "status": "done"},
        {"module": "go_mf_cc", "status": "done"},
        {"module": "metabolism", "status": "skipped"},
        {"module": "sigma", "status": "error"},
    ]}
    summary = annotate_wizard.progress_summary(_res_con_capas(), chain)
    assert summary["steps_total"] == 4
    assert summary["steps_done"] == 2
    assert summary["steps_skipped"] == 1
    assert summary["steps_error"] == 1
    assert summary["chain_ok"] is False


def test_progress_summary_sin_layer_status_usa_los_registros():
    res = {
        "genome": "x",
        "ncrna": {"ok": True, "status": "ok"},
        "domains": {"ok": False, "status": "not_available",
                    "reason": "requiere anotación funcional"},
        "metabolic": None,
    }
    summary = annotate_wizard.progress_summary(res)
    assert summary["layers_ok"] == 1
    assert summary["layers_omitted"] == 1
    assert "domains" in summary["omitted_layers"]


def test_progress_summary_tolera_resultados_vacios():
    summary = annotate_wizard.progress_summary({})
    assert summary["layers_total"] == 0
    assert summary["steps_total"] == 0
    assert summary["coverage"] == 0.0
    vacio = annotate_wizard.progress_summary({}, None)
    assert vacio["chain_ok"] is None


# ---------------------------------------------------------------------------
# AppTest: pipeline simulado (sin binarios ni descargas)
# ---------------------------------------------------------------------------
def _fake_res(name: str = "demo.fna", *, ok: bool = True) -> dict:
    return {
        "name": name, "genome": "demo", "ok": ok, "status": "ok" if ok else "error",
        "error": "" if ok else "FASTA inválido",
        "bp": 5000, "gc": 0.5, "coverage": 0.9, "contigs": 2,
        "stats": {"cds": 10, "trna": 2, "rrna": 1},
        "features": [], "proteins": [], "sequences": {"c1": "ACGT"},
        "candidates": [], "deserts": [], "gff": "##gff-version 3\n",
        "proteins_fasta": "", "report_md": "# informe", "outputs": {},
        "degraded": [], "elapsed": 0.25,
        "layer_status": {"ncrna": "ok", "functional": "not_available",
                         "regulation": "ok", "metabolic": "disabled"},
        "ncrna": {"ok": True, "status": "ok"},
        "functional": {"ok": False, "status": "not_available",
                       "reason": "falta db"},
        "regulation": {"ok": True, "status": "ok"},
        "metabolic": None,
        "tss_tts": {"ok": True, "status": "available"},
    }


def _install_fakes(monkeypatch, *, ok: bool = True) -> dict:
    """Monkeypatchea pipeline, cadena, staging, corridas y contexto."""
    calls: dict = {"run": [], "chain": [], "persist": [], "context": [],
                   "runs": []}

    def fake_run(name, data, outdir, data_root, options=None, threads=4):
        calls["run"].append({
            "name": name, "data": bytes(data), "outdir": str(outdir),
            "data_root": str(data_root), "options": dict(options or {}),
            "threads": threads,
        })
        return _fake_res(name, ok=ok)

    def fake_chain(res, data_root, out_root, *, include_metabolism=False,
                   only=None):
        calls["chain"].append({"genome": res.get("genome"),
                               "include_metabolism": include_metabolism})
        return {"ok": True, "staging": str(Path(out_root) / "tmp_chain"),
                "steps": [{"module": "protein_cost", "status": "done"},
                          {"module": "metabolism", "status": "skipped"}]}

    def fake_persist(res, report, data_root, out_root):
        target = Path(out_root) / "genomas" / str(res.get("genome")) / "data"
        calls["persist"].append({"report": report, "target": str(target)})
        return target

    def fake_context(genome, **kwargs):
        calls["context"].append((genome, kwargs))
        return SimpleNamespace(genome=genome)

    class FakeRuns:
        @staticmethod
        def record_annotation_run(res, **kwargs):
            calls["runs"].append({"genome": res.get("genome"), **kwargs})
            return {"id": "run-1", "run_path": "/tmp/run-1/run.json"}

    monkeypatch.setattr(pipeline_adapter, "run_in_memory", fake_run)
    monkeypatch.setattr(module_pipeline, "run_chain", fake_chain)
    monkeypatch.setattr(annotate_wizard, "persist_staged", fake_persist)
    monkeypatch.setattr(annotate_wizard, "runs_registry", FakeRuns)
    monkeypatch.setattr(context, "set_context", fake_context)
    return calls


def _app(script: str):
    return AppTest.from_string(_PRELUDE + script, default_timeout=120)


@requires_apptest
def test_render_flujo_estudiante_anota_y_abre_contexto(monkeypatch, tmp_path):
    calls = _install_fakes(monkeypatch)
    data_root = tmp_path / "data"
    data_root.mkdir()
    out_root = tmp_path / "out"
    out_root.mkdir()
    script = (
        "if 'perfil' not in st.session_state:\n"
        "    st.session_state['perfil'] = 'estudiante'\n"
        "def _nav(page):\n"
        "    st.session_state.setdefault('_nav', []).append(page)\n"
        f"st.session_state['_out'] = annotate_wizard.render("
        f"{str(data_root)!r}, {str(out_root)!r}, navigate=_nav)\n"
    )
    at = _app(script).run()
    assert not at.exception
    at.file_uploader[0].set_value(
        ("demo.fna", b">c1\nACGTACGT\n", "text/plain")).run()
    at.button(key="annotate_next1").click().run()
    assert not at.exception
    radio = at.radio(key="annotate_preset_student")
    assert len(radio.options) == 2
    assert "Análisis guiado (recomendado)" in radio.options
    assert "Análisis completo" in radio.options
    assert radio.value == "guiado"
    assert at.session_state["annotate_step"] == 2
    # El perfil estudiante no muestra parámetros ni casillas.
    assert len(at.checkbox) == 0
    assert len(at.number_input) == 0

    at.button(key="annotate_run").click().run()
    assert not at.exception
    out = at.session_state["_out"]
    assert out is not None and out["genome"] == "demo"
    assert len(calls["run"]) == 1
    assert calls["run"][0]["name"] == "demo.fna"
    assert calls["run"][0]["threads"] == 4
    assert calls["run"][0]["options"]["derived_chain"] is True
    assert len(calls["chain"]) == 1
    assert calls["chain"][0]["include_metabolism"] is False
    assert len(calls["persist"]) == 1
    assert calls["persist"][0]["target"].endswith("/genomas/demo/data")
    assert len(calls["runs"]) == 1
    assert calls["runs"][0]["profile"] == "estudiante"
    assert calls["runs"][0]["data_root"].endswith("/genomas/demo/data")
    genome, kwargs = calls["context"][0]
    assert genome == "demo"
    assert kwargs["origin"] == "demo"
    assert kwargs["run_id"] == "run-1"
    assert kwargs["data_root"].endswith("/genomas/demo/data")
    assert at.session_state["last_annotation_result"]["genome"] == "demo"
    assert at.session_state["last_annotation_run"]["id"] == "run-1"
    assert at.session_state["annotate_finished"] is True
    labels = [metric.label for metric in at.metric]
    assert "Genoma" in labels and "Capas ok" in labels
    assert any(button.key == "annotate_view_result" for button in at.button)

    # «Ir al resumen» delega en el navigate del shell y fuerza el rerun.
    at.button(key="annotate_go_summary").click().run()
    assert not at.exception
    assert "resumen" in _state(at, "_nav", [])


@requires_apptest
def test_render_fallo_no_crea_contexto_y_permite_reintentar(monkeypatch,
                                                            tmp_path):
    calls = _install_fakes(monkeypatch, ok=False)
    data_root = tmp_path / "data"
    data_root.mkdir()
    out_root = tmp_path / "out"
    out_root.mkdir()
    script = (
        "if 'perfil' not in st.session_state:\n"
        "    st.session_state['perfil'] = 'estudiante'\n"
        f"st.session_state['_out'] = annotate_wizard.render("
        f"{str(data_root)!r}, {str(out_root)!r})\n"
    )
    at = _app(script)
    at.session_state["annotate_step"] = 3
    at.session_state["annotate_source"] = "subida"
    at.session_state["annotate_input"] = [("demo.fna", b">c1\nACGT\n")]
    at.session_state["annotate_options"] = annotate_wizard.options_for(
        "estudiante", "guiado")
    at = at.run()
    assert not at.exception
    assert at.session_state["_out"] is None
    assert at.session_state["annotate_finished"] is True
    assert calls["context"] == []
    assert calls["runs"] == []
    assert calls["persist"] == []
    assert any("No se pudo anotar" in error.value for error in at.error)
    assert any(button.key == "annotate_retry" for button in at.button)

    at.button(key="annotate_retry").click().run()
    assert not at.exception
    assert len(calls["run"]) == 2
    assert calls["context"] == []
    assert at.session_state["_out"] is None


@requires_apptest
def test_render_paso2_investigacion_casillas_y_personalizado(monkeypatch,
                                                             tmp_path):
    calls = _install_fakes(monkeypatch)
    data_root = tmp_path / "data"
    data_root.mkdir()
    out_root = tmp_path / "out"
    out_root.mkdir()
    script = (
        "if 'perfil' not in st.session_state:\n"
        "    st.session_state['perfil'] = 'investigacion'\n"
        f"st.session_state['_out'] = annotate_wizard.render("
        f"{str(data_root)!r}, {str(out_root)!r})\n"
    )
    at = _app(script)
    at.session_state["annotate_step"] = 2
    at.session_state["annotate_input"] = [("demo.fna", b">c1\nACGT\n")]
    at = at.run()
    assert not at.exception
    radio = at.radio(key="annotate_preset_radio")
    assert len(radio.options) == 3
    assert radio.value == "guiado"
    assert len(at.checkbox) == len(annotate_wizard.BOOL_OPTIONS) + 1
    assert len(at.number_input) == 3
    assert at.checkbox(key="annotate_opt_metabolic").value is False
    assert at.checkbox(key="annotate_opt_cds").value is True

    at.radio(key="annotate_preset_radio").set_value("completo").run()
    assert at.checkbox(key="annotate_opt_metabolic").value is True
    assert at.checkbox(key="annotate_opt_cds").value is True

    at.checkbox(key="annotate_opt_cds").uncheck().run()
    assert at.radio(key="annotate_preset_radio").value == "personalizado"

    at.button(key="annotate_run").click().run()
    assert not at.exception
    options = calls["run"][0]["options"]
    assert options["metabolic"] is True
    assert options["cds"] is False
    assert calls["chain"][0]["include_metabolism"] is True
    assert at.session_state["_out"] is not None


@requires_apptest
def test_render_paso1_modo_demo_usa_los_samples(tmp_path):
    data_root = tmp_path / "data"
    data_root.mkdir()
    out_root = tmp_path / "out"
    out_root.mkdir()
    script = (
        "if 'perfil' not in st.session_state:\n"
        "    st.session_state['perfil'] = 'estudiante'\n"
        f"annotate_wizard.render({str(data_root)!r}, {str(out_root)!r})\n"
    )
    at = _app(script).run()
    assert not at.exception
    captions = " ".join(caption.value for caption in at.caption)
    assert "equipo" in captions  # privacidad del FASTA
    assert at.file_uploader and at.file_uploader[0].label == "Subir FASTA"

    at.radio(key="annotate_mode").set_value("demo").run()
    assert not at.exception
    picker = at.multiselect(key="annotate_demo_pick")
    assert set(picker.options) == {"demo.fna", "demo1b.fna"}
    at.button(key="annotate_next1_demo").click().run()
    assert not at.exception
    assert at.session_state["annotate_step"] == 2
    names = [name for name, _ in at.session_state["annotate_input"]]
    assert names == ["demo.fna", "demo1b.fna"]
    assert at.session_state["annotate_source"] == "demo"


@requires_apptest
def test_render_empezar_de_nuevo_resetea_el_estado(tmp_path):
    data_root = tmp_path / "data"
    data_root.mkdir()
    out_root = tmp_path / "out"
    out_root.mkdir()
    script = (
        "if 'perfil' not in st.session_state:\n"
        "    st.session_state['perfil'] = 'estudiante'\n"
        f"annotate_wizard.render({str(data_root)!r}, {str(out_root)!r})\n"
    )
    at = _app(script)
    at.session_state["annotate_step"] = 3
    at.session_state["annotate_input"] = [("demo.fna", b">c1\nACGT\n")]
    at.session_state["annotate_options"] = annotate_wizard.options_for(
        "estudiante", "guiado")
    at.session_state["annotate_finished"] = True
    at.session_state["annotate_results"] = [_fake_res()]
    at.session_state["annotate_show_result"] = True
    at = at.run()
    assert not at.exception
    at.button(key="annotate_restart").click().run()
    assert not at.exception
    assert at.session_state["annotate_step"] == 1
    assert not at.session_state["annotate_input"]
    assert not at.session_state["annotate_results"]
    assert at.file_uploader and at.file_uploader[0].label == "Subir FASTA"
