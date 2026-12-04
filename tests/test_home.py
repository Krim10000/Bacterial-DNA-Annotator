"""Pruebas de Inicio, Resumen de Mi genoma y Estado (Fase 0/1 del rediseño).

Cubren tres capas:

- los *helpers* puros de ``webapp/home.py``: ``home_cards`` por perfil y
  ``context_summary`` con un ``data_root`` temporal (tablas presentes,
  ausentes y contexto cerrado), incluida la tolerancia a que ``webapp.runs`` no
  exista;
- los *helpers* puros de ``webapp/status_view.py``: filas, resumen, agrupación,
  comandos ``sudo`` y colas de salida, con ``Check`` simulados;
- que importar ambos módulos no ejecuta Streamlit (subproceso con
  ``streamlit`` bloqueado) y que ``run_setup`` se adapta a la firma real.

Los AppTest de render son opcionales (se saltan si ``streamlit.testing`` no
está) y usan doctor/onboarding simulados: no lanzan descargas ni subprocesos.
"""
from __future__ import annotations

import subprocess
import sys
from pathlib import Path
from types import SimpleNamespace

import pytest

ROOT = Path(__file__).resolve().parents[1]
WEBAPP = ROOT / "webapp"
if str(WEBAPP) not in sys.path:
    sys.path.insert(0, str(WEBAPP))

import context  # noqa: E402
import home  # noqa: E402
import i18n  # noqa: E402
import pages  # noqa: E402
import persona  # noqa: E402
import status_view  # noqa: E402

try:  # pragma: no cover - Streamlit está en las dependencias de la GUI
    from streamlit.testing.v1 import AppTest
except Exception:  # pragma: no cover
    AppTest = None

requires_apptest = pytest.mark.skipif(
    AppTest is None, reason="streamlit.testing no disponible",
)

CARD_KEYS = {"id", "title", "caption", "page", "audience"}


# ---------------------------------------------------------------------------
# Fixtures
# ---------------------------------------------------------------------------
@pytest.fixture(autouse=True)
def _spanish_and_closed_context():
    """Idioma español y contexto cerrado (el módulo guarda un fallback global)."""
    i18n.set_language("es")
    context.close_context()
    yield
    i18n.set_language("es")
    context.close_context()


def _write_tsv(path: Path, rows: int) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    lines = ["col_a\tcol_b"] + [f"r{index}\tv{index}" for index in range(rows)]
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def _check(**overrides) -> SimpleNamespace:
    """Check simulado con los mismos campos que ``doctor.Check``."""
    data = {
        "id": "x",
        "category": "Entorno",
        "label": "Python 3.10+",
        "status": "ok",
        "required": True,
        "detail": "",
        "fix": "",
    }
    data.update(overrides)
    return SimpleNamespace(**data)


# ---------------------------------------------------------------------------
# home_cards
# ---------------------------------------------------------------------------
def test_home_cards_estudiante_ids_y_contrato():
    cards = home.home_cards("estudiante")
    assert [card["id"] for card in cards] == [
        "demo", "annotate", "help", "runs"]
    for card in cards:
        assert set(card) == CARD_KEYS
        assert card["title"] and card["caption"]
        assert card["audience"] in ("estudiante", "investigacion", "all")
    by_id = {card["id"]: card for card in cards}
    assert by_id["demo"]["page"] == ""
    assert by_id["annotate"]["page"] == "annotate"
    assert by_id["help"]["page"] == "help"
    assert by_id["runs"]["page"] == "runs"


def test_home_cards_investigacion_ids_y_paginas_validas():
    cards = home.home_cards("investigacion")
    assert [card["id"] for card in cards] == [
        "annotate", "continue", "summary", "catalog", "status"]
    for card in cards:
        assert set(card) == CARD_KEYS
        assert card["title"] and card["caption"]
        if card["page"]:
            assert pages.get_page(card["page"]) is not None, card
    by_id = {card["id"]: card for card in cards}
    assert by_id["continue"]["page"] == "runs"
    assert by_id["summary"]["page"] == "resumen"
    assert by_id["status"]["page"] == "status"


def test_home_cards_desconocido_cae_en_investigacion():
    assert home.home_cards("otro") == home.home_cards("investigacion")


def test_home_cards_devuelve_lista_nueva_y_aislada():
    first = home.home_cards("estudiante")
    first[0]["title"] = "mutado"
    second = home.home_cards("estudiante")
    assert second[0]["title"] != "mutado"
    assert first is not second


# ---------------------------------------------------------------------------
# context_summary
# ---------------------------------------------------------------------------
def test_context_summary_sin_contexto(tmp_path):
    summary = home.context_summary(tmp_path / "data", tmp_path / "out")
    assert summary["genome"] == ""
    assert summary["origin"] == ""
    assert summary["label"] == ""
    assert summary["genes"] == 0
    assert summary["operons"] == 0
    assert summary["operon_genes"] == 0
    assert summary["has_data"] is False
    assert summary["has_tables"] is False
    assert summary["last_run"] is None
    assert summary["data_root"] == str(tmp_path / "data")


def test_context_summary_cuenta_tablas(tmp_path):
    data_root = tmp_path / "data"
    genome_dir = data_root / "regulation" / "ecoli"
    _write_tsv(genome_dir / "genes.tsv", 3)
    _write_tsv(genome_dir / "operons.tsv", 2)
    _write_tsv(genome_dir / "operon_genes.tsv", 5)
    context.set_context("ecoli", origin="catalogo", data_root=data_root)

    summary = home.context_summary(data_root, tmp_path / "out")
    assert summary["genome"] == "ecoli"
    assert summary["origin"] == "catalogo"
    assert summary["label"] == "Catálogo"
    assert summary["genes"] == 3
    assert summary["operons"] == 2
    assert summary["operon_genes"] == 5
    assert summary["has_data"] is True
    assert summary["run_id"] == ""


def test_context_summary_tolera_tablas_ausentes(tmp_path):
    data_root = tmp_path / "data"
    _write_tsv(data_root / "regulation" / "nuevo" / "genes.tsv", 4)
    context.set_context("nuevo", origin="catalogo", data_root=data_root)

    summary = home.context_summary(data_root, tmp_path / "out")
    assert summary["genes"] == 4
    assert summary["operons"] == 0
    assert summary["operon_genes"] == 0
    assert summary["has_data"] is True


def test_context_summary_sin_tablas_no_tiene_datos(tmp_path):
    context.set_context("fantasma", origin="catalogo",
                        data_root=tmp_path / "data")
    summary = home.context_summary(tmp_path / "data", tmp_path / "out")
    assert summary["genome"] == "fantasma"
    assert summary["genes"] == 0
    assert summary["has_data"] is False
    assert summary["has_tables"] is False


def test_context_summary_demo_usa_tablas_empaquetadas(tmp_path):
    """La demo no vive en ``data/regulation/demo``: se lee de ``webapp/demo``."""
    context.open_demo(tmp_path / "data")
    summary = home.context_summary(tmp_path / "data", tmp_path / "out")
    assert summary["genome"] == "demo"
    assert summary["origin"] == "demo"
    assert summary["genes"] > 0
    assert summary["has_data"] is True


def test_context_summary_infiere_subida_por_data_root(tmp_path):
    """La URL ?contexto= pierde el origen: se reconstruye desde ``genomas/``."""
    data_root = tmp_path / "out" / "genomas" / "cepa" / "data"
    _write_tsv(data_root / "regulation" / "cepa" / "genes.tsv", 2)
    context.set_context("cepa", origin="catalogo", data_root=data_root)
    summary = home.context_summary(data_root, tmp_path / "out")
    assert summary["origin"] == "catalogo"  # lo que dice el contexto, sin tocar
    assert summary["display_origin"] == "subida"
    assert summary["uploaded"] is True
    assert summary["label"] == "FASTA subido"


def test_context_summary_catalogo_no_es_subida(tmp_path):
    data_root = tmp_path / "data"
    _write_tsv(data_root / "regulation" / "ecoli" / "genes.tsv", 1)
    context.set_context("ecoli", origin="catalogo", data_root=data_root)
    summary = home.context_summary(data_root, tmp_path / "out")
    assert summary["display_origin"] == "catalogo"
    assert summary["uploaded"] is False
    assert summary["label"] == "Catálogo"


def test_context_summary_demo_se_muestra_como_demo(tmp_path):
    context.open_demo(tmp_path / "data")
    summary = home.context_summary(tmp_path / "data", tmp_path / "out")
    assert summary["display_origin"] == "demo"
    assert summary["label"] == "Demo"


def test_context_summary_tolera_runs_ausente(monkeypatch, tmp_path):
    monkeypatch.setattr(home, "runs", None)
    context.set_context("ecoli", origin="catalogo",
                        data_root=tmp_path / "data")
    summary = home.context_summary(tmp_path / "data", tmp_path / "out")
    assert summary["last_run"] is None
    assert home.recent_runs(tmp_path / "out") == []


def test_context_summary_lee_ultima_corrida(monkeypatch, tmp_path):
    fake_runs = SimpleNamespace(
        find_run_for_genome=lambda genome, out_root=None: {
            "run_id": "r1",
            "created": "2026-12-01T10:00",
            "state": "ok",
            "duration": 12.5,
        },
        latest_run=lambda out_root=None: None,
        list_runs=lambda out_root=None, limit=20: [],
    )
    monkeypatch.setattr(home, "runs", fake_runs)
    context.set_context("ecoli", origin="catalogo",
                        data_root=tmp_path / "data")
    summary = home.context_summary(tmp_path / "data", tmp_path / "out")
    assert summary["last_run"] == {
        "id": "r1",
        "created_at": "2026-12-01T10:00",
        "status": "ok",
        "elapsed": 12.5,
    }


def test_context_summary_sin_genoma_usa_ultima_global(monkeypatch, tmp_path):
    fake_runs = SimpleNamespace(
        find_run_for_genome=lambda genome, out_root=None: None,
        latest_run=lambda out_root=None: SimpleNamespace(
            run_id="r2", status="running", created_at="ayer"),
    )
    monkeypatch.setattr(home, "runs", fake_runs)
    summary = home.context_summary(tmp_path / "data", tmp_path / "out")
    assert summary["last_run"]["id"] == "r2"
    assert summary["last_run"]["status"] == "running"
    assert summary["last_run"]["elapsed"] is None


def test_context_summary_no_mezcla_corridas_de_otro_genoma(
        monkeypatch, tmp_path):
    def _boom(genome, out_root=None):
        raise RuntimeError("registro roto")

    fake_runs = SimpleNamespace(
        find_run_for_genome=_boom,
        latest_run=lambda out_root=None: {"id": "de-otro-genoma",
                                          "status": "done"},
    )
    monkeypatch.setattr(home, "runs", fake_runs)
    context.set_context("ecoli", origin="catalogo",
                        data_root=tmp_path / "data")
    summary = home.context_summary(tmp_path / "data", tmp_path / "out")
    assert summary["last_run"] is None


try:  # ``runs.py`` lo crea otro agente en paralelo: la prueba es opcional
    import runs as runs_module  # noqa: E402
except Exception:  # pragma: no cover
    runs_module = None

requires_runs = pytest.mark.skipif(
    runs_module is None, reason="webapp.runs no disponible todavía")


@requires_runs
def test_integra_con_runs_real_keyword_only(monkeypatch, tmp_path):
    """La API real de ``runs`` usa ``out_root`` keyword-only; debe respetarse."""
    monkeypatch.setattr(home, "runs", runs_module)
    out_root = tmp_path / "out"
    other_root = tmp_path / "otro_out"
    record = runs_module.save_run(kind="anotacion", genome="ecoli",
                                  status="done", elapsed=7.5,
                                  out_root=out_root)
    context.set_context("ecoli", origin="catalogo",
                        data_root=tmp_path / "data")
    summary = home.context_summary(tmp_path / "data", out_root)
    assert summary["last_run"]["id"] == record["id"]
    assert summary["last_run"]["status"] == "done"
    assert summary["last_run"]["elapsed"] == 7.5
    recent = home.recent_runs(out_root)
    assert [run["id"] for run in recent] == [record["id"]]
    assert home.recent_runs(other_root) == []
    assert home.latest_run(out_root)["id"] == record["id"]


def test_recent_runs_normaliza_y_respeta_limite(monkeypatch, tmp_path):
    values = [
        {"id": f"r{index}", "status": "ok", "created_at": "2026-12-01",
         "elapsed": index}
        for index in range(5)
    ]
    fake_runs = SimpleNamespace(
        list_runs=lambda out_root=None, limit=20: values[:limit],
        find_run_for_genome=lambda genome, out_root=None: None,
        latest_run=lambda out_root=None: None,
    )
    monkeypatch.setattr(home, "runs", fake_runs)
    recent = home.recent_runs(tmp_path / "out", limit=3)
    assert [run["id"] for run in recent] == ["r0", "r1", "r2"]
    assert recent[0]["elapsed"] == 0


def test_recent_runs_tolera_list_runs_roto(monkeypatch, tmp_path):
    def _boom(*args, **kwargs):
        raise RuntimeError("sin disco")

    monkeypatch.setattr(home, "runs",
                        SimpleNamespace(list_runs=_boom))
    assert home.recent_runs(tmp_path / "out") == []


def test_open_run_action_usa_open_run(tmp_path):
    calls: list[object] = []
    opened = home._open_run_action(
        {"id": "r1", "genome": "ecoli"},
        open_run=calls.append, navigate=lambda page: None,
        data_root=tmp_path / "data")
    assert opened is True
    assert calls == ["r1"]


def test_open_run_action_sin_open_run_fija_contexto(tmp_path):
    pages_visited: list[str] = []
    opened = home._open_run_action(
        {"id": "r2", "genome": "ecoli"},
        open_run=None, navigate=pages_visited.append,
        data_root=tmp_path / "data")
    assert opened is True
    assert pages_visited == ["resumen"]
    active = context.get_context()
    assert active.genome == "ecoli"
    assert active.run_id == "r2"


# ---------------------------------------------------------------------------
# status_view: helpers puros
# ---------------------------------------------------------------------------
def test_status_rows_contrato_y_tolerancia():
    checks = [
        _check(id="py", label="Python", status="ok"),
        _check(id="diamond", category="Anotación", label="DIAMOND",
               status="missing", required=True, detail="no encontrado",
               fix="sudo apt install diamond-aligner"),
        _check(id="panels", category="Paneles", label="Paneles",
               status="optional", required=False),
        None,
    ]
    rows = status_view.status_rows(checks)
    assert len(rows) == 3
    for row in rows:
        assert set(row) == {"category", "status", "icon", "label", "detail",
                            "fix", "required"}
    by_label = {row["label"]: row for row in rows}
    assert by_label["Python"]["icon"] == "✅"
    assert by_label["DIAMOND"]["icon"] == "❌"
    assert by_label["DIAMOND"]["detail"] == "no encontrado"
    assert by_label["Paneles"]["icon"] == "⏭️"
    assert status_view.status_rows(None) == []
    assert status_view.status_rows("no-es-lista") == []


def test_summary_from_checks_cuenta_estados():
    checks = [
        _check(status="ok"),
        _check(status="missing", required=True),
        _check(status="missing", required=False),
        _check(status="warn", required=False),
        _check(status="optional", required=False),
        _check(status="error", required=False),
        _check(status="raro", required=False),
    ]
    summary = status_view.summary_from_checks(checks)
    assert summary["ok"] == 1
    assert summary["missing"] == 2
    assert summary["warn"] == 1
    assert summary["optional"] == 1
    assert summary["error"] == 2  # error explícito + estado desconocido
    assert summary["total"] == 7
    assert summary["required_missing"] == 1


def test_group_rows_ordena_categorias_conocidas_y_extras():
    rows = [
        {"category": "Python", "label": "extra"},
        {"category": "Entorno", "label": "a"},
        {"category": "Datos", "label": "b"},
        {"category": "Datos", "label": "c"},
        {"category": "", "label": "sin categoría"},
    ]
    grouped = status_view.group_rows(rows)
    names = [category for category, _ in grouped]
    assert names[0] == "Entorno"
    assert "Datos" in names
    assert names.index("Datos") < names.index("Python")
    by_name = dict(grouped)
    assert len(by_name["Datos"]) == 2
    assert by_name[""][0]["label"] == "sin categoría"


def test_sudo_lines_incluye_install_y_arreglos_sin_duplicar():
    checks = [
        _check(fix="sudo apt install hmmer"),
        _check(fix="sudo apt install hmmer"),
        _check(fix="pip install algo"),
        _check(),
    ]
    lines = status_view.sudo_lines(checks)
    assert lines[0] == "bash install.sh --with-tools"
    assert lines.count("sudo apt install hmmer") == 1
    assert "pip install algo" not in lines


def test_tail_lines_recorta_vacias():
    text = "uno\n\n dos \n\n tres \n\n"
    assert status_view.tail_lines(text, limit=2) == "dos\ntres"
    assert status_view.tail_lines("", limit=3) == ""
    assert status_view.tail_lines("solo", limit=10) == "solo"


def test_run_setup_sin_onboarding_no_lanza():
    outcome = status_view._run_setup(None, "/tmp/data", panels=False)
    assert outcome["ok"] is False
    assert outcome["code"] is None
    assert outcome["output"]


def test_run_setup_adopta_firma_moderna():
    calls: list[dict] = []

    def fake_run_setup(data_root, *, panels):
        calls.append({"data_root": data_root, "panels": panels})
        return {"ok": True, "code": 0, "output": "listo", "command": ["x"]}

    outcome = status_view._run_setup(
        SimpleNamespace(run_setup=fake_run_setup), "/tmp/data", panels=True)
    assert outcome["ok"] is True
    assert calls == [{"data_root": "/tmp/data", "panels": True}]


def test_run_setup_adopta_firma_antigua_posicional():
    def legacy_run_setup(data_root, panels):
        return {"ok": True, "code": 0, "output": "ok", "command": []}

    outcome = status_view._run_setup(
        SimpleNamespace(run_setup=legacy_run_setup), "/tmp/data", panels=True)
    assert outcome["ok"] is True


# ---------------------------------------------------------------------------
# Upload de módulos sin Streamlit
# ---------------------------------------------------------------------------
_BLOCK_STREAMLIT = """
import sys

class _BlockStreamlit:
    def find_spec(self, name, path=None, target=None):
        if name.split(".")[0] == "streamlit":
            raise ImportError("streamlit bloqueado por la prueba")
        return None

sys.meta_path.insert(0, _BlockStreamlit())
sys.path.insert(0, {webapp!r})
import home
import status_view

assert home.home_cards("estudiante")
assert home.home_cards("investigacion")
summary = home.context_summary(None, None)
assert summary["genes"] == 0
assert status_view.sudo_lines([])[0] == "bash install.sh --with-tools"
assert status_view.tail_lines("a\\nb", 1) == "b"
print("sin-streamlit-ok")
"""


def test_importar_modulos_no_ejecuta_streamlit():
    script = _BLOCK_STREAMLIT.format(webapp=str(WEBAPP))
    proc = subprocess.run(
        [sys.executable, "-c", script], cwd=str(ROOT),
        capture_output=True, text=True, timeout=120,
    )
    assert proc.returncode == 0, proc.stderr
    assert "sin-streamlit-ok" in proc.stdout


def test_api_de_paquete_expone_los_helpers():
    import importlib

    package_home = importlib.import_module("webapp.home")
    package_status = importlib.import_module("webapp.status_view")
    for name in ("home_cards", "context_summary", "recent_runs", "render",
                 "render_context_summary"):
        assert callable(getattr(package_home, name)), name
    for name in ("render", "status_rows", "summary_from_checks", "group_rows",
                 "sudo_lines", "tail_lines"):
        assert callable(getattr(package_status, name)), name


# ---------------------------------------------------------------------------
# AppTest (opcional): render sin lanzar procesos ni descargas
# ---------------------------------------------------------------------------
_PRELUDE = (
    "import sys\n"
    f"sys.path.insert(0, {str(WEBAPP)!r})\n"
)


def _apptest(script: str):
    return AppTest.from_string(_PRELUDE + script, default_timeout=120).run()


@requires_apptest
def test_home_render_apptest(tmp_path, monkeypatch):
    monkeypatch.setattr(persona, "get_profile", lambda: "investigacion")
    monkeypatch.setattr(
        home, "_doctor_summary",
        lambda data_root, out_root: {"required_missing": 2, "ok": 3,
                                     "missing": 2},
    )
    calls: list[str] = []
    at = _apptest(
        "import home\n"
        "home.render({data!r}, {out!r}, navigate=lambda page: None)\n".format(
            data=str(tmp_path / "data"), out=str(tmp_path / "out"))
    )
    assert not at.exception
    text = "\n".join(element.value for element in at.markdown)
    assert "Anotar" in text or "Analizar" in text
    labels = [button.label for button in at.button]
    assert any("FASTA" in label for label in labels), labels
    assert any("Revisar el estado" in label for label in labels), labels
    assert any("funciona aunque falten" in element.value
               for element in at.info), text
    assert calls == []


@requires_apptest
def test_summary_render_apptest_con_contexto(tmp_path):
    data_root = tmp_path / "data"
    _write_tsv(data_root / "regulation" / "ecoli" / "genes.tsv", 3)
    _write_tsv(data_root / "regulation" / "ecoli" / "operons.tsv", 1)
    at = _apptest(
        "import context, home\n"
        "context.set_context('ecoli', origin='catalogo', data_root={data!r})\n"
        "calls = []\n"
        "home.render_context_summary({data!r}, {out!r}, "
        "navigate=calls.append)\n"
        "import streamlit as st\n"
        "st.write('CALLS', calls)\n".format(
            data=str(data_root), out=str(tmp_path / "out"))
    )
    assert not at.exception
    metrics = {metric.label: metric.value for metric in at.metric}
    assert metrics.get("Genes") in (3, "3")
    assert "ecoli" in "\n".join(
        element.value for element in at.markdown)
    labels = [button.label for button in at.button]
    assert any("Regulación" in label for label in labels), labels


@requires_apptest
def test_summary_render_apptest_sin_contexto(tmp_path):
    at = _apptest(
        "import home\n"
        "home.render_context_summary({data!r}, {out!r}, "
        "navigate=lambda page: None)\n".format(
            data=str(tmp_path / "data"), out=str(tmp_path / "out"))
    )
    assert not at.exception
    labels = [button.label for button in at.button]
    assert any("demo" in label.lower() for label in labels), labels
    assert any("FASTA" in label for label in labels), labels


@requires_apptest
def test_status_render_apptest(tmp_path):
    checks = [
        _check(id="py", label="Python 3.10+", status="ok", detail="3.10"),
        _check(id="diamond", category="Anotación", label="DIAMOND",
               status="missing", required=True,
               detail="no encontrado",
               fix="sudo apt install diamond-aligner"),
        _check(id="panels", category="Paneles", label="Paneles incluidos",
               status="optional", required=False),
    ]
    at = _apptest(
        "import status_view\n"
        "checks = {checks!r}\n"
        "class FakeDoctor:\n"
        "    run_checks = staticmethod(lambda data_root, out_root: checks)\n"
        "    summary = staticmethod(\n"
        "        lambda values: status_view.summary_from_checks(values))\n"
        "status_view._load_doctor = lambda: FakeDoctor()\n"
        "status_view._load_onboarding = lambda: None\n"
        "status_view.render({data!r}, {out!r}, "
        "navigate=lambda page: None)\n".format(
            checks=[
                {"id": check.id, "category": check.category,
                 "label": check.label, "status": check.status,
                 "required": check.required, "detail": check.detail,
                 "fix": check.fix}
                for check in checks
            ],
            data=str(tmp_path / "data"), out=str(tmp_path / "out"))
    )
    assert not at.exception
    labels = [button.label for button in at.button]
    assert any("Descargar datos" in label for label in labels), labels
    assert any("paneles incluidos" in label.lower() for label in labels), labels
    assert any("Volver a comprobar" in label for label in labels), labels
    assert [checkbox.label for checkbox in at.checkbox]
    code = "\n".join(block.value for block in at.code)
    assert "install.sh --with-tools" in code
    table = "\n".join(frame.value.to_string() for frame in at.dataframe)
    assert "DIAMOND" in table
    metrics = {metric.label: metric.value for metric in at.metric}
    assert any("Obligatorios" in label for label in metrics)
