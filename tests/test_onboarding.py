"""Pruebas de la GUI de primera vez (``webapp/onboarding.py``).

Cubren tres cosas:

- los *helpers* puros ``layer_rows``/``layer_summary``/``status_rows`` con
  diccionarios sacados de ``pipeline_adapter.run_in_memory`` y de
  ``webapp.doctor`` (incluidos resultados incompletos: nunca deben lanzar);
- ``run_setup`` con ``subprocess`` **monkeypatcheado**: se comprueba el comando
  exacto (con y sin ``--panels``) y que un fallo o un timeout no lanzan. No se
  ejecuta ninguna descarga ni instalación real;
- el render con ``streamlit.testing`` (AppTest) con doctor y ``run_setup``
  simulados dentro del propio script, para no lanzar procesos de verdad.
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

import onboarding  # noqa: E402

try:  # pragma: no cover - Streamlit está en las dependencias de la GUI
    from streamlit.testing.v1 import AppTest
except Exception:  # pragma: no cover
    AppTest = None

requires_apptest = pytest.mark.skipif(
    AppTest is None, reason="streamlit.testing no disponible",
)


# ---------------------------------------------------------------------------
# Datos de ejemplo
# ---------------------------------------------------------------------------
def _res_example() -> dict:
    """Resultado mínimo con capas ok, omitidas y una entrada de ``degraded``."""
    return {
        "layer_status": {
            "ncrna": "ok",
            "functional": "not_available",
            "regulation": "ok",
            "tss_tts": "available",
            "metabolic": "disabled",
        },
        "ncrna": {"ok": True, "status": "ok", "reason": ""},
        "functional": {
            "ok": False,
            "status": "not_available",
            "reason": "falta data/db/swissprot.dmnd",
        },
        "regulation": {"ok": True, "status": "ok", "reason": ""},
        "tss_tts": {"ok": True, "status": "available", "reason": ""},
        "metabolic": None,
        "metabolic_status": {
            "ok": False,
            "status": "disabled",
            "reason": "metabolismo desactivado (capa opcional)",
        },
        "degraded": [{
            "layer": "annotate",
            "option": "cds",
            "status": "not_available",
            "reason": "pyrodigal no está instalado; CDS desactivado",
        }],
    }


def _check(**overrides) -> SimpleNamespace:
    """Check de doctor simulado (mismos campos que el dataclass real)."""
    data = {
        "id": "x",
        "category": "Python",
        "label": "Python 3.10+",
        "status": "ok",
        "required": True,
        "detail": "",
        "fix": "",
    }
    data.update(overrides)
    return SimpleNamespace(**data)


_RES_KEYS = {"layer", "name", "status", "reason", "fix"}


# ---------------------------------------------------------------------------
# layer_rows / layer_summary
# ---------------------------------------------------------------------------
def test_layer_rows_contract_and_statuses():
    rows = onboarding.layer_rows(_res_example())
    by_layer = {row["layer"]: row for row in rows}

    assert set(by_layer) == {
        "ncrna", "functional", "regulation", "tss_tts", "metabolic", "cds",
    }
    for row in rows:
        assert set(row) == _RES_KEYS
        assert row["name"] and row["reason"] and row["fix"]

    assert by_layer["ncrna"]["status"] == onboarding.ICON_OK
    assert by_layer["regulation"]["status"] == onboarding.ICON_OK
    assert by_layer["tss_tts"]["status"] == onboarding.ICON_OK
    assert by_layer["functional"]["status"] == onboarding.ICON_SKIP
    assert "swissprot" in by_layer["functional"]["reason"]
    assert by_layer["metabolic"]["status"] == onboarding.ICON_SKIP
    assert "desactivado" in by_layer["metabolic"]["reason"]
    # La capa base apagada (degraded) aparece con su motivo y su arreglo.
    assert by_layer["cds"]["status"] == onboarding.ICON_SKIP
    assert "pyrodigal" in by_layer["cds"]["reason"]
    assert by_layer["cds"]["name"].startswith("CDS")
    assert by_layer["cds"]["fix"]


def test_layer_rows_reads_reason_from_layer_then_degraded():
    # La capa tiene reason propio: manda el de la capa.
    res = {
        "layer_status": {"functional": "disabled"},
        "functional": {"ok": False, "status": "disabled",
                       "reason": "desactivada por el usuario"},
        "degraded": [{"layer": "functional", "option": "functional",
                      "status": "not_available", "reason": "otro motivo"}],
    }
    row = {r["layer"]: r for r in onboarding.layer_rows(res)}["functional"]
    assert "desactivada por el usuario" in row["reason"]
    assert "otro motivo" not in row["reason"]


def test_layer_rows_tolerates_missing_payload_without_raising():
    res = {"layer_status": {"regulation": "ok", "functional": "error"}}
    rows = {row["layer"]: row for row in onboarding.layer_rows(res)}
    assert rows["regulation"]["status"] == onboarding.ICON_OK
    assert rows["regulation"]["reason"] == onboarding.REASON_FALLBACK
    assert rows["functional"]["status"] == onboarding.ICON_FAIL


def test_layer_rows_uses_layer_object_without_layer_status():
    res = {"functional": {"ok": False, "status": "not_available",
                          "reason": "sin base Swiss-Prot"}}
    rows = onboarding.layer_rows(res)
    assert [row["layer"] for row in rows] == ["functional"]
    assert rows[0]["status"] == onboarding.ICON_SKIP


def test_layer_rows_degraded_with_unknown_option_falls_back_to_annotate():
    res = {"degraded": [{"layer": "annotate", "option": "ghost",
                         "status": "not_available",
                         "reason": "motor de ORFs ausente"}]}
    rows = {row["layer"]: row for row in onboarding.layer_rows(res)}
    assert "annotate" in rows
    assert rows["annotate"]["name"] == onboarding.LAYER_INFO["annotate"]["name"]
    assert "motor de ORFs" in rows["annotate"]["reason"]


@pytest.mark.parametrize("res", [
    None,
    {},
    {"layer_status": "no-es-un-dict"},
    {"degraded": "no-es-una-lista"},
    {"degraded": [None, "texto", 42]},
    {"layer_status": {"capa_futura": "ok"}},
])
def test_layer_rows_never_raises_with_incomplete_res(res):
    rows = onboarding.layer_rows(res)
    assert isinstance(rows, list)
    for row in rows:
        assert set(row) == _RES_KEYS
        assert row["fix"]


def test_layer_summary_counts():
    res = _res_example()
    rows = onboarding.layer_rows(res)
    summary = onboarding.layer_summary(res)
    assert summary["total"] == len(rows) == 6
    assert summary["ok"] == 3                     # ncrna, regulation, tss_tts
    assert summary["omitidas"] == 3               # functional, metabolic, cds
    assert summary["errores"] == 0
    assert summary["ok"] + summary["omitidas"] + summary["errores"] == summary["total"]
    assert {"ok", "omitidas", "total"} <= set(summary)


def test_layer_summary_empty():
    assert onboarding.layer_summary({}) == {
        "ok": 0, "omitidas": 0, "errores": 0, "total": 0,
    }


def test_layer_info_covers_pipeline_layers():
    for layer in onboarding.LAYER_ORDER:
        assert layer in onboarding.LAYER_INFO
        for field in ("name", "gives", "fix"):
            assert onboarding.LAYER_INFO[layer][field].strip(), (layer, field)


# ---------------------------------------------------------------------------
# status_rows
# ---------------------------------------------------------------------------
def test_status_rows_maps_doctor_statuses():
    checks = [
        _check(status="ok"),
        _check(status="missing", required=True,
               fix="sudo apt install diamond-aligner"),
        _check(status="warn"),
        _check(status="optional"),
        _check(status="error", required=False),
    ]
    rows = onboarding.status_rows(checks)
    assert [row["icon"] for row in rows] == [
        onboarding.ICON_OK, onboarding.ICON_FAIL, onboarding.ICON_WARN,
        onboarding.ICON_SKIP, onboarding.ICON_FAIL,
    ]
    for row in rows:
        assert {"category", "status", "icon", "label", "detail", "fix",
                "required"} <= set(row)
    assert rows[1]["category"] == "Python"
    assert rows[1]["required"] is True
    assert rows[1]["fix"].startswith("sudo apt install")
    assert rows[0]["status"] == "ok"


def test_status_rows_accepts_dicts_and_unknown_status():
    checks = [
        {"id": "py", "category": "Python", "label": "Python 3.10+",
         "status": "ok", "required": True, "detail": "3.10", "fix": ""},
        {"category": "", "label": "algo", "status": "estado_raro",
         "required": False, "detail": "d", "fix": "f"},
    ]
    rows = onboarding.status_rows(checks)
    assert rows[0]["icon"] == onboarding.ICON_OK
    assert rows[0]["detail"] == "3.10"
    assert rows[1]["icon"] == onboarding.ICON_WARN
    assert rows[1]["status"] == "estado_raro"


@pytest.mark.parametrize("checks", [None, [], "texto", {}, 42])
def test_status_rows_empty_or_invalid(checks):
    assert onboarding.status_rows(checks) == []


# ---------------------------------------------------------------------------
# run_setup: subprocess siempre monkeypatcheado
# ---------------------------------------------------------------------------
class _Proc:
    def __init__(self, returncode: int = 0, stdout: str = "", stderr: str = ""):
        self.returncode = returncode
        self.stdout = stdout
        self.stderr = stderr


def test_run_setup_builds_download_command(monkeypatch):
    recorded: dict = {}

    def fake_run(command, **kwargs):
        recorded["command"] = command
        recorded["kwargs"] = kwargs
        return _Proc(stdout="descargando...\nListo.\n")

    monkeypatch.setattr(onboarding.subprocess, "run", fake_run)
    result = onboarding.run_setup(Path("/tmp/data-demo"), panels=False)

    assert result["ok"] is True
    assert result["code"] == 0
    assert result["command"] == [
        sys.executable, "-m", "webapp.setup_data",
        "--data-root", "/tmp/data-demo",
    ]
    assert "--panels" not in result["command"]
    assert "Listo." in result["output"]
    assert recorded["kwargs"]["capture_output"] is True
    assert recorded["kwargs"]["timeout"] == 1800
    assert recorded["kwargs"]["cwd"] == str(onboarding.PROJECT_ROOT)


def test_run_setup_panels_and_failure_does_not_raise(monkeypatch):
    def fake_run(command, **kwargs):
        assert "--panels" in command
        return _Proc(returncode=1, stdout="ERROR: falta hmmpress\n")

    monkeypatch.setattr(onboarding.subprocess, "run", fake_run)
    result = onboarding.run_setup("/tmp/data-demo", panels=True)

    assert result["ok"] is False
    assert result["code"] == 1
    assert "--panels" in result["command"]
    assert "hmmpress" in result["output"]


def test_run_setup_timeout_and_oserror_do_not_raise(monkeypatch):
    def timeout_run(command, **kwargs):
        raise subprocess.TimeoutExpired(command, 1800)

    monkeypatch.setattr(onboarding.subprocess, "run", timeout_run)
    result = onboarding.run_setup(Path("/tmp/data"), panels=False)
    assert result["ok"] is False
    assert result["code"] is None
    assert result["output"]

    def broken_run(command, **kwargs):
        raise OSError("sin permisos")

    monkeypatch.setattr(onboarding.subprocess, "run", broken_run)
    result = onboarding.run_setup(Path("/tmp/data"), panels=True)
    assert result["ok"] is False
    assert result["code"] is None
    assert "OSError" in result["output"]


def test_run_setup_keeps_last_chars_of_output(monkeypatch):
    def fake_run(command, **kwargs):
        return _Proc(stdout=("x" * 9000) + "\nfinal relevante\n")

    monkeypatch.setattr(onboarding.subprocess, "run", fake_run)
    result = onboarding.run_setup(Path("/tmp/data"), panels=False)
    assert len(result["output"]) <= onboarding.OUTPUT_TAIL_CHARS
    assert result["output"].endswith("final relevante")


# ---------------------------------------------------------------------------
# Import perezoso (sin Streamlit ni pandas)
# ---------------------------------------------------------------------------
_LAZY_SCRIPT = """
import sys
import {module}
assert "streamlit" not in sys.modules, "streamlit se importó al cargar"
assert "pandas" not in sys.modules, "pandas se importó al cargar"
assert callable({module}.layer_rows)
assert callable({module}.render_system_status)
print("ok")
"""


def test_importing_onboarding_is_lazy():
    for module, prelude in (
        ("webapp.onboarding", ""),
        ("onboarding", "import sys; sys.path.insert(0, 'webapp')\n"),
    ):
        proc = subprocess.run(
            [sys.executable, "-c", prelude + _LAZY_SCRIPT.format(module=module)],
            cwd=str(ROOT), capture_output=True, text=True, timeout=120,
        )
        assert proc.returncode == 0, proc.stderr
        assert "ok" in proc.stdout


def test_package_import_exposes_same_api():
    import importlib

    module = importlib.import_module("webapp.onboarding")
    for name in ("layer_rows", "layer_summary", "status_rows", "run_setup",
                 "render_layer_status", "render_system_status", "LAYER_INFO"):
        assert hasattr(module, name), name


# ---------------------------------------------------------------------------
# Render con Streamlit AppTest (sin procesos reales)
# ---------------------------------------------------------------------------
_PRELUDE = (
    "import sys\n"
    f"sys.path.insert(0, {str(WEBAPP)!r})\n"
    "import onboarding\n"
)


def _apptest(script: str):
    return AppTest.from_string(_PRELUDE + script, default_timeout=120).run()


def _labels(buttons) -> list[str]:
    return [button.label for button in buttons]


def _button_index(at, label: str) -> int:
    labels = _labels(at.button)
    assert label in labels, labels
    return labels.index(label)


@requires_apptest
def test_render_layer_status_apptest_shows_omitted_layers():
    at = _apptest(f"onboarding.render_layer_status({_res_example()!r})")
    assert not at.exception
    captions = [caption.value for caption in at.caption]
    assert any("capas ok" in value for value in captions)
    assert any("omitidas" in value for value in captions)
    assert len(at.dataframe) == 1
    table = at.dataframe[0].value
    text = table.to_string()
    for token in ("Función", "CDS", "Motivo", "Cómo activarla"):
        assert token in text, token


@requires_apptest
def test_render_layer_status_apptest_all_ok_is_brief():
    res = {
        "layer_status": {"ncrna": "ok", "regulation": "ok"},
        "ncrna": {"ok": True, "status": "ok", "reason": ""},
        "regulation": {"ok": True, "status": "ok", "reason": ""},
    }
    at = _apptest(f"onboarding.render_layer_status({res!r})")
    assert not at.exception
    assert not at.dataframe
    text = "\n".join(caption.value for caption in at.caption)
    assert "sin omisiones" in text


@requires_apptest
def test_render_layer_status_apptest_empty_result_renders_nothing():
    at = _apptest("onboarding.render_layer_status({})")
    assert not at.exception
    assert not at.dataframe
    assert not at.caption


@requires_apptest
def test_render_system_status_without_doctor_warns_but_offers_buttons(tmp_path):
    root = tmp_path / "data"
    out = tmp_path / "out"
    at = _apptest(
        "onboarding._load_doctor = lambda: None\n"
        f"onboarding.render_system_status({str(root)!r}, {str(out)!r})\n"
    )
    assert not at.exception
    assert len(at.expander) == 1
    assert at.expander[0].label == onboarding.EXPANDER_LABEL
    assert at.warning
    labels = _labels(at.button)
    for label in (onboarding.DOWNLOAD_LABEL, onboarding.PANELS_LABEL,
                  onboarding.RECHECK_LABEL):
        assert label in labels
    assert [cb.label for cb in at.checkbox] == [onboarding.CONFIRM_DOWNLOAD_LABEL]

    # La descarga está bloqueada hasta marcar la confirmación (~160 MB).
    download = at.button[_button_index(at, onboarding.DOWNLOAD_LABEL)]
    assert download.proto.disabled is True
    at = at.checkbox[0].check().run()
    download = at.button[_button_index(at, onboarding.DOWNLOAD_LABEL)]
    assert download.proto.disabled is False
    assert not at.exception
    assert at.code  # comandos sudo mostrados, no ejecutados
    markdown = "\n".join(item.value for item in at.markdown)
    assert "docs/INSTALL.md" in markdown


@requires_apptest
def test_render_system_status_with_doctor_table(tmp_path):
    root = tmp_path / "data"
    out = tmp_path / "out"
    marker = tmp_path / "doctor_calls.txt"
    script = (
        "import types\n"
        "def _run_checks(data_root=None, out_root=None):\n"
        f"    open({str(marker)!r}, 'a').write(str(data_root) + '|' + "
        "str(out_root) + '\\n')\n"
        "    return [\n"
        "        types.SimpleNamespace(category='Python', label='Python 3.10+',\n"
        "            status='ok', required=True, detail='3.10', fix=''),\n"
        "        types.SimpleNamespace(category='Datos', label='Swiss-Prot',\n"
        "            status='missing', required=True, detail='no está',\n"
        "            fix='sudo apt install diamond-aligner'),\n"
        "    ]\n"
        "def _summary(checks):\n"
        "    return {'ok': 1, 'missing': 1, 'warn': 0, 'optional': 0,\n"
        "            'total': 2, 'required_missing': ['Swiss-Prot']}\n"
        "_fake = types.SimpleNamespace(run_checks=_run_checks, "
        "summary=_summary)\n"
        "onboarding._load_doctor = lambda: _fake\n"
        f"onboarding.render_system_status({str(root)!r}, {str(out)!r})\n"
    )
    at = _apptest(script)
    assert not at.exception
    assert marker.exists()
    called = marker.read_text(encoding="utf-8").strip()
    assert called == f"{root}|{out}"
    assert len(at.dataframe) == 1
    table = at.dataframe[0].value.to_string()
    for token in ("Python", "Swiss-Prot", "Categoría", "Comprobación"):
        assert token in table, token
    markdown = "\n".join(item.value for item in at.markdown)
    assert "correctos" in markdown
    assert at.warning  # falta un recurso obligatorio


@requires_apptest
def test_render_system_status_doctor_error_does_not_break(tmp_path):
    root = tmp_path / "data"
    out = tmp_path / "out"
    script = (
        "import types\n"
        "def _boom(data_root=None, out_root=None):\n"
        "    raise RuntimeError('diagnóstico roto')\n"
        "_fake = types.SimpleNamespace(run_checks=_boom)\n"
        "onboarding._load_doctor = lambda: _fake\n"
        f"onboarding.render_system_status({str(root)!r}, {str(out)!r})\n"
    )
    at = _apptest(script)
    assert not at.exception
    text = "\n".join(item.value for item in at.warning)
    assert "diagnóstico" in text or "No se pudo" in text


@requires_apptest
def test_render_system_status_buttons_run_setup_with_panels_flag(tmp_path):
    root = tmp_path / "data"
    out = tmp_path / "out"
    calls = tmp_path / "setup_calls.txt"
    script = (
        "def _fake_setup(data_root, *, panels):\n"
        f"    open({str(calls)!r}, 'a').write("
        "str(data_root) + '|' + str(bool(panels)) + '\\n')\n"
        "    command = ['python', '-m', 'webapp.setup_data',\n"
        "               '--data-root', str(data_root)]\n"
        "    if panels:\n"
        "        command.append('--panels')\n"
        "    return {'ok': True, 'code': 0, 'output': 'Listo.',\n"
        "            'command': command}\n"
        "onboarding.run_setup = _fake_setup\n"
        "onboarding._load_doctor = lambda: None\n"
        f"onboarding.render_system_status({str(root)!r}, {str(out)!r})\n"
    )
    at = _apptest(script)
    assert not at.exception
    assert not calls.exists()  # ningún botón pulsado todavía

    # 1) Confirmar la descarga y pulsar el botón de datos.
    at = at.checkbox[0].check().run()
    index = _button_index(at, onboarding.DOWNLOAD_LABEL)
    at = at.button[index].click().run()
    assert not at.exception
    lines = calls.read_text(encoding="utf-8").splitlines()
    assert lines == [f"{root}|False"]
    assert "Comando completado" in "\n".join(item.value for item in at.success)
    assert any("Listo." in code.value for code in at.code)

    # 2) Pulsar el botón de paneles (sin red) en una sesión limpia.
    at = _apptest(script)
    index = _button_index(at, onboarding.PANELS_LABEL)
    at = at.button[index].click().run()
    assert not at.exception
    lines = calls.read_text(encoding="utf-8").splitlines()
    assert lines == [f"{root}|False", f"{root}|True"]


@requires_apptest
def test_render_system_status_recheck_reruns_doctor(tmp_path):
    root = tmp_path / "data"
    out = tmp_path / "out"
    marker = tmp_path / "checks.txt"
    script = (
        "import types\n"
        "def _run_checks(data_root=None, out_root=None):\n"
        f"    open({str(marker)!r}, 'a').write('run\\n')\n"
        "    return [types.SimpleNamespace(category='Python', label='Python',\n"
        "        status='ok', required=True, detail='', fix='')]\n"
        "def _summary(checks):\n"
        "    return {'ok': 1, 'missing': 0, 'warn': 0, 'optional': 0,\n"
        "            'total': 1, 'required_missing': 0}\n"
        "_fake = types.SimpleNamespace(run_checks=_run_checks, "
        "summary=_summary)\n"
        "onboarding._load_doctor = lambda: _fake\n"
        f"onboarding.render_system_status({str(root)!r}, {str(out)!r})\n"
    )
    at = _apptest(script)
    assert not at.exception
    assert marker.read_text(encoding="utf-8").count("run") == 1
    index = _button_index(at, onboarding.RECHECK_LABEL)
    at = at.button[index].click().run()
    assert not at.exception
    # El botón invalida la caché de sesión y vuelve a diagnosticar.
    assert marker.read_text(encoding="utf-8").count("run") == 2
    assert len(at.dataframe) == 1
