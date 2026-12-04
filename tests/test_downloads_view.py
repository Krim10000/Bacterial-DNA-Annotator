"""Pruebas offline de ``webapp/downloads_view.py`` (Fase 3: Descargas).

Todo se ejecuta sobre ``tmp_path`` como ``out_root``: no se toca ``out_fl/``,
no se usa la red ni se ejecutan módulos. Se comprueban:

- la lectura de manifiestos de módulo (``module_outputs``): manifiesto
  corrupto ignorado, salidas relativas resueltas contra la carpeta del
  manifiesto y contra ``out_root``, salidas ausentes contadas pero no
  descargables y manifiestos sin ``ok``/``genome`` tolerados;
- la lectura de corridas (``run_outputs``): ``run.json`` y ``report.md``
  existentes, corrida sin informe y ``run.json`` corrupto ignorado;
- el resumen (``download_summary``): conteos, bytes existentes y tolerancia a
  una raíz vacía o inexistente;
- la normalización de subvistas y que ``render`` delega en la subvista activa,
  respeta ``subview`` explícito, recuerda la subvista en sesión, pinta la tabla
  de corridas con sus botones, muestra como ruta las salidas de más de 8 MB y
  navega desde los estados vacíos;
- que importar el módulo no arranca Streamlit (subproceso con ``streamlit``
  bloqueado) y que expone la API esperada tanto en modo paquete como plano.

``render`` se ejercita con un Streamlit falso: no hace falta el runtime de
Streamlit ni la carpeta ``out_fl/`` real.
"""
from __future__ import annotations

import importlib
import json
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
WEBAPP = ROOT / "webapp"
if str(WEBAPP) not in sys.path:
    sys.path.insert(0, str(WEBAPP))

import downloads_view as dv  # noqa: E402

API = ("render", "module_outputs", "run_outputs", "download_summary",
       "normalize_subview")


# ---------------------------------------------------------------------------
# Fixtures y utilidades
# ---------------------------------------------------------------------------
@pytest.fixture(autouse=True)
def _tr_identidad(monkeypatch):
    """``tr`` identidad: las pruebas comparan las claves en español."""
    monkeypatch.setattr(dv, "tr", lambda text="": text)


def _write_json(path: Path, data: object) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(data), encoding="utf-8")


def _write_text(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")


@pytest.fixture
def out_root(tmp_path: Path) -> Path:
    """``out_root`` con dos corridas válidas, una corrupta y dos manifiestos."""
    root = tmp_path / "out"

    # Corrida 1: con informe en ``report_path`` vacío (se detecta por archivo).
    _write_json(root / "runs" / "run-1" / "run.json", {
        "schema": 1, "id": "run-1",
        "created_at": "2026-01-01T10:00:00+00:00",
        "kind": "anotacion", "genome": "g1", "label": "G1 demo",
        "profile": "estudiante", "status": "done", "elapsed": 12.5,
        "report_path": "",
    })
    _write_text(root / "runs" / "run-1" / "report.md", "# Informe de G1\n")
    # Corrida 2: sin informe, más reciente.
    _write_json(root / "runs" / "run-2" / "run.json", {
        "schema": 1, "id": "run-2",
        "created_at": "2026-01-03T10:00:00+00:00",
        "kind": "modulo", "genome": "g2", "label": "", "profile": "",
        "status": "partial", "elapsed": 90.0, "report_path": "",
    })
    # Corrida corrupta: se ignora.
    _write_text(root / "runs" / "run-bad" / "run.json", "{esto no es json")

    # Manifiesto de módulo con salidas relativas, absolutas y ausentes.
    manifest_dir = root / "annotation" / "g1"
    _write_text(manifest_dir / "a.gff", "##gff-version 3\n" + "x" * 100)
    _write_text(root / "annotation" / "g1" / "b.tsv", "a\tb\n" + "y" * 50)
    external = tmp_path / "externo" / "tabla.tsv"
    _write_text(external, "externo\n")
    _write_json(manifest_dir / "run_manifest.json", {
        "schema": 1, "module": "annotation", "genome": "g1", "ok": True,
        "finished_at": "2026-02-01T00:00:00+00:00", "elapsed_s": 3.2,
        "outputs": {
            "rel": "a.gff",
            "desde_out": "annotation/g1/b.tsv",
            "absoluta": str(external),
            "missing": "annotation/g1/nope.tsv",
        },
    })
    # Manifiesto tolerable: sin module/genome/ok/outputs (se deduce de la ruta).
    _write_json(root / "tolerante" / "run_manifest.json", {
        "schema": 1, "outputs": [],
    })
    # Manifiesto corrupto: se ignora.
    _write_text(root / "broken" / "g1" / "run_manifest.json", "{oops")
    return root


# ---------------------------------------------------------------------------
# module_outputs
# ---------------------------------------------------------------------------
def test_module_outputs_lee_manifiestos_y_resuelve_rutas(out_root: Path,
                                                        tmp_path: Path):
    rows = dv.module_outputs(out_root)
    # El manifest corrupto se ignora: quedan annotation y tolerante (orden por
    # fecha descendente, y el tolerable no declara fecha).
    assert [row["module"] for row in rows] == ["annotation", "tolerante"]

    row = rows[0]
    assert set(row) >= {"module", "genome", "manifest_path", "outputs",
                        "n_outputs", "created", "ok"}
    assert row["module"] == "annotation"
    assert row["genome"] == "g1"
    assert row["ok"] is True
    assert row["created"] == "2026-02-01T00:00:00+00:00"
    assert row["elapsed"] == pytest.approx(3.2)
    assert Path(row["manifest_path"]) == (
        out_root / "annotation" / "g1" / "run_manifest.json")

    outputs = row["outputs"]
    assert set(outputs) == {"rel", "desde_out", "absoluta", "missing"}
    # Relativa a la carpeta del manifiesto.
    assert Path(outputs["rel"]) == out_root / "annotation" / "g1" / "a.gff"
    # Relativa a out_root cuando la carpeta del manifiesto no la contiene.
    assert Path(outputs["desde_out"]) == out_root / "annotation" / "g1" / "b.tsv"
    # Absoluta: se respeta tal cual.
    assert Path(outputs["absoluta"]) == tmp_path / "externo" / "tabla.tsv"
    # Ausente: se declara (con la interpretación relativa a out_root) pero no
    # cuenta como existente.
    assert Path(outputs["missing"]) == out_root / "annotation" / "g1" / "nope.tsv"

    assert row["n_outputs"] == 4
    assert row["n_existing"] == 3


def test_module_outputs_manifiesto_sin_metadatos_es_tolerante(out_root: Path):
    row = next(item for item in dv.module_outputs(out_root)
               if item["module"] == "tolerante")
    assert row["genome"] == ""
    assert row["outputs"] == {}
    assert row["n_outputs"] == 0
    assert row["n_existing"] == 0
    assert row["ok"] is True  # Missing `ok` no se interpreta como fallo.
    assert row["created"] == ""


def test_module_outputs_ok_false_se_respeta(tmp_path: Path):
    root = tmp_path / "out"
    _write_json(root / "failing" / "g" / "run_manifest.json", {
        "module": "failing", "genome": "g", "ok": False,
        "started_at": "2026-01-01T00:00:00+00:00",
        "outputs": {"tabla": "failing/g/tabla.tsv"},
    })
    row = dv.module_outputs(root)[0]
    assert row["ok"] is False
    assert row["created"] == "2026-01-01T00:00:00+00:00"


def test_module_outputs_raiz_inexistente_no_lanza(tmp_path: Path):
    assert dv.module_outputs(tmp_path / "no-existe") == []
    assert dv.module_outputs("/ruta/que/no/existe/descargas_view") == []


# ---------------------------------------------------------------------------
# run_outputs
# ---------------------------------------------------------------------------
def test_run_outputs_lista_corridas_y_artefactos(out_root: Path):
    rows = dv.run_outputs(out_root)
    assert [row["id"] for row in rows] == ["run-2", "run-1"]  # más reciente 1º
    for row in rows:
        assert set(row) >= {"id", "genome", "label", "created_at", "status",
                            "report_path", "run_path", "kind", "profile",
                            "elapsed"}
        assert Path(row["run_path"]).is_file()
    # run-2 no tiene informe.
    assert rows[0]["report_path"] == ""
    assert rows[0]["status"] == "partial"
    assert rows[0]["elapsed"] == 90.0
    # run-2 no tenía label: se usa el genoma.
    assert rows[0]["label"] == "g2"
    # run-1 tiene report.md aunque su run.json no lo declarara.
    assert Path(rows[1]["report_path"]) == (
        out_root / "runs" / "run-1" / "report.md")
    assert rows[1]["label"] == "G1 demo"
    # ``run.json`` corrupto ignorado.
    assert "run-bad" not in [row["id"] for row in rows]


def test_run_outputs_raiz_vacia(tmp_path: Path):
    assert dv.run_outputs(tmp_path / "vacio") == []


def test_run_outputs_report_path_inexistente_no_rompe(tmp_path: Path):
    root = tmp_path / "out"
    _write_json(root / "runs" / "run-x" / "run.json", {
        "id": "run-x", "created_at": "2026-01-01T10:00:00+00:00",
        "kind": "anotacion", "genome": "gx", "status": "done",
        "report_path": "/ruta/que/no/existe/report.md",
    })
    row = dv.run_outputs(root)[0]
    assert row["report_path"] == ""
    assert Path(row["run_path"]).is_file()


# ---------------------------------------------------------------------------
# download_summary
# ---------------------------------------------------------------------------
def test_download_summary_conteos_y_bytes(out_root: Path, tmp_path: Path):
    summary = dv.download_summary(out_root)
    assert summary["n_runs"] == 2
    assert summary["n_manifests"] == 2
    assert summary["n_outputs"] == 4  # declaradas en total
    assert summary["n_files"] == 3    # existentes (las descargables)

    module_bytes = sum((
        (out_root / "annotation" / "g1" / "a.gff").stat().st_size,
        (out_root / "annotation" / "g1" / "b.tsv").stat().st_size,
        (tmp_path / "externo" / "tabla.tsv").stat().st_size,
    ))
    runs_bytes = sum((
        (out_root / "runs" / "run-1" / "run.json").stat().st_size,
        (out_root / "runs" / "run-2" / "run.json").stat().st_size,
        (out_root / "runs" / "run-1" / "report.md").stat().st_size,
    ))
    assert summary["module_bytes"] == module_bytes
    assert summary["runs_bytes"] == runs_bytes
    assert summary["total_bytes"] == module_bytes + runs_bytes
    assert summary["total_human"].endswith("B")


def test_download_summary_raiz_vacia_es_cero(tmp_path: Path):
    summary = dv.download_summary(tmp_path / "vacio")
    assert summary == {
        "n_runs": 0, "n_manifests": 0, "n_outputs": 0, "n_files": 0,
        "module_bytes": 0, "runs_bytes": 0, "total_bytes": 0,
        "total_human": "0 B",
    }


# ---------------------------------------------------------------------------
# Subvistas
# ---------------------------------------------------------------------------
def test_subvistas_y_normalizacion():
    assert [key for key, _ in dv.SUBVIEWS] == [
        "proyecto", "mis_analisis", "modulos"]
    assert dv.DEFAULT_SUBVIEW == "proyecto"
    assert dv.normalize_subview("proyecto") == "proyecto"
    assert dv.normalize_subview("runs") == "mis_analisis"
    assert dv.normalize_subview("Módulos") == "modulos"
    assert dv.normalize_subview("reports") == "proyecto"
    assert dv.normalize_subview(None) == "proyecto"
    assert dv.normalize_subview("inventada") == "proyecto"


# ---------------------------------------------------------------------------
# Streamlit falso para ejercitar ``render`` sin runtime
# ---------------------------------------------------------------------------
class _FakeCtx:
    def __enter__(self):
        return self

    def __exit__(self, *exc):
        return False


class _FakeColumn(_FakeCtx):
    def __init__(self, owner: "_FakeStreamlit"):
        self.owner = owner

    def caption(self, text, *args, **kwargs):
        self.owner.caption(text)

    def markdown(self, text, *args, **kwargs):
        self.owner.markdown(text)

    def metric(self, label, value, *args, **kwargs):
        self.owner.metric(label, value)

    def button(self, label, *args, **kwargs):
        return self.owner.button(label, *args, **kwargs)

    def download_button(self, label, data, **kwargs):
        return self.owner.download_button(label, data, **kwargs)


class _FakeStreamlit:
    """Registra lo que la vista dibuja; nunca toca el runtime real."""

    def __init__(self) -> None:
        self.session_state: dict = {}
        self.calls: list[tuple[str, object]] = []
        self.metrics: list[tuple[str, object]] = []
        self.downloads: list[dict] = []
        self.dataframes: list[object] = []
        self.expanders: list[str] = []
        self.button_result = False
        self.radio_value = None
        self.radio_index = None

    def _record(self, name: str, value: object = "") -> None:
        self.calls.append((name, value))

    def subheader(self, text, *args, **kwargs):
        self._record("subheader", text)

    def caption(self, text, *args, **kwargs):
        self._record("caption", text)

    def markdown(self, text, *args, **kwargs):
        self._record("markdown", text)

    def info(self, text, *args, **kwargs):
        self._record("info", text)

    def success(self, text, *args, **kwargs):
        self._record("success", text)

    def warning(self, text, *args, **kwargs):
        self._record("warning", text)

    def error(self, text, *args, **kwargs):
        self._record("error", text)

    def divider(self):
        self._record("divider")

    def columns(self, spec, gap=None):
        count = spec if isinstance(spec, int) else len(spec)
        return [_FakeColumn(self) for _ in range(count)]

    def radio(self, label, options, index=0, format_func=None, **kwargs):
        options = list(options)
        self._record("radio", label)
        self.radio_index = index
        key = kwargs.get("key")
        if key and key in self.session_state:
            value = self.session_state[key]
        else:
            value = options[index]
        if format_func is not None:
            self.formatted = [format_func(option) for option in options]
        self.radio_value = value
        return value

    def metric(self, label, value, *args, **kwargs):
        self.metrics.append((label, value))

    def dataframe(self, data, *args, **kwargs):
        self.dataframes.append(data)

    def expander(self, label, *args, **kwargs):
        self.expanders.append(label)
        return _FakeCtx()

    def button(self, label, *args, **kwargs):
        self._record("button", label)
        return self.button_result

    def download_button(self, label, data, **kwargs):
        self.downloads.append({"label": label, "data": data, **kwargs})
        return False

    def captions(self) -> str:
        return "\n".join(str(value) for name, value in self.calls
                         if name == "caption")


@pytest.fixture
def fake_st(monkeypatch) -> _FakeStreamlit:
    fake = _FakeStreamlit()
    monkeypatch.setattr(dv, "_streamlit", lambda: fake)
    return fake


class _FakeDownloadsUI:
    def __init__(self) -> None:
        self.roots: list[Path] = []

    def render(self, root):
        self.roots.append(Path(root))


def test_render_por_defecto_muestra_proyecto(fake_st, monkeypatch, tmp_path,
                                             out_root):
    ui = _FakeDownloadsUI()
    monkeypatch.setattr(dv, "_downloads_ui", lambda: ui)
    dv.render(out_root, tmp_path / "proyecto")
    assert fake_st.radio_value == "proyecto"
    assert fake_st.session_state[dv.SESSION_KEY] == "proyecto"
    assert ui.roots == [tmp_path / "proyecto"]
    labels = [label for label, _ in fake_st.metrics]
    assert labels == ["Corridas", "Manifiestos", "Salidas", "Tamaño total"]
    assert dict(fake_st.metrics)["Corridas"] == 2


def test_render_respeta_subview_explicito(fake_st, tmp_path, out_root):
    fake_st.session_state[dv.SESSION_KEY] = "proyecto"
    dv.render(out_root, tmp_path, subview="mis_analisis")
    assert fake_st.radio_value == "mis_analisis"
    assert fake_st.radio_index == 1
    assert fake_st.session_state[dv.SESSION_KEY] == "mis_analisis"


def test_render_acepta_alias_de_subview(fake_st, tmp_path, out_root):
    dv.render(out_root, tmp_path, subview="runs")
    assert fake_st.radio_value == "mis_analisis"


def test_render_recuerda_subvista_en_sesion(fake_st, tmp_path, tmp_path_factory):
    raiz = tmp_path_factory.mktemp("vacia")
    fake_st.session_state[dv.SESSION_KEY] = "modulos"
    dv.render(raiz, tmp_path, subview=None)
    assert fake_st.radio_value == "modulos"
    assert fake_st.radio_index == 2


def test_render_corridas_muestra_tabla_y_descargas(fake_st, tmp_path,
                                                   out_root):
    navegacion: list[str] = []
    dv.render(out_root, tmp_path, subview="mis_analisis",
              navigate=navegacion.append)
    etiquetas = [item["label"] for item in fake_st.downloads]
    assert etiquetas.count("⬇️ run.json") == 2  # dos corridas
    assert etiquetas.count("⬇️ informe") == 1
    archivos = [item["file_name"] for item in fake_st.downloads]
    assert "run-1.json" in archivos
    assert "run-2.json" in archivos
    assert "run-1_informe.md" in archivos
    # Sin informe no hay botón de informe para run-2.
    assert "run-2_informe.md" not in archivos
    # El run.json descargado es el del registro (JSON parseable).
    payload = next(item["data"] for item in fake_st.downloads
                   if item["file_name"] == "run-1.json")
    assert json.loads(payload.decode("utf-8"))["id"] == "run-1"
    # El botón final no navega mientras no se pulse.
    assert navegacion == []


def test_render_corridas_vacias_navega_a_anotar(fake_st, tmp_path):
    raiz = tmp_path / "vacio"
    fake_st.button_result = True
    navegacion: list[str] = []
    dv.render(raiz, tmp_path, subview="mis_analisis",
              navigate=navegacion.append)
    assert "annotate" in navegacion
    assert any("Analizar un FASTA" in str(value)
               for name, value in fake_st.calls if name == "button")


def test_render_modulos_tabla_expander_y_limite_de_tamano(fake_st, monkeypatch,
                                                          tmp_path):
    root = tmp_path / "out"
    manifest = root / "m" / "g" / "run_manifest.json"
    _write_text(root / "m" / "g" / "pequena.tsv", "x" * 10)
    _write_text(root / "m" / "g" / "grande.bin", "z" * 50)
    _write_json(manifest, {
        "module": "m", "genome": "g", "ok": True,
        "finished_at": "2026-03-01T00:00:00+00:00",
        "outputs": {
            "pequena": "pequena.tsv",
            "grande": "grande.bin",
            "ausente": "ausente.tsv",
        },
    })
    monkeypatch.setattr(dv, "MAX_DOWNLOAD_BYTES", 20)

    dv.render(root, tmp_path, subview="modulos")
    assert fake_st.expanders == ["📦 m · g"]
    assert len(fake_st.dataframes) == 1
    etiquetas = [item["label"] for item in fake_st.downloads]
    assert "⬇️ pequena" in etiquetas
    assert "⬇️ run_manifest.json" in etiquetas
    assert "⬇️ grande" not in etiquetas      # demasiado grande: solo la ruta
    assert "⬇️ ausente" not in etiquetas     # no existe
    captions = fake_st.captions()
    assert "Demasiado grande" in captions
    assert "No encontrado" in captions
    assert "usa la ruta del archivo" in captions


def test_render_modulos_estado_vacio(fake_st, tmp_path):
    dv.render(tmp_path / "vacio", tmp_path, subview="modulos")
    assert fake_st.expanders == []
    captions = fake_st.captions()
    assert "Avanzado → Módulos" in captions


def test_render_boton_final_abre_mis_analisis(fake_st, monkeypatch, tmp_path,
                                              out_root):
    ui = _FakeDownloadsUI()
    monkeypatch.setattr(dv, "_downloads_ui", lambda: ui)
    fake_st.button_result = True
    navegacion: list[str] = []
    dv.render(out_root, tmp_path, subview="proyecto", navigate=navegacion.append)
    assert "runs" in navegacion
    assert any("Abrir Mis análisis" in str(value)
               for name, value in fake_st.calls if name == "button")


# ---------------------------------------------------------------------------
# Import: sin Streamlit y API en modo paquete
# ---------------------------------------------------------------------------
_BLOCK_STREAMLIT = """
import sys
sys.path.insert(0, {webapp!r})
sys.path.insert(0, {root!r})


class _BlockStreamlit:
    def find_spec(self, name, path=None, target=None):
        if name.split(".")[0] == "streamlit":
            raise ImportError("streamlit bloqueado por la prueba")
        return None


sys.meta_path.insert(0, _BlockStreamlit())
import downloads_view

assert callable(downloads_view.render)
assert callable(downloads_view.module_outputs)
assert callable(downloads_view.run_outputs)
assert callable(downloads_view.download_summary)
assert downloads_view._store is not None, "modules.store no se pudo importar"
assert downloads_view.module_outputs("/ruta/que/no/existe") == []
assert downloads_view.run_outputs("/ruta/que/no/existe") == []
assert downloads_view.download_summary("/ruta/que/no/existe")["total_bytes"] == 0
print("sin-streamlit-ok")
"""


def test_importar_no_ejecuta_streamlit():
    script = _BLOCK_STREAMLIT.format(webapp=str(WEBAPP), root=str(ROOT))
    proc = subprocess.run(
        [sys.executable, "-c", script], cwd=str(ROOT),
        capture_output=True, text=True, timeout=120,
    )
    assert proc.returncode == 0, proc.stderr
    assert "sin-streamlit-ok" in proc.stdout


def test_api_de_paquete():
    if str(ROOT) not in sys.path:
        sys.path.insert(0, str(ROOT))
    package = importlib.import_module("webapp.downloads_view")
    for name in API:
        assert callable(getattr(package, name)), name
    assert package.SUBVIEWS == dv.SUBVIEWS
    assert package.DEFAULT_SUBVIEW == "proyecto"
