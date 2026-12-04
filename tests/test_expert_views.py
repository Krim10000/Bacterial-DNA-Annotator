"""Pruebas de las páginas del **modo experto**: benchmarks y API/CLI.

Cubren tres capas, sin red, sin subprocesos de la app y sin Streamlit real:

- helpers puros de ``webapp/benchmarks_view.py``: lectura tolerante del TSV,
  conteo por estado, filtros, exportación TSV y enlaces a docs;
- helpers puros de ``webapp/api_view.py``: comandos documentados y ejemplo del
  manifiesto ``run_manifest.json`` (serializable a JSON);
- que importar ambos módulos no arranca Streamlit (subproceso con
  ``streamlit`` bloqueado) y que el import dual paquete/plano funciona.

Los AppTest de ``render`` son opcionales: se saltan si
``streamlit.testing`` no está disponible.
"""
from __future__ import annotations

import csv
import importlib
import io
import json
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
WEBAPP = ROOT / "webapp"
for _path in (str(ROOT), str(WEBAPP)):
    if _path not in sys.path:
        sys.path.insert(0, _path)

import api_view  # noqa: E402
import benchmarks_view  # noqa: E402
import i18n  # noqa: E402

try:  # pragma: no cover - Streamlit está en las dependencias de la GUI
    from streamlit.testing.v1 import AppTest
except Exception:  # pragma: no cover
    AppTest = None

requires_apptest = pytest.mark.skipif(
    AppTest is None, reason="streamlit.testing no disponible",
)

HEADER = "module\tstatus\tdataset\tmetric\tvalue\tsource\n"
VALID_ANNOTATION = (
    "annotation\tvalidated\t40 genomas RefSeq\tparidad CDS\tdiagnóstico"
    "\tdocs/ANNOTATION_PARITY.md\n"
)
VALID_RRna = (
    "rrna\tno_gold\tgenomas RefSeq\tcoordenadas 16S/23S\tparidad por clase"
    "\tdocs/ANNOTATION_PARITY.md\n"
)


@pytest.fixture(autouse=True)
def _spanish():
    i18n.set_language("es")
    yield
    i18n.set_language("es")


def _write_registry(path: Path, text: str = "") -> Path:
    path.write_text(text or (HEADER + VALID_ANNOTATION + VALID_RRna),
                    encoding="utf-8")
    return path


# ---------------------------------------------------------------------------
# benchmarks_view.registry_rows
# ---------------------------------------------------------------------------
def test_registry_rows_reads_valid_rows(tmp_path):
    registry = _write_registry(tmp_path / "registry.tsv")
    rows = benchmarks_view.registry_rows(registry)
    assert [row["module"] for row in rows] == ["annotation", "rrna"]
    assert rows[0]["status"] == "validated"
    assert rows[1]["status"] == "no_gold"
    for row in rows:
        assert tuple(row) == benchmarks_view.COLUMNS
        assert all(isinstance(value, str) for value in row.values())
    assert rows[0]["source"] == "docs/ANNOTATION_PARITY.md"


def test_registry_rows_skips_empty_and_incomplete_lines(tmp_path):
    text = (
        HEADER
        + VALID_ANNOTATION
        + "\n"
        + "solo_un_campo\n"
        + "rrna\t\n"
        + VALID_RRna
    )
    registry = _write_registry(tmp_path / "registry.tsv", text)
    rows = benchmarks_view.registry_rows(registry)
    assert [row["module"] for row in rows] == ["annotation", "rrna"]


def test_registry_rows_normalizes_status_to_lowercase(tmp_path):
    text = HEADER + "oric\tPARTIAL\tDoriC\torigen\t271/400\tdocs/ORIC.md\n"
    registry = _write_registry(tmp_path / "registry.tsv", text)
    rows = benchmarks_view.registry_rows(registry)
    assert rows and rows[0]["status"] == "partial"


def test_registry_rows_tolerates_missing_file_and_bad_header(tmp_path):
    assert benchmarks_view.registry_rows(tmp_path / "no-existe.tsv") == []
    bad = tmp_path / "malo.tsv"
    bad.write_text("otra_columna\nvalor\n", encoding="utf-8")
    assert benchmarks_view.registry_rows(bad) == []
    empty = tmp_path / "vacio.tsv"
    empty.write_text("", encoding="utf-8")
    assert benchmarks_view.registry_rows(empty) == []


def test_registry_rows_default_path_is_project_registry():
    assert benchmarks_view.REGISTRY_PATH.name == "registry.tsv"
    assert benchmarks_view.REGISTRY_PATH.parent.name == "benchmarks"
    assert benchmarks_view.REGISTRY_PATH.exists()
    rows = benchmarks_view.registry_rows()
    assert rows, "el registro del proyecto no debería estar vacío"
    assert all(row["module"] for row in rows)
    assert rows == benchmarks_view.registry_rows(benchmarks_view.REGISTRY_PATH)


def test_registry_rows_accepts_str_path(tmp_path):
    registry = _write_registry(tmp_path / "registry.tsv")
    assert benchmarks_view.registry_rows(str(registry)) == \
        benchmarks_view.registry_rows(registry)


# ---------------------------------------------------------------------------
# benchmarks_view.status_counts
# ---------------------------------------------------------------------------
def test_status_counts_counts_each_declared_status(tmp_path):
    text = (
        HEADER
        + VALID_ANNOTATION
        + "rrna\tpartial\tdataset\tmetric\tvalue\tsource\n"
        + "oric\tpartial\tdataset\tmetric\tvalue\tsource\n"
        + "metabolism\tdescriptive\tdataset\tmetric\tvalue\tsource\n"
        + VALID_RRna
    )
    rows = benchmarks_view.registry_rows(_write_registry(
        tmp_path / "registry.tsv", text))
    counts = benchmarks_view.status_counts(rows)
    assert counts["validated"] == 1
    assert counts["partial"] == 2
    assert counts["descriptive"] == 1
    assert counts["no_gold"] == 1
    assert set(benchmarks_view.STATUS_ORDER) <= set(counts)


def test_status_counts_empty_and_unknown():
    counts = benchmarks_view.status_counts([])
    assert counts == {status: 0 for status in benchmarks_view.STATUS_ORDER}
    counts = benchmarks_view.status_counts(
        [{"module": "x", "status": "not_applicable"},
         {"module": "y", "status": ""}])
    assert counts["not_applicable"] == 1
    assert counts[benchmarks_view.UNKNOWN_STATUS] == 1
    assert counts["validated"] == 0


# ---------------------------------------------------------------------------
# benchmarks_view.filter_rows / rows_to_tsv
# ---------------------------------------------------------------------------
_ROWS = [
    {"module": "annotation", "status": "validated", "dataset": "RefSeq",
     "metric": "paridad", "value": "ok", "source": "docs/A.md"},
    {"module": "oric", "status": "partial", "dataset": "DoriC",
     "metric": "origen", "value": "271/400", "source": "docs/O.md"},
    {"module": "metabolism", "status": "no_gold", "dataset": "Rhea",
     "metric": "rutas", "value": "cobertura", "source": "docs/M.md"},
]


def test_filter_rows_by_status_and_search():
    assert [row["module"] for row in benchmarks_view.filter_rows(_ROWS)] == \
        ["annotation", "oric", "metabolism"]
    partial = benchmarks_view.filter_rows(_ROWS, {"partial"})
    assert [row["module"] for row in partial] == ["oric"]
    searched = benchmarks_view.filter_rows(_ROWS, None, "ORI")
    assert [row["module"] for row in searched] == ["oric"]
    assert benchmarks_view.filter_rows(_ROWS, {"partial"}, "meta") == []
    assert benchmarks_view.filter_rows(_ROWS, []) == []
    without_status = benchmarks_view.filter_rows(
        [{"module": "x", "status": ""}, {"module": "y", "status": "validated"}],
        {benchmarks_view.UNKNOWN_STATUS})
    assert [row["module"] for row in without_status] == ["x"]


def test_rows_to_tsv_has_header_and_only_filtered_rows():
    text = benchmarks_view.rows_to_tsv([_ROWS[1]])
    parsed = list(csv.reader(io.StringIO(text), delimiter="\t"))
    assert parsed[0] == list(benchmarks_view.COLUMNS)
    assert parsed[1][0] == "oric"
    assert len(parsed) == 2
    assert text.endswith("\n")


def test_rows_to_tsv_sanitizes_tabs_and_newlines():
    rows = [{"module": "x", "status": "partial", "dataset": "a\tb",
             "metric": "c\nd", "value": "", "source": ""}]
    parsed = list(csv.reader(io.StringIO(benchmarks_view.rows_to_tsv(rows)),
                             delimiter="\t"))
    assert len(parsed[1]) == len(benchmarks_view.COLUMNS)


def test_multiple_filtered_rows_survive_roundtrip(tmp_path):
    registry = _write_registry(tmp_path / "registry.tsv")
    rows = benchmarks_view.registry_rows(registry)
    text = benchmarks_view.rows_to_tsv(rows)
    reparsed = list(csv.DictReader(io.StringIO(text), delimiter="\t"))
    assert [row["module"] for row in reparsed] == [row["module"] for row in rows]


def test_docs_links_are_absolute_github_urls():
    assert benchmarks_view.DOCS == (
        "BENCHMARK_REGISTRY.md", "BENCHMARK.md", "BENCHMARK_ENV.md")
    for name in benchmarks_view.DOCS:
        url = benchmarks_view.docs_url(name)
        assert url.startswith("https://github.com/")
        assert url.endswith("dna_poc/docs/" + name)


# ---------------------------------------------------------------------------
# api_view.commands
# ---------------------------------------------------------------------------
_REQUIRED_COMMAND_KEYS = {"id", "label", "command", "description"}


def test_commands_are_well_formed():
    commands = api_view.commands()
    assert len(commands) >= 6
    ids = [entry["id"] for entry in commands]
    assert len(set(ids)) == len(ids)
    for entry in commands:
        assert _REQUIRED_COMMAND_KEYS <= set(entry), entry
        for key in _REQUIRED_COMMAND_KEYS:
            assert isinstance(entry[key], str) and entry[key].strip(), entry
        assert not entry["command"].startswith("sudo")
        assert "\n" not in entry["command"]


def test_commands_cover_the_documented_tools():
    text = "\n".join(entry["command"] for entry in api_view.commands())
    for needle in (
        "python -m webapp.pipeline",
        "python -m modules --list",
        "python -m modules --selftest all",
        "python -m modules --describe",
        "python -m webapp.doctor --json",
        "bash install.sh --full",
        "check_benchmarks.py --strict",
        "python -m webapp.setup_data",
    ):
        assert needle in text, needle
    descriptions = "\n".join(entry["description"] for entry in api_view.commands())
    assert "no tiene un `--json` global" in descriptions


def test_commands_returns_copies():
    first = api_view.commands()
    first[0]["command"] = "mutado"
    assert api_view.commands()[0]["command"] != "mutado"


# ---------------------------------------------------------------------------
# api_view.manifest_example / contrato
# ---------------------------------------------------------------------------
def test_manifest_example_is_json_serializable():
    manifest = api_view.manifest_example()
    encoded = json.dumps(manifest, ensure_ascii=False)
    assert isinstance(encoded, str)
    assert json.loads(encoded) == manifest


def test_manifest_example_has_the_declared_schema():
    manifest = api_view.manifest_example()
    for key in ("module", "version", "genome", "options", "inputs", "outputs",
                "metrics", "credits", "created_at"):
        assert key in manifest, key
    assert isinstance(manifest["module"], str) and manifest["module"]
    assert isinstance(manifest["options"], dict)
    assert isinstance(manifest["inputs"], dict)
    assert isinstance(manifest["outputs"], dict)
    assert isinstance(manifest["metrics"], dict)
    assert isinstance(manifest["credits"], list) and manifest["credits"]
    assert all(credit.get("source_id") for credit in manifest["credits"])
    # El ejemplo no inventa resultados: los métricos no medidos son None.
    assert all(value is None for value in manifest["metrics"].values())


def test_manifest_example_returns_independent_values():
    first = api_view.manifest_example()
    first["options"]["cds"] = False
    assert api_view.manifest_example()["options"]["cds"] is True


def test_contract_rows_cover_required_module_fields():
    rows = api_view.contract_rows()
    fields = {row["Campo"] for row in rows}
    for field in ("id", "name", "category", "scope", "modes", "input_kind",
                  "consumes", "produces", "options", "deliverable",
                  "credits"):
        assert field in fields, field
    assert all(row["Qué declara"].strip() for row in rows)


def test_api_docs_links_are_absolute_github_urls():
    assert api_view.DOCS == (
        "MODULE_CONTRACT.md", "MODULE_REGISTRY.md", "DATA_LAYOUT.md")
    for name in api_view.DOCS:
        assert api_view.docs_url(name).endswith("dna_poc/docs/" + name)


# ---------------------------------------------------------------------------
# Import dual y sin Streamlit
# ---------------------------------------------------------------------------
def test_package_import_exposes_the_same_helpers():
    package_benchmarks = importlib.import_module("webapp.benchmarks_view")
    package_api = importlib.import_module("webapp.api_view")
    for name in ("registry_rows", "status_counts", "filter_rows", "rows_to_tsv",
                 "render"):
        assert callable(getattr(package_benchmarks, name)), name
    for name in ("commands", "manifest_example", "contract_rows", "render"):
        assert callable(getattr(package_api, name)), name
    assert package_benchmarks.status_counts([]) == benchmarks_view.status_counts([])
    assert package_api.manifest_example() == api_view.manifest_example()


_BLOCK_STREAMLIT = """
import json
import sys
import tempfile
from pathlib import Path


class _BlockStreamlit:
    def find_spec(self, name, path=None, target=None):
        if name.split(".")[0] == "streamlit":
            raise ImportError("streamlit bloqueado por la prueba")
        return None


sys.meta_path.insert(0, _BlockStreamlit())
sys.path.insert(0, {webapp!r})

import api_view
import benchmarks_view

assert len(api_view.commands()) >= 6
assert json.dumps(api_view.manifest_example())
assert benchmarks_view.status_counts([])["validated"] == 0
assert benchmarks_view.registry_rows(
    Path(tempfile.gettempdir()) / "no-existe-modo-experto.tsv") == []
print("sin-streamlit-ok")
"""


def test_importar_paginas_expertas_no_ejecuta_streamlit():
    script = _BLOCK_STREAMLIT.format(webapp=str(WEBAPP))
    proc = subprocess.run(
        [sys.executable, "-c", script], cwd=str(ROOT),
        capture_output=True, text=True, timeout=120,
    )
    assert proc.returncode == 0, proc.stderr
    assert "sin-streamlit-ok" in proc.stdout


# ---------------------------------------------------------------------------
# AppTest (opcional): render sin ejecutar comandos ni red
# ---------------------------------------------------------------------------
def _apptest(script: str):
    prelude = (
        "import sys\n"
        f"sys.path.insert(0, {str(WEBAPP)!r})\n"
    )
    return AppTest.from_string(prelude + script, default_timeout=120).run()


@requires_apptest
def test_benchmarks_render_apptest(tmp_path):
    registry = _write_registry(tmp_path / "registry.tsv")
    at = _apptest(
        "import pathlib\n"
        "import benchmarks_view\n"
        "benchmarks_view.REGISTRY_PATH = pathlib.Path({path!r})\n"
        "benchmarks_view.render(None, None, navigate=lambda page: None)\n"
        .format(path=str(registry)))
    assert not at.exception
    metrics = {metric.label: metric.value for metric in at.metric}
    assert any("Validado" in label for label in metrics), metrics
    assert any("Sin gold" in label for label in metrics), metrics
    assert int(next(value for label, value in metrics.items()
                   if "Parcial" in label)) == 0
    table = "\n".join(frame.value.to_string() for frame in at.dataframe)
    assert "annotation" in table and "rrna" in table


@requires_apptest
def test_api_render_apptest():
    at = _apptest(
        "import api_view\n"
        "api_view.render(None, None, navigate=lambda page: None)\n")
    assert not at.exception
    code = "\n".join(block.value for block in at.code)
    assert "python -m webapp.pipeline" in code
    assert "python -m webapp.doctor --json" in code
    table = "\n".join(frame.value.to_string() for frame in at.dataframe)
    assert "input_kind" in table and "credits" in table
