"""Tests del contrato de layout y de ``tools/audit_data_layout.py``.

No dependen de ``data/`` ni de ``out/`` reales: todos los fixtures viven en
directorios temporales. Fijan el criterio de la auditoría: carpeta ajena en
``out/``, manifiesto ausente (informativo), sección ``Salidas`` obligatoria y
deuda de escrituras a ``data_root``.
"""
from __future__ import annotations

import importlib.util
import json
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
TOOL = ROOT / "tools" / "audit_data_layout.py"
DATA_LAYOUT = ROOT / "docs" / "DATA_LAYOUT.md"
REPO_LAYOUT = ROOT / "docs" / "REPO_LAYOUT.md"
SCRIPTS_README = ROOT / "scripts" / "README.md"
ARCHIVE_MOVES = ROOT / "docs" / "ARCHIVE_MOVES.md"
BASELINE = ROOT / "docs" / "DATA_LAYOUT_BASELINE.json"
TOOLS_README = ROOT / "tools" / "README.md"


def _load_tool():
    spec = importlib.util.spec_from_file_location("audit_data_layout", TOOL)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    # Las dataclasses resuelven anotaciones con sys.modules[__module__].
    sys.modules.setdefault(spec.name, module)
    spec.loader.exec_module(module)
    return module


mod = _load_tool()


# ---------------------------------------------------------------------------
# Fixtures sintéticos
# ---------------------------------------------------------------------------
def _write(path: Path, text: str = "") -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")
    return path


def _module(root: Path, module_id: str, *, salidas: bool = True,
            body: str = "def run(ctx, inputs=None):\n    return None\n",
            module_py: bool = True) -> None:
    """Crea ``modules/<id>/module.py`` (y README con o sin Salidas)."""
    if module_py:
        _write(root / "modules" / module_id / "module.py", body)
    if salidas:
        readme = (f"# {module_id}\n\n## Salidas\n\n```text\n"
                  f"out/{module_id}/<genoma>/tabla.tsv\n```\n")
    else:
        readme = f"# {module_id}\n\n## Qué hace\n\nNada todavía.\n"
    _write(root / "modules" / module_id / "README.md", readme)


def _manifest(root: Path, module_id: str, genome: str = "genoma") -> Path:
    path = _write(root / "out" / module_id / genome / "run_manifest.json",
                  json.dumps({"module": module_id, "genome": genome,
                              "schema": 1, "ok": True}))
    return path


def _run_tool(root: Path, *args: str) -> subprocess.CompletedProcess[str]:
    return subprocess.run(
        [sys.executable, str(TOOL), "--root", str(root), *args],
        capture_output=True, text=True, cwd=str(ROOT), timeout=120)


def _audit_json(root: Path, *args: str) -> tuple[subprocess.CompletedProcess,
                                                 dict]:
    result = _run_tool(root, "--json", *args)
    return result, json.loads(result.stdout)


# ---------------------------------------------------------------------------
# Documentación del layout
# ---------------------------------------------------------------------------
def test_documento_de_layout_existe_y_cubre_el_contrato():
    assert DATA_LAYOUT.is_file(), "falta docs/DATA_LAYOUT.md"
    text = DATA_LAYOUT.read_text(encoding="utf-8")
    for marker in (
            "out/<module_id>/<genoma>/", "run_manifest.json",
            "run_ledger.jsonl", "data_root", "solo lectura",
            "benchmarks/", "provenance/", "reports/", "results/", "cache/",
            "logs/", ".gitignore", "legado", "Deuda",
            "DATA_LAYOUT_BASELINE.json", "out-herramienta"):
        assert marker in text, f"docs/DATA_LAYOUT.md no menciona {marker!r}"


def test_documentos_de_raiz_y_politica_de_scripts():
    assert REPO_LAYOUT.is_file(), "falta docs/REPO_LAYOUT.md"
    repo = REPO_LAYOUT.read_text(encoding="utf-8")
    for marker in ("modules/", "tools/", "scripts/", "webapp/", "archive/",
                   "DATA_LAYOUT.md", "MODULE_CONTRACT.md"):
        assert marker in repo, f"docs/REPO_LAYOUT.md no menciona {marker!r}"
    assert SCRIPTS_README.is_file()
    scripts = SCRIPTS_README.read_text(encoding="utf-8")
    for marker in ("cuarentena", "No se añaden scripts nuevos",
                   "modules/", "tools/"):
        assert marker in scripts, \
            f"scripts/README.md no documenta la política: {marker!r}"


def test_baseline_versionado_existe_y_es_valido():
    assert BASELINE.is_file(), "falta docs/DATA_LAYOUT_BASELINE.json"
    data = json.loads(BASELINE.read_text(encoding="utf-8"))
    assert data.get("schema") == 1
    assert isinstance(data.get("known"), dict)
    outputs = data.get("tool_outputs")
    assert isinstance(outputs, dict) and outputs
    # Las salidas de tools/ de ejemplo deben estar registradas y documentadas.
    for name in ("hypothesis_benchmark", "loop_hypothesis_catalog"):
        assert name in outputs, f"baseline no registra out/{name}"
        assert outputs[name].get("producer")
        assert outputs[name].get("docs")


def test_tools_readme_documenta_la_auditoria_y_el_contrato():
    assert TOOLS_README.is_file()
    text = TOOLS_README.read_text(encoding="utf-8")
    assert "audit_data_layout.py" in text
    assert "DATA_LAYOUT.md" in text


def test_registro_de_archivos_movidos():
    assert ARCHIVE_MOVES.is_file(), "falta docs/ARCHIVE_MOVES.md"
    text = ARCHIVE_MOVES.read_text(encoding="utf-8")
    assert "archive/" in text and "motivo" in text.lower()


# ---------------------------------------------------------------------------
# La herramienta corre en un proyecto vacío
# ---------------------------------------------------------------------------
def test_auditoria_en_tmp_vacio_pasa_sin_romperse(tmp_path: Path):
    result = _run_tool(tmp_path, "--check")
    assert result.returncode == 0, result.stderr
    assert "Sin hallazgos" in result.stdout
    result, payload = _audit_json(tmp_path, "--check")
    assert result.returncode == 0
    assert payload["counts"] == {"error": 0, "warning": 0, "info": 0}
    assert payload["findings"] == []


def test_auditoria_sin_out_pero_con_data_no_falla(tmp_path: Path):
    _write(tmp_path / "data" / "catalog" / "leeme.tsv", "a\tb\n")
    result, payload = _audit_json(tmp_path, "--check")
    assert result.returncode == 0
    assert payload["counts"]["error"] == 0


# ---------------------------------------------------------------------------
# (a) Carpeta de out/ que no es un module_id
# ---------------------------------------------------------------------------
def test_detecta_carpeta_ajena_en_out(tmp_path: Path):
    _module(tmp_path, "bueno")
    _manifest(tmp_path, "bueno")
    _write(tmp_path / "out" / "viejo_sin_modulo" / "tabla.tsv", "x\n")
    result, payload = _audit_json(tmp_path, "--check")
    assert result.returncode == 1, "una carpeta ajena en out/ debe ser error"
    codes = payload["codes"]
    assert codes.get("out-ajeno") == 1
    assert payload["counts"]["error"] == 1
    foreign = [f for f in payload["findings"] if f["code"] == "out-ajeno"]
    assert foreign[0]["path"] == "out/viejo_sin_modulo"
    assert foreign[0]["severity"] == "error"
    # El módulo registrado con su manifiesto no se marca como ajeno.
    assert not [f for f in payload["findings"]
                if f["path"].startswith("out/bueno")]


def test_archivo_suelto_en_out_es_aviso_no_error(tmp_path: Path):
    _module(tmp_path, "bueno")
    _manifest(tmp_path, "bueno")
    _write(tmp_path / "out" / "suelto.tsv", "x\n")
    result, payload = _audit_json(tmp_path, "--check")
    assert result.returncode == 0
    assert payload["codes"].get("out-archivo-suelto") == 1


# ---------------------------------------------------------------------------
# (b) Manifiestos
# ---------------------------------------------------------------------------
def test_detecta_salida_sin_manifiesto_sin_fallar(tmp_path: Path):
    _module(tmp_path, "bueno")
    _manifest(tmp_path, "bueno", "genoma_a")
    _write(tmp_path / "out" / "bueno" / "genoma_b" / "tabla.tsv", "x\n")
    result, payload = _audit_json(tmp_path, "--check")
    assert result.returncode == 0, "un manifiesto ausente es informativo"
    assert payload["codes"].get("manifest-ausente") == 1
    finding = [f for f in payload["findings"]
               if f["code"] == "manifest-ausente"][0]
    assert finding["path"] == "out/bueno/genoma_b"
    assert finding["severity"] == "info"


def test_manifiesto_sin_campo_module_usa_la_carpeta(tmp_path: Path):
    _module(tmp_path, "bueno")
    # Manifiesto antiguo sin la clave «module»: se deduce de out/<module_id>/.
    _write(tmp_path / "out" / "bueno" / "genoma_a" / "run_manifest.json",
           json.dumps({"genome": "genoma_a"}))
    _write(tmp_path / "out" / "bueno" / "genoma_b" / "tabla.tsv", "x\n")
    result, payload = _audit_json(tmp_path, "--check")
    assert result.returncode == 0
    assert not [f for f in payload["findings"]
                if f["code"] == "out-ajeno"
                and f["path"] == "out/bueno"]
    assert payload["codes"].get("manifest-ausente") == 1


# ---------------------------------------------------------------------------
# (c) Escrituras a data_root (deuda)
# ---------------------------------------------------------------------------
def test_detecta_escritura_data_root_por_ast(tmp_path: Path):
    body = (
        "from pathlib import Path\n\n"
        "def run(ctx, inputs=None):\n"
        "    (ctx.data_root / \'salida.tsv\').write_text(\'x\')\n"
        "    return None\n")
    _module(tmp_path, "escribe", body=body)
    _manifest(tmp_path, "escribe")
    result, payload = _audit_json(tmp_path, "--check")
    assert result.returncode == 0, "la deuda es aviso, no error"
    codes = payload["codes"]
    assert codes.get("data-root-write") == 1
    finding = [f for f in payload["findings"]
               if f["code"] == "data-root-write"][0]
    assert finding["path"].startswith("modules/escribe/module.py:")
    assert finding["severity"] == "warning"


def test_lectura_de_data_root_no_es_deuda(tmp_path: Path):
    body = ("def run(ctx, inputs=None):\n"
            "    return (ctx.data_root / 'catalogo.tsv').read_text()\n")
    _module(tmp_path, "lee", body=body)
    _manifest(tmp_path, "lee")
    _, payload = _audit_json(tmp_path)
    assert "data-root-write" not in payload["codes"]


def test_module_py_ilegible_no_rompe_la_auditoria(tmp_path: Path):
    _module(tmp_path, "roto", module_py=False)
    _write(tmp_path / "modules" / "roto" / "module.py", "def roto(:\n")
    _write(tmp_path / "modules" / "roto" / "README.md",
           "# roto\n\n## Salidas\n\nout/roto/x.tsv\n")
    result, payload = _audit_json(tmp_path, "--check")
    assert result.returncode == 0
    assert payload["codes"].get("module-no-parseable") == 1


# ---------------------------------------------------------------------------
# (d) READMEs con sección Salidas
# ---------------------------------------------------------------------------
def test_readme_sin_salidas_es_error(tmp_path: Path):
    _module(tmp_path, "sin_doc", salidas=False)
    _manifest(tmp_path, "sin_doc")
    result, payload = _audit_json(tmp_path, "--check")
    assert result.returncode == 1
    assert payload["codes"].get("readme-sin-salidas") == 1
    finding = [f for f in payload["findings"]
               if f["code"] == "readme-sin-salidas"][0]
    assert finding["path"] == "modules/sin_doc/README.md"


def test_deliverable_ajeno_es_aviso(tmp_path: Path):
    _write(tmp_path / "modules" / "propio" / "module.py", "x = 1\n")
    _write(tmp_path / "modules" / "propio" / "README.md",
           "# propio\n\n## Salidas\n\n`out/otro_modulo/tabla.tsv`\n")
    _manifest(tmp_path, "propio")
    result, payload = _audit_json(tmp_path, "--check")
    assert result.returncode == 0
    assert payload["codes"].get("deliverable-ajeno") == 1


def test_seccion_salidas_y_deliverables_helper():
    text = ("# m\n\n## Entradas\n\nx\n\n### Salidas\n\n"
            "- `out/m/<genoma>/tabla.tsv`\n- `out/m/resumen.json`\n\n"
            "## Límites\n\nnada\n")
    section = mod.salidas_section(text)
    assert section is not None and "out/m/resumen.json" in section
    assert "## Límites" not in section
    assert mod.salidas_section("# m\n\n## Qué hace\n") is None
    paths = mod._deliverable_paths(section or "")
    assert "out/m/<genoma>/tabla.tsv" in paths
    assert "out/m/resumen.json" in paths


# ---------------------------------------------------------------------------
# Contrato de la CLI
# ---------------------------------------------------------------------------
def test_check_es_el_unico_que_devuelve_codigo(tmp_path: Path):
    _write(tmp_path / "out" / "ajena" / "x.tsv", "x\n")
    assert _run_tool(tmp_path).returncode == 0, "sin --check siempre es 0"
    assert _run_tool(tmp_path, "--check").returncode == 1


def test_json_es_estable_y_ordenado(tmp_path: Path):
    _module(tmp_path, "bueno")
    _manifest(tmp_path, "bueno")
    _write(tmp_path / "out" / "ajena" / "x.tsv", "x\n")
    result, payload = _audit_json(tmp_path, "--check")
    assert result.returncode == 1
    for key in ("root", "out_root", "data_root", "module_ids", "ok",
                "counts", "codes", "findings"):
        assert key in payload
    severities = [f["severity"] for f in payload["findings"]]
    order = {"error": 0, "warning": 1, "info": 2}
    assert severities == sorted(severities, key=lambda s: order[s])


def test_raiz_inexistente_devuelve_2(tmp_path: Path):
    result = subprocess.run(
        [sys.executable, str(TOOL), "--root", str(tmp_path / "no_existe")],
        capture_output=True, text=True, cwd=str(ROOT), timeout=120)
    assert result.returncode == 2


# ---------------------------------------------------------------------------
# Limpieza de la raíz: orchestrator.py queda como shim deprecado
# ---------------------------------------------------------------------------
def test_orchestrator_help_es_un_shim_deprecado():
    result = subprocess.run(
        [sys.executable, str(ROOT / "orchestrator.py"), "--help"],
        capture_output=True, text=True, cwd=str(ROOT), timeout=180)
    assert result.returncode == 0, result.stderr
    assert "DEPRECADO" in result.stderr
    assert "modules.executor" in result.stdout
    # No debe quedar lógica antigua de subprocess a scripts/03_oric.
    source = (ROOT / "orchestrator.py").read_text(encoding="utf-8")
    assert "scripts/03_oric" not in source.replace(
        "scripts/03_oric/orchestrator.py", "")
    assert "subprocess.call" in source


def test_orchestrator_flujo_viejo_no_ejecuta():
    result = subprocess.run(
        [sys.executable, str(ROOT / "orchestrator.py"),
         "--workflow", "oric"],
        capture_output=True, text=True, cwd=str(ROOT), timeout=180)
    assert result.returncode == 2
    assert "ya no existe" in result.stderr or "Sustitución" in result.stderr


# ---------------------------------------------------------------------------
# Baseline de deuda conocida
# ---------------------------------------------------------------------------
def test_write_baseline_deja_el_check_verde(tmp_path: Path):
    _module(tmp_path, "sin_doc", salidas=False)
    _write(tmp_path / "out" / "viejo" / "dato.tsv", "x\n")
    result, payload = _audit_json(tmp_path, "--check")
    assert result.returncode == 1
    # Regenerar el baseline: la deuda actual deja de romper --check.
    write = _run_tool(tmp_path, "--write-baseline")
    assert write.returncode == 0, write.stderr
    assert (tmp_path / "docs" / "DATA_LAYOUT_BASELINE.json").is_file()
    result, payload = _audit_json(tmp_path, "--check")
    assert result.returncode == 0, payload
    assert payload["known"] == 2  # out-ajeno + readme-sin-salidas
    assert payload["counts"]["error"] == 2
    assert all(f["known"] for f in payload["findings"]
               if f["severity"] == "error")
    assert payload["baseline"]["matched"] == 2


def test_baseline_no_enmascara_hallazgo_nuevo(tmp_path: Path):
    _module(tmp_path, "sin_doc", salidas=False)
    _write(tmp_path / "out" / "viejo" / "dato.tsv", "x\n")
    assert _run_tool(tmp_path, "--write-baseline").returncode == 0
    assert _run_tool(tmp_path, "--check").returncode == 0
    # Un hallazgo nuevo (no baselined) sí debe romper el check.
    _write(tmp_path / "out" / "intruso_nuevo" / "dato.tsv", "x\n")
    result, payload = _audit_json(tmp_path, "--check")
    assert result.returncode == 1
    nuevos = [f for f in payload["findings"]
              if not f["known"] and f["severity"] == "error"]
    assert [f["path"] for f in nuevos] == ["out/intruso_nuevo"]
    assert payload["counts"]["error"] == 3
    assert payload["new_errors"] == 1


def test_baseline_obsoleto_se_tolera(tmp_path: Path):
    _module(tmp_path, "sin_doc", salidas=False)
    assert _run_tool(tmp_path, "--write-baseline").returncode == 0
    # El agente de contrato normaliza el README: el baseline queda obsoleto.
    _write(tmp_path / "modules" / "sin_doc" / "README.md",
           "# sin_doc\n\n## Salidas\n\n`out/sin_doc/<genoma>/x.tsv`\n")
    result, payload = _audit_json(tmp_path, "--check")
    assert result.returncode == 0, "una entrada obsoleta no debe romper nada"
    assert payload["counts"]["error"] == 0
    assert payload["baseline"]["stale"]


def test_salidas_de_herramientas_son_categoria_permitida(tmp_path: Path):
    _write(tmp_path / "out" / "hypothesis_benchmark" / "summary.json", "{}")
    _write(tmp_path / "out" / "loop_hypothesis_catalog" / "e" / "x.tsv", "x\n")
    result, payload = _audit_json(tmp_path, "--check")
    assert result.returncode == 0
    assert payload["codes"].get("out-herramienta") == 2
    assert "out-ajeno" not in payload["codes"]
    detalle = " ".join(f["detail"] for f in payload["findings"]
                       if f["code"] == "out-herramienta")
    assert "tools/regulation/loop_hypothesis_catalog.py" in detalle


def test_carpeta_oculta_en_out_es_informativa(tmp_path: Path):
    _write(tmp_path / "out" / ".baseline_ir" / "x.tsv", "x\n")
    result, payload = _audit_json(tmp_path, "--check")
    assert result.returncode == 0
    assert payload["codes"].get("out-oculto") == 1
    assert "out-ajeno" not in payload["codes"]


def test_strict_falla_aunque_el_baseline_cubra_todo(tmp_path: Path):
    _module(tmp_path, "sin_doc", salidas=False)
    assert _run_tool(tmp_path, "--write-baseline").returncode == 0
    assert _run_tool(tmp_path, "--check").returncode == 0
    assert _run_tool(tmp_path, "--check", "--strict").returncode == 1
