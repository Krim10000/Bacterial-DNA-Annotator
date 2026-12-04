#!/usr/bin/env python3
"""Auditoría del contrato de módulos: consumes, produces, deliverable y créditos.

El contrato de un módulo vive en ``modules/<id>/module.py`` (``Module``). Este
script no edita nada: deriva **candidatos** desde las fuentes reales para que la
revisión humana sea rápida y para detectar deuda (artefactos no registrados,
campos vacíos, README sin bloque generado).

Fuentes que consulta
--------------------
- ``Module.consumes`` / ``produces`` / ``deliverable`` / ``input_kind`` actuales.
- README del módulo: secciones «Entradas» y «Salidas» (tablas y backticks) y
  tabla «Herramientas y bases de datos» (para créditos).
- Fuente de ``run_fn`` (AST): claves del dict ``outputs``, escrituras y lecturas
  bajo ``ctx.data_root``/``ctx.out_root`` y ``ModuleResult(outputs=...)``.
- ``modules/executor.ARTIFACT_OUTPUT_KEYS`` y ``modules/planner.OUT_ARTIFACTS``.
- ``modules.artifacts.DEFAULT_REGISTRY``: artefactos registrados y productor.
- ``provenance/sources.tsv``: fuente de verdad de los ``SRC:*`` y columna
  ``module`` (pistas de atribución, no vínculo definitivo).
- ``benchmarks/registry.tsv``: benchmark declarado por módulo.

Uso
---
    python3 tools/modules/audit_contract.py            # resumen legible
    python3 tools/modules/audit_contract.py --json -   # volcado JSON (stdout)
    python3 tools/modules/audit_contract.py --json report.json
    python3 tools/modules/audit_contract.py --check    # exit 1 si hay deuda

``--check`` comprueba lo mínimo del contrato: todo módulo declara
``deliverable``, ``consumes``, ``produces``, ``input_kind``; ``deliverable``
está en ``produces``; los artefactos producidos están registrados o son
salidas bajo ``out_root`` conocidas (deuda declarada); y el README tiene el
bloque autogenerado de ``tools/modules/docgen.py``.
"""
from __future__ import annotations

import argparse
import ast
import json
import re
import sys
from pathlib import Path
from typing import Any, Iterable

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

MODULES_DIR = ROOT / "modules"
SOURCES_TSV = ROOT / "provenance" / "sources.tsv"
BENCHMARKS_TSV = ROOT / "benchmarks" / "registry.tsv"
AUTO_START = "<!-- auto:contract:start -->"
AUTO_END = "<!-- auto:contract:end -->"

#: Módulos del refactor GenomeIR (task-1): su contrato y su README los cierra
#: el agente IR; el docgen global lo corre el Lead al integrar.
IR_MODULES: frozenset[str] = frozenset({
    "genome_ir", "control_loops", "regulatory_cycles",
    "case_template_transfer", "operon_regulator_candidates",
})

#: Funciones que escriben en disco. Se detecta la ruta del primer argumento.
WRITE_CALLS = frozenset({
    "write_text", "write_bytes", "write_tsv", "write_tsv_rows", "write_json",
    "write_jsonl", "write_yaml", "dump_json", "save_json", "to_csv",
    "to_tsv", "mkdir", "dump",
})
OPEN_WRITE_MODES = frozenset({"w", "wb", "a", "ab", "x", "xb"})

#: Funciones de lectura de TSV/JSON del proyecto.
READ_CALLS = frozenset({
    "read_tsv", "read_tsv_rows", "read_json", "read_yaml", "read_text",
    "load_json", "load_tsv", "_read", "_read_json", "_load_json",
    "read_table", "load_table", "read_jsonl",
})

_READMES_CACHE: dict[str, "ReadmeInfo"] = {}


# ---------------------------------------------------------------------------
# Fuentes auxiliares
# ---------------------------------------------------------------------------
def _read_text(path: Path) -> str:
    try:
        return path.read_text(encoding="utf-8")
    except (OSError, UnicodeDecodeError):
        return ""


def load_provenance() -> dict[str, dict[str, Any]]:
    """``SRC:*`` -> fila de ``provenance/sources.tsv`` (lista de módulos)."""
    text = _read_text(SOURCES_TSV)
    if not text:
        return {}
    lines = [ln for ln in text.splitlines() if ln.strip()]
    if not lines:
        return {}
    header = lines[0].split("\t")
    out: dict[str, dict[str, Any]] = {}
    for line in lines[1:]:
        cells = line.split("\t")
        if len(cells) < len(header):
            cells += [""] * (len(header) - len(cells))
        row = dict(zip(header, cells))
        sid = (row.get("source_id") or "").strip()
        if not sid:
            continue
        modules = [m.strip() for m in (row.get("module") or "").split(",")
                   if m.strip()]
        row["modules"] = modules
        out[sid] = row
    return out


def load_benchmarks() -> dict[str, list[dict[str, str]]]:
    """``module`` -> filas de ``benchmarks/registry.tsv``."""
    text = _read_text(BENCHMARKS_TSV)
    if not text:
        return {}
    lines = [ln for ln in text.splitlines() if ln.strip()]
    header = lines[0].split("\t")
    out: dict[str, list[dict[str, str]]] = {}
    for line in lines[1:]:
        cells = line.split("\t")
        if len(cells) < len(header):
            cells += [""] * (len(header) - len(cells))
        row = dict(zip(header, cells))
        mid = (row.get("module") or "").strip()
        if mid:
            out.setdefault(mid, []).append(row)
    return out


# ---------------------------------------------------------------------------
# README
# ---------------------------------------------------------------------------
_SECTION_ALIASES = {
    "entradas": "entradas",
    "inputs": "entradas",
    "salidas": "salidas",
    "outputs": "salidas",
    "herramientas": "herramientas",
    "herramientas y bases de datos": "herramientas",
    "créditos": "herramientas",
    "creditos": "herramientas",
    "fuentes": "herramientas",
}


class ReadmeInfo(dict):
    """Vista simple de un README: secciones crudas y nombres de herramientas."""


def _split_sections(text: str) -> list[tuple[int, str, str]]:
    """Devuelve ``(nivel, título, cuerpo)`` por sección Markdown."""
    out: list[tuple[int, str, str]] = []
    level, title, body = 0, "", []
    for line in text.splitlines():
        m = re.match(r"^(#{1,6})\s+(.*)$", line)
        if m:
            if title:
                out.append((level, title, "\n".join(body).strip()))
            level, title, body = len(m.group(1)), m.group(2).strip(), []
        else:
            body.append(line)
    if title:
        out.append((level, title, "\n".join(body).strip()))
    return out


def _section_text(text: str, names: Iterable[str]) -> str:
    wanted = {n.lower() for n in names}
    chunks: list[str] = []
    for _level, title, body in _split_sections(text):
        clean = title.strip().lower().rstrip(":.")
        if clean in wanted:
            chunks.append(body)
    return "\n\n".join(chunks)


def _bullets_and_tables(text: str) -> list[str]:
    """Líneas con backticks y primera columna de tablas, en orden."""
    items: list[str] = []
    for line in text.splitlines():
        stripped = line.strip()
        if not stripped:
            continue
        if stripped.startswith("|") and not re.match(r"^\|[\s:|-]+\|?$",
                                                    stripped):
            cells = [c.strip() for c in stripped.strip("|").split("|")]
            if cells and cells[0] and cells[0].lower() not in {"entrada",
                                                               "salida",
                                                               "archivo"}:
                items.append(cells[0])
        for m in re.finditer(r"`([^`]+)`", stripped):
            items.append(m.group(1))
    seen: set[str] = set()
    out: list[str] = []
    for item in items:
        key = item.strip()
        if key and key not in seen:
            seen.add(key)
            out.append(key)
    return out


def readme_info(module_id: str) -> ReadmeInfo:
    if module_id in _READMES_CACHE:
        return _READMES_CACHE[module_id]
    path = MODULES_DIR / module_id / "README.md"
    text = _read_text(path)
    info = ReadmeInfo()
    info["path"] = str(path.relative_to(ROOT)) if path.exists() else ""
    info["exists"] = path.exists()
    info["auto_block"] = AUTO_START in text
    entradas = _section_text(text, ("Entradas", "Inputs"))
    salidas = _section_text(text, ("Salidas", "Outputs"))
    herramientas = _section_text(
        text, ("Herramientas y bases de datos", "Herramientas", "Créditos",
               "Creditos", "Fuentes", "Crédito"))
    info["entradas"] = _bullets_and_tables(entradas)
    info["salidas"] = _bullets_and_tables(salidas)
    info["herramientas"] = _tool_names(herramientas)
    _READMES_CACHE[module_id] = info
    return info


def _tool_names(section: str) -> list[str]:
    """Nombres de herramientas citadas en la tabla de herramientas del README."""
    names: list[str] = []
    for line in section.splitlines():
        stripped = line.strip()
        if stripped.startswith("|"):
            cells = [c.strip() for c in stripped.strip("|").split("|")]
            if cells and cells[0] and cells[0].lower().rstrip(":") not in {
                    "recurso", "herramienta", "base", "fuente"}:
                name = re.sub(r"[*_`]", "", cells[0]).strip()
                if name and name.lower() not in {"recurso", "—", "-"}:
                    names.append(name)
        else:
            for m in re.finditer(r"\*\*([^*]+)\*\*", stripped):
                names.append(m.group(1).strip())
    seen: set[str] = set()
    out: list[str] = []
    for n in names:
        if n and n.lower() not in seen:
            seen.add(n.lower())
            out.append(n)
    return out


# ---------------------------------------------------------------------------
# Análisis AST de module.py
# ---------------------------------------------------------------------------
def _call_name(node: ast.Call) -> str:
    func = node.func
    if isinstance(func, ast.Name):
        return func.id
    if isinstance(func, ast.Attribute):
        return func.attr
    return ""


def _is_write_call(node: ast.Call) -> bool:
    name = _call_name(node)
    if name in WRITE_CALLS:
        return True
    # ``open(path, "w")`` / ``df.to_csv(path)``
    if name in {"open", "Path"}:
        return False
    if isinstance(node.func, ast.Attribute) and node.func.attr in {
            "write_text", "write_bytes", "to_csv", "mkdir"}:
        return True
    if name == "open" and len(node.args) >= 2:
        mode = node.args[1]
        if isinstance(mode, ast.Constant) and str(mode.value) in OPEN_WRITE_MODES:
            return True
    return False


def _mentions_data_root(expr: ast.AST) -> bool:
    text = ast.unparse(expr)
    return "data_root" in text or "DATA_ROOT" in text


def _const_parts(expr: ast.AST) -> list[str]:
    """Componentes literales de una expresión de ruta (para ids de artefacto)."""
    parts: list[str] = []
    for node in ast.walk(expr):
        if isinstance(node, ast.Constant) and isinstance(node.value, str):
            parts.append(node.value)
    return parts


def analyse_module_source(source: str) -> dict[str, Any]:
    """Extrae del ``module.py`` las pistas del contrato (sin ejecutarlo)."""
    out: dict[str, Any] = {
        "parse_ok": False, "error": "", "run_fn": "", "kw_present": [],
        "options_n": 0, "output_keys": [], "output_write_keys": [],
        "data_write_exprs": [], "data_read_exprs": [], "out_dirs": [],
        "data_write_parts": [], "data_read_parts": [],
    }
    try:
        tree = ast.parse(source)
    except SyntaxError as exc:  # pragma: no cover - defensivo
        out["error"] = str(exc)
        return out
    out["parse_ok"] = True

    # 1) Llamada Module(...) y sus keywords.
    module_call: ast.Call | None = None
    for node in ast.walk(tree):
        if isinstance(node, ast.Assign) and isinstance(node.value, ast.Call):
            targets = [t.id for t in node.targets if isinstance(t, ast.Name)]
            if "MODULE" in targets and _call_name(node.value) in {"Module"}:
                module_call = node.value
                break
    if module_call is not None:
        kw = {k.arg: k.value for k in module_call.keywords if k.arg}
        out["kw_present"] = sorted(kw)
        run_value = kw.get("run_fn")
        if isinstance(run_value, ast.Name):
            out["run_fn"] = run_value.id
        elif isinstance(run_value, ast.Attribute):
            out["run_fn"] = run_value.attr
        elif isinstance(run_value, ast.Lambda):
            out["run_fn"] = "<lambda>"
        options = kw.get("options")
        if isinstance(options, (ast.Tuple, ast.List)):
            out["options_n"] = len(options.elts)

    # 2) Nombres ligados a rutas de data_root/out_root.
    data_names: set[str] = set()
    out_names: set[str] = set()
    for node in ast.walk(tree):
        if not isinstance(node, ast.Assign):
            continue
        if not isinstance(node.value, (ast.BinOp, ast.Call)):
            continue
        text = ast.unparse(node.value)
        names = [t.id for t in node.targets if isinstance(t, ast.Name)]
        if "data_root" in text or "DATA_ROOT" in text:
            data_names.update(names)
        if "out_root" in text or "OUT_ROOT" in text:
            out_names.update(names)

    def _roots(expr: ast.AST) -> set[str]:
        text = ast.unparse(expr)
        roots: set[str] = set()
        if "data_root" in text or "DATA_ROOT" in text:
            roots.add("data")
        if "out_root" in text or "OUT_ROOT" in text:
            roots.add("out")
        for name in data_names:
            if name in text:
                roots.add("data")
        for name in out_names:
            if name in text:
                roots.add("out")
        return roots

    # 3) outputs[...] = clave / outputs.update({...}) / ModuleResult(outputs=...)
    output_keys: list[str] = []
    for node in ast.walk(tree):
        if isinstance(node, ast.Assign):
            for target in node.targets:
                if isinstance(target, ast.Subscript):
                    base = ast.unparse(target.value)
                    if base.split("[")[0].split(".")[-1] in {"outputs", "outs"}:
                        key = target.slice
                        if isinstance(key, ast.Constant):
                            output_keys.append(str(key.value))
        if isinstance(node, ast.Call) and _call_name(node) in {
                "update", "setdefault"}:
            if node.args and isinstance(node.args[0], ast.Dict):
                for key in node.args[0].keys:
                    if isinstance(key, ast.Constant):
                        output_keys.append(str(key.value))
        if isinstance(node, ast.Call) and _call_name(node) in {
                "ModuleResult", "Result"}:
            for k in node.keywords:
                if k.arg == "outputs" and isinstance(k.value, ast.Dict):
                    for key in k.value.keys:
                        if isinstance(key, ast.Constant):
                            output_keys.append(str(key.value))
            for k in node.keywords:
                if k.arg == "outputs" and isinstance(k.value, ast.Name):
                    pass
        if isinstance(node, ast.Dict):
            # ``outputs = {"a": path}``
            pass

    # 4) Escrituras / lecturas con ruta raíz.
    def _iter_calls(tree: ast.AST):
        for node in ast.walk(tree):
            if isinstance(node, ast.Call):
                yield node

    for call in _iter_calls(tree):
        name = _call_name(call)
        if name in {"open"}:
            if len(call.args) >= 2:
                mode = call.args[1]
                if not (isinstance(mode, ast.Constant)
                        and str(mode.value) in OPEN_WRITE_MODES):
                    continue
            else:
                continue
        if _is_write_call(call) and call.args:
            roots = _roots(call.args[0])
            if not roots:
                # Ruta construida en variable sin data_root en el nombre.
                text = ast.unparse(call.args[0])
                if any(n in text for n in data_names):
                    roots = {"data"}
                elif any(n in text for n in out_names):
                    roots = {"out"}
            if "data" in roots:
                out["data_write_exprs"].append(ast.unparse(call.args[0]))
                out["data_write_parts"].extend(_const_parts(call.args[0]))
            if "out" in roots:
                dirs = [p for p in _const_parts(call.args[0])
                        if p not in {"", "\n"}]
                if dirs:
                    out["out_dirs"].append(dirs[0])
        elif name in READ_CALLS and call.args:
            if _roots(call.args[0]) == {"data"}:
                out["data_read_exprs"].append(ast.unparse(call.args[0]))
                out["data_read_parts"].extend(_const_parts(call.args[0]))
        elif isinstance(call.func, ast.Attribute) and name in {"read_text",
                                                               "exists"}:
            if call.args and _roots(call.args[0]) == {"data"}:
                out["data_read_exprs"].append(ast.unparse(call.args[0]))
                out["data_read_parts"].extend(_const_parts(call.args[0]))

    # 5) Métodos path.read_text() / .exists() sobre variables data_root.
    for node in ast.walk(tree):
        if isinstance(node, ast.Call) and isinstance(node.func, ast.Attribute):
            attr = node.func.attr
            if attr not in {"read_text", "read_bytes", "exists", "is_file",
                            "is_dir", "glob", "iterdir"}:
                continue
            roots = _roots(node.func.value)
            if "data" in roots:
                out["data_read_exprs"].append(ast.unparse(node.func.value))
                out["data_read_parts"].extend(_const_parts(node.func.value))

    out["output_keys"] = list(dict.fromkeys(output_keys))
    out["data_write_parts"] = list(dict.fromkeys(out["data_write_parts"]))
    out["data_read_parts"] = list(dict.fromkeys(out["data_read_parts"]))
    out["out_dirs"] = list(dict.fromkeys(out["out_dirs"]))
    return out


# ---------------------------------------------------------------------------
# Auditoría de contrato
# ---------------------------------------------------------------------------
def _module_sources_from_readme(tool_names: Iterable[str],
                                provenance: dict[str, dict]) -> list[str]:
    """Mapea nombres de herramientas del README a ``SRC:*`` (heurística)."""
    aliases: dict[str, str] = {}
    for sid, row in provenance.items():
        for key in {sid, row.get("name", "")}:
            if key:
                aliases[key.lower()] = sid
    out: list[str] = []
    for name in tool_names:
        low = name.lower()
        for alias, sid in aliases.items():
            if not alias:
                continue
            if alias in low or low in alias:
                if sid not in out:
                    out.append(sid)
                break
    return out


def audit_modules() -> dict[str, Any]:
    """Devuelve el informe completo (JSON-serializable) del contrato."""
    from modules.artifacts import DEFAULT_REGISTRY, UNREGISTERED_ARTIFACTS
    from modules.executor import ARTIFACT_OUTPUT_KEYS
    from modules.planner import OUT_ARTIFACTS
    from modules.registry import discover, quarantined

    provenance = load_provenance()
    benchmarks = load_benchmarks()
    known = set(DEFAULT_REGISTRY.ids)
    modules = discover()
    quarantined_ids = set(quarantined())

    rows: list[dict[str, Any]] = []
    for mod in modules:
        mid = mod.id
        directory = MODULES_DIR / mid
        module_py = directory / "module.py"
        source = _read_text(module_py)
        ast_info = analyse_module_source(source) if source else {
            "parse_ok": False, "error": "sin module.py"}
        readme = readme_info(mid)
        produces = list(getattr(mod, "produces", ()) or ())
        consumes = list(getattr(mod, "consumes", ()) or ())
        missing_produced = [a for a in produces if a not in known]
        missing_consumed = [a for a in consumes if a not in known]
        doc_sources = _module_sources_from_readme(readme["herramientas"],
                                                  provenance)
        tsv_sources = [sid for sid, row in provenance.items()
                       if mid in row.get("modules", ())]
        missing_fields = []
        if not getattr(mod, "deliverable", ""):
            missing_fields.append("deliverable")
        if not consumes:
            missing_fields.append("consumes")
        if not produces:
            missing_fields.append("produces")
        if getattr(mod, "needs_active_species", False) \
                and not getattr(mod, "input_kind", None):
            missing_fields.append("input_kind")
        rows.append({
            "id": mid,
            "dir": str(directory.relative_to(ROOT)),
            "module_py": str(module_py.relative_to(ROOT))
            if module_py.exists() else "",
            "readme": str(readme["path"]),
            "summary": mod.summary,
            "category": mod.category,
            "order": mod.order,
            "scope": mod.scope,
            "modes": list(mod.modes),
            "needs_active_species": bool(
                getattr(mod, "needs_active_species", False)),
            "current": {
                "consumes": consumes,
                "produces": produces,
                "deliverable": getattr(mod, "deliverable", ""),
                "input_kind": getattr(mod, "input_kind", None),
            },
            "missing_fields": missing_fields,
            "missing_produced_artifacts": missing_produced,
            "missing_consumed_artifacts": missing_consumed,
            "registered_producer": {
                a: DEFAULT_REGISTRY.producer_of(a) for a in produces
                if DEFAULT_REGISTRY.get(a) is not None},
            "out_root_artifacts": [a for a in produces if a in OUT_ARTIFACTS],
            "output_aliases": ARTIFACT_OUTPUT_KEYS.get(mid, {}),
            "module_py_ast": ast_info,
            "readme_info": {
                "exists": readme["exists"],
                "auto_block": readme["auto_block"],
                "entradas": readme["entradas"],
                "salidas": readme["salidas"],
                "herramientas": readme["herramientas"],
            },
            "credits": {
                "readme_tools": readme["herramientas"],
                "readme_sources": doc_sources,
                "sources_tsv_hint": tsv_sources,
            },
            "benchmarks": benchmarks.get(mid, []),
        })

    missing_deliverable = [r["id"] for r in rows
                           if "deliverable" in r["missing_fields"]]
    missing_consumes = [r["id"] for r in rows
                        if "consumes" in r["missing_fields"]]
    missing_produces = [r["id"] for r in rows
                        if "produces" in r["missing_fields"]]
    missing_input_kind = [r["id"] for r in rows
                          if "input_kind" in r["missing_fields"]]
    documented = [r for r in rows if not r["missing_fields"]]
    documented_ir = [r for r in documented if r["id"] in IR_MODULES]
    documented_non_ir = [r for r in documented if r["id"] not in IR_MODULES]
    unregistered = {
        "produces": sorted({a for r in rows
                            for a in r["missing_produced_artifacts"]
                            if a not in OUT_ARTIFACTS}),
        "consumes": sorted({a for r in rows
                            for a in r["missing_consumed_artifacts"]}),
    }
    return {
        "generated_from": (
            "modules.registry.discover() + modules.artifacts.DEFAULT_REGISTRY "
            "+ provenance/sources.tsv + benchmarks/registry.tsv + READMEs"),
        "n_modules": len(rows),
        "n_quarantined": len(quarantined_ids),
        "ir_modules": sorted(IR_MODULES),
        "registry": {
            "n_artifacts": len(DEFAULT_REGISTRY),
            "ids": list(DEFAULT_REGISTRY.ids),
            "producers": {spec.id: spec.producer
                          for spec in DEFAULT_REGISTRY.artifacts},
        },
        "out_root_artifacts": dict(OUT_ARTIFACTS),
        "provenance": {sid: {"name": row.get("name", ""),
                             "modules": row.get("modules", [])}
                       for sid, row in provenance.items()},
        "summary": {
            "contract_complete": len(documented),
            "contract_complete_non_ir": len(documented_non_ir),
            "ir_pending_contract": [r["id"] for r in rows
                                    if r["id"] in IR_MODULES
                                    and r["missing_fields"]],
            "declared_debt_artifacts": sorted(
                {a for r in rows
                 for a in (*r["missing_produced_artifacts"],
                           *r["missing_consumed_artifacts"])
                 if a in set(UNREGISTERED_ARTIFACTS)}),
            "missing_deliverable": missing_deliverable,
            "missing_consumes": missing_consumes,
            "missing_produces": missing_produces,
            "missing_input_kind": missing_input_kind,
            "unregistered": unregistered,
            "readme_without_auto_block": [r["id"] for r in rows
                                          if not r["readme_info"]["auto_block"]],
            "modules_without_readme": [r["id"] for r in rows
                                       if not r["readme_info"]["exists"]],
        },
        "modules": rows,
    }


# ---------------------------------------------------------------------------
# Chequeo para CI
# ---------------------------------------------------------------------------
def contract_issues(report: dict[str, Any] | None = None) -> list[str]:
    """Problemas de contrato que deben romper CI (sin mirar el contenido SemVer)."""
    from modules.artifacts import UNREGISTERED_ARTIFACTS
    from modules.planner import OUT_ARTIFACTS

    report = report or audit_modules()
    issues: list[str] = []
    out_artifacts = set(report["out_root_artifacts"]) | set(OUT_ARTIFACTS) \
        | set(UNREGISTERED_ARTIFACTS)
    for row in report["modules"]:
        mid = row["id"]
        if mid in IR_MODULES:
            continue  # contrato pendiente de task-1 (genome_ir)
        cur = row["current"]
        for field in ("deliverable", "consumes", "produces"):
            if not cur.get(field):
                issues.append(f"{mid}: falta {field}")
        if row.get("needs_active_species") and not cur.get("input_kind"):
            issues.append(f"{mid}: usa especie activa y falta input_kind")
        if cur["deliverable"] and cur["produces"] \
                and cur["deliverable"] not in cur["produces"]:
            issues.append(f"{mid}: deliverable {cur['deliverable']!r} "
                          f"fuera de produces")
        for artifact in row["missing_produced_artifacts"]:
            if artifact not in out_artifacts:
                issues.append(
                    f"{mid}: produce {artifact!r} sin registrar en artifacts.py "
                    f"ni en planner.OUT_ARTIFACTS (deuda no declarada)")
        if not row["readme_info"]["auto_block"]:
            issues.append(f"{mid}: README sin bloque auto:contract")
    return issues


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------
def render_summary(report: dict[str, Any]) -> str:
    s = report["summary"]
    lines = [
        "# Auditoría del contrato de módulos",
        "",
        f"- Módulos: **{report['n_modules']}** "
        f"({report['n_quarantined']} en cuarentena)",
        f"- Artefactos registrados: **{report['registry']['n_artifacts']}**",
        f"- Contrato completo: **{s['contract_complete']}/{report['n_modules']}** "
        f"(sin módulos IR: **{s['contract_complete_non_ir']}**)",
        f"- README sin bloque generado: **{len(s['readme_without_auto_block'])}**",
        "",
        f"## Falta deliverable ({len(s['missing_deliverable'])})",
        " ".join(f"`{m}`" for m in s["missing_deliverable"]) or "—",
        "",
        f"## Falta consumes ({len(s['missing_consumes'])})",
        " ".join(f"`{m}`" for m in s["missing_consumes"]) or "—",
        "",
        f"## Falta produces ({len(s['missing_produces'])})",
        " ".join(f"`{m}`" for m in s["missing_produces"]) or "—",
        "",
        f"## Falta input_kind ({len(s['missing_input_kind'])})",
        " ".join(f"`{m}`" for m in s["missing_input_kind"]) or "—",
        "",
        "## Artefactos producidos no registrados",
        " ".join(f"`{a}`" for a in s["unregistered"]["produces"]) or "—",
        "",
        "## Artefactos consumidos no registrados",
        " ".join(f"`{a}`" for a in s["unregistered"]["consumes"]) or "—",
        "",
        "## Deuda declarada (`modules/artifacts.UNREGISTERED_ARTIFACTS`)",
        " ".join(f"`{a}`" for a in s["declared_debt_artifacts"]) or "—",
        "",
    ]
    return "\n".join(lines)


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--json", metavar="PATH",
                    help="escribe el informe JSON (usa '-' para stdout)")
    ap.add_argument("--check", action="store_true",
                    help="exit 1 si el contrato tiene deuda no declarada")
    args = ap.parse_args(argv)
    report = audit_modules()
    if args.json:
        payload = json.dumps(report, ensure_ascii=False, indent=2) + "\n"
        if args.json == "-":
            sys.stdout.write(payload)
        else:
            Path(args.json).write_text(payload, encoding="utf-8")
            print(f"escrito {args.json}")
        return 0
    print(render_summary(report))
    if args.check:
        issues = contract_issues(report)
        for issue in issues:
            print(f"ERROR: {issue}")
        if issues:
            print(f"\n{len(issues)} problemas de contrato")
            return 1
        print("\ncontrato completo y sin deuda no declarada")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
