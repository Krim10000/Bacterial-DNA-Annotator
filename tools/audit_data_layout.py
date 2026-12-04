"""Audita la separación entre datos, salidas derivadas e informes legados.

Es la comprobación automática del contrato de [`docs/DATA_LAYOUT.md`]:
``data/`` es solo lectura para los módulos, las salidas van a
``out/<module_id>[/<genoma>]/`` con su ``run_manifest.json`` y nada generado se
commitea. No importa Streamlit ni ejecuta módulos: solo lee el sistema de
archivos y hace AST de ``modules/*/module.py``.

Uso::

    python tools/audit_data_layout.py                  # informe legible
    python tools/audit_data_layout.py --json           # informe JSON
    python tools/audit_data_layout.py --check          # exit 1 si hay errores
    python tools/audit_data_layout.py --check --strict # tolerancia cero
    python tools/audit_data_layout.py --root /tmp/otro # auditar otra raíz
    python tools/audit_data_layout.py --write-baseline # versiona la deuda
    python tools/audit_data_layout.py --baseline RUTA # baseline alternativo

Categorías y severidad
----------------------
====================================  =========  ===============================
código                                severidad  qué detecta
====================================  =========  ===============================
``out-ajeno``                         error      directorio de primer nivel en
                                                 ``out/`` que no es un
                                                 ``module_id`` (legado)
``out-archivo-suelto``                aviso      archivo suelto en la raíz de
                                                 ``out/`` (legado)
``out-herramienta``                   info       salida documentada de ``tools/``
                                                 (o de una herramienta histórica)
                                                 que no es un módulo: permitida,
                                                 no es ``out-ajeno``
``out-oculto``                        info       carpeta oculta (``out/.algo/``)
                                                 usada como artifact de
                                                 verificación/scratch; no es una
                                                 salida que se publique
``manifest-ausente``                  info       carpeta de salida de un módulo
                                                 que ya tiene manifiesto en otra
                                                 corrida, pero esta no
``out-sin-manifiestos``               info       ``out/`` con salidas y ningún
                                                 ``run_manifest.json`` (migración
                                                 pendiente)
``data-root-write``                   aviso      escritura a ``data_root``
                                                 detectada por AST (deuda)
``module-no-parseable``               aviso      ``module.py`` con error de
                                                 sintaxis (no se pudo auditar)
``readme-sin-salidas``               error      README de módulo sin sección
                                                 ``## Salidas``
``deliverable-ajeno``                 aviso      la sección ``Salidas`` promete
                                                 una ruta que no empieza por
                                                 ``out/<module_id>``
``deliverable-no-encontrado``         aviso      la sección ``Salidas`` promete un
                                                 archivo que no está en ``out/``
====================================  =========  ===============================

Baseline de deuda conocida
--------------------------
La deuda de layout que ya existe se versiona en
``docs/DATA_LAYOUT_BASELINE.json`` (``--write-baseline`` lo regenera a partir de
los errores actuales). ``--check`` falla **solo** con errores nuevos que no estén
en el baseline; los conocidos se reportan como ``baseline`` / deuda conocida y
no rompen CI. ``--strict`` es tolerancia cero: falla si hay cualquier hallazgo,
conocido o no. Una entrada obsoleta del baseline (porque el hallazgo ya se
corrigió) se tolera y se informa: así el baseline no enmascara nada ni rompe
cuando otro agente normaliza un README.

La auditoría degrada con gracia: si no existe ``out/`` ni ``data/`` (clon recién
descargado, tests con directorios temporales) informa ``0`` hallazgos. Los datos
e informes reales nunca se modifican: la herramienta es de solo lectura salvo
``--write-baseline``, que solo escribe el JSON de baseline.
"""
from __future__ import annotations

import argparse
import ast
import json
import re
import sys
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Any, Iterable, Mapping, Sequence

ROOT = Path(__file__).resolve().parents[1]

#: Nombre del manifiesto por corrida (contrato de ``modules/store.py``).
MANIFEST_NAME = "run_manifest.json"
#: Registro global de corridas en ``out/``.
LEDGER_NAME = "run_ledger.jsonl"
#: Baseline versionado de la deuda de layout conocida.
BASELINE_NAME = "docs/DATA_LAYOUT_BASELINE.json"
#: Versión del esquema del baseline; cambiarla si se rompe compatibilidad.
BASELINE_SCHEMA = 1
#: Salidas de herramientas (``tools/``) permitidas y documentadas. No son
#: errores: los scripts de análisis viven fuera del contrato de módulos y sus
#: salidas se conservan en ``out/`` a propósito. El baseline versiona el mapa.
DEFAULT_TOOL_OUTPUTS: dict[str, dict[str, str]] = {
    "dna_interface_data_recovery": {
        "producer": "tools/structures/fetch_dna_complexes.py",
        "docs": "docs/DNA_INTERFACE_DATA_RECOVERY.md",
    },
    "hypothesis_benchmark": {
        "producer": "tools/regulation/compare_hypotheses_to_benchmark.py",
        "docs": "docs/GLOBAL_STATE_AND_MODULE_AUDIT.md",
    },
    "loop_hypothesis_catalog": {
        "producer": "tools/regulation/loop_hypothesis_catalog.py",
        "docs": "docs/LOOP_HYPOTHESIS_CATALOG.md",
    },
    "motif_autoreg_cycles": {
        "producer": "tools/regulation/motif_autoreg_closure.py",
        "docs": "docs/MOTIF_AUTOREG_CLOSURE.md",
    },
    "new_species_loop_benchmark": {
        "producer": "tools/regulation/benchmark_new_species.py",
        "docs": "docs/NEW_SPECIES_LOOP_BENCHMARK.md",
    },
    "ortholog_annotation": {
        "producer": "tools/regulation/transfer_tf_annotation.py",
        "docs": "docs/ORTHOLOG_ANNOTATION_TRANSFER.md",
    },
}

SEVERITIES = ("error", "warning", "info")
SEVERITY_ORDER = {severity: index for index, severity in enumerate(SEVERITIES)}
SEVERITY_LABEL = {"error": "ERROR", "warning": "AVISO", "info": "INFO"}

#: Métodos que escriben en el receptor (``(ctx.data_root / "x").write_text``).
WRITE_METHODS = frozenset({
    "write_text", "write_bytes", "writelines", "mkdir", "touch", "open",
    "to_csv", "to_json", "to_parquet", "to_excel", "to_pickle", "to_feather",
    "to_hdf", "to_netcdf", "to_stata", "to_sql", "to_markdown", "to_latex",
    "dump", "dumps", "save", "savefig", "tofile", "write",
})
#: Funciones que publican en una ruta pasada como argumento (destino).
PUBLISH_FUNCS = frozenset({
    "copy", "copy2", "copyfile", "copytree", "move", "rename", "replace",
    "symlink_to", "hardlink_to", "link_to",
})
#: Modos de ``open()`` que escriben.
WRITE_OPEN_MODES = frozenset({"w", "a", "x", "w+", "a+", "x+", "wb", "ab",
                              "xb", "w+b", "a+b", "x+b"})

HEADING_RE = re.compile(r"^(#{2,4})\s+(.*)$")
SALIDAS_HEADING_RE = re.compile(r"\bsalidas?\b", re.IGNORECASE)
BACKTICK_RE = re.compile(r"`([^`\n]+)`")
#: Máximo de hallazgos por código; evita informes kilométricos en el legado.
MAX_PER_CODE = 60


# ---------------------------------------------------------------------------
# Modelo del informe
# ---------------------------------------------------------------------------
@dataclass(frozen=True)
class Finding:
    """Un hallazgo de la auditoría."""

    code: str
    severity: str
    path: str
    message: str
    detail: str = ""
    #: ``True`` si el hallazgo está en el baseline (deuda conocida tolerada).
    known: bool = False

    def as_dict(self) -> dict[str, Any]:
        return asdict(self)


@dataclass
class AuditReport:
    """Resultado completo de auditar una raíz."""

    root: str
    out_root: str
    data_root: str
    module_ids: list[str]
    findings: list[Finding]
    counts: dict[str, int]
    codes: dict[str, int]
    #: Nº de hallazgos que vienen del baseline (deuda conocida).
    known: int = 0
    #: Metadatos del baseline aplicado: ruta, entradas, obsoletas, etc.
    baseline: dict[str, Any] = field(default_factory=dict)

    @property
    def new_errors(self) -> int:
        """Errores que no están en el baseline (los que rompen --check)."""
        return sum(1 for f in self.findings
                   if f.severity == "error" and not f.known)

    def check_failed(self, strict: bool = False) -> bool:
        """``--check``: solo errores nuevos; ``--strict``: cualquier hallazgo."""
        if strict:
            return bool(self.findings)
        return self.new_errors > 0

    @property
    def ok(self) -> bool:
        """``True`` si ``--check`` (no estricto) pasaría."""
        return not self.check_failed()

    def to_dict(self) -> dict[str, Any]:
        return {
            "root": self.root,
            "out_root": self.out_root,
            "data_root": self.data_root,
            "module_ids": len(self.module_ids),
            "ok": self.ok,
            "known": self.known,
            "new_errors": self.new_errors,
            "baseline": self.baseline,
            "counts": dict(self.counts),
            "codes": dict(self.codes),
            "findings": [f.as_dict() for f in self.findings],
        }


# ---------------------------------------------------------------------------
# Utilidades
# ---------------------------------------------------------------------------
def _rel(path: Path, root: Path) -> str:
    """Ruta relativa a ``root`` en formato POSIX (o absoluta si no cuelga)."""
    try:
        return path.resolve().relative_to(root.resolve()).as_posix()
    except (OSError, ValueError):
        return str(path)


def discover_module_ids(project_root: Path | str) -> list[str]:
    """IDs de módulo según el layout: una carpeta ``modules/<id>/module.py``.

    Es la misma fuente de verdad que ``modules.registry.discover()`` (el
    registro recorre esas carpetas), pero sin importar el paquete: así la
    auditoría no arrastra dependencias científicas y funciona en un checkout a
    medio hacer o en un directorio temporal de test.
    """
    modules = Path(project_root) / "modules"
    if not modules.is_dir():
        return []
    found = set()
    for path in modules.glob("*/module.py"):
        if path.is_file() and not path.parent.name.startswith("."):
            found.add(path.parent.name)
    return sorted(found)


def _module_from_manifest(path: Path, data: dict[str, Any] | None,
                          out_root: Path) -> str:
    """Deduce el ``module_id`` de un manifiesto, tolerando JSON corrupto."""
    if isinstance(data, dict) and data.get("module"):
        return str(data["module"])
    try:
        parts = path.relative_to(out_root).parts
    except ValueError:
        parts = path.parts
    if len(parts) > 1:
        return parts[0]
    return path.parent.name


def _load_json(path: Path, errors: list[str]) -> dict[str, Any] | None:
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError) as exc:
        errors.append(f"{path}: {exc}")
        return None
    return data if isinstance(data, dict) else None


def _read_text(path: Path) -> str:
    try:
        return path.read_text(encoding="utf-8")
    except (OSError, UnicodeDecodeError):
        return ""


def _add(findings: list[Finding], code: str, severity: str, path: str,
         message: str, detail: str = "") -> None:
    """Añade un hallazgo respetando el tope por código."""
    used = sum(1 for item in findings if item.code == code)
    if used >= MAX_PER_CODE:
        if used == MAX_PER_CODE:
            findings.append(Finding(
                code=code, severity=severity, path="…",
                message=f"hay más hallazgos «{code}»; se muestra solo "
                        f"{MAX_PER_CODE}",
            ))
        return
    findings.append(Finding(code=code, severity=severity, path=path,
                            message=message, detail=detail))


def _is_within(path: Path, parent: Path) -> bool:
    try:
        path.relative_to(parent)
        return True
    except ValueError:
        return False


# ---------------------------------------------------------------------------
# (a) Directorios de out/ que no son un module_id
# ---------------------------------------------------------------------------
def audit_out_top_level(out_root: Path, module_ids: Iterable[str],
                        root: Path,
                        tool_outputs: Mapping[str, Mapping[str, str]]
                        | None = None) -> list[Finding]:
    """Detecta carpetas y archivos sueltos en la raíz de ``out/``.

    Orden de clasificación: ``module_id`` registrado → normal; salida de una
    herramienta documentada (``tool_outputs``) → ``out-herramienta`` (info,
    permitida); cualquier otra carpeta → ``out-ajeno`` (error, legado).
    """
    findings: list[Finding] = []
    out_root = Path(out_root)
    if not out_root.is_dir():
        return findings
    ids = set(module_ids)
    tools = dict(tool_outputs or {})
    try:
        entries = sorted(out_root.iterdir(), key=lambda p: p.name)
    except OSError:
        return findings
    for entry in entries:
        rel = _rel(entry, root)
        if entry.is_dir():
            if entry.name in ids:
                continue
            spec = tools.get(entry.name)
            if spec is not None:
                producer = spec.get("producer") or "tools/ (sin ruta declarada)"
                docs = spec.get("docs") or ""
                detail = f"productor: {producer}"
                if docs:
                    detail += f" · documentación: {docs}"
                _add(findings, "out-herramienta", "info", rel,
                     f"«{entry.name}» es una salida de herramienta documentada",
                     detail)
                continue
            if entry.name.startswith("."):
                # Artefactos ocultos de verificación/scratch de herramientas:
                # no son convención de salida ni se publican (out/ va ignorada).
                _add(findings, "out-oculto", "info", rel,
                     f"«{entry.name}» es una carpeta oculta en out/",
                     "No es una salida del contrato: se tolera como artifact "
                     "de verificación/scratch. Si se vuelve un resultado que "
                     "importa, documéntalo como salida de herramienta en "
                     "docs/DATA_LAYOUT_BASELINE.json.")
                continue
            _add(findings, "out-ajeno", "error", rel,
                 f"«{entry.name}» no es un module_id registrado",
                 "Una carpeta de primer nivel en out/ debe ser un módulo "
                 "(modules/<id>/module.py) o una salida de herramienta "
                 "documentada en docs/DATA_LAYOUT_BASELINE.json. Si es legado, "
                 "muévela a results/ (solo lectura) o regístrala como módulo.")
        elif entry.is_file() and entry.name != LEDGER_NAME:
            _add(findings, "out-archivo-suelto", "warning", rel,
                 "archivo suelto en la raíz de out/",
                 "Las salidas van en out/<module_id>/<genoma>/; si viene de "
                 "un script legado, muévelo a results/ y no lo vuelvas a "
                 "escribir en la raíz de out/.")
    return findings


# ---------------------------------------------------------------------------
# (b) Salidas sin manifiesto cuando el módulo ya tiene manifiesto
# ---------------------------------------------------------------------------
def audit_missing_manifests(out_root: Path, root: Path,
                            module_ids: Iterable[str]) -> list[Finding]:
    """Avisa de salidas de un módulo que no tienen ``run_manifest.json``."""
    findings: list[Finding] = []
    out_root = Path(out_root)
    if not out_root.is_dir():
        return findings
    manifests: list[Path] = []
    try:
        manifests = sorted(out_root.rglob(MANIFEST_NAME))
    except OSError:
        return findings
    ids = set(module_ids)
    manifest_dirs: set[Path] = set()
    by_module: dict[str, int] = {}
    for path in manifests:
        data = _load_json(path, [])
        module_id = _module_from_manifest(path, data, out_root)
        if module_id in ids or (out_root / module_id).is_dir():
            by_module[module_id] = by_module.get(module_id, 0) + 1
        manifest_dirs.add(path.parent)
    if not manifests:
        _add(findings, "out-sin-manifiestos", "info", _rel(out_root, root),
             "out/ tiene salidas y ningún run_manifest.json",
             "Es la deuda de migración inicial: cada Module.run nuevo deja "
             "run_manifest.json automáticamente (modules/store.py), así que "
             "las salidas antiguas seguirán sin manifiesto hasta regenerarse.")
        return findings
    for module_id in sorted(by_module):
        base = out_root / module_id
        if not base.is_dir():
            continue
        try:
            dirs = [p for p in sorted(base.rglob("*")) if p.is_dir()]
        except OSError:
            continue
        for directory in dirs:
            if directory in manifest_dirs:
                continue
            # Si debajo hay un manifiesto, esta carpeta es un contenedor.
            if any(_is_within(mdir, directory) and mdir != directory
                   for mdir in manifest_dirs):
                continue
            try:
                files = [p for p in directory.iterdir() if p.is_file()]
            except OSError:
                continue
            if not files:
                continue
            rel = _rel(directory, root)
            _add(findings, "manifest-ausente", "info", rel,
                 "salida del módulo sin run_manifest.json",
                 f"«{module_id}» ya tiene manifiesto en otra corrida; esta "
                 "carpeta parece anterior al contrato de salidas.")
    return findings


# ---------------------------------------------------------------------------
# (c) Escrituras a data_root detectadas por AST
# ---------------------------------------------------------------------------
def _call_name(node: ast.AST) -> str:
    """Nombre del método/función invocada (``write_text``, ``copy``, …)."""
    if isinstance(node, ast.Attribute):
        return node.attr
    if isinstance(node, ast.Name):
        return node.id
    return ""


def _unparse(node: ast.AST) -> str:
    try:
        return ast.unparse(node)  # type: ignore[attr-defined]
    except (AttributeError, ValueError, TypeError):
        return ""


def _mentions_data_root(node: ast.AST) -> bool:
    return "data_root" in _unparse(node)


def _open_writes(node: ast.Call) -> bool:
    """``open(..., "w")`` (o ``Path.open``) que escribe."""
    if not node.args:
        return False
    mode = ""
    if len(node.args) >= 2 and isinstance(node.args[1], ast.Constant):
        mode = str(node.args[1].value or "")
    for keyword in node.keywords:
        if keyword.arg == "mode" and isinstance(keyword.value, ast.Constant):
            mode = str(keyword.value.value or "")
    return mode in WRITE_OPEN_MODES


class _DataRootVisitor(ast.NodeVisitor):
    """Encuentra llamadas que escriben en una expresión con ``data_root``."""

    def __init__(self) -> None:
        self.hits: list[tuple[int, str]] = []

    def _record(self, node: ast.Call, method: str) -> None:
        line = getattr(node, "lineno", 1)
        where = " · ".join(
            part for part in (method, _unparse(node)[:120].replace("\n", " "))
            if part)
        self.hits.append((int(line), where))

    def visit_Call(self, node: ast.Call) -> None:  # noqa: N802 (ast)
        name = _call_name(node.func)
        targets: list[ast.AST] = []
        if isinstance(node.func, ast.Attribute):
            targets.append(node.func.value)
        targets.extend(node.args)
        targets.extend(kw.value for kw in node.keywords)
        if name in WRITE_METHODS:
            if name == "open":
                if _open_writes(node) and any(_mentions_data_root(t)
                                              for t in targets):
                    self._record(node, "open(..., 'w')")
            elif any(_mentions_data_root(t) for t in targets):
                self._record(node, name)
        elif name in PUBLISH_FUNCS:
            # Publica en un destino con data_root: los argumentos 2+ son
            # destinos; el 1º suele ser el origen (se revisa igualmente).
            if any(_mentions_data_root(t) for t in targets[1:]) or (
                    len(targets) == 1 and _mentions_data_root(targets[0])):
                self._record(node, name)
        self.generic_visit(node)


def audit_data_root_writes(project_root: Path, root: Path,
                           data_root: Path | None = None) -> list[Finding]:
    """Deuda: módulos que escriben en ``data_root`` (debe ser solo lectura)."""
    findings: list[Finding] = []
    modules = Path(project_root) / "modules"
    if not modules.is_dir():
        return findings
    target = _rel(data_root, root) if data_root is not None else "data/"
    for module_py in sorted(modules.glob("*/module.py")):
        rel = _rel(module_py, root)
        try:
            source = module_py.read_text(encoding="utf-8")
        except (OSError, UnicodeDecodeError) as exc:
            _add(findings, "module-no-parseable", "warning", rel,
                 "no se pudo leer module.py", str(exc))
            continue
        try:
            tree = ast.parse(source, filename=str(module_py))
        except SyntaxError as exc:
            _add(findings, "module-no-parseable", "warning", rel,
                 "module.py no compila; la auditoría no puede revisarlo",
                 f"línea {exc.lineno}: {exc.msg}")
            continue
        visitor = _DataRootVisitor()
        visitor.visit(tree)
        seen: set[int] = set()
        for line, where in sorted(visitor.hits):
            if line in seen:
                continue
            seen.add(line)
            _add(findings, "data-root-write", "warning",
                 f"{rel}:{line}",
                 f"posible escritura en {target}: {where}",
                 "data_root es solo lectura para los módulos: escribe en "
                 "ctx.out_root/<module_id>/. Si la escritura es deliberada "
                 "(staging), documéntalo como deuda en docs/DATA_LAYOUT.md.")
    return findings


# ---------------------------------------------------------------------------
# (d) README de módulo: sección Salidas y deliverables
# ---------------------------------------------------------------------------
def salidas_section(text: str) -> str | None:
    """Devuelve el cuerpo de la sección ``## Salidas`` o ``None``."""
    lines = text.splitlines()
    start: int | None = None
    level = 0
    for index, line in enumerate(lines):
        match = HEADING_RE.match(line)
        if not match:
            continue
        if SALIDAS_HEADING_RE.search(match.group(2)):
            start, level = index, len(match.group(1))
            break
    if start is None:
        return None
    body: list[str] = []
    for line in lines[start + 1:]:
        match = HEADING_RE.match(line)
        if match and len(match.group(1)) <= level:
            break
        body.append(line)
    return "\n".join(body)


def _deliverable_paths(section: str) -> list[str]:
    """Rutas ``out/...`` documentadas en la sección Salidas."""
    tokens: list[str] = []
    for token in BACKTICK_RE.findall(section):
        token = token.strip()
        if token.startswith("out/"):
            tokens.append(token)
    for line in section.splitlines():
        stripped = line.strip().lstrip("-*| ").strip()
        if stripped.startswith("out/") and stripped not in tokens:
            tokens.append(stripped)
    cleaned: list[str] = []
    for token in tokens:
        # ``out/<módulo>/<genoma>/ (id lógico)`` → solo la ruta.
        token = token.split()[0].strip().rstrip(".,;:")
        if token and token not in cleaned:
            cleaned.append(token)
    return cleaned


def _glob_deliverable(project_root: Path, token: str) -> list[Path]:
    """Expande ``out/<module>/<genoma>/x.tsv`` a archivos reales."""
    pattern = re.sub(r"<[^>]*>", "*", token)
    pattern = pattern.replace("{genoma}", "*").replace("{genome}", "*")
    try:
        return [p for p in Path(project_root).glob(pattern) if p.exists()]
    except (OSError, ValueError):
        return []


def audit_readmes(project_root: Path, out_root: Path,
                  module_ids: Iterable[str], root: Path) -> list[Finding]:
    """README de cada módulo: sección Salidas y deliverables consistentes."""
    findings: list[Finding] = []
    modules = Path(project_root) / "modules"
    if not modules.is_dir():
        return findings
    out_exists = Path(out_root).is_dir()
    for module_id in sorted(module_ids):
        readme = modules / module_id / "README.md"
        if not readme.is_file() or not readme.parent.is_dir():
            continue
        rel = _rel(readme, root)
        section = salidas_section(_read_text(readme))
        if section is None:
            _add(findings, "readme-sin-salidas", "error", rel,
                 "falta la sección «## Salidas»",
                 "Todo módulo debe documentar qué archivos deja y dónde "
                 "(out/<module_id>/...). Ver docs/MODULE_CONTRACT.md.")
            continue
        for token in _deliverable_paths(section):
            parts = token.split("/")
            own = parts[1] if len(parts) > 1 else ""
            # Una plantilla genérica (out/<módulo>/...) no es un deliverable
            # concreto: no se compara con el module_id ni con el disco.
            generic = not own or own.startswith("<") or "{" in own
            if own and own != module_id and not generic:
                _add(findings, "deliverable-ajeno", "warning", rel,
                     f"deliverable fuera de out/{module_id}/: {token}",
                     "La sección Salidas debe describir las salidas propias "
                     "del módulo; las de otro módulo se enlazan, no se "
                     "duplican.")
            if not out_exists or generic:
                continue
            if token.endswith("/"):
                found = (Path(project_root) / token).is_dir()
            else:
                found = bool(_glob_deliverable(project_root, token))
            if not found:
                _add(findings, "deliverable-no-encontrado", "warning", rel,
                     f"deliverable documentado que no está en disco: {token}",
                     "Puede ser una corrida no hecha en este checkout; si "
                     "está mal escrito, corrígelo. No se exige que todos los "
                     "módulos hayan corrido.")
            # Un solo aviso de ausencia por README basta para no inflar.
            if any(f.code == "deliverable-no-encontrado" and f.path == rel
                   for f in findings):
                break
    return findings


# ---------------------------------------------------------------------------
# Baseline de deuda conocida
# ---------------------------------------------------------------------------
def baseline_path(project_root: Path | str,
                  baseline: Path | str | None = None) -> Path:
    """Ruta del baseline: la indicada o ``<root>/docs/DATA_LAYOUT_BASELINE.json``."""
    if baseline is not None:
        return Path(baseline)
    return Path(project_root) / BASELINE_NAME


def load_baseline(path: Path | str) -> dict[str, Any]:
    """Carga el baseline; tolera archivo ausente o corrupto (devuelve vacío)."""
    result: dict[str, Any] = {
        "schema": BASELINE_SCHEMA,
        "path": str(path),
        "known": {},
        "tool_outputs": {},
    }
    path = Path(path)
    if not path.is_file():
        return result
    try:
        raw = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return result
    if not isinstance(raw, dict):
        return result
    result["schema"] = raw.get("schema", BASELINE_SCHEMA)
    known: dict[str, list[str]] = {}
    raw_known = raw.get("known")
    if isinstance(raw_known, dict):
        for code, paths in raw_known.items():
            if isinstance(paths, (list, tuple, set)):
                values = sorted({str(item) for item in paths if str(item)})
                if values:
                    known[str(code)] = values
    result["known"] = known
    outputs: dict[str, dict[str, str]] = {}
    raw_outputs = raw.get("tool_outputs")
    if isinstance(raw_outputs, dict):
        for name, spec in raw_outputs.items():
            if isinstance(spec, dict):
                outputs[str(name)] = {str(k): str(v) for k, v in spec.items()}
            else:
                outputs[str(name)] = {}
    result["tool_outputs"] = outputs
    return result


def tool_outputs_registry(
        baseline: dict[str, Any] | None = None) -> dict[str, dict[str, str]]:
    """Registro de salidas de herramientas: defaults + overrides del baseline."""
    merged: dict[str, dict[str, str]] = {
        name: dict(spec) for name, spec in DEFAULT_TOOL_OUTPUTS.items()}
    if baseline:
        for name, spec in (baseline.get("tool_outputs") or {}).items():
            merged.setdefault(name, {}).update(spec)
    return merged


def write_baseline(project_root: Path | str,
                   baseline: Path | str | None = None,
                   findings: Iterable[Finding] = ()) -> Path:
    """Escribe el baseline versionado con la deuda actual y las tools conocidas.

    Guarda en ``known`` los hallazgos de severidad error (los que harían fallar
    ``--check``) agrupados por código, y en ``tool_outputs`` el registro de
    salidas de herramientas permitidas/documentadas.
    """
    known: dict[str, list[str]] = {}
    for finding in findings:
        if finding.severity != "error" or finding.code == "out-sin-manifiestos":
            continue
        known.setdefault(finding.code, [])
        if finding.path not in known[finding.code]:
            known[finding.code].append(finding.path)
    for paths in known.values():
        paths.sort()
    payload = {
        "schema": BASELINE_SCHEMA,
        "generated_at": _today(),
        "description": (
            "Deuda de layout conocida y tolerada por tools/audit_data_layout.py. "
            "known = errores que --check no debe romper (se reportan como "
            "baseline); tool_outputs = salidas documentadas de tools/ que son "
            "categoría permitida out-herramienta. Regenerar con: python "
            "tools/audit_data_layout.py --write-baseline. Un hallazgo nuevo que "
            "no esté aquí sí rompe --check."
        ),
        "known": known,
        "tool_outputs": {name: dict(spec) for name, spec in
                         sorted(DEFAULT_TOOL_OUTPUTS.items())},
    }
    target = baseline_path(project_root, baseline)
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_text(json.dumps(payload, ensure_ascii=False, indent=2) + "\n",
                      encoding="utf-8")
    return target


def _today() -> str:
    """Fecha local en ISO (sin dependencias externas)."""
    from datetime import date
    return date.today().isoformat()


# ---------------------------------------------------------------------------
# Orquestación
# ---------------------------------------------------------------------------
def run_audit(project_root: Path | str = ROOT,
              data_root: Path | str | None = None,
              out_root: Path | str | None = None,
              baseline: Path | str | None = None,
              use_baseline: bool = True) -> AuditReport:
    """Audita una raíz de proyecto y devuelve el informe completo.

    Con ``use_baseline=False`` no se marca nada como conocido (lo usa
    ``--write-baseline`` para fotografiar la deuda actual).
    """
    root = Path(project_root)
    data = Path(data_root) if data_root is not None else root / "data"
    out = Path(out_root) if out_root is not None else root / "out"
    module_ids = discover_module_ids(root)
    bpath = baseline_path(root, baseline)
    if use_baseline:
        base = load_baseline(bpath)
        tools = tool_outputs_registry(base)
    else:
        base = {"schema": BASELINE_SCHEMA, "path": str(bpath),
                "known": {}, "tool_outputs": {}}
        tools = tool_outputs_registry(None)
    findings: list[Finding] = []
    findings.extend(audit_out_top_level(out, module_ids, root, tools))
    findings.extend(audit_missing_manifests(out, root, module_ids))
    findings.extend(audit_data_root_writes(root, root, data))
    findings.extend(audit_readmes(root, out, module_ids, root))
    # Marcar la deuda conocida del baseline.
    known_map: dict[str, list[str]] = (base.get("known") or {}) \
        if use_baseline else {}
    matched: set[tuple[str, str]] = set()
    annotated: list[Finding] = []
    for finding in findings:
        if finding.path in known_map.get(finding.code, []):
            annotated.append(Finding(
                code=finding.code, severity=finding.severity,
                path=finding.path, message=finding.message,
                detail=finding.detail, known=True))
            matched.add((finding.code, finding.path))
        else:
            annotated.append(finding)
    findings = annotated
    stale = sorted(f"{code}:{path}"
                   for code, paths in known_map.items() for path in paths
                   if (code, path) not in matched)
    findings.sort(key=lambda f: (f.known, SEVERITY_ORDER.get(f.severity, 99),
                                 f.code, f.path, f.message))
    counts = {severity: 0 for severity in SEVERITIES}
    codes: dict[str, int] = {}
    known_count = 0
    for finding in findings:
        counts[finding.severity] = counts.get(finding.severity, 0) + 1
        codes[finding.code] = codes.get(finding.code, 0) + 1
        if finding.known:
            known_count += 1
    baseline_info: dict[str, Any] = {
        "path": _rel(bpath, root),
        "schema": base.get("schema", BASELINE_SCHEMA),
        "entries": {code: len(paths) for code, paths in sorted(
            known_map.items())},
        "matched": len(matched),
        "stale": stale,
        "tool_outputs": sorted(tools),
    }
    return AuditReport(root=str(root), out_root=_rel(out, root),
                       data_root=_rel(data, root), module_ids=module_ids,
                       findings=findings, counts=counts, codes=codes,
                       known=known_count, baseline=baseline_info)


def _format_human(report: AuditReport, check: bool, strict: bool,
                  quiet: bool = False) -> str:
    lines = ["Auditoría de layout de datos (solo lectura)",
             f"raíz:      {report.root}",
             f"módulos:   {len(report.module_ids)}",
             f"out_root:  {report.out_root}",
             f"data_root: {report.data_root}"]
    if not quiet:
        lines.append("")
        for finding in report.findings:
            if (finding.code == "out-sin-manifiestos"
                    and finding.detail == ""):
                continue
            label = SEVERITY_LABEL.get(finding.severity, "?")
            if finding.known:
                label = f"BASELINE·{label}"
            lines.append(f"[{label}] {finding.code} · {finding.path}")
            lines.append(f"        {finding.message}")
            if finding.detail:
                lines.append(f"        → {finding.detail}")
        if len(lines) == 6:
            lines.append("Sin hallazgos: el layout respeta el contrato.")
        lines.append("")
    summary = ", ".join(f"{report.counts.get(sev, 0)} {label.lower()}"
                        for sev, label in (("error", "error(es)"),
                                           ("warning", "aviso(s)"),
                                           ("info", "informativo(s)")))
    if report.known:
        summary += (f" · {report.known} deuda conocida (baseline) · "
                    f"{report.new_errors} error(es) nuevo(s)")
    failed = report.check_failed(strict=strict)
    suffix = ""
    if check:
        suffix = " · --check: " + ("FALLA" if failed else "OK")
    lines.append(f"Resumen: {summary}{suffix}")
    info = report.baseline or {}
    if info.get("entries") or info.get("stale"):
        stale = info.get("stale") or []
        lines.append(
            f"Baseline: {info.get('path')} · "
            f"{info.get('matched', 0)} entrada(s) aplicada(s) · "
            f"{len(stale)} obsoleta(s)")
        if stale:
            lines.append("  obsoletas (toleradas, se pueden regenerar): "
                         + ", ".join(stale[:5])
                         + (" …" if len(stale) > 5 else ""))
    if report.codes:
        lines.append("Por código: " + ", ".join(
            f"{code}={count}" for code, count in sorted(report.codes.items())))
    return "\n".join(lines)


def _build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="python tools/audit_data_layout.py",
        description="Audita data/, out/, manifiestos y READMEs de módulos "
                    "(contrato de docs/DATA_LAYOUT.md).")
    parser.add_argument("--root", type=Path, default=ROOT,
                        help="Raíz del proyecto a auditar (default: la del "
                             "repositorio).")
    parser.add_argument("--data-root", type=Path, default=None,
                        help="Raíz de datos (default: <root>/data).")
    parser.add_argument("--out-root", type=Path, default=None,
                        help="Raíz de salidas (default: <root>/out).")
    parser.add_argument("--json", action="store_true",
                        help="Imprime el informe JSON (machine-readable).")
    parser.add_argument("--check", action="store_true",
                        help="Código de salida 1 si hay errores nuevos (no "
                             "presentes en el baseline).")
    parser.add_argument("--strict", action="store_true",
                        help="Con --check, tolerancia cero: falla si hay "
                             "cualquier hallazgo, conocido o nuevo.")
    parser.add_argument("--write-baseline", action="store_true",
                        help="Escribe/regenera el baseline versionado con la "
                             "deuda actual (docs/DATA_LAYOUT_BASELINE.json).")
    parser.add_argument("--baseline", type=Path, default=None,
                        help="Baseline alternativo (default: "
                             "<root>/docs/DATA_LAYOUT_BASELINE.json).")
    parser.add_argument("--quiet", action="store_true",
                        help="Solo el resumen (sin detallar hallazgos).")
    return parser


def main(argv: Sequence[str] | None = None) -> int:
    args = _build_parser().parse_args(argv)
    if not args.root.is_dir():
        print(f"error: la raíz no existe: {args.root}", file=sys.stderr)
        return 2
    report = run_audit(args.root, args.data_root, args.out_root,
                       baseline=args.baseline,
                       use_baseline=not args.write_baseline)
    if args.write_baseline:
        target = write_baseline(args.root, args.baseline, report.findings)
        try:
            shown = target.resolve().relative_to(args.root.resolve())
        except (OSError, ValueError):
            shown = target
        errors = report.counts.get("error", 0)
        print(f"Baseline escrito: {shown} · {errors} error(es) conocidos · "
              f"{len(DEFAULT_TOOL_OUTPUTS)} salida(s) de herramienta permitidas")
        return 0
    if args.json:
        print(json.dumps(report.to_dict(), ensure_ascii=False, indent=2))
    else:
        print(_format_human(report, args.check, args.strict, args.quiet))
    if not args.check:
        return 0
    return 1 if report.check_failed(strict=args.strict) else 0


if __name__ == "__main__":
    raise SystemExit(main())
