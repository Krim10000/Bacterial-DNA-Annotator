"""Registro persistente de corridas («Mis análisis»).

Una **corrida** es la unidad de resultado de la GUI: agrupa qué se ejecutó
(``kind``), sobre qué genoma, con qué perfil y opciones, el estado de las capas,
los artefactos producidos y, si existe, el informe en Markdown. Se guarda en::

    <out_root>/runs/<run_id>/
        run.json      # esquema 1: metadatos de la corrida
        report.md     # solo si se pasó un informe

``out_root`` se resuelve con :func:`webapp.context.project_out_root` (env
``DNA_OUT_ROOT`` o ``<proyecto>/out_fl``). Este módulo **no importa
Streamlit** y nunca lanza al leer: un ``run.json`` corrupto se ignora
(``get_run`` devuelve ``None`` y ``list_runs`` lo omite), de modo que un archivo
a medio escribir jamás rompe la página de Mis análisis.

Esquema 1 de ``run.json``:

``schema``
    Versión del esquema (``1``).
``id``
    Identificador único y ordenable de la corrida.
``created_at``
    Fecha de creación ISO 8601 en UTC.
``kind``
    Tipo de corrida (``"anotacion"``, ``"modulo"``, ...).
``genome``
    Genoma sobre el que se ejecutó.
``label``
    Etiqueta legible para el usuario (por defecto el nombre del FASTA).
``profile``
    Perfil activo (``"investigacion"`` | ``"estudiante"``).
``status``
    ``"done"``, ``"error"``, ``"partial"``, ...
``elapsed``
    Duración en segundos.
``options``
    Opciones efectivas de la ejecución.
``outputs``
    Diccionario ``nombre -> ruta`` (rutas como cadena).
``manifest``
    Manifiesto de módulo/pipeline, si existe (``{}`` si no).
``summary``
    Resumen corto (stats, cobertura, capas, conteos, cadena de módulos).
``source``
    Origen del genoma (``"demo"`` | ``"subida"`` | ...).
``data_root``
    Raíz de datos usada por la ejecución.
``report_path``
    Ruta del ``report.md`` de la corrida (``""`` si no hay informe).

API::

    runs_root(out_root=None) -> Path
    new_run_id(prefix="run") -> str
    save_run(kind, genome, label="", profile=..., status="done", ...) -> dict
    list_runs(out_root=None, limit=20, kind=None) -> list[dict]
    get_run(run_id, out_root=None) -> dict | None
    latest_run(out_root=None) -> dict | None
    delete_run(run_id, out_root=None) -> bool
    find_run_for_genome(genome, out_root=None) -> dict | None
    record_annotation_run(res, *, profile, elapsed=0.0, ...) -> dict
"""
from __future__ import annotations

import json
import os
import re
import secrets
import shutil
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Mapping

PROJECT_ROOT = Path(__file__).resolve().parents[1]

#: Versión del esquema de ``run.json``; cámbiala si se rompe compatibilidad.
SCHEMA = 1
#: Subcarpeta de ``out_root`` donde viven las corridas.
RUNS_DIRNAME = "runs"
#: Nombre del archivo de metadatos dentro de cada corrida.
RUN_FILE = "run.json"
#: Nombre del informe Markdown dentro de cada corrida.
REPORT_FILE = "report.md"
#: Origen para la demo incluida en el paquete.
SOURCE_DEMO = "demo"
#: Origen para un FASTA subido por el usuario.
SOURCE_UPLOAD = "subida"
#: Prefix por defecto de los identificadores.
DEFAULT_PREFIX = "run"

_PREFIX_RE = re.compile(r"[^A-Za-z0-9._-]+")


# ---------------------------------------------------------------------------
# Raíces y utilidades internas
# ---------------------------------------------------------------------------
def _project_out_root() -> Path:
    """``out_root`` del proyecto, vía :mod:`context` con respaldo local."""
    try:
        try:  # paquete (webapp.runs)
            from . import context
        except ImportError:  # ejecución con webapp/ en sys.path
            import context  # type: ignore

        return Path(context.project_out_root())
    except Exception:  # noqa: BLE001 - sin context importable
        return Path(os.environ.get("DNA_OUT_ROOT", str(PROJECT_ROOT / "out_fl")))


def runs_root(out_root: Path | str | None = None) -> Path:
    """Carpeta de corridas: ``<out_root>/runs`` (no la crea)."""
    root = Path(out_root) if out_root is not None else _project_out_root()
    return root / RUNS_DIRNAME


def _now_iso() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="microseconds")


def _safe_prefix(prefix: str | None) -> str:
    text = _PREFIX_RE.sub("-", str(prefix or DEFAULT_PREFIX)).strip("-._")
    return text or DEFAULT_PREFIX


def new_run_id(prefix: str = "run") -> str:
    """Identificador único y ordenable: fecha UTC + sufijo aleatorio."""
    stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
    return f"{_safe_prefix(prefix)}-{stamp}-{secrets.token_hex(3)}"


def _check_id(run_id: str) -> str:
    """Valida un identificador para que no pueda escapar de ``runs/``."""
    text = str(run_id or "").strip()
    if not text or text in {".", ".."} or "/" in text or "\\" in text:
        raise ValueError(f"run_id inválido: {run_id!r}")
    return text


def _jsonable(value: Any) -> Any:
    """Convierte valores arbitrarios en algo serializable a JSON."""
    if value is None or isinstance(value, (bool, int, float, str)):
        return value
    if isinstance(value, Path):
        return str(value)
    if isinstance(value, Mapping):
        return {str(k): _jsonable(v) for k, v in value.items()}
    if isinstance(value, (list, tuple, set, frozenset)):
        return [_jsonable(v) for v in value]
    if isinstance(value, bytes):
        return value.decode("utf-8", errors="replace")
    return str(value)


def _float(value: Any) -> float:
    """Número decimal a partir de un valor arbitrario (sin redondear)."""
    try:
        return float(value or 0.0)
    except (TypeError, ValueError):
        return 0.0


def _seconds(value: Any) -> float:
    try:
        return round(float(value or 0.0), 3)
    except (TypeError, ValueError):
        return 0.0


def _count(value: Any) -> int:
    """Conteo de una colección (``list``/``dict``/...); ``0`` si no aplica."""
    if value is None or isinstance(value, (bool, int, float)):
        return 0
    try:
        return len(value)
    except TypeError:
        return 0


def _int(value: Any) -> int:
    """Entero a partir de un conteo numérico (``bp``, etc.)."""
    try:
        return max(int(value or 0), 0)
    except (TypeError, ValueError):
        return 0


def _source_for(genome: str, source: str | None) -> str:
    """La demo siempre es ``demo``; el resto conserva el origen declarado."""
    if str(genome or "").strip() == SOURCE_DEMO:
        return SOURCE_DEMO
    text = str(source or "").strip()
    return text or SOURCE_UPLOAD


def _norm_genome(value: Any) -> str:
    return str(value or "").strip().casefold()


def _write_json(path: Path, data: dict[str, Any]) -> None:
    """Escritura atómica: escribe a ``.tmp`` y renombra."""
    tmp = path.with_name(path.name + ".tmp")
    text = json.dumps(data, ensure_ascii=False, indent=2, sort_keys=False)
    tmp.write_text(text + "\n", encoding="utf-8")
    os.replace(tmp, path)


def _read_run(path: Path) -> dict[str, Any] | None:
    """Lee un ``run.json``; ``None`` si falta, no es un dict o está corrupto."""
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError, UnicodeDecodeError):
        return None
    if not isinstance(data, dict):
        return None
    run_id = path.parent.name
    data.setdefault("schema", SCHEMA)
    data.setdefault("id", run_id)
    for key, default in (
        ("created_at", ""), ("kind", ""), ("genome", ""), ("label", ""),
        ("profile", ""), ("status", ""), ("elapsed", 0.0), ("options", {}),
        ("outputs", {}), ("manifest", {}), ("summary", {}), ("source", ""),
        ("data_root", ""), ("report_path", ""),
    ):
        data.setdefault(key, default)
    report = path.parent / REPORT_FILE
    if not data.get("report_path") and report.is_file():
        data["report_path"] = str(report)
    return data


# ---------------------------------------------------------------------------
# API pública
# ---------------------------------------------------------------------------
def save_run(*, kind: str, genome: str, label: str = "",
             profile: str = "investigacion", status: str = "done",
             elapsed: float = 0.0, options: Mapping[str, Any] | None = None,
             outputs: Mapping[str, Any] | None = None,
             manifest: Mapping[str, Any] | None = None,
             report_md: str = "", summary: Mapping[str, Any] | None = None,
             source: str = SOURCE_UPLOAD, data_root: str = "",
             out_root: Path | str | None = None) -> dict[str, Any]:
    """Guarda una corrida nueva y devuelve su registro.

    Crea ``<out_root>/runs/<run_id>/`` con ``run.json`` y, si ``report_md`` no
    está vacío, ``report.md``. Lanza ``OSError`` solo si el disco no deja
    escribir; los datos se normalizan antes para que el JSON siempre sea válido.
    """
    run_id = new_run_id()
    run_dir = runs_root(out_root) / run_id
    run_dir.mkdir(parents=True, exist_ok=True)

    report_path = run_dir / REPORT_FILE
    if report_md:
        report_path.write_text(str(report_md), encoding="utf-8")

    record: dict[str, Any] = {
        "schema": SCHEMA,
        "id": run_id,
        "created_at": _now_iso(),
        "kind": str(kind or "").strip(),
        "genome": str(genome or "").strip(),
        "label": str(label or "").strip(),
        "profile": str(profile or "investigacion").strip(),
        "status": str(status or "done").strip(),
        "elapsed": _seconds(elapsed),
        "options": _jsonable(dict(options or {})),
        "outputs": {str(k): str(v) for k, v in (outputs or {}).items()
                    if v is not None},
        "manifest": _jsonable(dict(manifest or {})),
        "summary": _jsonable(dict(summary or {})),
        "source": _source_for(genome, source),
        "data_root": str(data_root or ""),
        "report_path": str(report_path) if report_md else "",
    }
    _write_json(run_dir / RUN_FILE, record)
    return record


def list_runs(*, out_root: Path | str | None = None, limit: int | None = 20,
              kind: str | None = None) -> list[dict[str, Any]]:
    """Corridas guardadas, de la más reciente a la más antigua.

    ``limit=None`` devuelve todas; ``limit <= 0`` no devuelve ninguna. Las
    carpetas sin ``run.json`` válido se ignoran (nunca lanza).
    """
    root = runs_root(out_root)
    try:
        entries = sorted(root.iterdir())
    except (OSError, ValueError):
        return []
    found: list[dict[str, Any]] = []
    wanted_kind = str(kind).strip() if kind else None
    for entry in entries:
        try:
            if not entry.is_dir():
                continue
        except OSError:
            continue
        run = _read_run(entry / RUN_FILE)
        if run is None:
            continue
        if wanted_kind and str(run.get("kind") or "") != wanted_kind:
            continue
        found.append(run)
    found.sort(
        key=lambda run: (str(run.get("created_at") or ""),
                         str(run.get("id") or "")),
        reverse=True,
    )
    if limit is None:
        return found
    try:
        n = int(limit)
    except (TypeError, ValueError):
        n = 20
    return found[:max(n, 0)]


def get_run(run_id: str,
            *, out_root: Path | str | None = None) -> dict[str, Any] | None:
    """Registro de una corrida; ``None`` si no existe, es inválida o está corrupta."""
    try:
        run_dir = runs_root(out_root) / _check_id(run_id)
    except ValueError:
        return None
    return _read_run(run_dir / RUN_FILE)


def latest_run(*, out_root: Path | str | None = None) -> dict[str, Any] | None:
    """Corrida más reciente (o ``None`` si todavía no hay ninguna)."""
    rows = list_runs(out_root=out_root, limit=1)
    return rows[0] if rows else None


def delete_run(run_id: str,
               *, out_root: Path | str | None = None) -> bool:
    """Borra una corrida completa. ``False`` si no existe o no se pudo borrar."""
    try:
        run_dir = runs_root(out_root) / _check_id(run_id)
    except ValueError:
        return False
    try:
        if not run_dir.is_dir():
            return False
        shutil.rmtree(run_dir)
        return True
    except OSError:
        return False


def find_run_for_genome(
    genome: str, *, out_root: Path | str | None = None,
) -> dict[str, Any] | None:
    """Corrida más reciente de un genoma (comparación sin mayúsculas/espacios)."""
    target = _norm_genome(genome)
    if not target:
        return None
    for run in list_runs(out_root=out_root, limit=None):
        if _norm_genome(run.get("genome")) == target:
            return run
    return None


# ---------------------------------------------------------------------------
# Adaptador desde el resultado de una anotación
# ---------------------------------------------------------------------------
def _chain_summary(chain: Any) -> dict[str, Any]:
    """Resumen de ``module_chain``: solo conteos y estados, no todo el payload."""
    if not isinstance(chain, Mapping) or not chain:
        return {}
    steps = chain.get("steps")
    steps = steps if isinstance(steps, (list, tuple)) else []
    states: dict[str, int] = {}
    for step in steps:
        if isinstance(step, Mapping):
            state = str(step.get("status") or "unknown")
        else:
            state = "unknown"
        states[state] = states.get(state, 0) + 1
    return {
        "n_steps": len(steps),
        "states": states,
        "ok": bool(chain.get("ok", False)),
        "branch": str(chain.get("branch") or ""),
        "staging": str(chain.get("staging") or ""),
    }


def _annotation_summary(res: Mapping[str, Any]) -> dict[str, Any]:
    """Resumen compacto del resultado de ``pipeline_adapter.run_in_memory``."""
    return {
        "stats": _jsonable(res.get("stats") or {}),
        "coverage": _float(res.get("coverage")),
        "bp": _int(res.get("bp")),
        "gc": _float(res.get("gc")),
        "layer_status": _jsonable(res.get("layer_status") or {}),
        "n_candidates": _count(res.get("candidates")),
        "n_deserts": _count(res.get("deserts")),
        "n_degraded": _count(res.get("degraded")),
        "module_chain": _chain_summary(res.get("module_chain")),
    }


def _annotation_status(res: Mapping[str, Any]) -> str:
    """Traduce el estado del adaptador (``ok``/``error``) al de las corridas."""
    raw = str(res.get("status") or "").strip().lower()
    if raw in {"ok", "done", "completado", "completada"}:
        return "done"
    if raw in {"error", "failed", "fallida"}:
        return "error"
    if res.get("ok") is False:
        return "error"
    return "done"


def _manifest_of(res: Mapping[str, Any]) -> Mapping[str, Any]:
    """Manifiesto declarado por el resultado o por su cadena de módulos."""
    manifest = res.get("manifest")
    if isinstance(manifest, Mapping) and manifest:
        return manifest
    chain = res.get("module_chain")
    if isinstance(chain, Mapping):
        nested = chain.get("manifest")
        if isinstance(nested, Mapping):
            return nested
    return {}


def record_annotation_run(
    res: Mapping[str, Any], *, profile: str, elapsed: float = 0.0,
    out_root: Path | str | None = None, report_md: str = "",
    data_root: str = "",
) -> dict[str, Any]:
    """Guarda como corrida el resultado de ``pipeline_adapter.run_in_memory``.

    Resume el resultado en lugar de volcarlo: ``stats``, cobertura, ``bp``,
    ``gc``, estado de capas, conteos de candidatos/desiertos y un resumen de la
    cadena de módulos (número de pasos y estados, sin el payload completo).
    """
    res = res or {}
    genome = str(res.get("genome") or res.get("name") or "").strip()
    label = str(res.get("name") or genome).strip()
    report = str(report_md or res.get("report_md") or "")
    total = elapsed if elapsed else res.get("elapsed")
    source = SOURCE_DEMO if genome == SOURCE_DEMO else SOURCE_UPLOAD
    return save_run(
        kind="anotacion",
        genome=genome,
        label=label,
        profile=profile,
        status=_annotation_status(res),
        elapsed=_seconds(total),
        options=res.get("options") or {},
        outputs=res.get("outputs") or {},
        manifest=_manifest_of(res),
        report_md=report,
        summary=_annotation_summary(res),
        source=source,
        data_root=str(data_root or res.get("data_root") or ""),
        out_root=out_root,
    )


__all__ = [
    "DEFAULT_PREFIX", "REPORT_FILE", "RUNS_DIRNAME", "RUN_FILE", "SCHEMA",
    "SOURCE_DEMO", "SOURCE_UPLOAD", "delete_run", "find_run_for_genome",
    "get_run", "latest_run", "list_runs", "new_run_id",
    "record_annotation_run", "runs_root", "save_run",
]
