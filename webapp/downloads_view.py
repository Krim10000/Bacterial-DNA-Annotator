"""Página «Descargas» (rediseño GUI, Fase 3): un solo lugar para lo reusable.

Reúne en una página las tres cosas que un usuario quiere bajar después de
trabajar con la app, sin duplicar catálogos ni ZIPs:

``proyecto``
    Resultados del proyecto (tablas de ``data/``, informes de ``reports/`` y
    el ZIP de investigación). Delega en :func:`webapp.downloads_ui.render`
    para no mantener una segunda lista de artefactos.
``mis_analisis``
    Corridas guardadas en ``<out_root>/runs/<id>/``: ``run.json`` y, si existe,
    ``report.md``. Lee el registro con :mod:`webapp.runs` (nunca lo reescribe)
    y ofrece la descarga de cada artefacto.
``modulos``
    Salidas de módulos declaradas en los ``run_manifest.json`` de
    ``<out_root>/<module>/<genoma>/`` vía :mod:`modules.store`. Cada manifiesto
    se abre en un expander con un botón por salida existente; los archivos de
    más de 8 MB se muestran como ruta (descargarlos desde la app no es
    práctico).

El resumen superior (:func:`download_summary`) cuenta corridas, manifiestos,
salidas declaradas y el peso total de lo que se puede descargar. Todas las
funciones de lectura son **tolerantes**: un ``run.json`` corrupto, un
manifiesto inválido, una salida ausente o una ruta relativa rara no lanzan; se
omiten o se muestran como «no encontrado».

Contrato::

    module_outputs(out_root) -> list[dict]
    run_outputs(out_root) -> list[dict]
    download_summary(out_root) -> dict
    render(out_root, project_root, *, subview=None, navigate=None) -> None

- ``subview`` explícito manda; si no, se recuerda en
  ``st.session_state["subview_descargas"]`` y por defecto es ``"proyecto"``.
- ``navigate(page_key)`` cambia de página (``"annotate"``, ``"runs"``). Puede
  ser ``None``: la vista sigue funcionando y muestra un aviso en su lugar.

Import dual: funciona como ``webapp.downloads_view`` (paquete) y con
``webapp/`` en ``sys.path`` (``app.py``). Streamlit se importa de forma
perezosa dentro de :func:`render`, de modo que importar este módulo no arranca
Streamlit ni ejecuta nada.
"""
from __future__ import annotations

import sys
from datetime import datetime
from pathlib import Path
from typing import Any, Callable, Mapping

#: Ruta del checkout (para ``from modules import store`` cuando la app se
#: lanza desde otro directorio de trabajo).
PROJECT_ROOT = Path(__file__).resolve().parents[1]
if str(PROJECT_ROOT) not in sys.path:  # pragma: no cover - según entorno
    sys.path.insert(0, str(PROJECT_ROOT))
#: Carpeta ``webapp/`` (para los imports planos cuando se importa como paquete).
WEBAPP_DIR = Path(__file__).resolve().parent
if str(WEBAPP_DIR) not in sys.path:  # pragma: no cover - según entorno
    sys.path.append(str(WEBAPP_DIR))

try:  # paquete (webapp.downloads_view)
    from . import runs as _runs
    from .i18n import tr
except ImportError:  # app.py con webapp/ en sys.path
    import runs as _runs  # type: ignore[no-redef]
    from i18n import tr  # type: ignore[no-redef]

#: Almacén de manifiestos de módulos; ``None`` si no se puede importar (la
#: subvista «módulos» queda vacía, el resto de la página sigue funcionando).
try:
    from modules import store as _store
except Exception:  # noqa: BLE001 - nunca debe romper la página
    _store = None  # type: ignore[assignment]

#: Clave de sesión donde se recuerda la subvista activa.
SESSION_KEY = "subview_descargas"
#: Subvista inicial si no hay ninguna guardada.
DEFAULT_SUBVIEW = "proyecto"
#: Subvistas visibles: ``(clave, texto en español que se traduce con tr())``.
SUBVIEWS: tuple[tuple[str, str], ...] = (
    ("proyecto", "Resultados del proyecto"),
    ("mis_analisis", "Mis análisis (corridas)"),
    ("modulos", "Salidas de módulos"),
)
#: Alias aceptados (redirecciones antiguas como ``reports`` y navegación).
SUBVIEW_ALIASES: dict[str, str] = {
    "proyecto": "proyecto",
    "project": "proyecto",
    "reportes": "proyecto",
    "reports": "proyecto",
    "resultados": "proyecto",
    "mis_analisis": "mis_analisis",
    "mis-análisis": "mis_analisis",
    "mis analisis": "mis_analisis",
    "analisis": "mis_analisis",
    "runs": "mis_analisis",
    "modulos": "modulos",
    "módulos": "modulos",
    "modules": "modulos",
    "salidas": "modulos",
}

#: Tamaño máximo (bytes) que se ofrece como descarga directa en «módulos».
MAX_DOWNLOAD_BYTES = 8 * 1024 * 1024
#: Máximo de manifiestos con expander y de corridas con botones (el resto se
#: resume en una nota; no se pierde nada porque el registro completo está en
#: disco y se puede descargar desde ahí).
MAX_MANIFESTS = 50
MAX_RUNS = 50

#: Icono por estado de corrida (mismo criterio que «Mis análisis»).
STATUS_ICONS = {
    "done": "✅", "ok": "✅", "error": "❌", "failed": "❌",
    "partial": "⚠️", "degraded": "⚠️", "running": "⏳", "pending": "⏳",
}
#: Etiqueta legible por estado (texto en español: clave de tr()).
STATUS_LABELS = {
    "done": "Completada", "ok": "Completada", "error": "Con error",
    "failed": "Con error", "partial": "Parcial", "degraded": "Parcial",
    "running": "En curso", "pending": "Pendiente",
}
#: Etiqueta legible por tipo de corrida (texto en español: clave de tr()).
KIND_LABELS = {
    "anotacion": "Anotación", "annotate": "Anotación", "modulo": "Módulo",
    "cadena": "Cadena de módulos",
}
#: Etiqueta por perfil (respaldo si el valor no está en el catálogo de tr()).
PROFILE_LABELS = {
    "investigacion": "Investigación", "estudiante": "Estudiante",
}

#: Paleta mínima de extensiones -> MIME para ``st.download_button``.
_MIMES = {
    ".tsv": "text/tab-separated-values",
    ".tab": "text/tab-separated-values",
    ".csv": "text/csv",
    ".json": "application/json",
    ".jsonl": "application/x-ndjson",
    ".md": "text/markdown",
    ".txt": "text/plain",
    ".fa": "text/plain",
    ".fna": "text/plain",
    ".fasta": "text/plain",
    ".faa": "text/plain",
    ".gff": "text/plain",
    ".gff3": "text/plain",
    ".pdb": "text/plain",
    ".png": "image/png",
    ".svg": "image/svg+xml",
    ".pdf": "application/pdf",
    ".zip": "application/zip",
    ".gz": "application/gzip",
}

NavCall = Callable[[str], None]


# ---------------------------------------------------------------------------
# Utilidades de lectura tolerantes
# ---------------------------------------------------------------------------
def _streamlit():
    """Importa Streamlit solo al dibujar (importar el módulo no lo arranca)."""
    import streamlit as st

    return st


def _downloads_ui():
    """Importa perezosamente ``downloads_ui`` (catálogo y ZIP del proyecto)."""
    try:
        from . import downloads_ui as module
    except ImportError:
        import downloads_ui as module  # type: ignore[no-redef]
    return module


def _as_path(value: Any) -> Path | None:
    """``Path`` a partir de un valor arbitrario; ``None`` si no sirve."""
    text = str(value or "").strip()
    if not text:
        return None
    try:
        return Path(text).expanduser()
    except (OSError, ValueError, TypeError):
        return None


def _is_file(path: Path | None) -> bool:
    if path is None:
        return False
    try:
        return path.is_file()
    except (OSError, ValueError):
        return False


def _file_size(path: Any) -> int | None:
    """Tamaño en bytes de un archivo existente; ``None`` si no se puede leer."""
    candidate = _as_path(path)
    if candidate is None:
        return None
    try:
        return candidate.stat().st_size if candidate.is_file() else None
    except (OSError, ValueError):
        return None


def _read_bytes(path: Any) -> bytes | None:
    """Contenido de un archivo; ``None`` si no existe o no se puede leer."""
    candidate = _as_path(path)
    if candidate is None or not _is_file(candidate):
        return None
    try:
        return candidate.read_bytes()
    except (OSError, ValueError):
        return None


def _human_size(size: Any) -> str:
    """Tamaño legible (``1.5 MB``); ``—`` si no se conoce."""
    try:
        value = float(size)
    except (TypeError, ValueError):
        return "—"
    if value < 0:
        return "—"
    for unit in ("B", "KB", "MB", "GB"):
        if value < 1024 or unit == "GB":
            return f"{value:.1f} {unit}" if unit != "B" else f"{int(value)} B"
        value /= 1024.0
    return f"{value:.1f} GB"


def _mime(path: Path) -> str:
    return _MIMES.get(path.suffix.lower(), "application/octet-stream")


def _fmt_created(value: Any) -> str:
    """Fecha ISO a ``YYYY-MM-DD HH:MM``; tolerante con texto libre."""
    text = str(value or "").strip()
    if not text:
        return "—"
    try:
        moment = datetime.fromisoformat(text.replace("Z", "+00:00"))
    except ValueError:
        return text[:16]
    return moment.strftime("%Y-%m-%d %H:%M")


def _fmt_elapsed(value: Any) -> str:
    """Duración en segundos a un texto corto (``—`` si no aplica)."""
    try:
        seconds = float(value or 0.0)
    except (TypeError, ValueError):
        seconds = 0.0
    if seconds <= 0:
        return "—"
    if seconds < 60:
        return f"{seconds:.1f} s"
    return f"{seconds / 60.0:.1f} min"


def _kind_label(kind: Any) -> str:
    text = str(kind or "").strip()
    return tr(KIND_LABELS.get(text, text or "Sin tipo"))


def _profile_label(profile: Any) -> str:
    text = str(profile or "").strip()
    if not text:
        return tr("Sin perfil")
    return tr(PROFILE_LABELS.get(text, text))


def _status_bits(status: Any) -> tuple[str, str]:
    """``(icono, etiqueta)`` de un estado de corrida."""
    raw = str(status or "").strip().lower()
    icon = STATUS_ICONS.get(raw, "•")
    label = tr(STATUS_LABELS.get(raw, raw or "Sin estado"))
    return icon, label


def _resolve_output(raw: Any, manifest_path: Path, out_root: Path) -> Path | None:
    """Resuelve una ruta de salida declarada en un manifiesto.

    Acepta rutas absolutas y relativas. Una ruta relativa se prueba, en orden,
    contra la carpeta del manifiesto (``<module>/<genoma>/``, donde los módulos
    suelen escribir) y contra ``out_root`` (convención ``<module>/<genoma>/``).
    Si no existe en ninguna, se devuelve la mejor candidata para poder mostrar
    su ruta: nunca se lanza por una ruta rara.
    """
    candidate = _as_path(raw)
    if candidate is None:
        return None
    if candidate.is_absolute():
        return candidate
    manifest_dir = manifest_path.parent
    attempts = (manifest_dir / candidate, out_root / candidate)
    for attempt in attempts:
        if _is_file(attempt):
            return attempt
    # Ninguna existe: si la ruta declarada tiene carpetas suele ser relativa a
    # ``out_root`` (convención ``<module>/<genoma>/archivo``); si es solo un
    # nombre, el módulo la escribió junto a su manifiesto.
    if len(candidate.parts) > 1:
        return attempts[1]
    return attempts[0]


def _manifest_string(data: Mapping[str, Any], *keys: str) -> str:
    """Primer valor no vacío de ``data`` para las claves dadas (como texto)."""
    for key in keys:
        value = data.get(key)
        if value is None:
            continue
        text = str(value).strip()
        if text:
            return text
    return ""


def _manifest_outputs(data: Mapping[str, Any], manifest_path: Path,
                      out_root: Path) -> dict[str, str]:
    """Salidas declaradas ``nombre -> ruta resuelta``; tolerante a basura."""
    declared = data.get("outputs")
    if not isinstance(declared, Mapping):
        return {}
    outputs: dict[str, str] = {}
    for name, raw in declared.items():
        resolved = _resolve_output(raw, manifest_path, out_root)
        if resolved is None:
            continue
        outputs[str(name)] = str(resolved)
    return outputs


# ---------------------------------------------------------------------------
# API de lectura
# ---------------------------------------------------------------------------
def module_outputs(out_root: Path | str) -> list[dict[str, Any]]:
    """Manifiestos de módulos bajo ``out_root`` con sus salidas.

    Recorre ``<out_root>/**/run_manifest.json`` con
    :func:`modules.store.find_manifests` y lee cada uno con
    :func:`modules.store.load_manifest`. Un manifiesto corrupto o que no es un
    objeto JSON se **ignora** (nunca lanza).

    Cada fila es un dict con:

    ``module``
        Id del módulo (del manifiesto; si falta, se deduce de la ruta).
    ``genome``
        Genoma del manifiesto (``""`` si no declara uno; se deduce de
        ``<out_root>/<module>/<genoma>/`` cuando la ruta lo permite).
    ``manifest_path``
        Ruta del ``run_manifest.json``.
    ``outputs``
        ``nombre -> ruta`` resuelta (relativa al manifiesto o a ``out_root``).
    ``n_outputs``
        Número de salidas **declaradas** en el manifiesto.
    ``n_existing``
        Cuántas de esas salidas existen en disco (las descargables).
    ``created``
        ``finished_at``/``started_at``/``created_at`` del manifiesto o ``""``.
    ``ok``
        ``False`` solo si el manifiesto declara explícitamente ``ok: false``.
    ``elapsed``
        Duración declarada en segundos (``0.0`` si falta).

    Orden: de la ejecución más reciente a la más antigua.
    """
    root = Path(out_root)
    if _store is None:  # pragma: no cover - entorno sin `modules/`
        return []
    try:
        manifests = _store.find_manifests(root)
    except Exception:  # noqa: BLE001 - lectura defensiva
        return []

    rows: list[dict[str, Any]] = []
    for manifest_path in manifests:
        try:
            data = _store.load_manifest(manifest_path)
        except Exception:  # noqa: BLE001 - nunca debe romper la página
            data = None
        if not isinstance(data, Mapping):
            continue
        manifest_path = Path(manifest_path)
        outputs = _manifest_outputs(data, manifest_path, root)

        module = _manifest_string(data, "module", "module_id")

        genome = _manifest_string(data, "genome")
        try:
            parts = manifest_path.relative_to(root).parts
        except (ValueError, OSError):
            parts = ()
        # Convención <out_root>/<module>/<genoma>/run_manifest.json.
        if len(parts) >= 3:
            if not module:
                module = parts[-3]
            if not genome:
                genome = parts[-2]
        if not module:
            module = manifest_path.parent.name

        created = _manifest_string(
            data, "finished_at", "started_at", "created_at", "created", "date")
        ok_raw = data.get("ok")
        ok = True if ok_raw is None else bool(ok_raw)
        elapsed = data.get("elapsed_s", data.get("elapsed", 0.0))
        try:
            elapsed_value = round(float(elapsed or 0.0), 3)
        except (TypeError, ValueError):
            elapsed_value = 0.0

        rows.append({
            "module": module,
            "genome": genome,
            "manifest_path": str(manifest_path),
            "outputs": outputs,
            "n_outputs": len(outputs),
            "n_existing": sum(1 for path in outputs.values()
                              if _is_file(_as_path(path))),
            "created": created,
            "ok": ok,
            "elapsed": elapsed_value,
        })

    rows.sort(key=lambda row: (row["created"], row["module"], row["genome"]),
              reverse=True)
    return rows


def run_outputs(out_root: Path | str) -> list[dict[str, Any]]:
    """Corridas guardadas en ``<out_root>/runs/<id>/`` con sus descargables.

    Usa :func:`webapp.runs.list_runs` (que ya ignora ``run.json`` corruptos).
    Cada fila es un dict con:

    ``id``, ``genome``, ``label``, ``created_at``, ``status``
        Metadatos de la corrida.
    ``kind``, ``profile``, ``elapsed``
        Tipo, perfil y duración (para la tabla de la subvista).
    ``report_path``
        Ruta del ``report.md`` **si existe**; ``""`` si la corrida no tiene
        informe (o la ruta declarada ya no está).
    ``run_path``
        Ruta del ``run.json`` de la corrida (``""`` si no se puede inferir).

    Orden: de la más reciente a la más antigua (el de ``list_runs``).
    """
    try:
        records = _runs.list_runs(out_root=out_root, limit=None)
    except Exception:  # noqa: BLE001 - lectura defensiva
        return []
    try:
        runs_dir = Path(_runs.runs_root(out_root))
    except Exception:  # noqa: BLE001 - sin out_root resoluble
        runs_dir = Path(out_root) / "runs"

    rows: list[dict[str, Any]] = []
    for record in records:
        if not isinstance(record, Mapping):
            continue
        run_id = str(record.get("id") or "").strip()
        run_path = runs_dir / run_id / _runs.RUN_FILE if run_id else None
        report_path = None
        declared = _as_path(record.get("report_path"))
        if _is_file(declared):
            report_path = declared
        elif run_id:
            fallback = runs_dir / run_id / _runs.REPORT_FILE
            if _is_file(fallback):
                report_path = fallback
        rows.append({
            "id": run_id,
            "genome": str(record.get("genome") or ""),
            "label": (str(record.get("label") or "").strip()
                      or str(record.get("genome") or "")),
            "created_at": str(record.get("created_at") or ""),
            "status": str(record.get("status") or ""),
            "kind": str(record.get("kind") or ""),
            "profile": str(record.get("profile") or ""),
            "elapsed": record.get("elapsed") or 0.0,
            "report_path": str(report_path) if report_path is not None else "",
            "run_path": str(run_path) if run_path is not None else "",
        })
    return rows


def download_summary(out_root: Path | str) -> dict[str, Any]:
    """Resumen numérico de lo descargable bajo ``out_root``.

    Devuelve un dict con:

    ``n_runs``
        Corridas guardadas (``run.json`` válidos).
    ``n_manifests``
        Manifiestos de módulo válidos.
    ``n_outputs``
        Salidas **declaradas** en esos manifiestos.
    ``n_files``
        De ellas, cuántas existen en disco (descargables ahora mismo).
    ``module_bytes``
        Bytes de las salidas de módulo existentes.
    ``runs_bytes``
        Bytes de los ``run.json`` y los ``report.md`` existentes.
    ``total_bytes``
        ``module_bytes + runs_bytes`` (todo lo que ofrece esta página aparte
        del catálogo del proyecto).
    ``total_human``
        El mismo total en texto legible.

    Nunca lanza: un archivo que desaparece o no se puede leer se ignora.
    """
    modules = module_outputs(out_root)
    runs = run_outputs(out_root)

    module_bytes = 0
    n_files = 0
    for row in modules:
        for path in row["outputs"].values():
            size = _file_size(path)
            if size is None:
                continue
            module_bytes += size
            n_files += 1
    runs_bytes = 0
    for row in runs:
        for key in ("run_path", "report_path"):
            size = _file_size(row.get(key))
            if size is not None:
                runs_bytes += size
    total = module_bytes + runs_bytes
    return {
        "n_runs": len(runs),
        "n_manifests": len(modules),
        "n_outputs": sum(int(row["n_outputs"]) for row in modules),
        "n_files": n_files,
        "module_bytes": module_bytes,
        "runs_bytes": runs_bytes,
        "total_bytes": total,
        "total_human": _human_size(total),
    }


# ---------------------------------------------------------------------------
# Subvista «Resultados del proyecto»
# ---------------------------------------------------------------------------
def _render_project(project_root: Path | str | None) -> None:
    """Delega en ``downloads_ui`` (no duplica catálogo ni ZIP)."""
    root = Path(project_root) if project_root else PROJECT_ROOT
    try:
        ui = _downloads_ui()
        ui.render(root)
    except Exception as exc:  # noqa: BLE001 - la página no debe caerse
        _streamlit().error(
            tr("No se pudo mostrar el catálogo de resultados del proyecto.") +
            f" ({type(exc).__name__}: {exc})")


# ---------------------------------------------------------------------------
# Subvista «Mis análisis (corridas)»
# ---------------------------------------------------------------------------
def _render_runs_table(st, rows: list[Mapping[str, Any]]) -> None:
    """Tabla de corridas con fecha, genoma, tipo, perfil, estado y descargas."""
    headers = (
        "Fecha", "Genoma", "Tipo", "Perfil", "Estado", "Duración",
        "run.json", "Informe",
    )
    widths = [2.0, 2.0, 1.2, 1.2, 1.6, 1.1, 0.9, 0.9]
    header_cols = st.columns(widths, gap="small")
    for column, text in zip(header_cols, headers):
        with column:
            st.caption(tr(text))
    for row in rows:
        run_id = str(row.get("id") or "")
        icon, status_label = _status_bits(row.get("status"))
        columns = st.columns(widths, gap="small")
        with columns[0]:
            st.caption(_fmt_created(row.get("created_at")))
        with columns[1]:
            st.caption(str(row.get("genome") or "—"))
        with columns[2]:
            st.caption(_kind_label(row.get("kind")))
        with columns[3]:
            st.caption(_profile_label(row.get("profile")))
        with columns[4]:
            st.caption(f"{icon} {status_label}")
        with columns[5]:
            st.caption(_fmt_elapsed(row.get("elapsed")))
        with columns[6]:
            payload = _read_bytes(row.get("run_path"))
            if payload is None:
                st.caption(tr("No encontrado"))
            else:
                st.download_button(
                    tr("⬇️ run.json"), payload,
                    file_name=f"{run_id or 'run'}.json",
                    mime="application/json",
                    key=f"dl-run-json-{run_id or 'run'}",
                    help=tr("Descargar run.json"),
                    width="stretch",
                )
        with columns[7]:
            report = _read_bytes(row.get("report_path"))
            if report is None:
                st.caption("—")
            else:
                st.download_button(
                    tr("⬇️ informe"), report,
                    file_name=f"{run_id or 'run'}_informe.md",
                    mime="text/markdown",
                    key=f"dl-run-report-{run_id or 'run'}",
                    help=tr("Descargar informe (Markdown)"),
                    width="stretch",
                )


def _render_runs(st, out_root: Path | str, navigate: NavCall | None) -> None:
    """Corridas guardadas: tabla con botones de descarga o estado vacío."""
    rows = run_outputs(out_root)
    if not rows:
        st.info(tr("Todavía no hay análisis guardados. Anota un FASTA y su "
                   "corrida aparecerá aquí con sus descargables."))
        if callable(navigate):
            if st.button("🚀 " + tr("Analizar un FASTA"), type="primary",
                         key="dl-empty-annotate"):
                navigate("annotate")
        else:
            st.caption(tr("Analiza un FASTA desde la página Anotar."))
        return

    _render_runs_table(st, rows)
    if len(rows) > MAX_RUNS:
        st.caption(tr("Mostrando las corridas más recientes.") +
                   f" {MAX_RUNS}/{len(rows)}")


# ---------------------------------------------------------------------------
# Subvista «Salidas de módulos»
# ---------------------------------------------------------------------------
def _render_modules_table(st, rows: list[Mapping[str, Any]]) -> None:
    """Tabla module / genoma / nº de salidas / estado / fecha."""
    import pandas as pd

    table = []
    for row in rows:
        table.append({
            tr("Módulo"): row["module"],
            tr("Genoma"): row.get("genome") or "—",
            tr("Salidas"): int(row.get("n_outputs") or 0),
            tr("Existentes"): int(row.get("n_existing") or 0),
            tr("Estado"): ("✅ " + tr("Completado") if row.get("ok")
                          else "❌ " + tr("Con error")),
            tr("Fecha"): _fmt_created(row.get("created")),
        })
    st.dataframe(pd.DataFrame(table), hide_index=True, width="stretch")


def _render_manifest(st, row: Mapping[str, Any], index: int) -> None:
    """Expander de un manifiesto con un botón por salida existente."""
    module = str(row.get("module") or "?")
    genome = str(row.get("genome") or "—")
    with st.expander(f"📦 {module} · {genome}"):
        st.caption(tr("Manifiesto:") + f" `{row.get('manifest_path', '')}`")
        if row.get("created"):
            st.caption(tr("Fecha:") + f" {_fmt_created(row.get('created'))} · "
                       + tr("Duración:") +
                       f" {_fmt_elapsed(row.get('elapsed'))} · "
                       + tr("Estado:") + " " +
                       ("✅ " + tr("Completado") if row.get("ok")
                        else "❌ " + tr("Con error")))
        outputs = row.get("outputs") or {}
        if not outputs:
            st.caption(tr("Este manifiesto no declara salidas."))
        else:
            st.caption(tr("Salidas") + " · " + tr("límite de descarga:") +
                       f" {_human_size(MAX_DOWNLOAD_BYTES)}")
        for name, raw_path in outputs.items():
            path = _as_path(raw_path)
            size = _file_size(path)
            name_text = str(name)
            if path is None or size is None:
                st.caption(f"• **{name_text}** — " +
                           tr("No encontrado:") + f" `{raw_path}`")
                continue
            if size > MAX_DOWNLOAD_BYTES:
                st.caption(f"• **{name_text}** — `{path}` · "
                           f"{_human_size(size)} — " +
                           tr("Demasiado grande para descargar desde la app; "
                              "usa la ruta del archivo."))
                continue
            payload = _read_bytes(path)
            if payload is None:
                st.caption(f"• **{name_text}** — " + tr("No se pudo leer:") +
                           f" `{path}`")
                continue
            st.download_button(
                "⬇️ " + name_text, payload, file_name=path.name,
                mime=_mime(path), key=f"dl-mod-{index}-{name_text}",
                help=str(path), width="stretch",
            )
        manifest_payload = _read_bytes(row.get("manifest_path"))
        if manifest_payload is not None:
            st.download_button(
                "⬇️ run_manifest.json", manifest_payload,
                file_name="run_manifest.json", mime="application/json",
                key=f"dl-manifest-{index}",
                help=str(row.get("manifest_path")), width="stretch",
            )


def _render_modules(st, out_root: Path | str) -> None:
    """Manifiestos de módulos con sus salidas o estado vacío."""
    rows = module_outputs(out_root)
    if not rows:
        st.info(tr("Todavía no hay salidas de módulos en este equipo."))
        st.caption(tr("Ejecuta un módulo en Avanzado → Módulos; cada ejecución "
                      "deja un run_manifest.json con sus salidas."))
        return

    _render_modules_table(st, rows)
    st.caption(tr("Cada ejecución deja un manifiesto con sus salidas; ábrelo "
                  "para descargar los archivos uno a uno."))
    for index, row in enumerate(rows[:MAX_MANIFESTS]):
        _render_manifest(st, row, index)
    if len(rows) > MAX_MANIFESTS:
        st.caption(tr("Mostrando los manifiestos más recientes.") +
                   f" {MAX_MANIFESTS}/{len(rows)}")


# ---------------------------------------------------------------------------
# Página
# ---------------------------------------------------------------------------
def normalize_subview(value: Any) -> str:
    """Clave de subvista válida; alias conocidos o ``proyecto`` por defecto."""
    text = str(value or "").strip().lower()
    return SUBVIEW_ALIASES.get(text, DEFAULT_SUBVIEW)


def _render_radio(st, subview: str | None) -> str:
    """Radio de subvistas; ``subview`` explícito manda y se recuerda."""
    keys = [key for key, _ in SUBVIEWS]
    labels = dict(SUBVIEWS)
    if subview:
        current = normalize_subview(subview)
        st.session_state[SESSION_KEY] = current
    else:
        current = normalize_subview(st.session_state.get(SESSION_KEY))
    chosen = st.radio(
        tr("Ver"), keys, index=keys.index(current),
        format_func=lambda key: tr(labels.get(key, key)),
        horizontal=True, key="dl_subview_radio",
        label_visibility="collapsed",
    )
    chosen = normalize_subview(chosen)
    st.session_state[SESSION_KEY] = chosen
    return chosen


def _render_summary(st, summary: Mapping[str, Any]) -> None:
    """Métricas de cabecera: corridas, manifiestos, salidas y peso total."""
    columns = st.columns(4)
    columns[0].metric(tr("Corridas"), int(summary.get("n_runs") or 0))
    columns[1].metric(tr("Manifiestos"), int(summary.get("n_manifests") or 0))
    columns[2].metric(tr("Salidas"), int(summary.get("n_outputs") or 0))
    columns[3].metric(tr("Tamaño total"), str(summary.get("total_human") or "—"))


def render(out_root: Path | str, project_root: Path | str | None = None, *,
           subview: str | None = None,
           navigate: NavCall | None = None) -> None:
    """Dibuja la página «Descargas» y delega en la subvista activa.

    ``out_root`` es la raíz de salidas (corridas y manifiestos) y
    ``project_root`` la raíz del checkout con ``data/``, ``reports/`` y el ZIP
    del proyecto. ``navigate`` es opcional.
    """
    st = _streamlit()
    st.subheader("📥 " + tr("Descargas"))
    st.caption(tr(
        "Todo lo que puedes reutilizar en un solo lugar: resultados del "
        "proyecto, tus corridas guardadas y las salidas de los módulos. "
        "No se recalcula nada; se descarga lo que ya está en disco."))

    chosen = _render_radio(st, subview)
    summary = download_summary(out_root)
    _render_summary(st, summary)
    st.divider()

    if chosen == "mis_analisis":
        _render_runs(st, out_root, navigate)
    elif chosen == "modulos":
        _render_modules(st, out_root)
    else:
        _render_project(project_root)

    st.divider()
    st.caption(tr(
        "Los resultados del proyecto también están en el ZIP de la subvista "
        "«Resultados del proyecto», junto con la citación y las licencias."))
    if callable(navigate):
        if st.button("🗂️ " + tr("Abrir Mis análisis"), key="dl-open-runs"):
            navigate("runs")
    else:
        st.caption(tr("Abre «Mis análisis» desde el menú Resultados."))


__all__ = [
    "DEFAULT_SUBVIEW", "KIND_LABELS", "MAX_DOWNLOAD_BYTES", "MAX_MANIFESTS",
    "MAX_RUNS", "PROFILE_LABELS", "PROJECT_ROOT", "SESSION_KEY", "STATUS_ICONS",
    "STATUS_LABELS", "SUBVIEWS", "SUBVIEW_ALIASES", "download_summary",
    "module_outputs", "normalize_subview", "render", "run_outputs",
]
