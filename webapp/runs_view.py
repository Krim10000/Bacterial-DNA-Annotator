"""Página «Mis análisis»: historial persistente de corridas.

Presenta ``<out_root>/runs/`` (ver :mod:`webapp.runs`) como tarjetas: fecha,
genoma, tipo, perfil, estado con icono y duración. Cada tarjeta permite
reabrir el resultado, descargar el informe Markdown y el ``run.json``, o
eliminar la corrida con confirmación explícita.

No ejecuta ciencia ni recalcula nada: solo lee el registro en disco. Si no hay
corridas, muestra un estado vacío con el botón para ir a Anotar.

Contrato de integración::

    render(out_root, *, navigate=None, open_run=None)

- ``navigate(page_key)``: cambia de página (p. ej. ``"annotate"`` o
  ``"resumen"``). Puede ser ``None``: la vista sigue funcionando.
- ``open_run(run)``: abre el resultado de una corrida. Si no se pasa, se
  reabre el contexto con :func:`webapp.context.set_context` y se navega a
  ``resumen``.
"""
from __future__ import annotations

import json
from datetime import datetime
from pathlib import Path
from typing import Any, Callable, Mapping

import streamlit as st

try:  # paquete (webapp.runs_view)
    from . import context, runs
    from .i18n import tr
except ImportError:  # ejecución con webapp/ en sys.path (app.py)
    import context  # type: ignore
    import runs  # type: ignore
    from i18n import tr  # type: ignore

#: Máximo de tarjetas que se dibujan; el registro completo queda en disco.
MAX_CARDS = 50

#: Icono por estado de corrida.
STATUS_ICONS = {
    "done": "✅", "ok": "✅", "error": "❌", "failed": "❌",
    "partial": "⚠️", "degraded": "⚠️", "running": "⏳", "pending": "⏳",
}

#: Etiqueta legible por estado (texto en español: clave de traducción).
STATUS_LABELS = {
    "done": "Completada", "ok": "Completada", "error": "Con error",
    "failed": "Con error", "partial": "Parcial", "degraded": "Parcial",
    "running": "En curso", "pending": "Pendiente",
}

#: Etiqueta legible por tipo de corrida (texto en español: clave de tr()).
KIND_LABELS = {
    "anotacion": "Anotación", "modulo": "Módulo",
    "cadena": "Cadena de módulos",
}

#: Etiqueta por perfil (respaldo si ``persona`` no está disponible).
PROFILE_LABELS = {
    "investigacion": "Investigación", "estudiante": "Estudiante",
}

NavCall = Callable[[str], None]
OpenCall = Callable[[Mapping[str, Any]], None]


# ---------------------------------------------------------------------------
# Formato y etiquetas
# ---------------------------------------------------------------------------
def _run_id(run: Mapping[str, Any]) -> str:
    return str(run.get("id") or "").strip()


def _status(run: Mapping[str, Any]) -> str:
    return str(run.get("status") or "").strip().lower()


def _kind_label(kind: str) -> str:
    return tr(KIND_LABELS.get(str(kind or ""), str(kind or "")))


def _profile_label(profile: str) -> str:
    text = str(profile or "").strip()
    if not text:
        return tr("Sin perfil")
    try:
        from . import persona  # type: ignore
    except ImportError:
        try:
            import persona  # type: ignore
        except ImportError:
            persona = None  # type: ignore
    label = PROFILE_LABELS.get(text, text)
    if persona is not None:
        short = getattr(persona, "SHORT_LABELS", {}) or {}
        label = short.get(text, label)
    return tr(label)


def _status_icon(run: Mapping[str, Any]) -> str:
    return STATUS_ICONS.get(_status(run), "•")


def _status_label(run: Mapping[str, Any]) -> str:
    raw = _status(run)
    return tr(STATUS_LABELS.get(raw, raw or "Sin estado"))


def _fmt_created(created_at: Any) -> str:
    text = str(created_at or "").strip()
    if not text:
        return "—"
    try:
        moment = datetime.fromisoformat(text.replace("Z", "+00:00"))
    except ValueError:
        return text[:16]
    return moment.strftime("%Y-%m-%d %H:%M") + " UTC"


def _fmt_elapsed(elapsed: Any) -> str:
    try:
        seconds = float(elapsed or 0.0)
    except (TypeError, ValueError):
        seconds = 0.0
    if seconds <= 0:
        return "—"
    if seconds < 60:
        return f"{seconds:.1f} s"
    return f"{seconds / 60.0:.1f} min"


# ---------------------------------------------------------------------------
# Acciones
# ---------------------------------------------------------------------------
def _reopen(run: Mapping[str, Any], *, navigate: NavCall | None,
            open_run: OpenCall | None) -> None:
    """Reabre una corrida: por callback o reconstruyendo el contexto."""
    if callable(open_run):
        try:
            open_run(dict(run))
        except Exception as exc:  # noqa: BLE001 - la UI no debe caerse
            st.error(tr("No se pudo reabrir la corrida.") +
                     f" ({type(exc).__name__}: {exc})")
        return
    genome = str(run.get("genome") or "").strip()
    if not genome:
        st.warning(tr("Esta corrida no tiene un genoma asociado."))
        return
    try:
        context.set_context(
            genome,
            origin=str(run.get("source") or runs.SOURCE_UPLOAD),
            data_root=str(run.get("data_root") or "") or None,
            run_id=_run_id(run),
            label=str(run.get("label") or ""),
        )
    except Exception as exc:  # noqa: BLE001 - la UI no debe caerse
        st.error(tr("No se pudo abrir el contexto de la corrida.") +
                 f" ({type(exc).__name__}: {exc})")
        return
    if callable(navigate):
        navigate("resumen")
    else:
        st.success(tr("Contexto reabierto:") + f" {genome}")


def _show_downloads(run: Mapping[str, Any]) -> None:
    """Botones de descarga del informe y del ``run.json``."""
    run_id = _run_id(run) or "run"
    report_path = str(run.get("report_path") or "")
    if report_path:
        path = Path(report_path)
        try:
            report = path.read_text(encoding="utf-8") if path.is_file() else ""
        except OSError:
            report = ""
        if report:
            st.download_button(
                tr("⬇️ Informe (Markdown)"), report,
                file_name=f"{run_id}_informe.md", mime="text/markdown",
                key=f"runs-report-{run_id}", width="stretch",
            )
    raw = json.dumps(dict(run), ensure_ascii=False, indent=2)
    st.download_button(
        tr("⬇️ run.json"), raw, file_name=f"{run_id}.json",
        mime="application/json", key=f"runs-json-{run_id}", width="stretch",
    )


def _show_delete(run: Mapping[str, Any], *, out_root: Any) -> None:
    """Elimina la corrida sólo tras confirmar con una casilla."""
    run_id = _run_id(run)
    confirm = st.checkbox(
        tr("Confirmar eliminación"), key=f"runs-del-confirm-{run_id}",
        help=tr("Borra la carpeta de la corrida y su informe de este equipo."),
    )
    if st.button(tr("🗑️ Eliminar corrida"), key=f"runs-del-{run_id}",
                 disabled=not confirm, width="stretch"):
        if runs.delete_run(run_id, out_root=out_root):
            st.success(tr("Corrida eliminada."))
            st.rerun()
        else:
            st.error(tr("No se pudo eliminar la corrida."))


def _run_card(run: Mapping[str, Any], *, out_root: Any,
              navigate: NavCall | None, open_run: OpenCall | None) -> None:
    """Tarjeta de una corrida con información y acciones."""
    run_id = _run_id(run)
    genome = str(run.get("genome") or "") or "—"
    label = str(run.get("label") or "").strip() or genome
    with st.container(border=True):
        info, actions = st.columns([3, 2], gap="medium")
        with info:
            st.markdown(f"**{label}**")
            st.caption(f"{_fmt_created(run.get('created_at'))} · `{genome}`")
            st.caption(
                f"{_kind_label(str(run.get('kind') or ''))} · "
                f"{_profile_label(str(run.get('profile') or ''))} · "
                f"{_fmt_elapsed(run.get('elapsed'))}")
            st.markdown(f"{_status_icon(run)} {_status_label(run)}")
        with actions:
            if st.button(tr("Reabrir"), key=f"runs-open-{run_id}",
                         type="primary", width="stretch"):
                _reopen(run, navigate=navigate, open_run=open_run)
                st.rerun()
            _show_downloads(run)
            _show_delete(run, out_root=out_root)


# ---------------------------------------------------------------------------
# Contadores y filtro
# ---------------------------------------------------------------------------
def _show_metrics(all_runs: list[Mapping[str, Any]]) -> None:
    done = sum(1 for run in all_runs if _status(run) in {"done", "ok"})
    failed = sum(1 for run in all_runs
                 if _status(run) in {"error", "failed"})
    with_report = sum(1 for run in all_runs if run.get("report_path"))
    columns = st.columns(4)
    columns[0].metric(tr("Corridas"), len(all_runs))
    columns[1].metric(tr("Completadas"), done)
    columns[2].metric(tr("Con error"), failed)
    columns[3].metric(tr("Con informe"), with_report)


def _kind_filter(all_runs: list[Mapping[str, Any]]) -> str:
    """Selector de tipo de corrida; devuelve ``""`` para «Todas»."""
    kinds = sorted({str(run.get("kind") or "").strip()
                    for run in all_runs if run.get("kind")})
    options = ["", *kinds]
    return st.selectbox(
        tr("Tipo de corrida"), options,
        format_func=lambda kind: tr("Todas") if not kind else _kind_label(kind),
        key="runs_kind_filter",
    )


def _empty_state(navigate: NavCall | None) -> None:
    st.info(tr("Todavía no hay análisis guardados. Anota un FASTA y su "
               "corrida aparecerá aquí."))
    if callable(navigate):
        if st.button(tr("🧬 Analizar un FASTA"), type="primary",
                     key="runs-empty-annotate"):
            navigate("annotate")
    else:
        st.caption(tr("Anotación no disponible desde esta página."))


# ---------------------------------------------------------------------------
# Página
# ---------------------------------------------------------------------------
def render(out_root: Path | str | None = None, *,
           navigate: NavCall | None = None,
           open_run: OpenCall | None = None) -> None:
    """Dibuja «Mis análisis» a partir de ``<out_root>/runs/``."""
    st.subheader(tr("🗂️ Mis análisis"))
    st.caption(tr("Corridas guardadas en este equipo. Reabre un resultado, "
                  "descarga su informe o elimínalo; no se recalcula nada."))
    all_runs = runs.list_runs(out_root=out_root, limit=None)
    _show_metrics(all_runs)
    if not all_runs:
        st.divider()
        _empty_state(navigate)
        return

    selected_kind = _kind_filter(all_runs)
    visible = [run for run in all_runs
               if not selected_kind or str(run.get("kind") or "") == selected_kind]
    st.divider()
    if not visible:
        st.info(tr("No hay corridas de este tipo."))
        return

    for run in visible[:MAX_CARDS]:
        _run_card(run, out_root=out_root, navigate=navigate, open_run=open_run)
    if len(visible) > MAX_CARDS:
        st.caption(
            tr("Mostrando las corridas más recientes.") +
            f" {MAX_CARDS}/{len(visible)}")


__all__ = ["KIND_LABELS", "MAX_CARDS", "PROFILE_LABELS", "STATUS_ICONS",
           "STATUS_LABELS", "render"]
