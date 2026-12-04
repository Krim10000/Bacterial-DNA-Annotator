"""Página de una sola acción: autopoiesis + cierre metabólico automático.

El usuario no elige módulos ni etapas: pulsa un botón. La vista llama al
orquestador ``autopoiesis_closure_workflow``, muestra el progreso y deja un
informe descargable. Los detalles técnicos (máximo de pliegues, rondas,
recalcular auditorías) viven en opciones avanzadas.
"""
from __future__ import annotations

import re
from pathlib import Path
from typing import Any

import streamlit as st

from modules import get
from modules.base import RunContext

try:
    from .i18n import tr
except ImportError:  # ejecución con webapp/ en sys.path (app.py)
    from i18n import tr  # type: ignore

TITLE = "🦠 Autopoiesis y cierre metabólico"
INTRO = (
    "Ejecuta en un solo paso la auditoría de autopoiesis, la clasificación de "
    "vacíos metabólicos y, si ESMFold local está instalado, el plegado de "
    "proteínas candidatas. Al final deja un informe con prioridades. "
    "**No declara rutas cerradas experimentalmente.**"
)
RUN_LABEL = "🦠 Analizar autopoiesis y cerrar brechas"
RESULT_KEY = "autopoiesis_closure_last"
MODULE_ID = "autopoiesis_closure_workflow"

#: Pasos visibles del flujo (el orquestador los marca en sus logs como [n/4]).
STEP_LABELS = (
    "Red metabólica",
    "Auditoría metabólica",
    "Autopoiesis",
    "Ciclo de cierre",
)
_STEP_RE = re.compile(r"\[(\d+)/4\]")
_STAGE2_RE = re.compile(r"etapa 2|pliegue \d+/\d+", re.IGNORECASE)


def _step_from_log(message: str, current: int) -> int:
    """Actualiza el paso actual a partir de un log estructurado."""
    match = _STEP_RE.search(str(message or ""))
    if not match:
        return current
    try:
        value = int(match.group(1))
    except ValueError:
        return current
    return max(current, min(4, value))


def _steps_markdown(current: int, labels: tuple[str, ...] = STEP_LABELS) -> str:
    """Checklist de pasos: hechos, actual y pendientes."""
    lines = ["**Progreso del flujo:**"]
    for number, label in enumerate(labels, start=1):
        if number < current:
            icon = "✅"
        elif number == current:
            icon = "🔄"
        else:
            icon = "⬜"
        suffix = " **(en curso)**" if number == current else ""
        lines.append(f"{icon} {number}. {label}{suffix}")
    return "\n\n".join(lines)


def _module():
    return get(MODULE_ID)


def _status_line(module, data_root: Path) -> str:
    try:
        status = module.status(Path(data_root))
        if status.available:
            return "✅ " + tr("Listo para ejecutar")
        return "⚠️ " + "; ".join(status.reasons)
    except Exception:  # noqa: BLE001 - la vista nunca debe romperse
        return "⚠️ " + tr("No se pudo comprobar el estado del flujo.")


def _render_result(result: Any) -> None:
    if not getattr(result, "ok", False):
        st.error(result.error or tr("El flujo falló sin detalle."))
        for warning in getattr(result, "warnings", []) or []:
            st.warning(warning)
        return
    st.success(tr("Flujo completado en {s} s.").format(s=result.elapsed))
    metrics = getattr(result, "metrics", {}) or {}
    cols = st.columns(4)
    cols[0].metric(tr("Pasos de red"), metrics.get("n_steps", "—"))
    cols[1].metric(tr("Vacíos de proteína"),
                   metrics.get("n_protein_gaps", "—"))
    cols[2].metric(tr("Candidatas"), metrics.get("n_candidates", "—"))
    cols[3].metric(tr("Pliegues"), metrics.get("n_folded", "—"))
    if result.warnings:
        with st.expander("⚠️ " + tr("Avisos del flujo"), expanded=False):
            for warning in result.warnings:
                st.warning(warning)
    report = (result.outputs or {}).get("report")
    if report and Path(report).is_file():
        text = Path(report).read_text(encoding="utf-8", errors="replace")
        with st.expander("📄 " + tr("Informe completo"), expanded=True):
            st.markdown(text)
        st.download_button(
            "⬇️ " + tr("Descargar informe"), text,
            file_name=Path(report).name, mime="text/markdown",
            key="autopoiesis_closure_download_report")
    recommendations = (result.outputs or {}).get("recommendations")
    if recommendations and Path(recommendations).is_file():
        st.download_button(
            "⬇️ " + tr("Descargar prioridades (TSV)"),
            Path(recommendations).read_bytes(),
            file_name=Path(recommendations).name, mime="text/tab-separated-values",
            key="autopoiesis_closure_download_recommendations")
    st.caption(
        tr("Los pasos de medio/transporte no son enzimas ausentes. Una "
           "candidata es una prioridad de validación, no una función."))


def render(data_root: Path, out_root: Path, genome: str | None = None,
           navigate: Any = None) -> None:
    st.subheader(TITLE)
    st.caption(tr(INTRO))
    module = _module()
    if module is None:
        st.error(tr("El módulo de flujo automático no está disponible."))
        return
    if not genome:
        st.warning(tr("Abre un genoma en «Mi genoma» antes de ejecutar."))
        return
    st.markdown(f"**{tr('Genoma activo')}:** `{genome}`")
    st.caption(_status_line(module, data_root))
    try:
        _status = module.status(Path(data_root))
        _fold_ok = (_status.detail or {}).get("fold_available")
        if _fold_ok is True:
            st.caption("🟢 " + tr("ESMFold local disponible"))
        elif _fold_ok is False:
            st.warning("⚠️ " + tr("ESMFold local no disponible: {r}").format(
                r=(_status.detail or {}).get("fold", "")))
    except Exception:  # noqa: BLE001 - no romper la página por el estado
        pass
    defaults = module.defaults()
    with st.expander("⚙️ " + tr("Opciones avanzadas"), expanded=False):
        c1, c2 = st.columns(2)
        auto_audit = c1.checkbox(
            tr("Ejecutar auditorías automáticamente"), value=defaults["auto_audit"],
            key="auto_closure_auto_audit")
        auto_fold = c1.checkbox(
            tr("Plegar candidatas si ESMFold está disponible"),
            value=defaults["auto_fold"], key="auto_closure_auto_fold")
        max_folds = c2.number_input(
            tr("Máximo de pliegues"), min_value=0, max_value=500,
            value=int(defaults["max_folds"]), step=1,
            key="auto_closure_max_folds")
        fold_rounds = c2.number_input(
            tr("Rondas de plegado"), min_value=0, max_value=5,
            value=int(defaults["fold_rounds"]), step=1,
            key="auto_closure_fold_rounds")
        max_minutes = c2.number_input(
            tr("Presupuesto orientativo (min)"), min_value=0, max_value=1440,
            value=int(defaults["max_minutes"]), step=5,
            key="auto_closure_max_minutes")
        force_audits = c1.checkbox(
            tr("Recalcular auditorías aunque existan"),
            value=bool(defaults["force_audits"]),
            key="auto_closure_force_audits")
    if st.button(tr(RUN_LABEL), type="primary",
                 key="autopoiesis_closure_run", width="stretch"):
        config = {
            "auto_audit": bool(auto_audit),
            "auto_fold": bool(auto_fold),
            "max_minutes": int(max_minutes),
            "max_folds": int(max_folds),
            "fold_rounds": int(fold_rounds),
            "include_environment": True,
            "force_audits": bool(force_audits),
            "resume": True,
        }
        logs: list[str] = []
        current_step = 0
        progress = st.status(tr("Ejecutando el flujo automático…"),
                             expanded=True)
        with progress:
            step_box = st.empty()
            step_box.markdown(_steps_markdown(0))
            bar = st.progress(0.0, text=tr("Preparando el flujo…"))

        def on_log(message: str) -> None:
            nonlocal current_step
            text = str(message)
            logs.append(text)
            step = _step_from_log(text, current_step)
            if step != current_step:
                current_step = step
                label = STEP_LABELS[step - 1]
                bar.progress(step / 4.0,
                             text=f"{tr('Paso')} {step}/4: {tr(label)}")
            step_box.markdown(_steps_markdown(current_step))
            progress.write(text)

        try:
            result = module.run(
                RunContext(data_root, out_root, module.config(config),
                           log=on_log), genome)
            st.session_state[RESULT_KEY] = result
        except Exception as exc:  # noqa: BLE001 - la GUI no debe caerse
            bar.progress(1.0, text=tr("El flujo falló"))
            progress.update(label=tr("El flujo falló"), state="error")
            st.error(f"{type(exc).__name__}: {exc}")
            return
        if result.ok:
            bar.progress(1.0, text=tr("Flujo completado"))
            step_box.markdown(_steps_markdown(5))
            progress.update(label=tr("Flujo terminado"), state="complete")
        else:
            progress.update(label=tr("Flujo con errores"), state="error")
        if logs:
            with st.expander(tr("Registro de la ejecución"), expanded=False):
                st.code("\n".join(logs[-120:]), language="text")
        _render_result(result)
        return
    last = st.session_state.get(RESULT_KEY)
    if last is not None:
        st.divider()
        st.caption(tr("Último resultado de esta sesión:"))
        _render_result(last)
