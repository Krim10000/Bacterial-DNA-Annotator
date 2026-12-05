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

#: Pasos visibles del flujo (el orquestador los marca en sus logs como [n/5]).
STEP_LABELS = (
    "Red metabólica",
    "Auditoría metabólica",
    "Autopoiesis",
    "Ciclo de cierre",
    "Ciclos regulatorios",
)
_STEP_RE = re.compile(r"\[(\d+)/5\]")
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
    return max(current, min(5, value))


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


def _read_tsv_rows(path: Path | str | None) -> list[dict[str, str]]:
    if not path:
        return []
    source = Path(path)
    if not source.is_file():
        return []
    try:
        with source.open(encoding="utf-8", errors="replace", newline="") as fh:
            return [{str(k or ""): str(v or "") for k, v in row.items()}
                    for row in __import__("csv").DictReader(fh, delimiter="\t")]
    except Exception:  # noqa: BLE001 - la vista nunca debe romperse
        return []


def _cycle_table(rows: list[dict[str, str]]) -> list[dict[str, str]]:
    columns = ("cycle_type", "tf", "operon", "enzyme", "metabolite",
               "n_edges", "status", "claim_level")
    return [{column: row.get(column, "") for column in columns}
            for row in rows[:20]]


def _cycles_signature(rows: list[dict[str, str]]) -> str:
    return "|".join(sorted(row.get("cycle_id", "") for row in rows))


def _show_cycles_dialog(rows: list[dict[str, str]], source: Path,
                        has_baseline: bool = True) -> None:
    """Ventana emergente con los ciclos nuevos; no bloquea el informe."""
    @st.dialog("🔄 Nuevos ciclos regulatorios / hipótesis")
    def _dialog() -> None:
        st.caption(
            tr("Ciclos topológicos nuevos respecto a la corrida anterior."
               if has_baseline else
               "Ciclos topológicos detectados (no había corrida anterior).")
            + " " + tr("Un ciclo no es un lazo demostrado y no incorpora "
                       "candidatas plegadas como aristas."))
        st.dataframe(_cycle_table(rows), hide_index=True, width="stretch")
        if rows:
            st.download_button(
                "⬇️ " + tr("Descargar ciclos nuevos"),
                source.read_bytes(), file_name=source.name,
                mime="text/tab-separated-values",
                key="cycles_dialog_download")
        st.warning(tr("Revisar con evidencia; no es una validación funcional."))

    _dialog()


def _render_cycles(result: Any) -> None:
    """Panel persistente + ventana emergente de ciclos nuevos."""
    outputs = getattr(result, "outputs", {}) or {}
    path_value = outputs.get("new_regulatory_cycles")
    metrics = getattr(result, "metrics", {}) or {}
    n_new = int(metrics.get("n_new_cycles", 0) or 0)
    n_changed = int(metrics.get("n_changed_cycles", 0) or 0)
    n_cycles = int(metrics.get("n_cycles", 0) or 0)
    has_baseline = bool(metrics.get("cycles_baseline_available", True))
    if not path_value and not n_cycles:
        return
    source = Path(path_value) if path_value else Path("")
    rows = _read_tsv_rows(source)
    st.markdown("### 🔄 Ciclos regulatorios / hipótesis")
    st.caption(tr(
        "Comparación con la corrida anterior. Los ciclos son topológicos: "
        "no son lazos demostrados ni incorporan candidatas plegadas como "
        "aristas."))
    cols = st.columns(3)
    cols[0].metric(tr("Ciclos actuales"), n_cycles)
    cols[1].metric(tr("Nuevos") if has_baseline else tr("Detectados"), n_new)
    cols[2].metric(tr("Cambiados") if has_baseline else tr("Comparación"),
                   n_changed if has_baseline else "sin línea base")
    if rows:
        st.dataframe(_cycle_table(rows), hide_index=True, width="stretch")
        st.download_button(
            "⬇️ " + tr("Descargar ciclos nuevos"), source.read_bytes(),
            file_name=source.name, mime="text/tab-separated-values",
            key="autopoiesis_cycles_download")
        st.warning(tr(
            "Un ciclo topológico no demuestra regulación ni función; "
            "requiere validación experimental."
            + ("" if has_baseline else
               " No había una corrida anterior: se muestran los ciclos "
               "detectados, no una comparación.")))
        signature = _cycles_signature(rows)
        if st.session_state.get("autopoiesis_cycles_seen") != signature:
            st.session_state["autopoiesis_cycles_seen"] = signature
            _show_cycles_dialog(rows, source, has_baseline)
    else:
        if n_changed:
            st.info(tr("Sin ciclos nuevos; {n} ciclos cambiaron respecto a la "
                       "corrida anterior.").format(n=n_changed))
        else:
            st.info(tr("Sin ciclos nuevos respecto a la corrida anterior."))


AUTO_COLORS = {
    "self_maintaining": "green",
    "partial": "yellow",
    "requires_environment": "orange",
    "unknown": "red",
}
COLOR_ICONS = {"green": "🟢", "yellow": "🟡", "orange": "🟠", "red": "🔴"}


def _autopoiesis_color(status: str) -> str:
    return AUTO_COLORS.get(str(status or "").strip(), "red")


def _autopoiesis_html(subsystems: list[dict[str, str]],
                      summary: list[dict[str, str]]) -> str:
    """Diagrama HTML de cajas: verde presente, amarillo parcial, rojo ausente."""
    import html as _html
    from collections import defaultdict

    grouped: dict[str, list[dict[str, str]]] = defaultdict(list)
    for row in subsystems:
        grouped[str(row.get("subsystem", "") or "otros")].append(row)
    summary_by = {str(row.get("subsystem", "")): row for row in summary}
    order = [str(row.get("subsystem", "")) for row in summary
             if str(row.get("subsystem", "")) in grouped]
    order += [name for name in grouped if name not in order]
    parts = [
        "<style>",
        ".auto-wrap{display:flex;flex-wrap:wrap;gap:12px;margin:8px 0;}",
        ".auto-card{flex:1 1 280px;border:1px solid #d0d7de;border-radius:10px;"
        "padding:10px 12px;background:#f6f8fa;}",
        ".auto-card h4{margin:0 0 4px 0;font-size:0.95rem;}",
        ".auto-boxes{display:flex;flex-wrap:wrap;gap:5px;margin-top:6px;}",
        ".auto-box{display:inline-block;padding:3px 6px;border-radius:6px;"
        "font-size:0.76rem;font-weight:600;color:#111;}",
        ".auto-green{background:#b7e4c7;border:1px solid #2d6a4f;}",
        ".auto-yellow{background:#ffe8a3;border:1px solid #b08900;}",
        ".auto-orange{background:#ffd0a8;border:1px solid #b35900;}",
        ".auto-red{background:#ffc2c2;border:1px solid #9b2226;}",
        ".auto-legend{font-size:0.82rem;color:#57606a;margin-top:4px;}",
        "</style>",
        "<div class='auto-legend'>🟢 presente/demostrado · 🟡 parcial "
        "(algunas unidades) · 🟠 requiere entorno · 🔴 ausencia no demostrada"
        " — sin veredicto global de autopoiesis.</div>",
        "<div class='auto-wrap'>",
    ]
    for subsystem in order:
        rows = grouped[subsystem]
        sm = summary_by.get(subsystem, {})
        title = subsystem.replace("_", " ")
        parts.append("<div class='auto-card'>")
        parts.append(f"<h4>{_html.escape(title)}</h4>")
        parts.append(
            "<div class='auto-legend'>"
            f"presentes {_html.escape(str(sm.get('n_present', '')))} · "
            f"ausentes {_html.escape(str(sm.get('n_missing', '')))}</div>")
        parts.append("<div class='auto-boxes'>")
        for row in rows:
            status = str(row.get("status", ""))
            color = _autopoiesis_color(status)
            component = str(row.get("component", "") or "?")
            evidence = str(row.get("evidence", ""))
            pathway = ""
            for part in evidence.split(";"):
                if part.startswith("pathway_name="):
                    pathway = part.split("=", 1)[1]
                    break
            missing = str(row.get("missing", ""))
            title_text = f"{component} · {status}"
            if pathway:
                title_text += f" · {pathway}"
            if missing:
                title_text += f" · {missing[:180]}"
            parts.append(
                f"<span class='auto-box auto-{color}' "
                f"title='{_html.escape(title_text)}'>"
                f"{_html.escape(component)}</span>")
        parts.append("</div></div>")
    parts.append("</div>")
    return "".join(parts)


def _render_autopoiesis(result: Any) -> None:
    outputs = getattr(result, "outputs", {}) or {}
    sub_path = outputs.get("autopoiesis_subsystems")
    summary_path = outputs.get("autopoiesis_summary")
    if not sub_path:
        return
    subsystems = _read_tsv_rows(sub_path)
    if not subsystems:
        return
    summary = _read_tsv_rows(summary_path) if summary_path else []
    st.markdown("### 🦠 Autopoiesis: qué está y qué no")
    st.caption(tr(
        "Cajas verdes: componente presente/demostrado. Amarillo: parcial. "
        "Naranja: depende del medio. Rojo: ausencia no demostrada. La "
        "autopoiesis se audita por subsistema; no hay veredicto global."))
    st.markdown(_autopoiesis_html(subsystems, summary), unsafe_allow_html=True)


_SPANISH_COLORS = {"rojo": "red", "amarillo": "yellow",
                   "verde": "green", "naranja": "orange"}


def _fold_change_icon(row: dict[str, str]) -> str:
    def _icon(value: str) -> str:
        key = _SPANISH_COLORS.get(str(value or ""), str(value or "red"))
        return COLOR_ICONS.get(key, "🔴")
    return f"{_icon(row.get('before_color', 'rojo'))}→"            f"{_icon(row.get('after_color', 'rojo'))}"


def _render_fold_findings(result: Any) -> None:
    outputs = getattr(result, "outputs", {}) or {}
    path_value = outputs.get("fold_changes")
    if not path_value:
        return
    rows = _read_tsv_rows(path_value)
    metrics = getattr(result, "metrics", {}) or {}
    if not rows:
        if metrics.get("n_folded"):
            st.info(tr("Se plegaron candidatas, pero no se registraron "
                       "cambios de evidencia."))
        return
    st.markdown("### 🧬 Etapa 2: qué se encontró al plegar")
    st.caption(tr(
        "Cada fila compara el estado anterior del hueco con el posterior al "
        "plegado. 🟡 significa posible función/evidencia nueva, no una enzima "
        "demostrada ni un cierre."))
    yellow = sum(1 for row in rows
                 if str(row.get("after_color")) == "amarillo")
    cols = st.columns(3)
    cols[0].metric(tr("Candidatas plegadas"), len(rows))
    cols[1].metric(tr("Con evidencia nueva"), yellow)
    cols[2].metric(tr("Rondas"), len({row.get("round") for row in rows}))
    table = []
    for row in rows:
        function = (row.get("function_product")
                    or row.get("function_accession")
                    or row.get("function_match") or "—")
        table.append({
            tr("Ronda"): row.get("round", ""),
            tr("Candidata"): row.get("candidate_protein", ""),
            tr("Antes → después"): _fold_change_icon(row),
            tr("Función/evidencia"): function,
            tr("Bolsillos"): row.get("n_pockets", ""),
            tr("Estado"): row.get("fold_status", ""),
        })
    st.dataframe(table, hide_index=True, width="stretch")
    st.download_button(
        "⬇️ " + tr("Descargar hallazgos del plegado"),
        Path(path_value).read_bytes() if Path(path_value).is_file() else b"",
        file_name=Path(path_value).name,
        mime="text/tab-separated-values",
        key="autopoiesis_fold_changes_download")
    st.warning(tr("Un amarillo es evidencia para revisar, no una función "
                  "demostrada."))
    with st.expander("🔎 " + tr("Detalle por ronda"), expanded=False):
        for round_value in sorted({row.get("round", "") for row in rows},
                                  key=lambda value: int(value or 0)):
            st.markdown(f"**{tr('Ronda')} {round_value}**")
            for row in [item for item in rows
                        if item.get("round") == round_value]:
                function = (row.get("function_product")
                            or row.get("function_accession")
                            or row.get("function_match") or "")
                extra = f" · {function}" if function else ""
                st.markdown(
                    f"- `{row.get('candidate_protein', '')}` "
                    f"{_fold_change_icon(row)}{extra}")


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
    if metrics.get("n_pockets"):
        st.caption("🧠 " + tr("P2Rank: {n} bolsillos en candidatas plegadas")
                   .format(n=metrics.get("n_pockets")))
    _render_autopoiesis(result)
    _render_fold_findings(result)
    _render_cycles(result)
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
        analyze_pockets = c1.checkbox(
            tr("Predecir bolsillos con P2Rank"), value=defaults["analyze_pockets"],
            key="auto_closure_analyze_pockets")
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
            "analyze_pockets": bool(analyze_pockets),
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
                bar.progress(step / 5.0,
                             text=f"{tr('Paso')} {step}/5: {tr(label)}")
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
