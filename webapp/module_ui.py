"""GUI genérica para los módulos autodescubiertos.

No hay una pestaña escrita a mano por módulo: esta vista lee el contrato de
`modules/` y dibuja estado, opciones, tiempo estimado, autoprueba y ejecución.
Añadir un módulo no requiere tocar `app.py`.

La parte superior muestra las **ramas de análisis** declaradas en
`modules/branches.py`: una cadena ordenada de módulos ya existentes asociada a
una pantalla. La rama se puede planificar (sin escribir nada) y ejecutar con el
ejecutor del DAG; al elegir una rama, la tabla y el selector de módulos se
filtran a los de esa rama.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path
from typing import Any

import pandas as pd
import streamlit as st

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from modules import discover, get  # noqa: E402
from modules.base import (SCOPE_ORDER, Module, Option, RunContext,
                          mode_label, scope_label)  # noqa: E402
from modules.benchmarks import for_module as benchmark_for  # noqa: E402
from modules.branches import (branches_for_module, get_branch,  # noqa: E402
                              list_branches, plan_branch, run_branch)
from modules.executor import find_fasta  # noqa: E402

from i18n import tr  # noqa: E402

#: Valor del selector de rama que significa «sin filtro».
BRANCH_ALL = "todas"

#: Iconos de estado del plan de una rama.
BRANCH_STATUS_ICON = {"ready": "✅", "waiting": "⏳", "skipped": "⏭️"}


@st.cache_data(show_spinner=False)
def _all_status(data_root: str) -> dict:
    """Calcula el estado una sola vez (importar torch/pyrodigal es lento)."""
    root = Path(data_root)
    return {m.id: m.status(root) for m in discover()}


def _status(module: Module, data_root: Path):
    try:
        return module.status(data_root)
    except Exception as exc:  # noqa: BLE001
        return type("S", (), {"available": False, "badge": lambda self: "⚠️",
                             "reasons": (str(exc),), "detail": {}})()


def _active_genome() -> str:
    """Especie activa elegida en la barra lateral de ``app.py`` (si hay)."""
    try:
        return str(st.session_state.get("genoma_global") or "").strip()
    except Exception:  # noqa: BLE001 - módulo sin runtime de Streamlit
        return ""


def _screen_label(screen: str) -> str:
    """Etiqueta de la pantalla GUI asociada a una rama (``webapp/pages.py``)."""
    try:
        from pages import page as page_registry  # type: ignore[import-not-found]

        value = page_registry(screen)
        if value is not None:
            return value.label()
    except Exception:  # noqa: BLE001 - sin registro de páginas se usa la clave
        pass
    return tr(screen)


def _select_branch(branch_id: str) -> None:
    """Callback: elige una rama en el selector de la vista de módulos."""
    if get_branch(branch_id) is None:
        return
    st.session_state["branch_selected"] = branch_id


def _option_value(module: Module, opt: Option, values: dict[str, Any]) -> Any:
    key = f"mod_{module.id}_{opt.key}"
    label = tr(opt.label)
    help_ = tr(opt.help) if opt.help else None
    if opt.depends_on and not values.get(opt.depends_on):
        return opt.default
    if opt.kind == "bool":
        return st.checkbox(label, value=bool(opt.default), help=help_, key=key)
    if opt.kind == "int":
        return st.number_input(label, min_value=int(opt.min or 0),
                               max_value=int(opt.max or 10_000),
                               value=int(opt.default),
                               step=int(opt.step or 1), help=help_, key=key)
    if opt.kind == "float":
        return st.number_input(label, min_value=float(opt.min or 0.0),
                               max_value=float(opt.max or 1e9),
                               value=float(opt.default),
                               step=float(opt.step or 0.1), help=help_, key=key)
    if opt.kind == "select":
        idx = list(opt.choices).index(opt.default) if opt.default in opt.choices else 0
        return st.selectbox(label, opt.choices, index=idx, help=help_, key=key)
    if opt.kind == "multiselect":
        return st.multiselect(label, opt.choices, default=list(opt.default),
                              help=help_, key=key)
    return st.text_input(label, value=str(opt.default), help=help_, key=key)


def _render_options(module: Module) -> dict[str, Any]:
    values: dict[str, Any] = {}
    basic = [o for o in module.options if not o.advanced]
    advanced = [o for o in module.options if o.advanced]
    changed = False
    for opt in basic:
        val = _option_value(module, opt, values)
        values[opt.key] = val
        if val != opt.default:
            changed = True
    if advanced:
        with st.expander(tr("⚙️ Opciones avanzadas")):
            for opt in advanced:
                val = _option_value(module, opt, values)
                values[opt.key] = val
                if val != opt.default:
                    changed = True
    try:
        cfg = module.config(values)
    except ValueError as exc:
        st.error(str(exc))
        return values
    if changed:
        st.caption(tr("Configuración no predeterminada; se usará al ejecutar."))
    return cfg


def _store(module: Module, results: dict[str, Any]) -> None:
    """Guarda resultados para que los vea otro módulo (p. ej. metabolismo)."""
    st.session_state[f"module_results_{module.id}"] = results


def _render_preview(res) -> None:
    """Muestra una tabla de evidencia si el módulo declara `preview`."""
    path = res.outputs.get("preview")
    if not path:
        return
    p = Path(path)
    if not p.exists():
        return
    try:
        preview = pd.read_csv(p, sep="\t", nrows=500)
    except Exception:  # noqa: BLE001 - una vista previa no debe tumbar la app
        return
    if preview.empty:
        return
    st.markdown("#### " + tr("Vista previa"))
    st.caption(tr(
        "Cada fila conserva la evidencia, el paso del pipeline que la detectó "
        "y la confianza. Descarga el TSV para ver todas las filas."))
    st.dataframe(preview, hide_index=True, width="stretch")
    key = next((c for c in ("operon_id", "genome", "tf_locus_tag", "gene_id")
                if c in preview.columns), None)
    if key:
        selected = st.selectbox(
            tr("Fila"), preview[key].astype(str).tolist(),
            key=f"preview_{res.module}_{key}")
        row = json.loads(
            preview[preview[key].astype(str) == str(selected)]
            .iloc[[0]].to_json(orient="records"))[0]
        st.json(row, expanded=False)


def _module_sources(module: Module) -> list[dict]:
    """Fuentes declaradas del módulo (decoradores ``@credit`` + provenance)."""
    try:
        from modules.credits import credits_for

        return list(credits_for(module.id) or [])
    except Exception:  # noqa: BLE001 - los créditos no deben romper la vista
        return []


def _render_result(res) -> None:
    if res.ok:
        st.success(tr("Módulo ejecutado en {s} s.").format(s=res.elapsed))
        if res.metrics:
            st.json(res.metrics, expanded=False)
        _render_preview(res)
        for name, path in res.outputs.items():
            if name == "preview":
                continue
            p = Path(path)
            if p.exists() and p.stat().st_size < 5_000_000:
                st.download_button(f"⬇️ {name}", p.read_bytes(), file_name=p.name,
                                   key=f"dl_{res.module}_{name}")
        for w in res.warnings:
            st.warning(w)
    else:
        st.error(res.error or tr("El módulo falló sin detalle."))


# ---------------------------------------------------------------------------
# Ramas de análisis
# ---------------------------------------------------------------------------
def _render_branch_requirements(branch, data_root: Path) -> None:
    """Avisos de requisitos declarados por la rama (especie/FASTA/catálogo)."""
    st.markdown("**" + tr("Requisitos") + "**")
    shown = False
    if branch.needs("genome"):
        shown = True
        active = _active_genome()
        if active:
            st.markdown("✅ " + tr("Especie activa:") + f" `{active}`")
        else:
            st.warning(tr(
                "Falta la especie activa: elige un genoma en la barra "
                "lateral."))
    if branch.needs("fasta"):
        shown = True
        fasta = None
        active = _active_genome()
        if active:
            try:
                fasta = find_fasta(active, data_root)
            except Exception:  # noqa: BLE001 - la búsqueda no debe romper la UI
                fasta = None
        if fasta is not None:
            st.markdown("✅ " + tr("FASTA:") + f" `{fasta.name}`")
        else:
            st.caption("🧬 " + tr(
                "Necesita un FASTA subido: esta rama arranca en la pantalla "
                "Anotar FASTA. Aquí solo se puede planificar."))
    if branch.needs("catalog"):
        shown = True
        if (Path(data_root) / "regulation").is_dir():
            st.markdown("✅ " + tr("Datos de catálogo disponibles."))
        else:
            st.warning(tr("Sin datos de catálogo en `data/regulation`."))
    if not shown:
        st.caption(tr("Sin requisitos de datos de especie."))


def _branch_plan_rows(plan: dict[str, Any]) -> list[dict[str, Any]]:
    """Filas de la tabla del plan: orden, estado, caché y motivo de omisión."""
    status_label = {
        "ready": tr("listo"),
        "waiting": tr("espera productores"),
        "skipped": tr("omitido"),
    }
    try:
        statuses = _all_status(str(plan.get("data_root") or ""))
    except Exception:  # noqa: BLE001 - el plan se muestra aunque falle el estado
        statuses = {}
    rows: list[dict[str, Any]] = []
    for i, row in enumerate(plan.get("modules") or (), 1):
        module_id = str(row.get("module") or "")
        status = str(row.get("status") or "")
        module_status = statuses.get(module_id)
        rows.append({
            "#": i,
            tr("Módulo"): tr(str(row.get("name") or module_id))
            + (" · " + tr("opcional") if row.get("optional") else ""),
            tr("Estado"): f"{BRANCH_STATUS_ICON.get(status, '•')} "
                          f"{status_label.get(status, status)}",
            tr("Disponible"): module_status.badge() if module_status else "—",
            tr("En caché"): "♻️" if row.get("cached") else "—",
            tr("Motivo"): tr(str(row.get("reason") or "")),
        })
    return rows


def _render_branch_report(report: dict[str, Any]) -> None:
    """Informe de ``run_branch``: éxitos, omitidos, errores y salidas."""
    if not isinstance(report, dict):
        st.warning(tr("La rama no devolvió un informe."))
        return
    if report.get("error"):
        st.error(tr("La rama falló: {e}").format(e=report["error"]))
        return
    counts = report.get("counts") or {}
    done = int(counts.get("done", 0))
    skipped = int(counts.get("skipped", 0)) + int(counts.get("blocked", 0))
    errors = int(counts.get("error", 0))
    planned = int(counts.get("planned", 0))
    c1, c2, c3, c4 = st.columns(4)
    c1.metric("✅ " + tr("Ejecutados"), done)
    c2.metric("⏭️ " + tr("Omitidos"), skipped)
    c3.metric("⚠️ " + tr("Errores"), errors)
    c4.metric("⏱️ " + tr("Tiempo (s)"), f"{float(report.get('elapsed') or 0):.1f}")
    status = str(report.get("status") or "")
    st.caption(
        tr("Estado de la rama:") + f" `{status}`"
        + (f" · {planned} " + tr("planificados") if planned else ""))
    steps = report.get("steps") or []
    if steps:
        rows = []
        for i, step in enumerate(steps, 1):
            output_names = ", ".join(str(k) for k in (step.get("outputs") or {}))
            rows.append({
                "#": i,
                tr("Módulo"): tr(str(step.get("module") or "")),
                tr("Estado"): str(step.get("status") or ""),
                tr("Tiempo (s)"): f"{float(step.get('elapsed') or 0):.1f}",
                tr("Motivo"): tr(str(step.get("skip_reason")
                                    or step.get("error") or "")),
                tr("Salidas"): output_names,
            })
        st.dataframe(pd.DataFrame(rows), hide_index=True, width="stretch")
    for step in steps:
        if step.get("error"):
            st.warning(f"⚠️ {step.get('module')}: {step['error']}")
    outputs = report.get("outputs") or {}
    if outputs:
        with st.expander(tr("Salidas por módulo")):
            st.json(outputs, expanded=False)


def _render_branches(data_root: Path, out_root: Path) -> str | None:
    """Dibuja la sección de ramas y devuelve la rama elegida (o ``None``)."""
    branches = list_branches()
    if not branches:
        return None
    st.markdown("### 🔀 " + tr("Ramas de análisis"))
    st.caption(tr(
        "Una rama es una cadena ordenada de módulos ya existentes, asociada a "
        "una pantalla. Planificar no ejecuta nada; ejecutar lanza solo los "
        "módulos de la rama, en el orden del DAG."))
    labels = {branch.id: tr(branch.name) for branch in branches}
    options = [BRANCH_ALL] + list(labels)
    if st.session_state.get("branch_selected") not in options:
        st.session_state.pop("branch_selected", None)
    selected = st.selectbox(
        tr("Rama"), options,
        format_func=lambda bid: (tr("Todas las ramas")
                                 if bid == BRANCH_ALL else labels[bid]),
        key="branch_selected")
    if selected == BRANCH_ALL:
        st.caption(tr(
            "Sin filtro de rama: la tabla muestra todos los módulos."))
        return None
    branch = get_branch(selected)
    if branch is None:  # pragma: no cover - el selector solo ofrece ids válidos
        return None
    active = _active_genome()
    left, right = st.columns([3, 2])
    with left:
        st.markdown(f"**{tr(branch.name)}**")
        st.markdown(tr(branch.summary))
        st.caption(f"🖥️ {tr('Pantalla asociada:')} "
                   f"{_screen_label(branch.screen)}")
        if branch.gui_hint:
            st.caption("💡 " + tr(branch.gui_hint))
        st.caption(tr("Entrada:") + " " + {
            "fasta": tr("FASTA subido"),
            "genome": tr("especie activa / genoma anotado"),
            None: tr("catálogo precalculado"),
        }.get(branch.input_kind, str(branch.input_kind)))
    with right:
        _render_branch_requirements(branch, data_root)

    plan: dict[str, Any] | None = None
    if active:
        try:
            plan = plan_branch(branch.id, active, data_root, out_root)
        except Exception as exc:  # noqa: BLE001 - la GUI no debe caerse
            st.warning(tr("No se pudo planificar la rama: {e}").format(e=exc))
    else:
        st.info(tr(
            "Elige una especie activa para ver el plan de la rama."))
    if plan is not None:
        st.markdown("#### " + tr("Plan de la rama"))
        rows = _branch_plan_rows(plan)
        if rows:
            st.dataframe(pd.DataFrame(rows), hide_index=True, width="stretch")
        counts = plan.get("counts") or {}
        st.caption(
            "🧩 " + tr(
                "{r} listos · {w} en espera · {s} omitidos · {c} en caché · "
                "{t} módulos"
            ).format(r=counts.get("ready", 0), w=counts.get("waiting", 0),
                     s=counts.get("skipped", 0), c=counts.get("cached", 0),
                     t=counts.get("total", 0)))
        if plan.get("missing_required"):
            st.warning(tr(
                "Módulos obligatorios omitidos por falta de recursos: {m}"
            ).format(m=", ".join(plan["missing_required"])))

    if st.button("▶️ " + tr("Ejecutar rama"), type="primary",
                 disabled=not active, key=f"branch_run_{branch.id}",
                 help=tr("Ejecuta solo los módulos de esta rama, en orden. "
                         "Puede tardar y escribe resultados en las carpetas "
                         "reales del proyecto.")):
        with st.spinner(tr("Ejecutando la rama «{b}»…").format(b=tr(branch.name))):
            report = run_branch(branch.id, active, data_root, out_root,
                                sandbox=False)
        st.session_state[f"branch_report_{branch.id}"] = report
        st.session_state["branch_report_last"] = branch.id
    last = st.session_state.get(f"branch_report_{branch.id}")
    if last:
        st.markdown("#### " + tr("Informe de la rama"))
        _render_branch_report(last)
    return branch.id


def _run_inputs(module: Module, data_root: Path):
    if module.input_kind == "genome":
        genomes = []
        reg = data_root / "regulation"
        if reg.exists():
            genomes = sorted(d.name for d in reg.iterdir()
                             if d.is_dir() and (d / "genes.tsv").exists())
        if (ROOT / "webapp" / "demo" / "genes.tsv").exists():
            genomes = ["demo"] + [g for g in genomes if g != "demo"]
        if not genomes:
            st.info(tr("No hay genomas con datos para resumir."))
            return None
        return st.selectbox(tr("Genoma"), genomes,
                            key=f"mod_genome_{module.id}")
    if module.input_kind == "fasta":
        uploaded = st.file_uploader(
            tr("FASTA para anotar"), type=["fa", "fna", "fasta", "fas", "gz"],
            accept_multiple_files=True, key="mod_annot_files",
        )
        use_demo = st.checkbox(tr("Usar el genoma de demostración"),
                               value=not uploaded, key="mod_annot_demo")
        inputs = []
        if use_demo:
            demo = ROOT / "webapp" / "samples" / "demo.fna"
            if demo.exists():
                inputs.append(("demo.fna", demo.read_bytes()))
        for f in uploaded or []:
            inputs.append((f.name, f.read()))
        return inputs
    if module.input_kind == "structure":
        uploaded = st.file_uploader(
            tr("Estructuras PDB/mmCIF"), type=["pdb", "ent", "cif", "mmcif"],
            accept_multiple_files=True, key=f"mod_struct_{module.id}",
        )
        if not uploaded:
            st.info(tr("Sube una o más estructuras PDB/mmCIF para buscar bolsillos."))
            return None
        return [(f.name, f.read()) for f in uploaded]
    if module.id == "metabolism":
        last = (st.session_state.get("module_results_annotation") or [None])[-1]
        if last:
            return last.get("proteins")
        st.info(tr("Ejecuta primero el módulo de Anotación en esta sesión."))
        return None
    return None


def render(data_root: Path, out_root: Path) -> None:
    st.subheader("🧩 " + tr("Módulos"))
    st.caption(tr(
        "Cada módulo declara sus opciones, requisitos, tiempo y autoprueba. "
        "La interfaz se construye sola: añadir una carpeta en `modules/` la "
        "hace aparecer aquí, sin editar la aplicación."))

    all_mods = discover()
    if not all_mods:
        st.warning(tr("No se encontró ningún módulo en `modules/`."))
        return

    # --- Ramas de análisis (planificables y ejecutables) -------------------
    selected_branch = _render_branches(data_root, out_root)
    st.divider()

    branch = get_branch(selected_branch) if selected_branch else None
    if branch is not None:
        available = {m.id for m in all_mods}
        missing = [mid for mid in branch.modules if mid not in available]
        if missing:
            st.warning(tr(
                "La rama declara módulos que no existen en `modules/`: {m}"
            ).format(m=", ".join(missing)))
        base_mods = tuple(m for m in all_mods if m.id in branch.module_set)
        st.caption(tr("Mostrando solo los módulos de la rama «{b}».").format(
            b=tr(branch.name)))
    else:
        base_mods = all_mods
    if not base_mods:
        st.info(tr("La rama elegida no tiene módulos disponibles."))
        return

    scope_options = [s for s in SCOPE_ORDER
                     if any(m.scope == s for m in base_mods)]
    scope_selector = ["todos"] + scope_options
    if st.session_state.get("module_scope_filter") not in scope_selector:
        st.session_state.pop("module_scope_filter", None)
    scope_choice = st.selectbox(
        tr("Alcance"), scope_selector,
        format_func=lambda s: tr("Todos") if s == "todos"
        else tr(scope_label(s)), key="module_scope_filter")
    mods = tuple(m for m in base_mods
                 if scope_choice == "todos" or m.scope == scope_choice)
    if not mods:
        st.info(tr("No hay módulos de ese alcance en la rama elegida."))
        return
    st.caption(tr("Módulos filtrados por alcance; el alcance no es una categoría biológica."))
    statuses = _all_status(str(data_root))
    st.markdown("#### " + tr("Estado de todos los módulos"))
    rows = []
    for m in mods:
        st_m = statuses[m.id]
        rows.append({
            tr("Módulo"): tr(m.name),
            tr("Alcance"): tr(scope_label(m.scope)),
            tr("Modos"): " · ".join(tr(mode_label(x)) for x in m.modes),
            tr("Estado"): st_m.badge(),
            tr("Opciones"): len(m.options),
            tr("Hardware"): "GPU" if m.gpu else "CPU",
            tr("Tiempo estimado:"): tr(m.estimate(m.defaults())),
        })
    st.dataframe(pd.DataFrame(rows), hide_index=True, width="stretch")

    labels = {m.id: f"{statuses[m.id].badge()} {tr(m.name)}" for m in mods}
    if st.session_state.get("module_selected") not in labels:
        st.session_state.pop("module_selected", None)
    current = st.session_state.get("module_selected")
    if current not in labels:
        current = mods[0].id
    sel = st.selectbox(tr("Módulo"), list(labels), index=list(labels).index(current),
                       format_func=lambda i: labels[i], key="module_selected")

    module = get(sel)
    if module is None:
        st.error(tr("Módulo no encontrado."))
        return
    status = statuses.get(module.id) or _status(module, data_root)

    st.markdown(f"### {tr(module.name)}")
    st.caption(
        f"🧭 {tr('Alcance:')} {tr(scope_label(module.scope))} · "
        f"{tr('Modos:')} {' · '.join(tr(mode_label(x)) for x in module.modes)}")
    module_branches = branches_for_module(module.id)
    if module_branches:
        st.caption("🔀 " + tr("Ramas:") + " "
                   + " · ".join(tr(b.name) for b in module_branches))
        jump_cols = st.columns(min(len(module_branches), 4))
        for i, module_branch in enumerate(module_branches):
            with jump_cols[i % len(jump_cols)]:
                st.button(
                    "🔀 " + tr(module_branch.name),
                    key=f"branch_jump_{module.id}_{module_branch.id}",
                    width="stretch",
                    on_click=_select_branch, args=(module_branch.id,),
                    help=tr("Filtrar la vista y ver el plan de esta rama."))
    else:
        st.caption("🔀 " + tr("Este módulo no pertenece a ninguna rama declarada."))
    st.markdown(tr(module.summary))
    c1, c2, c3, c4 = st.columns(4)
    c1.metric(tr("Estado"), "✅ " + tr("disponible") if status.available
              else "⚠️ " + tr("incompleto"))
    c2.metric(tr("Hardware"), "GPU" if module.gpu else "CPU")
    c3.metric(tr("Opciones"), len(module.options))
    c4.metric(tr("Versión"), module.version)
    st.caption(f"⏱️ {tr('Tiempo estimado:')} {tr(module.estimate(module.defaults()))}")
    bench = benchmark_for(module.id)
    if bench:
        st.caption(
            f"📊 {tr('Benchmark:')} {bench.get('status', '?')} · "
            f"{bench.get('metric', '')}: {bench.get('value', '')}"
        )
    if len(module.modes) > 1:
        for mode in module.modes:
            ms = module.status(data_root, mode)
            st.caption(
                f"{ms.badge()} {tr(mode_label(mode))}: "
                f"{tr('disponible') if ms.available else tr('incompleto')}"
                + (f" — {'; '.join(ms.reasons)}" if ms.reasons else ""))
    if status.reasons:
        for reason in status.reasons:
            st.warning(tr(reason))
    if module.experimental:
        st.warning(tr("Módulo experimental: no forma parte del núcleo estable."))

    cfg = _render_options(module)

    a, b = st.columns(2)
    with a:
        if st.button("🧪 " + tr("Probar módulo"), key=f"test_{module.id}"):
            with st.spinner(tr("Ejecutando autoprueba…")):
                try:
                    st.success(module.selftest())
                except Exception as exc:  # noqa: BLE001
                    st.error(str(exc))
    with b:
        st.caption(tr("La autoprueba no descarga datos ni modifica el proyecto."))

    st.divider()
    if module.run_fn is None:
        st.info(tr(
            "Este módulo ya declara sus opciones y su autoprueba, pero su "
            "ejecución desde esta vista todavía no está conectada. Puedes "
            "explorarlo en su pestaña correspondiente."))
    else:
        inputs = _run_inputs(module, data_root)
        disabled = not status.available or (module.input_kind is not None and inputs is None)
        if st.button("▶️ " + tr(module.run_label), type="primary",
                     disabled=disabled, key=f"run_{module.id}"):
            ctx = RunContext(
                data_root=data_root, out_root=out_root, config=cfg,
                log=lambda msg: st.write(msg),
                results={k: v for k, v in (
                    (m.id, st.session_state.get(f"module_results_{m.id}"))
                    for m in mods) if v},
            )
            with st.spinner(tr("Ejecutando {m}…").format(m=tr(module.name))):
                res = module.run(ctx, inputs)
            _store(module, ctx.results.get(module.id, []))
            _render_result(res)
            if module.id == "annotation" and res.ok:
                st.session_state["annotation_results"] = ctx.results.get("annotation", [])

    with st.expander(tr("Contrato del módulo")):
        st.markdown(tr(
            "Un módulo es una carpeta `modules/<id>/module.py` que exporta "
            "`MODULE` con opciones, estado, tiempo, autoprueba y, si aplica, "
            "una función de ejecución. Ver `docs/MODULE_CONTRACT.md`."))
        st.caption("📦 " + tr("Entregable:") + " "
                   + (f"`{module.deliverable}`" if module.deliverable else "—"))
        if module.consumes:
            st.caption("⬅️ " + tr("Entradas:") + " "
                       + ", ".join(f"`{a}`" for a in module.consumes))
        if module.produces:
            st.caption("➡️ " + tr("Salidas:") + " "
                       + ", ".join(f"`{a}`" for a in module.produces))
        sources = _module_sources(module)
        if sources:
            st.markdown("**" + tr("Fuentes") + "**")
            for source in sources:
                name = str(source.get("name") or source.get("id") or "?")
                detail = " · ".join(str(x) for x in
                                    (source.get("license"), source.get("role"))
                                    if x)
                url = str(source.get("url") or "").strip()
                line = f"- **{name}**"
                if url:
                    line += f" — {url}"
                if detail:
                    line += f" · {detail}"
                st.markdown(line)
        else:
            st.caption(tr("Sin fuentes declaradas para este módulo "
                          "(deuda en docs/CREDITS_MODULES.md)."))
        st.caption("📄 " + tr("Ficha:") + " "
                   f"`{module.docs or f'modules/{module.id}/README.md'}`")
        st.code(f"python -m modules --describe {module.id}\n"
                f"python -m modules --selftest {module.id}", language="bash")
