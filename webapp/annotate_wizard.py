"""Wizard de «Analizar FASTA» en tres pasos (rediseño GUI 2026-12).

El flujo reemplaza la antigua barra lateral de opciones por un recorrido
guiado y dependiente del perfil:

1. **Qué analizar** — subir uno o varios FASTA (`fna/fa/fasta/fas/gz`) o usar
   los dos genomas de demostración incluidos en ``webapp/samples/``.
2. **Con cuánta profundidad** — el perfil Estudiante solo elige un preset
   (`guiado`/`completo`); el perfil Investigación puede partir de un preset y
   ajustar capas, metabolismo, parámetros y módulos derivados.
3. **Progreso** — ejecuta ``pipeline_adapter.run_in_memory`` por cada FASTA,
   corre la cadena derivada (``module_pipeline.run_chain``) si está activada,
   persiste el staging en ``<out_root>/genomas/<genoma>/data`` y crea la
   corrida (``runs.record_annotation_run``, si el registro está disponible).
   Al terminar abre «Mi genoma» con ``context.set_context``.

La GUI **no dibuja el resultado**: este módulo devuelve el primer resultado
correcto y ``result_view.render_annotation_result`` lo presenta (lo integra la
app). El estado del wizard vive en ``st.session_state`` con el prefijo
``annotate_`` para que la página pueda reiniciarse sin tocar el resto del shell.

Los helpers ``demo_files``, ``options_for``, ``persist_staged`` y
``progress_summary`` son puros (no importan Streamlit al cargarse) para poder
probarlos sin GUI.
"""
from __future__ import annotations

import shutil
import time
from pathlib import Path
from typing import Any, Callable, Mapping, Sequence

try:  # paquete: ``webapp.annotate_wizard``
    from . import context, module_pipeline, persona, pipeline_adapter, staging
    from .i18n import tr
except ImportError:  # ejecución con ``webapp/`` en sys.path (app.py)
    import context  # type: ignore
    import module_pipeline  # type: ignore
    import persona  # type: ignore
    import pipeline_adapter  # type: ignore
    import staging  # type: ignore
    from i18n import tr  # type: ignore

#: Registro de corridas (puede no existir todavía: la GUI no debe fallar).
try:
    try:
        from . import runs as runs_registry
    except ImportError:
        import runs as runs_registry  # type: ignore
except Exception:  # noqa: BLE001 - módulo opcional
    runs_registry = None


#: Hilos del pipeline (igual que la CLI y el flujo anterior de Anotar).
THREADS = 4

#: Extensiones aceptadas por el cargador (mismas que el flujo anterior).
FASTA_TYPES = ("fna", "fa", "fasta", "fas", "gz")

#: FASTA de demostración incluidos en el paquete.
DEMO_NAMES = ("demo.fna", "demo1b.fna")

#: Opciones booleanas que la GUI de Investigación expone como casillas.
BOOL_OPTIONS = (
    "cds", "trna", "rrna", "ghost", "deserts", "esm",
    "ncrna", "taxonomy", "functional", "domains", "context", "structural_b",
    "structural_b_filters", "complexes", "regulation", "membrane", "oric",
    "metabolic",
)

#: Opciones numéricas editables en «Parámetros».
INT_OPTIONS = ("min_region_len", "min_aa", "esm_top")

#: Valores por defecto de las opciones numéricas.
INT_DEFAULTS = {"min_region_len": 150, "min_aa": 60, "esm_top": 0}

#: Preset de cada perfil (el Estudiante no puede inventar uno).
_PRESETS_STUDENT = ("guiado", "completo")
_PRESETS_RESEARCH = ("guiado", "completo", "personalizado")

#: Estados de capa que cuentan como «ok» en el resumen de progreso.
_OK_STATUSES = {"ok", "available", "done", "complete", "complete_with_warnings",
                "success"}

#: Capas conocidas si el resultado no trae ``layer_status``.
_LAYER_NAMES = ("ncrna", "taxonomy", "functional", "domains", "context_c",
                "structural_b", "structural_b_filters", "complexes",
                "regulation", "tss_tts", "membrane", "oric")


# ---------------------------------------------------------------------------
# Helpers puros (sin Streamlit)
# ---------------------------------------------------------------------------
def demo_files() -> list[Path]:
    """FASTA de demostración existentes en ``webapp/samples/``."""
    samples = Path(__file__).resolve().parent / "samples"
    return [samples / name for name in DEMO_NAMES if (samples / name).is_file()]


def _as_int(value: Any, default: int) -> int:
    try:
        return int(value)
    except (TypeError, ValueError):
        return int(default)


def _as_bool(value: Any, default: bool = False) -> bool:
    if isinstance(value, bool):
        return value
    if isinstance(value, str):
        return value.strip().lower() in {"1", "true", "si", "sí", "yes", "on"}
    if value is None:
        return bool(default)
    return bool(value)


def options_for(profile: str = persona.DEFAULT_PROFILE, preset: str = "guiado",
                overrides: dict[str, Any] | None = None) -> dict[str, Any]:
    """Opciones de anotación para ``pipeline_adapter.run_in_memory``.

    Mezcla, en este orden: ``pipeline_adapter.DEFAULT_OPTIONS`` → preset del
    perfil (``persona.PRESETS``) → ``overrides``. Las claves desconocidas de
    ``overrides`` se ignoran (nunca se inventan opciones nuevas) y los valores
    de las opciones numéricas se convierten a entero. El perfil Estudiante solo
    acepta los presets ``guiado``/``completo``; Investigación además admite
    ``personalizado`` (equivale a preset guiado + overrides explícitos).

    Devuelve una copia nueva: no muta ``DEFAULT_OPTIONS`` ni ``PRESETS``.
    """
    profile = str(profile or persona.DEFAULT_PROFILE).strip().lower()
    if profile not in persona.PROFILES:
        profile = persona.DEFAULT_PROFILE
    allowed = _PRESETS_STUDENT if profile == "estudiante" else tuple(persona.PRESETS)
    name = str(preset or "guiado").strip().lower()
    if name not in allowed:
        name = "guiado"

    opts: dict[str, Any] = dict(pipeline_adapter.DEFAULT_OPTIONS)
    opts.update(persona.preset(name))
    opts["derived_chain"] = True

    for key, value in dict(overrides or {}).items():
        if key == "derived_chain":
            opts["derived_chain"] = _as_bool(value, True)
            continue
        if key not in pipeline_adapter.DEFAULT_OPTIONS:
            continue
        if key in INT_DEFAULTS:
            opts[key] = _as_int(value, INT_DEFAULTS[key])
        elif key in persona.PRESETS["guiado"] and isinstance(
                persona.PRESETS["guiado"].get(key), bool):
            opts[key] = _as_bool(value)
        else:
            opts[key] = value

    # Coherencia mínima con ``pipeline_adapter._normalize_options``.
    opts["esm_top"] = _as_int(opts.get("esm_top"), INT_DEFAULTS["esm_top"])
    if not opts.get("esm"):
        opts["esm_top"] = 0
    for key, default in INT_DEFAULTS.items():
        opts[key] = _as_int(opts.get(key), default)
    for key in ("reference", "accession"):
        opts[key] = str(opts.get(key) or "")
    return opts


def _safe_genome(res: Mapping[str, Any] | None) -> str:
    """Nombre de genoma saneado para usarlo como directorio (sin separadores)."""
    data = res or {}
    raw = str(data.get("genome") or data.get("name") or "genoma")
    name = "".join(c for c in raw if c.isalnum() or c in "._-")[:80]
    if not name or not name.strip("._-"):
        return "genoma"
    return name


def _is_within(path: Path | str, root: Path | str) -> bool:
    """``True`` si ``path`` resuelto queda dentro de ``root`` resuelto."""
    try:
        return Path(path).resolve().is_relative_to(Path(root).resolve())
    except (OSError, ValueError):
        return False


def _same_path(left: Path, right: Path) -> bool:
    try:
        return left.resolve() == right.resolve()
    except OSError:  # pragma: no cover - rutas inaccesibles
        return left == right


def _report_staging(report: Mapping[str, Any] | None) -> Path | None:
    """Directorio temporal de ``report["staging"]``, si la cadena lo informa."""
    if not isinstance(report, Mapping):
        return None
    value = report.get("staging")
    if not value:
        return None
    try:
        return Path(str(value))
    except (TypeError, ValueError):  # pragma: no cover - valor no convertible
        return None


def _drop_temp_dir(source: Path, out_root: Path, target: Path) -> None:
    """Borra el staging temporal si está dentro de ``out_root`` y no es destino."""
    if _same_path(source, target) or not _is_within(source, out_root):
        return
    if source.is_symlink():
        try:
            source.unlink()
        except OSError:  # pragma: no cover - enlace ya borrado
            pass
        return
    if source.is_dir():
        shutil.rmtree(source, ignore_errors=True)
    else:  # pragma: no cover - el staging siempre es un directorio
        try:
            source.unlink()
        except OSError:
            pass


def persist_staged(res: dict[str, Any], report: dict[str, Any] | None,
                   data_root: Path | str,
                   out_root: Path | str) -> Path:
    """Mueve el staging del genoma a ``<out_root>/genomas/<genoma>/data``.

    Fuente: el directorio temporal que declara ``report["staging"]`` (lo crea
    ``module_pipeline.run_chain``); si no existe, se construye uno con
    :func:`webapp.staging.build`. El destino se crea si falta; **si ya existe
    se conserva** y solo se borra el temporal (anotar dos veces el mismo genoma
    no pisa los datos buenos). Verifica que el nombre del genoma está saneado y
    que el destino queda dentro de ``out_root`` antes de mover o borrar nada.

    Devuelve la ruta final del ``data_root`` del genoma.
    """
    out_root = Path(out_root)
    genome = _safe_genome(res)
    target = out_root / "genomas" / genome / "data"
    if not _is_within(target, out_root):
        raise ValueError(f"destino de staging fuera de out_root: {target}")
    if target.exists() and not _is_within(target, out_root):
        raise ValueError(f"destino de staging apunta fuera de out_root: {target}")

    source = _report_staging(report)
    if source is None or not source.exists():
        source = staging.build(res, Path(data_root), out_root)
    source = Path(source)

    if not source.exists():  # pragma: no cover - staging.build garantiza dir
        target.mkdir(parents=True, exist_ok=True)
        return target
    if _same_path(source, target):
        return target

    target.parent.mkdir(parents=True, exist_ok=True)
    if target.exists():
        _drop_temp_dir(source, out_root, target)
        return target
    shutil.move(str(source), str(target))
    return target


def progress_summary(res: dict[str, Any], chain: dict[str, Any] | None = None) -> dict[str, Any]:
    """Resumen numérico de capas y módulos derivados para el paso 3.

    No recalcula nada: cuenta los estados que ya trae ``res["layer_status"]``
    (o los registros por capa si falta) y los pasos de ``chain["steps"]``.
    Tolerante a resultados incompletos: un diccionario vacío devuelve ceros.
    """
    res = res if isinstance(res, Mapping) else {}
    raw_status = res.get("layer_status")
    layers: list[dict[str, Any]] = []
    if isinstance(raw_status, Mapping) and raw_status:
        for name, status in raw_status.items():
            layers.append({
                "name": str(name),
                "status": str(status or "not_available"),
                "reason": "",
            })
    else:
        for name in _LAYER_NAMES:
            record = res.get(name)
            if isinstance(record, Mapping):
                status = record.get("status") or (
                    "ok" if record.get("ok") else "not_available")
                layers.append({
                    "name": name,
                    "status": str(status),
                    "reason": str(record.get("reason") or ""),
                })
            elif name == "metabolic" and record:
                layers.append({"name": name, "status": "ok", "reason": ""})
    # Motivos de las capas omitidas (si el registro por capa los trae).
    for layer in layers:
        if layer["reason"]:
            continue
        record = res.get(layer["name"])
        if isinstance(record, Mapping):
            layer["reason"] = str(record.get("reason") or "")
        elif layer["name"] == "metabolic":
            status = res.get("metabolic_status")
            if isinstance(status, Mapping):
                layer["reason"] = str(status.get("reason") or "")

    for layer in layers:
        layer["ok"] = layer["status"] in _OK_STATUSES
    layers_ok = sum(1 for layer in layers if layer["ok"])
    layers_total = len(layers)

    steps: list[Mapping[str, Any]] = []
    if isinstance(chain, Mapping):
        raw_steps = chain.get("steps")
        if isinstance(raw_steps, Sequence) and not isinstance(raw_steps, (str, bytes)):
            steps = [step for step in raw_steps if isinstance(step, Mapping)]
    steps_done = sum(1 for step in steps if step.get("status") == "done")
    steps_skipped = sum(1 for step in steps if step.get("status") == "skipped")
    steps_error = sum(1 for step in steps if step.get("status") == "error")
    chain_ok = None
    if isinstance(chain, Mapping) and "ok" in chain:
        chain_ok = bool(chain.get("ok"))

    return {
        "genome": str(res.get("genome") or ""),
        "ok": bool(res.get("ok", True)),
        "coverage": _num(res.get("coverage")),
        "bp": _as_int(res.get("bp"), 0),
        "contigs": _as_int(res.get("contigs"), 0),
        "elapsed": _num(res.get("elapsed")),
        "layers_ok": layers_ok,
        "layers_omitted": layers_total - layers_ok,
        "layers_total": layers_total,
        "layers": layers,
        "omitted_layers": [layer["name"] for layer in layers if not layer["ok"]],
        "steps_done": steps_done,
        "steps_skipped": steps_skipped,
        "steps_error": steps_error,
        "steps_total": len(steps),
        "chain_ok": chain_ok,
    }


def _num(value: Any, default: float = 0.0) -> float:
    try:
        return float(value)
    except (TypeError, ValueError):
        return default


# ---------------------------------------------------------------------------
# Estado de sesión
# ---------------------------------------------------------------------------
_STATE_KEYS = {
    "annotate_step": 1,
    "annotate_source": "",
    "annotate_input": [],
    "annotate_options": {},
    "annotate_results": [],
    "annotate_errors": [],
    "annotate_finished": False,
    "annotate_show_result": False,
}


def _st():
    """``streamlit`` importado en tiempo de ejecución (el módulo no lo exige)."""
    import streamlit as st  # type: ignore

    return st


def _ensure(st, key: str, default: Any) -> Any:
    if key not in st.session_state:
        st.session_state[key] = default
    return st.session_state.get(key)


def _init_state(st) -> None:
    for key, default in _STATE_KEYS.items():
        _ensure(st, key, default)
    step = st.session_state.get("annotate_step")
    if step not in (1, 2, 3):
        st.session_state["annotate_step"] = 1


def _reset_callback() -> None:
    """«Empezar de nuevo»: borra todo el estado ``annotate_*`` (en callback)."""
    st = _st()
    for key in list(st.session_state.keys()):
        if str(key).startswith("annotate_"):
            del st.session_state[key]
    st.session_state["annotate_step"] = 1


def _change_files_callback() -> None:
    """«Cambiar archivos»: descarta la selección actual sin tocar las opciones."""
    st = _st()
    for key in ("annotate_input", "annotate_results", "annotate_errors",
                "annotate_finished", "annotate_show_result",
                "annotate_opts_ready", "annotate_preset_applied"):
        if key in st.session_state:
            del st.session_state[key]
    st.session_state["annotate_step"] = 1
    st.session_state["annotate_input"] = []


def _commit_inputs(st, inputs: list[tuple[str, bytes]], source: str) -> None:
    """Guarda los FASTA elegidos y avanza al paso 2."""
    st.session_state["annotate_input"] = [
        (str(name), bytes(data)) for name, data in inputs if data
    ]
    st.session_state["annotate_source"] = source
    st.session_state["annotate_results"] = []
    st.session_state["annotate_errors"] = []
    st.session_state["annotate_finished"] = False
    st.session_state["annotate_show_result"] = False
    for key in ("annotate_opts_ready", "annotate_preset_applied"):
        if key in st.session_state:
            del st.session_state[key]
    st.session_state["annotate_step"] = 2


# ---------------------------------------------------------------------------
# Paso 1 · Qué analizar
# ---------------------------------------------------------------------------
_MODE_LABELS = {
    "subida": "📤 Subir un FASTA",
    "demo": "🧬 Usar la demo incluida",
}


def _privacy_note(st) -> None:
    st.caption(tr("🔒 El FASTA se queda en tu equipo: no se sube a ningún "
                  "servicio externo."))


def _render_step1(st) -> None:
    st.markdown("**" + tr("Paso 1 · ¿Qué quieres analizar?") + "**")
    st.caption(tr("Puedes anotar un genoma o varios a la vez con las mismas "
                  "opciones."))

    if st.session_state.get("annotate_input"):
        inputs = st.session_state["annotate_input"]
        names = ", ".join(name for name, _ in inputs)
        st.info(tr("Archivos cargados ({n}): {names}").format(
            n=len(inputs), names=names))
        c1, c2 = st.columns(2)
        if c1.button("➡️ " + tr("Continuar con estos archivos"),
                     type="primary", key="annotate_resume"):
            st.session_state["annotate_step"] = 2
            st.rerun()
        c2.button("🔁 " + tr("Cambiar archivos"), key="annotate_change",
                  on_click=_change_files_callback)
        _privacy_note(st)
        return

    mode = _ensure(st, "annotate_mode", "subida")
    st.radio(
        tr("Origen del FASTA"),
        options=list(_MODE_LABELS),
        format_func=lambda value: tr(_MODE_LABELS[value]),
        key="annotate_mode",
        horizontal=True,
    )
    mode = st.session_state.get("annotate_mode", mode)

    if mode == "demo":
        paths = demo_files()
        if not paths:
            st.warning(tr("No hay FASTA de demostración en "
                          "webapp/samples/."))
            return
        names = [path.name for path in paths]
        _ensure(st, "annotate_demo_pick", names)
        st.multiselect(
            tr("Genomas de ejemplo"),
            options=names,
            key="annotate_demo_pick",
            help=tr("Se analizan los genomas de demostración incluidos en el "
                    "paquete; no se descarga nada."),
        )
        st.caption(tr("Genomas de ejemplo: {names}").format(
            names=", ".join(names)))
        _privacy_note(st)
        chosen = st.session_state.get("annotate_demo_pick") or []
        if st.button("➡️ " + tr("Continuar"), type="primary",
                     key="annotate_next1_demo", disabled=not chosen):
            selected = [path for path in paths if path.name in set(chosen)]
            inputs = [(path.name, path.read_bytes()) for path in selected]
            inputs = [(name, data) for name, data in inputs if data]
            if not inputs:
                st.error(tr("No hay ningún FASTA de ejemplo seleccionado."))
                return
            _commit_inputs(st, inputs, "demo")
            st.rerun()
        return

    files = st.file_uploader(
        tr("Subir FASTA"),
        type=list(FASTA_TYPES),
        accept_multiple_files=True,
        key="annotate_files",
        help=tr("Formatos: {types}. Se acepta gzip.").format(
            types=", ".join(FASTA_TYPES)),
    )
    _privacy_note(st)
    if st.button("➡️ " + tr("Continuar"), type="primary", key="annotate_next1",
                 disabled=not files):
        inputs: list[tuple[str, bytes]] = []
        for uploaded in files or []:
            try:
                data = uploaded.read()
            except Exception as exc:  # noqa: BLE001 - lectura del navegador
                st.error(tr("No se pudo leer {name}: {error}").format(
                    name=getattr(uploaded, "name", "?"), error=exc))
                continue
            if data:
                inputs.append((getattr(uploaded, "name", "fasta.fna"), data))
        if not inputs:
            st.error(tr("Sube al menos un FASTA con contenido."))
            return
        _commit_inputs(st, inputs, "subida")
        st.rerun()


# ---------------------------------------------------------------------------
# Paso 2 · Con cuánta profundidad
# ---------------------------------------------------------------------------
_LABELS_ANNOTATION = (
    ("cds", "Genes codificantes (CDS)"),
    ("trna", "tRNA"),
    ("rrna", "rRNA"),
    ("ghost", "ORFs en regiones no anotadas"),
    ("deserts", "Desiertos de anotación"),
    ("esm", "Puntuar con ESM-2"),
)
_LABELS_LAYERS = (
    ("ncrna", "ncRNA"),
    ("taxonomy", "Taxonomía"),
    ("functional", "Anotación funcional"),
    ("domains", "Dominios"),
    ("context", "Contexto C"),
    ("structural_b", "Estado estructural B"),
    ("structural_b_filters", "Filtros estructurales"),
    ("complexes", "Complejos"),
    ("regulation", "Regulación putativa"),
    ("membrane", "Membrana y transporte"),
    ("oric", "oriC"),
)
_TOOL_OPTION = {
    "cds": "pyrodigal",
    "trna": "trna",
    "rrna": "rrna",
    "esm": "esm",
}


def _preset_label(name: str) -> str:
    return tr(persona.PRESET_LABELS.get(name, name))


def _preset_description(name: str) -> str:
    if name == "completo":
        return tr("Más lento: activa todas las capas, incluido el "
                  "metabolismo.")
    if name == "personalizado":
        return tr("Elige las capas y parámetros a mano.")
    return tr("Rápido: anotación base y capas principales, sin metabolismo.")


def _on_preset_change() -> None:
    """Callback del preset: vuelca sus valores en las casillas del perfil."""
    st = _st()
    name = st.session_state.get("annotate_preset_radio")
    if name not in persona.PRESETS:
        return
    base = persona.preset(name)
    for key in BOOL_OPTIONS:
        st.session_state[f"annotate_opt_{key}"] = _as_bool(base.get(key))
    for key in INT_OPTIONS:
        st.session_state[f"annotate_opt_{key}"] = _as_int(
            base.get(key), INT_DEFAULTS[key])
    st.session_state["annotate_preset_applied"] = name


def _on_option_change() -> None:
    """Cualquier casilla o parámetro manual convierte el preset en personalizado."""
    st = _st()
    st.session_state["annotate_preset_radio"] = "personalizado"


def _ensure_research_state(st) -> None:
    """Inicializa las casillas de Investigación a partir del preset activo."""
    ready = st.session_state.get("annotate_opts_ready")
    keys = [f"annotate_opt_{key}" for key in (*BOOL_OPTIONS, *INT_OPTIONS)]
    complete = all(key in st.session_state for key in keys)
    if ready and complete and "annotate_derived_chain" in st.session_state:
        return
    applied = str(st.session_state.get("annotate_preset_radio") or "guiado")
    if applied not in persona.PRESETS:
        applied = "guiado"
    base = options_for("investigacion", applied)
    # Análisis nuevo: las casillas vuelven al preset (no se arrastran valores
    # de la anotación anterior). ``_commit_inputs`` borra ``opts_ready``.
    for key in BOOL_OPTIONS:
        st.session_state[f"annotate_opt_{key}"] = _as_bool(base.get(key))
    for key in INT_OPTIONS:
        st.session_state[f"annotate_opt_{key}"] = _as_int(
            base.get(key), INT_DEFAULTS[key])
    _ensure(st, "annotate_derived_chain", True)
    st.session_state["annotate_preset_radio"] = applied
    st.session_state["annotate_preset_applied"] = applied
    st.session_state["annotate_opts_ready"] = True


def _option_checkbox(st, key: str, label: str, tools: Mapping | None = None) -> None:
    tool = _TOOL_OPTION.get(key)
    disabled = bool(
        tool and isinstance(tools, Mapping) and tools.get(tool) is False)
    st.checkbox(tr(label), key=f"annotate_opt_{key}",
                on_change=_on_option_change, disabled=disabled,
                help=tr("Esta herramienta no está instalada; el pipeline la "
                        "omitirá con motivo.") if disabled else None)


def _tools_note(st, tools: Mapping | None) -> None:
    if not isinstance(tools, Mapping) or not tools:
        return
    missing = [name for name in ("pyrodigal", "trna", "rrna", "esm", "diamond")
               if tools.get(name) is False]
    if missing:
        st.caption(tr("Herramientas no disponibles: {names}. Las capas que las "
                      "necesitan se omiten con motivo; no bloquean el "
                      "análisis.").format(names=", ".join(missing)))


def _student_preset(st) -> str:
    value = str(st.session_state.get("annotate_preset_student") or "guiado")
    return value if value in _PRESETS_STUDENT else "guiado"


def _render_step2_student(st, tools: Mapping | None) -> None:
    st.markdown("**" + tr("Paso 2 · ¿Con cuánta profundidad?") + "**")
    st.caption(tr("Con el perfil Estudiante no hay parámetros: elige la "
                  "profundidad y el resto se aplica solo."))
    _ensure(st, "annotate_preset_student", "guiado")
    st.radio(
        tr("Profundidad del análisis"),
        options=list(_PRESETS_STUDENT),
        format_func=_preset_label,
        key="annotate_preset_student",
    )
    st.caption(_preset_description(_student_preset(st)))
    _tools_note(st, tools)


def _render_step2_research(st, tools: Mapping | None) -> None:
    st.markdown("**" + tr("Paso 2 · ¿Con cuánta profundidad?") + "**")
    st.caption(tr("El preset cambia las casillas; después puedes ajustarlas y "
                  "el análisis pasa a «personalizado»."))
    _ensure_research_state(st)
    st.radio(
        tr("Preset de profundidad"),
        options=list(_PRESETS_RESEARCH),
        format_func=_preset_label,
        key="annotate_preset_radio",
        on_change=_on_preset_change,
    )
    st.caption(_preset_description(
        str(st.session_state.get("annotate_preset_radio") or "guiado")))

    left, right = st.columns(2)
    with left:
        st.markdown("**" + tr("Anotación") + "**")
        for key, label in _LABELS_ANNOTATION:
            _option_checkbox(st, key, label, tools)
        st.markdown("**" + tr("Metabolismo") + "**")
        _option_checkbox(st, "metabolic", "Red metabólica y brechas", tools)
        st.caption(tr("El metabolismo es más lento y solo tiene sentido con "
                      "proteínas anotadas."))
    with right:
        st.markdown("**" + tr("Capas") + "**")
        for key, label in _LABELS_LAYERS:
            _option_checkbox(st, key, label, tools)

    with st.expander("⚙️ " + tr("Parámetros"), expanded=False):
        c1, c2, c3 = st.columns(3)
        with c1:
            st.number_input(
                tr("Longitud mínima de región (nt)"),
                min_value=30, max_value=5000, step=10,
                key="annotate_opt_min_region_len",
                on_change=_on_option_change,
            )
        with c2:
            st.number_input(
                tr("Longitud mínima de ORF (aa)"),
                min_value=20, max_value=500, step=5,
                key="annotate_opt_min_aa",
                on_change=_on_option_change,
            )
        with c3:
            st.number_input(
                tr("Puntuar con ESM los N mejores (0 = todos)"),
                min_value=0, max_value=2000, step=10,
                key="annotate_opt_esm_top",
                on_change=_on_option_change,
            )
        st.checkbox(
            tr("Ejecutar los módulos derivados después de anotar"),
            key="annotate_derived_chain",
            help=tr("Coste, ncRNA-GO, GO MF/CC, GO BP, etiquetas y sigma. Si "
                    "una dependencia falla, los siguientes se omiten con "
                    "motivo."),
        )
    _tools_note(st, tools)


def _current_options(st, profile: str) -> dict[str, Any]:
    """Opciones finales del paso 2 según el perfil activo."""
    if profile == "estudiante":
        return options_for("estudiante", _student_preset(st))
    overrides: dict[str, Any] = {
        key: bool(st.session_state.get(f"annotate_opt_{key}"))
        for key in BOOL_OPTIONS
    }
    for key in INT_OPTIONS:
        overrides[key] = _as_int(st.session_state.get(f"annotate_opt_{key}"),
                                  INT_DEFAULTS[key])
    preset = str(st.session_state.get("annotate_preset_radio") or "guiado")
    opts = options_for("investigacion", preset, overrides)
    opts["derived_chain"] = bool(
        st.session_state.get("annotate_derived_chain", True))
    return opts


def _render_step2(st, tools: Mapping | None) -> None:
    profile = persona.get_profile()
    if profile == "estudiante":
        _render_step2_student(st, tools)
    else:
        _render_step2_research(st, tools)

    st.divider()
    c1, c2, _ = st.columns([1, 1, 3])
    if c1.button("⬅️ " + tr("Volver"), key="annotate_back2"):
        st.session_state["annotate_step"] = 1
        st.rerun()
    if c2.button("🔬 " + tr("Analizar"), type="primary", key="annotate_run"):
        st.session_state["annotate_options"] = _current_options(st, profile)
        st.session_state["annotate_results"] = []
        st.session_state["annotate_errors"] = []
        st.session_state["annotate_finished"] = False
        st.session_state["annotate_show_result"] = False
        st.session_state["annotate_step"] = 3
        st.rerun()


# ---------------------------------------------------------------------------
# Paso 3 · Progreso y ejecución
# ---------------------------------------------------------------------------
def _open_context(res: Mapping[str, Any], run: Mapping[str, Any] | None,
                  staging_dir: Path, st) -> None:
    """Abre «Mi genoma» con el resultado y lo deja en session_state."""
    genome = str(res.get("genome") or "")
    origin = "demo" if genome == "demo" else "subida"
    run_id = str((run or {}).get("id") or "")
    try:
        context.set_context(
            genome,
            origin=origin,
            data_root=str(staging_dir),
            label=str(res.get("name") or ""),
            run_id=run_id,
        )
    except Exception as exc:  # noqa: BLE001 - el contexto no tumba el resultado
        st.session_state["annotate_context_error"] = (
            f"{type(exc).__name__}: {exc}")
    st.session_state["last_annotation_result"] = res
    st.session_state["last_annotation_run"] = dict(run) if isinstance(run, Mapping) else run


def _record_run(res: Mapping[str, Any], *, profile: str, elapsed: float,
                out_root: Path, staging_dir: Path) -> dict[str, Any] | None:
    """Registra la corrida si ``runs`` está disponible; nunca falla."""
    if runs_registry is None:
        return None
    try:
        value = runs_registry.record_annotation_run(
            res,
            profile=profile,
            elapsed=elapsed,
            out_root=str(out_root),
            report_md=str(res.get("report_md") or ""),
            data_root=str(staging_dir),
        )
    except TypeError:  # API antigua/simplificada
        try:
            value = runs_registry.record_annotation_run(
                res, profile=profile, elapsed=elapsed)
        except Exception:  # noqa: BLE001 - registro opcional
            return None
    except Exception:  # noqa: BLE001 - registro opcional
        return None
    return dict(value) if isinstance(value, Mapping) else None


def _run_one(st, name: str, data: bytes, opts: Mapping[str, Any],
             data_root: Path, out_root: Path, profile: str,
             position: tuple[int, int], status) -> tuple[dict[str, Any], dict[str, Any] | None]:
    """Anota un FASTA y devuelve ``(res, run)``; no lanza por el pipeline."""
    index, total = position
    status.write(f"🧬 {name} ({index}/{total}): "
                 + tr("anotación y capas…"))
    started = time.perf_counter()
    try:
        res = pipeline_adapter.run_in_memory(
            name, data, Path(out_root), Path(data_root), dict(opts),
            threads=THREADS)
    except Exception as exc:  # noqa: BLE001 - FASTA inválido o capa base rota
        reason = f"{type(exc).__name__}: {exc}"
        return ({"ok": False, "name": name, "genome": _safe_genome({"name": name}),
                 "status": "error", "error": reason, "reason": reason,
                 "elapsed": round(time.perf_counter() - started, 2)}, None)
    if not isinstance(res, dict):
        reason = tr("resultado inválido del pipeline: {type}").format(
            type=type(res).__name__)
        return ({"ok": False, "name": name, "genome": _safe_genome({"name": name}),
                 "status": "error", "error": reason, "reason": reason,
                 "elapsed": round(time.perf_counter() - started, 2)}, None)

    elapsed = _num(res.get("elapsed")) or round(time.perf_counter() - started, 2)
    res["elapsed"] = elapsed
    if not res.get("ok"):
        return res, None

    report: dict[str, Any] | None = None
    if _as_bool(opts.get("derived_chain"), True):
        status.write("🧩 " + tr("Módulos derivados…"))
        try:
            report = module_pipeline.run_chain(
                res, Path(data_root), Path(out_root),
                include_metabolism=_as_bool(opts.get("metabolic")))
        except Exception as exc:  # noqa: BLE001 - la cadena es opcional
            report = {"ok": False, "steps": [],
                      "error": f"{type(exc).__name__}: {exc}"}
            status.write("⚠️ " + tr("Módulos derivados: {error}").format(
                error=exc))
    res["module_chain"] = report

    try:
        staging_dir = persist_staged(res, report, Path(data_root),
                                     Path(out_root))
    except Exception as exc:  # noqa: BLE001 - sin staging no hay contexto
        reason = f"{type(exc).__name__}: {exc}"
        res["ok"] = False
        res["status"] = "error"
        res["error"] = reason
        res["reason"] = reason
        return res, None

    res["staging"] = str(staging_dir)
    run = _record_run(res, profile=profile, elapsed=elapsed,
                      out_root=Path(out_root), staging_dir=staging_dir)
    summary = progress_summary(res, report)
    status.write(
        f"✅ {name}: {summary['coverage'] * 100:.1f} % · "
        f"{summary['layers_ok']} " + tr("capas ok") + " · "
        f"{summary['layers_omitted']} " + tr("omitidas"))
    if run and run.get("id"):
        status.write(tr("Corrida guardada: {id}").format(id=run["id"]))
    return res, run


def _run_annotations(st, inputs: list[tuple[str, bytes]],
                     opts: Mapping[str, Any], data_root: Path,
                     out_root: Path) -> tuple[list[dict[str, Any]], list[str]]:
    """Ejecuta todos los FASTA y devuelve ``(resultados, errores)``."""
    profile = persona.get_profile()
    results: list[dict[str, Any]] = []
    errors: list[str] = []
    total = len(inputs)
    label = (tr("Anotando {n} FASTA…").format(n=total) if total > 1
             else tr("Anotando el FASTA…"))
    first_success: dict[str, Any] | None = None
    with st.status(label, expanded=True) as status:
        for index, (name, data) in enumerate(inputs, start=1):
            res, run = _run_one(st, name, data, opts, data_root, out_root,
                                profile, (index, total), status)
            results.append(res)
            if first_success is None and res.get("ok"):
                first_success = res
                _open_context(res, run, Path(str(res.get("staging") or "")), st)
            if not res.get("ok"):
                reason = str(res.get("error") or res.get("reason")
                             or res.get("status") or tr("error desconocido"))
                errors.append(f"{name}: {reason}")
                status.write(f"❌ {name}: {reason}")
            elif total > 1:
                status.write(tr("Siguiente genoma…"))
        ok_count = sum(1 for res in results if res.get("ok"))
        status.update(
            label=(tr("Anotación completa") if ok_count
                   else tr("La anotación falló")),
            state="complete" if ok_count else "error",
        )
    if runs_registry is None:
        st.session_state["annotate_run_warning"] = tr(
            "El registro de corridas no está disponible; el resultado no se "
            "guardará en Mis análisis.")
    return results, errors


def _render_failure(st) -> None:
    errors = st.session_state.get("annotate_errors") or []
    st.error(tr("No se pudo anotar ningún FASTA. Revisa el diagnóstico y "
                "reintenta."))
    for message in errors:
        st.error("· " + str(message))
    st.caption(tr("Puedes volver al paso 2 para cambiar opciones o reintentar "
                  "con los mismos archivos."))


def _render_result_summary(st, res: Mapping[str, Any]) -> None:
    summary = progress_summary(dict(res), res.get("module_chain"))
    cols = st.columns(4)
    cols[0].metric(tr("Genoma"), summary["genome"] or "—")
    cols[1].metric(tr("Cobertura anotada"),
                   f"{summary['coverage'] * 100:.1f} %")
    cols[2].metric(tr("Capas ok"), summary["layers_ok"])
    cols[3].metric(tr("Capas omitidas"), summary["layers_omitted"])
    details = tr("Genoma de {bp:,} pb · {contigs} contig(s) · {elapsed:.1f} s").format(
        bp=summary["bp"], contigs=summary["contigs"], elapsed=summary["elapsed"])
    st.caption(details)
    if summary["steps_total"]:
        st.caption(tr("Módulos derivados: {done} ejecutados · {skipped} "
                      "omitidos · {error} con error.").format(
            done=summary["steps_done"], skipped=summary["steps_skipped"],
            error=summary["steps_error"]))
    if summary["omitted_layers"]:
        st.caption(tr("Capas omitidas: {names}").format(
            names=", ".join(summary["omitted_layers"])))
    if res.get("staging"):
        st.caption(tr("Datos del genoma: {path}").format(
            path=res.get("staging")))
    if st.session_state.get("annotate_run_warning"):
        st.caption(st.session_state["annotate_run_warning"])
    if st.session_state.get("annotate_context_error"):
        st.caption(st.session_state["annotate_context_error"])


def _navigate_to(st, navigate: Callable[[str], Any] | None, page: str) -> None:
    """Navega a otra página del shell (``navigate`` o respaldo por sesión)."""
    if callable(navigate):
        navigate(page)
        st.rerun()
        return
    st.session_state["mode_key"] = page
    st.session_state["nav_page"] = page
    try:
        st.query_params["modo"] = page
    except Exception:  # noqa: BLE001 - sin query params
        pass
    st.rerun()


def _render_actions(st, navigate: Callable[[str], Any] | None,
                    has_success: bool) -> None:
    """Acciones del final del wizard (máximo 4 visibles)."""
    c1, c2, c3, c4 = st.columns(4)
    if has_success:
        if c1.button("🔎 " + tr("Ver resultado"), type="primary",
                     key="annotate_view_result"):
            st.session_state["annotate_show_result"] = True
            st.rerun()
    if c2.button("📋 " + tr("Ir al resumen"), key="annotate_go_summary"):
        _navigate_to(st, navigate, "resumen")
    if not has_success and c2.button("🔁 " + tr("Reintentar"),
                                     key="annotate_retry", type="primary"):
        st.session_state["annotate_finished"] = False
        st.session_state["annotate_results"] = []
        st.session_state["annotate_errors"] = []
        st.session_state["annotate_show_result"] = False
        st.rerun()
    if c3.button("⬅️ " + tr("Volver al paso 2"), key="annotate_back3"):
        st.session_state["annotate_step"] = 2
        st.session_state["annotate_finished"] = False
        st.rerun()
    c4.button("🧹 " + tr("Empezar de nuevo"), key="annotate_restart",
              on_click=_reset_callback)


def _render_step3(st, data_root: Path, out_root: Path,
                  navigate: Callable[[str], Any] | None) -> dict[str, Any] | None:
    st.markdown("**" + tr("Paso 3 · Progreso") + "**")
    inputs: list[tuple[str, bytes]] = list(
        st.session_state.get("annotate_input") or [])
    opts = dict(st.session_state.get("annotate_options") or {})
    if not inputs:
        st.warning(tr("No hay ningún FASTA cargado. Vuelve al paso 1."))
        if st.button("⬅️ " + tr("Volver al paso 1"), key="annotate_back3_empty"):
            st.session_state["annotate_step"] = 1
            st.rerun()
        return None

    if not st.session_state.get("annotate_finished"):
        results, errors = _run_annotations(st, inputs, opts, data_root,
                                           out_root)
        st.session_state["annotate_results"] = results
        st.session_state["annotate_errors"] = errors
        st.session_state["annotate_finished"] = True
        st.session_state["annotate_show_result"] = any(
            res.get("ok") for res in results)

    results = list(st.session_state.get("annotate_results") or [])
    success = next((res for res in results if res.get("ok")), None)
    if success is None:
        _render_failure(st)
        _render_actions(st, navigate, has_success=False)
        return None

    st.success(tr("{n} genoma(s) anotado(s) correctamente.").format(
        n=sum(1 for res in results if res.get("ok"))))
    for res in results:
        if res.get("ok"):
            _render_result_summary(st, res)
        else:
            reason = str(res.get("error") or res.get("reason")
                         or res.get("status") or tr("error desconocido"))
            st.error(f"**{res.get('name') or res.get('genome') or '?'}**: "
                     f"{reason}")
    st.divider()
    _render_actions(st, navigate, has_success=True)
    if st.session_state.get("annotate_show_result", True):
        return success
    return None


# ---------------------------------------------------------------------------
# API pública
# ---------------------------------------------------------------------------
def render(data_root: Path | str, out_root: Path | str, *,
           navigate: Callable[[str], Any] | None = None,
           tools: Mapping[str, Any] | None = None) -> dict[str, Any] | None:
    """Dibuja el wizard de 3 pasos y devuelve el resultado a mostrar.

    ``navigate`` recibe la clave de página del shell (p. ej. ``"resumen"``);
    ``tools`` es el diccionario de herramientas disponibles del arranque
    (``pyrodigal``/``trna``/``rrna``/``esm``/``diamond``) y solo desactiva
    casillas y muestra avisos: no altera la ciencia.

    Con varios FASTA se procesan todos y se devuelve el **primer resultado
    correcto** (el contexto «Mi genoma» también se abre con ese primero); si
    ninguno funciona devuelve ``None`` y la página muestra el diagnóstico.
    """
    st = _st()
    data_root = Path(data_root)
    out_root = Path(out_root)
    _init_state(st)

    step = int(st.session_state.get("annotate_step") or 1)
    st.subheader("🚀 " + tr("Analizar FASTA"))
    st.caption(tr("Tres pasos: elige el FASTA, decide la profundidad y anota. "
                  "La evidencia y el informe quedan en Mi genoma y en Mis "
                  "análisis."))
    _render_step_bar(st, step)

    if step == 1:
        _render_step1(st)
        return None
    if step == 2:
        _render_step2(st, tools)
        return None
    return _render_step3(st, data_root, out_root, navigate)


def _render_step_bar(st, step: int) -> None:
    labels = (tr("Elegir FASTA"), tr("Profundidad"), tr("Progreso"))
    cols = st.columns(3)
    for index, (column, label) in enumerate(zip(cols, labels), start=1):
        with column:
            if index < step:
                st.markdown(f"✅ **{index}.** {label}")
            elif index == step:
                st.markdown(f"🔵 **{index}.** {label}")
            else:
                st.markdown(f"◻️ {index}. {label}")
    st.progress(min(1.0, (step - 1) / 2.0))


__all__ = [
    "BOOL_OPTIONS", "DEMO_NAMES", "FASTA_TYPES", "INT_OPTIONS", "THREADS",
    "demo_files", "options_for", "persist_staged", "progress_summary",
    "render",
]
