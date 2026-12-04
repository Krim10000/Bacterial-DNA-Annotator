"""Página **Sistema → Estado**: diagnóstico e instalación guiada.

Es la versión de página completa de lo que ``webapp.onboarding`` ya muestra en
un expander dentro de Anotar. Aquí no hay ciencia: se ejecuta el doctor
(``webapp.doctor``), se agrupa el resultado por categoría y se ofrecen las dos
acciones de primera vez (descargar datos ~220 MB o instalar los paneles
incluidos sin red), los comandos ``sudo`` **como texto** y los enlaces a la guía
de instalación.

Reglas:

- La app **nunca** ejecuta ``sudo`` interactivo; el botón de reparación usa
  ``webapp.repair`` (pip + paneles, sin sudo). Las herramientas del sistema se
  pueden intentar con ``sudo -n`` solo si el usuario lo pide y hay permiso.
- ``run_setup`` corre en un subproceso y nunca lanza: el resultado (código y
  últimas líneas) se muestra tal cual.
- El diagnóstico se cachea en ``st.session_state`` y «🔄 Volver a comprobar»
  borra ``_doctor_summary`` (y las claves propias) para forzarlo.
- Si falta ``webapp.doctor`` o ``webapp.onboarding``, la página avisa y los
  helpers puros siguen funcionando.

Streamlit, ``webapp.doctor`` y ``webapp.onboarding`` se importan de forma
perezosa; ``webapp.runs`` se consulta también en el render (a través de
``webapp.home``, que tolera que no exista). Importar este módulo no arranca la
app ni ejecuta comprobaciones. Import dual paquete/plano y textos con ``tr()``.
"""
from __future__ import annotations

from typing import Any

try:  # paquete (webapp.status_view)
    from .i18n import tr
except ImportError:  # ejecución con webapp/ en sys.path (app.py)
    from i18n import tr  # type: ignore

TITLE = "🩺 Estado del sistema"
INTRO = (
    "Diagnóstico de la instalación: paquetes, herramientas, datos, paneles y "
    "carpetas. Nada se descarga sin pulsar un botón y la app funciona aunque "
    "falten recursos opcionales: las capas que no se pueden calcular quedan "
    "omitidas con su motivo."
)
DATA_TITLE = "💾 Datos y paneles"
DATA_NOTE = (
    "Los datos de la primera vez (Swiss-Prot, Rhea y el modelo ORCA, ~220 MB) "
    "se descargan por red. Los paneles incluidos se instalan sin red."
)
DOWNLOAD_LABEL = "⬇️ Descargar datos (~220 MB)"
CONFIRM_DOWNLOAD_LABEL = "Entiendo que descarga ~220 MB y requiere red"
PANELS_LABEL = "Instalar paneles incluidos (sin red)"
CATALOG_LABEL = "⬇️ Descargar catálogo NCBI (400 FASTA, solo Linux)"
CONFIRM_CATALOG_LABEL = ("Entiendo que descarga >20 GB, tarda horas y que los "
                          "datos de terceros no se redistribuyen")
CATALOG_NOTE = (
    "Descarga el catálogo NCBI de 400 genomas y sus FASTA en `data/` "
    "(>20 GB). **Solo Linux por ahora**; en macOS/Windows usa Docker con un "
    "volumen para `data/`. Después hay que anotar el catálogo (botón de "
    "anotación) y derivar capas. No se redistribuye: cada usuario lo descarga "
    "en su equipo y acepta las condiciones de NCBI."
)
KEGG_LABEL = "⬇️ Descargar catálogo KEGG (~194 rutas)"
KEGG_NOTE = (
    "Descarga una vez el catálogo de rutas KEGG desde la API pública "
    "(~194 rutas). Uso académico; se guarda en `data/kegg/`."
)
ROW_REPAIR_KEY = "status_repair_row"
ROW_REPAIR_TITLE = "🔧 Reparar comprobaciones una a una"
ROW_REPAIR_NOTE = (
    "Cada botón ejecuta solo el arreglo de esa fila. Si usa sudo, se intenta "
    "con `sudo -n`; si el sistema pide contraseña, el resultado muestra el "
    "comando para ejecutar en una terminal."
)
MODEL_DOWNLOAD_LABEL = "⬇️ Configurar LMetalSite completo (~11,3 GB)"
CONFIRM_MODEL_DOWNLOAD_LABEL = ("Entiendo que descarga ~11,3 GB, crea un "
                                "entorno Python 3.8 y tarda varios minutos")
MODEL_DOWNLOAD_NOTE = (
    "Abre una terminal y ejecuta "
    "`scripts/structure/run_lmetalsite.sh --bootstrap`: clona el repo oficial, "
    "crea el entorno Python 3.8 e instala los pesos ProtT5-XL (~11,3 GB). "
    "El modelo no se redistribuye; queda en `.scratch/` fuera de git. "
    "Necesita `git`, `uv` y red."
)
REPAIR_TITLE = "🔧 Reparar instalación"
REPAIR_LABEL = "🔧 Reparar paquetes y paneles"
REPAIR_NOTE = (
    "Ejecuta `python -m webapp.repair`: instala en el venv actual los paquetes "
    "Python que falten e instala los paneles incluidos (sin red). No usa sudo "
    "ni descarga los datos grandes del catálogo."
)
REPAIR_TOOLS_LABEL = "Intentar también herramientas del sistema (sudo -n)"
REPAIR_TOOLS_NOTE = (
    "Solo funciona si sudo no pide contraseña; si no, el resultado mostrará "
    "los comandos para ejecutar en una terminal."
)
RECHECK_LABEL = "🔄 Volver a comprobar"
TOOLS_TITLE = "🧰 Herramientas del sistema"
TOOLS_NOTE = (
    "La app no pide contraseñas. Puedes intentar la instalación con "
    "«Intentar también herramientas del sistema (sudo -n)» arriba; si sudo "
    "pide contraseña, copia estos comandos en una terminal y vuelve a "
    "comprobar."
)
INSTALL_DOCS_URL = (
    "https://github.com/Krim10000/Bacterial-DNA-Annotator/blob/main/"
    "dna_poc/docs/INSTALL.md"
)
INSTALL_DOCKER_URL = (
    "https://github.com/Krim10000/Bacterial-DNA-Annotator/blob/main/"
    "dna_poc/docs/INSTALL_DOCKER.md"
)
OPTIONAL_NOTE = (
    "Sin datos ni herramientas opcionales la app sigue funcionando: la "
    "anotación base (genes, tRNA, rRNA) no necesita red, y cada capa omitida "
    "explica por qué y cómo activarla."
)
RECHECK_NOTE = (
    "El diagnóstico se guarda durante la sesión para no repetirlo en cada "
    "rerun; «Volver a comprobar» lo vuelve a ejecutar."
)
SETUP_COMMAND = "bash install.sh --with-tools"
CATEGORY_FALLBACK = "Otros"
RECENT_TITLE = "🗂️ Análisis recientes"
NO_RUNS = "Todavía no hay corridas registradas."

#: Claves de sesión (``_doctor_summary`` es compartida con el shell).
SUMMARY_KEY = "_doctor_summary"
CHECKS_KEY = "_status_checks"
SETUP_KEY = "_status_setup"

#: Orden de categorías del doctor (respaldo si no se puede importar).
CATEGORY_ORDER = (
    "Entorno",
    "Paquetes Python",
    "Anotación",
    "Estructura",
    "Benchmark",
    "Auditorías",
    "Datos",
    "Paneles",
    "Scripts",
    "Directorios",
    "Sistema",
)

#: Estado de doctor → icono (respaldo local; no importa ``doctor``).
ICONS = {
    "ok": "✅",
    "warn": "⚠️",
    "optional": "⏭️",
    "missing": "❌",
    "error": "❌",
}
#: Estado de doctor → etiqueta corta (el icono nunca va solo).
STATUS_LABELS = {
    "ok": "correcto",
    "warn": "aviso",
    "optional": "opcional",
    "missing": "falta",
    "error": "error",
}


# ---------------------------------------------------------------------------
# Acceso tolerante (dict u objeto)
# ---------------------------------------------------------------------------
def _field(obj: Any, name: str, default: Any = "") -> Any:
    """Lee un campo de un dict o de un objeto, sin lanzar."""
    if isinstance(obj, dict):
        return obj.get(name, default)
    return getattr(obj, name, default)


def _text(value: Any) -> str:
    return "" if value is None else str(value).strip()


def _count(value: Any) -> int:
    """Cuenta entera de un valor de resumen (tolera listas/valores raros)."""
    if isinstance(value, bool):
        return 0
    if isinstance(value, int):
        return value
    if isinstance(value, (list, tuple, set)):
        return len(value)
    try:
        return int(value or 0)
    except (TypeError, ValueError):
        return 0


# ---------------------------------------------------------------------------
# Helpers puros
# ---------------------------------------------------------------------------
def status_rows(checks: Any) -> list[dict[str, Any]]:
    """Filas de la tabla de estado a partir de ``Check`` (o dicts).

    Es el mismo contrato que ``onboarding.status_rows``: ``category``,
    ``status``, ``icon``, ``label``, ``detail``, ``fix``, ``required``. Una
    lista vacía o ``None`` devuelve ``[]``; nunca lanza.
    """
    if not isinstance(checks, (list, tuple)):
        return []
    rows: list[dict[str, Any]] = []
    for check in checks:
        if check is None:
            continue
        status = _text(_field(check, "status", "")).lower()
        rows.append({
            "category": _text(_field(check, "category", "")),
            "status": status,
            "icon": ICONS.get(status, "⚠️"),
            "label": _text(_field(check, "label", "")),
            "detail": _text(_field(check, "detail", "")),
            "fix": _text(_field(check, "fix", "")),
            "required": bool(_field(check, "required", False)),
        })
    return rows


def summary_from_checks(checks: Any) -> dict[str, Any]:
    """Resumen local ``{ok, missing, warn, optional, error, total,
    required_missing}`` si ``doctor.summary`` no está disponible."""
    counts = {status: 0 for status in ICONS}
    for check in checks if isinstance(checks, (list, tuple)) else []:
        if check is None:
            continue
        status = _text(_field(check, "status", "")).lower()
        if status in counts:
            counts[status] += 1
        else:
            counts["error"] += 1
    total = sum(counts.values())
    required_missing = sum(
        1 for check in (checks if isinstance(checks, (list, tuple)) else [])
        if check is not None
        and bool(_field(check, "required", False))
        and _text(_field(check, "status", "")).lower() == "missing"
    )
    return {**counts, "total": total, "required_missing": required_missing}


def group_rows(rows: Any) -> list[tuple[str, list[dict[str, Any]]]]:
    """Agrupa filas por categoría en el orden del doctor; extras al final."""
    if not isinstance(rows, (list, tuple)):
        return []
    grouped: dict[str, list[dict[str, Any]]] = {name: [] for name in CATEGORY_ORDER}
    extra: dict[str, list[dict[str, Any]]] = {}
    for row in rows:
        if not isinstance(row, dict):
            continue
        category = _text(row.get("category"))
        bucket = grouped.get(category)
        if bucket is None:
            extra.setdefault(category, []).append(row)
        else:
            bucket.append(row)
    result: list[tuple[str, list[dict[str, Any]]]] = [
        (category, grouped[category])
        for category in CATEGORY_ORDER if grouped[category]
    ]
    result.extend((category, extra[category]) for category in sorted(extra))
    return result


def sudo_lines(checks: Any = None) -> list[str]:
    """Comandos de instalación de herramientas (solo texto, nunca se ejecutan).

    Empieza por ``bash install.sh --with-tools`` y añade los arreglos ``sudo``
    que propone el doctor, sin repetirlos.
    """
    lines = [SETUP_COMMAND]
    for check in checks if isinstance(checks, (list, tuple)) else []:
        if check is None:
            continue
        fix = _text(_field(check, "fix", ""))
        if fix.startswith("sudo ") and fix not in lines:
            lines.append(fix)
    return lines


def tail_lines(text: Any, limit: int = 20) -> str:
    """Últimas ``limit`` líneas no vacías de la salida de un comando."""
    lines = [line.strip() for line in _text(text).splitlines() if line.strip()]
    if not lines:
        return ""
    return "\n".join(lines[-max(int(limit), 1):])


# ---------------------------------------------------------------------------
# Imports perezosos
# ---------------------------------------------------------------------------
def _streamlit() -> Any:
    import streamlit as st  # noqa: PLC0415 - solo dentro de la app

    return st


def _load_doctor() -> Any:
    """``webapp.doctor`` o ``doctor``; ``None`` si no está disponible."""
    try:
        if __package__:
            from . import doctor  # noqa: PLC0415
        else:
            import doctor  # type: ignore  # noqa: PLC0415
        return doctor
    except Exception:  # noqa: BLE001 - el doctor es opcional
        return None


def _load_onboarding() -> Any:
    """``webapp.onboarding`` o ``onboarding``; ``None`` si no está."""
    try:
        if __package__:
            from . import onboarding  # noqa: PLC0415
        else:
            import onboarding  # type: ignore  # noqa: PLC0415
        return onboarding
    except Exception:  # noqa: BLE001 - onboarding es opcional
        return None


def _load_recent_runs(out_root: Any, limit: int = 3) -> list[dict[str, Any]]:
    """Corridas recientes vía ``webapp.home`` (que tolera que falte ``runs``)."""
    try:
        if __package__:
            from .home import recent_runs  # noqa: PLC0415
        else:
            from home import recent_runs  # type: ignore  # noqa: PLC0415
        return recent_runs(out_root, limit=limit)
    except Exception:  # noqa: BLE001 - las corridas son opcionales
        return []


# ---------------------------------------------------------------------------
# Diagnóstico (caché de sesión)
# ---------------------------------------------------------------------------
def _ensure_checks(st: Any, doctor: Any, data_root: Any,
                   out_root: Any) -> list[Any]:
    cached = st.session_state.get(CHECKS_KEY)
    if isinstance(cached, list):
        return cached
    checks: list[Any] = []
    if doctor is not None:
        try:
            checks = list(doctor.run_checks(data_root, out_root))
        except Exception as exc:  # noqa: BLE001 - se avisa, no se cae
            st.warning(
                tr("No se pudo ejecutar el diagnóstico:")
                + f" {type(exc).__name__}: {exc}")
    st.session_state[CHECKS_KEY] = checks
    return checks


def _ensure_summary(st: Any, doctor: Any, checks: list[Any]) -> dict[str, Any]:
    cached = st.session_state.get(SUMMARY_KEY)
    if isinstance(cached, dict) and cached:
        return cached
    value: Any = None
    if doctor is not None:
        try:
            value = doctor.summary(checks)
        except Exception:  # noqa: BLE001
            value = None
    if not isinstance(value, dict):
        value = summary_from_checks(checks)
    st.session_state[SUMMARY_KEY] = value
    return value


def _run_setup(onboarding: Any, data_root: Any, *,
               panels: bool) -> dict[str, Any]:
    """Ejecuta ``onboarding.run_setup`` adaptándose a su firma real."""
    if onboarding is None:
        return {
            "ok": False,
            "code": None,
            "output": tr("El instalador guiado no está disponible en esta copia."),
            "command": [],
        }
    run_setup = getattr(onboarding, "run_setup", None)
    if not callable(run_setup):
        return {
            "ok": False,
            "code": None,
            "output": tr("El instalador guiado no está disponible en esta copia."),
            "command": [],
        }
    error: Exception | None = None
    try:
        outcome = run_setup(data_root, panels=panels)
    except TypeError:  # firma antigua u otra variante
        try:
            outcome = run_setup(data_root) if not panels else run_setup(
                data_root, panels)
        except Exception as exc:  # noqa: BLE001
            outcome = None
            error = exc
        else:
            error = None
    except Exception as exc:  # noqa: BLE001 - run_setup no debería lanzar
        outcome = None
        error = exc
    else:
        error = None
    if outcome is None:
        return {
            "ok": False,
            "code": None,
            "output": (
                tr("No se pudo ejecutar el comando:")
                + f" {type(error).__name__}: {error}"),
            "command": [],
        }
    return dict(outcome) if isinstance(outcome, dict) else {
        "ok": False, "code": None,
        "output": tr("El instalador devolvió un resultado inesperado."),
        "command": [],
    }


# ---------------------------------------------------------------------------
# Reparación automática (pip + paneles)
# ---------------------------------------------------------------------------
def _load_licenses() -> Any:
    """Importa ``webapp.licenses`` de forma tolerante (paquete o plano)."""
    try:
        from . import licenses
    except ImportError:  # pragma: no cover
        try:
            import licenses  # type: ignore
        except ImportError:
            return None
    return licenses


def _load_repair() -> Any:
    """Importa ``webapp.repair`` de forma tolerante (paquete o plano)."""
    try:
        from . import repair
    except ImportError:  # pragma: no cover
        try:
            import repair  # type: ignore
        except ImportError:
            return None
    return repair


def _repair_command(data_root: Any, *, include_tools: bool = False) -> list[str]:
    """Comando que ejecuta el botón de reparación (sin shell)."""
    import sys

    command = [
        sys.executable, "-m", "webapp.repair", "--yes", "--json",
        "--data-root", str(data_root),
    ]
    if include_tools:
        command.append("--tools")
    return command


def _run_repair(data_root: Any, *, include_tools: bool = False) -> dict[str, Any]:
    """Ejecuta ``webapp.repair`` en un subproceso y devuelve un resultado."""
    import json
    import os
    import subprocess
    from pathlib import Path

    command = _repair_command(data_root, include_tools=include_tools)
    project = Path(__file__).resolve().parents[1]
    env = {**os.environ,
           "PYTHONPATH": str(project) + os.pathsep
           + os.environ.get("PYTHONPATH", "")}
    try:
        completed = subprocess.run(
            command, cwd=str(project), capture_output=True, text=True,
            timeout=1200, env=env)
    except (OSError, subprocess.SubprocessError) as exc:
        return {"ok": False, "code": None, "command": command,
                "output": f"{type(exc).__name__}: {exc}"}
    output = (completed.stdout or "") + (completed.stderr or "")
    payload: dict[str, Any] = {}
    for line in reversed((completed.stdout or "").strip().splitlines()):
        try:
            candidate = json.loads(line)
        except ValueError:
            continue
        if isinstance(candidate, dict):
            payload = candidate
            break
    return {
        "ok": bool(payload.get("ok", completed.returncode == 0)),
        "code": completed.returncode,
        "command": command,
        "output": str(payload.get("output") or output)[-4000:],
        "plan": payload.get("plan") or [],
    }


def _model_download_command() -> list[str]:
    """Comando del botón de descarga del modelo (sin shell)."""
    from pathlib import Path

    script = Path(__file__).resolve().parents[1] / "scripts" / "structure" / \
        "run_lmetalsite.sh"
    return ["bash", str(script), "--bootstrap"]


def _run_model_download() -> dict[str, Any]:
    """Abre una terminal con el bootstrap de LMetalSite (~11,3 GB).

    No bloquea la app: el progreso y la descarga se ven en la terminal. Si no
    hay escritorio, devuelve el comando para ejecutarlo a mano.
    """
    from pathlib import Path

    repair = _load_repair()
    command = tuple(_model_download_command())
    if repair is None:
        return {"ok": False, "code": None, "command": list(command),
                "output": "El reparador no está disponible; ejecuta: "
                          + " ".join(command)}
    action = repair.RepairAction(
        id="model.lmetalsite", kind="download",
        label="Configurar LMetalSite (código + entorno + pesos)",
        command=command)
    return repair.open_in_terminal(
        action, project_root=Path(__file__).resolve().parents[1])


# ---------------------------------------------------------------------------
# Render por bloques
# ---------------------------------------------------------------------------
def _render_metrics(st: Any, summary: dict[str, Any]) -> None:
    columns = st.columns(5)
    columns[0].metric("✅ " + tr("Correctos"), _count(summary.get("ok")))
    columns[1].metric("❌ " + tr("Faltan"), _count(summary.get("missing")))
    columns[2].metric("⚠️ " + tr("Avisos"), _count(summary.get("warn")))
    columns[3].metric("⏭️ " + tr("Opcionales"), _count(summary.get("optional")))
    columns[4].metric("❗ " + tr("Obligatorios faltantes"),
                      _count(summary.get("required_missing")))
    st.caption(tr("Total de comprobaciones: {n}").format(
        n=_count(summary.get("total"))))


def _render_table(st: Any, rows: list[dict[str, Any]]) -> None:
    st.markdown(f"### {tr('Diagnóstico por categoría')}")
    for category, items in group_rows(rows):
        st.markdown(f"**{tr(category) if category else tr(CATEGORY_FALLBACK)}**")
        table: list[dict[str, str]] = []
        for row in items:
            label = tr(row["label"])
            if row.get("required") and row["status"] in ("missing", "error"):
                label += " · " + tr("obligatorio")
            table.append({
                tr("Estado"): (
                    f"{row['icon']} "
                    f"{tr(STATUS_LABELS.get(row['status'], row['status']))}"),
                tr("Comprobación"): label,
                tr("Detalle"): tr(row["detail"]) or "—",
            })
        st.dataframe(table, hide_index=True, width="stretch")
    st.caption(tr(
        "Las comprobaciones con estado «opcional» no bloquean la anotación "
        "base: habilitan capas adicionales."))


def _render_repair_rows(st: Any, checks: list[Any], data_root: Any) -> None:
    """Un botón de reparación por cada comprobación no-ok."""
    repair = _load_repair()
    if repair is None:
        return
    actionable: list[tuple[Any, Any]] = []
    for check in checks if isinstance(checks, (list, tuple)) else []:
        status = _text(_field(check, "status", "")).lower()
        if status in ("ok", ""):
            continue
        try:
            action = repair.action_for_check(check, data_root)
        except Exception:  # noqa: BLE001 - nunca romper la página
            action = None
        if action is not None:
            actionable.append((check, action))
    if not actionable:
        return
    st.markdown(f"### {tr(ROW_REPAIR_TITLE)}")
    st.caption(tr(ROW_REPAIR_NOTE))
    for check, action in actionable:
        status = _text(_field(check, "status", "")).lower()
        icon = ICONS.get(status, "⚠️")
        with st.container(border=True):
            left, right = st.columns([5, 1.6])
            with left:
                st.markdown(f"{icon} **{tr(_text(_field(check, 'label')))}**")
                detail = _text(_field(check, "detail"))
                if detail:
                    st.caption(tr(detail))
            with right:
                if action.kind == "link":
                    st.link_button(tr("🌐 Abrir descarga"), action.url,
                                   width="stretch")
                elif st.button(tr("🔧 Reparar"),
                               key=f"status_fix_{action.id}",
                               width="stretch"):
                    with st.spinner(tr("Reparando esta comprobación…")):
                        st.session_state[ROW_REPAIR_KEY] = \
                            repair.run_actions([action])
    _render_setup_result(st, st.session_state.get(ROW_REPAIR_KEY))


def _render_setup_result(st: Any, outcome: Any) -> None:
    if not isinstance(outcome, dict) or not outcome:
        return
    if outcome.get("portal"):
        st.success(tr("Términos aceptados. Abre el portal para descargar los "
                      "datos:"))
        st.link_button("🌐 " + tr("Abrir portal"), str(outcome["portal"]),
                       width="stretch")
        return
    if outcome.get("launched"):
        st.info(outcome.get("output") or tr(
            "Se abrió una terminal para completar la instalación."))
        command = outcome.get("command")
        if isinstance(command, (list, tuple)) and command:
            st.caption(tr("Comando:") + " " + " ".join(
                str(part) for part in command))
        return
    code = outcome.get("code")
    if outcome.get("ok"):
        st.success(tr("Comando completado (código {code}).").format(code=code))
    elif code is None:
        st.error(tr("No se pudo ejecutar el comando."))
    else:
        st.error(tr("El comando falló (código {code}).").format(code=code))
    command = outcome.get("command")
    if isinstance(command, (list, tuple)) and command:
        st.caption(tr("Comando:") + " " + " ".join(str(part) for part in command))
    output = tail_lines(outcome.get("output"), limit=20)
    st.code(output or tr("(sin salida)"), language="text")


def _render_repair(st: Any, checks: list[Any], data_root: Any) -> None:
    """Botón único que ejecuta el reparador (pip + paneles, sin sudo)."""
    repair = _load_repair()
    st.markdown(f"### {tr(REPAIR_TITLE)}")
    if repair is None:
        st.info(tr("El reparador no está disponible en esta copia; usa "
                   "`bash install.sh` en una terminal."))
        return
    st.caption(tr(REPAIR_NOTE))
    try:
        preview = repair.plan(checks, data_root)
    except Exception:  # noqa: BLE001 - el diagnóstico manda
        preview = []
    if preview:
        with st.expander(tr("Ver qué se va a instalar")):
            for action in preview:
                st.code(action.label, language="text")
    include_tools = st.checkbox(tr(REPAIR_TOOLS_LABEL), key="status_repair_tools",
                                help=tr(REPAIR_TOOLS_NOTE))
    if st.button(tr(REPAIR_LABEL), key="status_repair", type="primary",
                 width="stretch"):
        with st.spinner(tr("Reparando instalación (sin sudo)…")):
            st.session_state[SETUP_KEY] = _run_repair(
                data_root, include_tools=include_tools)
        st.session_state.pop(SUMMARY_KEY, None)
        st.session_state.pop(CHECKS_KEY, None)
        st.rerun()
    if not preview and not include_tools:
        st.caption(tr("Ahora mismo no hay paquetes ni paneles que reparar."))
    _render_setup_result(st, st.session_state.get(SETUP_KEY))


def _catalog_command() -> list[str]:
    """Comando del botón de catálogo NCBI (solo Linux)."""
    from pathlib import Path

    script = Path(__file__).resolve().parents[1] / "scripts" / \
        "download_catalog.sh"
    return ["bash", str(script)]


def _run_catalog() -> dict[str, Any]:
    """Abre una terminal con la descarga del catálogo NCBI."""
    from pathlib import Path

    repair = _load_repair()
    command = tuple(_catalog_command())
    if repair is None:
        return {"ok": False, "code": None, "command": list(command),
                "output": "El reparador no está disponible; ejecuta: "
                          + " ".join(command)}
    action = repair.RepairAction(
        id="data.catalog", kind="terminal",
        label="Descargar catálogo NCBI (400 FASTA)", command=command)
    return repair.open_in_terminal(
        action, project_root=Path(__file__).resolve().parents[1])


def _kegg_command(data_root: Any) -> list[str]:
    """Comando del botón de descarga del catálogo KEGG."""
    import sys

    return [sys.executable, "-m", "webapp.fetch_kegg",
            "--data-root", str(data_root)]


def _run_kegg(data_root: Any) -> dict[str, Any]:
    """Descarga el catálogo KEGG en un subproceso y devuelve el resultado."""
    import os
    import subprocess
    from pathlib import Path

    command = _kegg_command(data_root)
    project = Path(__file__).resolve().parents[1]
    env = {**os.environ,
           "PYTHONPATH": str(project) + os.pathsep
           + os.environ.get("PYTHONPATH", "")}
    try:
        completed = subprocess.run(
            command, cwd=str(project), capture_output=True, text=True,
            timeout=600, env=env)
    except (OSError, subprocess.SubprocessError) as exc:
        return {"ok": False, "code": None, "command": command,
                "output": f"{type(exc).__name__}: {exc}"}
    output = (completed.stdout or "") + (completed.stderr or "")
    return {"ok": completed.returncode == 0, "code": completed.returncode,
            "command": command, "output": output[-4000:]}


def _render_catalog_download(st: Any) -> None:
    """Botón de catálogo NCBI con confirmación y advertencia Linux-only."""
    st.markdown(f"### {tr('📚 Catálogo NCBI de 400 genomas')}")
    st.caption(tr(CATALOG_NOTE))
    confirmed = st.checkbox(tr(CONFIRM_CATALOG_LABEL),
                            key="status_confirm_catalog")
    if st.button(tr(CATALOG_LABEL), key="status_catalog",
                 disabled=not confirmed, width="stretch"):
        with st.spinner(tr("Abriendo terminal de descarga…")):
            st.session_state[SETUP_KEY] = _run_catalog()
        st.session_state.pop(SUMMARY_KEY, None)
        st.session_state.pop(CHECKS_KEY, None)
        st.rerun()
    _render_setup_result(st, st.session_state.get(SETUP_KEY))


def _render_actions(st: Any, onboarding: Any, data_root: Any,
                    out_root: Any) -> None:
    st.markdown(f"### {tr(DATA_TITLE)}")
    st.caption(tr(DATA_NOTE))
    confirmed = st.checkbox(tr(CONFIRM_DOWNLOAD_LABEL),
                            key="status_confirm_download")
    columns = st.columns(3)
    with columns[0]:
        if st.button(tr(DOWNLOAD_LABEL), key="status_download",
                     disabled=not confirmed, width="stretch"):
            with st.spinner(tr("Descargando datos (puede tardar varios minutos)…")):
                st.session_state[SETUP_KEY] = _run_setup(
                    onboarding, data_root, panels=False)
    with columns[1]:
        if st.button(tr(PANELS_LABEL), key="status_panels", width="stretch"):
            with st.spinner(tr("Instalando paneles incluidos (sin red)…")):
                st.session_state[SETUP_KEY] = _run_setup(
                    onboarding, data_root, panels=True)
    with columns[2]:
        if st.button(tr(KEGG_LABEL), key="status_kegg",
                     help=tr(KEGG_NOTE), width="stretch"):
            lic = _load_licenses()
            item = lic.source("kegg") if lic is not None else None
            if item is not None and not lic.accepted(item, out_root):
                _terms_dialog(item, out_root)
            else:
                with st.spinner(tr("Abriendo descarga de KEGG…")):
                    st.session_state[SETUP_KEY] = (
                        _launch_licensed_source(item, out_root)
                        if item is not None else _run_kegg(data_root))
                st.session_state.pop(SUMMARY_KEY, None)
                st.session_state.pop(CHECKS_KEY, None)
    st.caption(tr(KEGG_NOTE))
    _render_setup_result(st, st.session_state.get(SETUP_KEY))
    st.caption(tr(RECHECK_NOTE))
    if st.button(tr(RECHECK_LABEL), key="status_recheck", width="stretch"):
        for key in (SUMMARY_KEY, CHECKS_KEY, SETUP_KEY):
            st.session_state.pop(key, None)
        st.rerun()


def optional_model_links(checks: Any, doctor: Any = None) -> list[dict[str, str]]:
    """Enlaces de descarga de modelos opcionales ausentes (LMetalSite).

    Devuelve ``[{label, url, note}]``; vacío si el modelo está instalado, no
    aparece en el diagnóstico o no hay enlaces conocidos.
    """
    model_url = getattr(doctor, "LMETALSITE_MODEL_URL",
                        "https://huggingface.co/Rostlab/prot_t5_xl_uniref50")
    repo_url = getattr(doctor, "LMETALSITE_REPO_URL",
                       "https://github.com/biomed-AI/LMetalSite")
    links: list[dict[str, str]] = []
    for check in checks if isinstance(checks, (list, tuple)) else []:
        check_id = _text(_field(check, "id", ""))
        if check_id != "model.lmetalsite":
            continue
        if _text(_field(check, "status", "")).lower() == "ok":
            return []
        links.append({
            "label": tr("⬇️ Descargar ProtT5-XL (~11,3 GB)"),
            "url": model_url,
            "note": tr("Modelo oficial; no se redistribuye (LMetalSite CC "
                       "BY-NC-ND 4.0)."),
        })
        links.append({
            "label": tr("Código de LMetalSite"),
            "url": repo_url,
            "note": "",
        })
        links.append({
            "label": tr("Guía y comandos"),
            "url": INSTALL_DOCS_URL.replace("INSTALL.md", "LMETALSITE.md"),
            "note": "",
        })
    return links


def _render_optional_models(st: Any, checks: list[Any]) -> None:
    links = optional_model_links(checks, _load_doctor())
    if not links:
        return
    st.markdown(f"### {tr('🧲 Modelo opcional: LMetalSite')}")
    st.caption(tr(
        "La capa de metales de novo necesita el modelo ProtT5-XL (~11,3 GB). "
        "No se incluye ni se descarga solo: usa estos enlaces y la guía."))
    for link in links:
        st.markdown(f"- [{link['label']}]({link['url']})"
                    + (f" — {link['note']}" if link["note"] else ""))
    st.caption(tr(MODEL_DOWNLOAD_NOTE))
    confirmed = st.checkbox(tr(CONFIRM_MODEL_DOWNLOAD_LABEL),
                            key="status_confirm_model_download")
    if st.button(tr(MODEL_DOWNLOAD_LABEL), key="status_download_model",
                 disabled=not confirmed, width="stretch"):
        with st.spinner(tr("Descargando ProtT5-XL (~11,3 GB)…")):
            st.session_state[SETUP_KEY] = _run_model_download()
        st.session_state.pop(SUMMARY_KEY, None)
        st.session_state.pop(CHECKS_KEY, None)
        st.rerun()
    _render_setup_result(st, st.session_state.get(SETUP_KEY))


def _render_tools(st: Any, checks: list[Any]) -> None:
    st.markdown(f"### {tr(TOOLS_TITLE)}")
    st.caption(tr(TOOLS_NOTE))
    st.code("\n".join(sudo_lines(checks)), language="bash")
    _render_optional_models(st, checks)


def _render_recent(st: Any, out_root: Any, *, navigate: Any) -> None:
    recent = _load_recent_runs(out_root, limit=3)
    if not recent:
        return
    st.markdown(f"### {tr(RECENT_TITLE)}")
    for index, run in enumerate(recent):
        parts = [part for part in (
            _text(run.get("id")),
            _text(run.get("status")),
            _text(run.get("created_at")),
        ) if part]
        if parts:
            st.caption(" · ".join(parts))
    if callable(navigate):
        if st.button("🗂️ " + tr("Ver todos mis análisis"), key="status_go_runs",
                     width="stretch"):
            navigate("runs")


#: Bases externas que no se pueden descargar automáticamente (licencia o
#: registro). La app abre su portal; el usuario acepta las condiciones allí.
LICENSED_RESOURCES: tuple[tuple[str, str], ...] = (
    ("RegulonDB", "https://regulondb.ccg.unam.mx/"),
    ("DBTBS", "https://dbtbs.hgc.jp/"),
    ("BSGatlas", "https://bsgatlas.raikowski.com/"),
    ("STRING", "https://string-db.org/"),
    ("DoriC", "http://tubic.tju.edu.cn/doric/"),
    ("PRODORIC", "https://www.prodoric.de/"),
    ("RegPrecise", "https://regprecise.lbl.gov/"),
    ("KEGG", "https://www.kegg.jp/"),
    ("InterPro/Pfam", "https://www.ebi.ac.uk/interpro/"),
    ("NCBI Datasets", "https://www.ncbi.nlm.nih.gov/datasets/"),
)


def _launch_licensed_source(item: Any, out_root: Any) -> dict[str, Any]:
    """Lanza la descarga (terminal) o devuelve el portal si no es automatizable."""
    from pathlib import Path

    if not item.automated:
        return {"ok": True, "portal": item.portal_url or item.terms_url,
                "command": [], "accepted": True,
                "output": ("Aceptado. Abre el portal para descargar los datos y "
                           "guárdalos en `data/`.")}
    repair = _load_repair()
    if repair is None:
        return {"ok": False, "command": list(item.command()),
                "output": "El reparador no está disponible; ejecuta: "
                          + " ".join(item.command())}
    action = repair.RepairAction(
        id=f"license.{item.id}", kind="terminal",
        label=f"Descargar {item.name}", command=item.command())
    outcome = repair.open_in_terminal(
        action, project_root=Path(__file__).resolve().parents[1])
    outcome["accepted"] = True
    return outcome


def _terms_dialog(item: Any, out_root: Any) -> None:
    """Ventana modal: resumen, enlace a términos, casilla y descarga."""
    import streamlit as st

    if not hasattr(st, "dialog"):
        st.error(tr("Esta versión de Streamlit no soporta ventanas modales. "
                    "Actualiza con: pip install -U 'streamlit>=1.40'"))
        return

    @st.dialog(f"{item.name} · términos y descarga")
    def _dialog() -> None:
        st.markdown(f"**{item.name}** · {item.license}")
        st.markdown(item.summary)
        if item.scope:
            st.markdown(f"**{tr('Uso en el proyecto')}:** {item.scope}")
        if item.downloads:
            st.markdown(f"**{tr('Qué descarga')}:** {item.downloads}")
        st.caption(tr("El catálogo de 400 genomas no se descarga aquí: usa el "
                      "botón 📚 Catálogo NCBI."))
        st.link_button("📜 Leer los términos oficiales", item.terms_url,
                       width="stretch")
        if item.note:
            st.caption(item.note)
        confirmed = st.checkbox(
            tr("He leído y acepto los términos de {name}; no redistribuiré "
               "estos datos y el registro/credenciales son míos.").format(
                   name=item.name),
            key=f"license_accept_{item.id}")
        if st.button(tr("Acepto y descargar"), key=f"license_confirm_{item.id}",
                     type="primary", disabled=not confirmed,
                     width="stretch"):
            licenses = _load_licenses()
            if licenses is not None:
                licenses.record_acceptance(item, out_root)
            st.session_state[SETUP_KEY] = _launch_licensed_source(
                item, out_root)
            st.rerun()

    _dialog()


def _render_licensed_resources(st: Any, out_root: Any) -> None:
    """Bases externas con aceptación explícita y descarga/portal."""
    licenses = _load_licenses()
    st.markdown(f"### {tr('🔗 Bases externas con licencia o registro')}")
    st.caption(tr(
        "Estas bases no se pueden redistribuir. La app muestra sus términos, "
        "registra tu aceptación en `out/licenses/acceptances.json` y solo "
        "entonces descarga (o abre el portal si no hay descarga automática)."))
    if licenses is None:
        st.warning(tr("El registro de licencias no está disponible en esta "
                      "copia; revisa DATA_NOTICE.md."))
        return
    for item in licenses.SOURCES:
        with st.container(border=True):
            left, right = st.columns([5, 1.7])
            with left:
                st.markdown(f"**{item.name}** · {item.license}")
                st.caption(item.scope or item.summary.split(".")[0] + ".")
                st.markdown(f"[📜 {tr('Términos')}]({item.terms_url})")
                if licenses.accepted(item, out_root):
                    record = licenses.load_acceptances(out_root).get(item.id, {})
                    st.caption("✅ " + tr("Aceptado el {date}").format(
                        date=str(record.get("accepted_at", ""))[:10]))
            with right:
                if licenses.accepted(item, out_root):
                    if item.automated:
                        if st.button("⬇️ " + tr("Descargar ahora"),
                                     key=f"license_run_{item.id}",
                                     width="stretch"):
                            st.session_state[SETUP_KEY] = \
                                _launch_licensed_source(item, out_root)
                            st.rerun()
                    else:
                        st.link_button("🌐 " + tr("Abrir portal"),
                                       item.portal_url or item.terms_url,
                                       width="stretch")
                else:
                    if st.button("📜 " + tr("Ver términos y aceptar"),
                                 key=f"license_open_{item.id}",
                                 width="stretch"):
                        _terms_dialog(item, out_root)
    _render_setup_result(st, st.session_state.get(SETUP_KEY))


def _render_links(st: Any) -> None:
    st.markdown(tr("📘 Guía de instalación: [docs/INSTALL.md]({url})").format(
        url=INSTALL_DOCS_URL))
    st.markdown(tr("🐳 Docker: [docs/INSTALL_DOCKER.md]({url})").format(
        url=INSTALL_DOCKER_URL))
    st.caption(tr(OPTIONAL_NOTE))


# ---------------------------------------------------------------------------
# API pública
# ---------------------------------------------------------------------------
def render(data_root: Any, out_root: Any, *, navigate: Any = None) -> None:
    """Página completa **Sistema → Estado**.

    ``data_root`` y ``out_root`` son las carpetas reales de la app.
    ``navigate(page_key)`` es opcional (``shell.go_to``); si falta, la página
    solo omite los botones que navegan.
    """
    st = _streamlit()
    st.markdown(f"## {tr(TITLE)}")
    st.caption(tr(INTRO))

    if callable(navigate):
        if st.button("🏠 " + tr("Volver al inicio"), key="status_go_home",
                     width="stretch"):
            navigate("home")

    doctor = _load_doctor()
    onboarding = _load_onboarding()
    if doctor is None:
        st.warning(tr(
            "El diagnóstico interno (`python -m webapp.doctor`) no está "
            "disponible en esta copia; revisa a mano los datos y las "
            "herramientas."))
    checks = _ensure_checks(st, doctor, data_root, out_root)
    summary = _ensure_summary(st, doctor, checks)
    _render_metrics(st, summary)

    rows = status_rows(checks)
    if rows:
        _render_table(st, rows)
        _render_repair_rows(st, checks, data_root)
    else:
        st.info(tr(
            "No hay comprobaciones que mostrar. Usa «Volver a comprobar» "
            "cuando la instalación haya cambiado."))

    st.divider()
    _render_repair(st, checks, data_root)
    st.divider()
    _render_catalog_download(st)
    st.divider()
    _render_actions(st, onboarding, data_root, out_root)
    st.divider()
    _render_tools(st, checks)
    _render_recent(st, out_root, navigate=navigate)
    st.divider()
    _render_licensed_resources(st, out_root)
    st.divider()
    _render_links(st)


__all__ = [
    "CONFIRM_DOWNLOAD_LABEL",
    "DOWNLOAD_LABEL",
    "INSTALL_DOCKER_URL",
    "INSTALL_DOCS_URL",
    "PANELS_LABEL",
    "RECHECK_LABEL",
    "CONFIRM_MODEL_DOWNLOAD_LABEL",
    "MODEL_DOWNLOAD_LABEL",
    "MODEL_DOWNLOAD_NOTE",
    "REPAIR_LABEL",
    "REPAIR_NOTE",
    "REPAIR_TITLE",
    "SETUP_COMMAND",
    "STATUS_LABELS",
    "TITLE",
    "CATALOG_LABEL",
    "CATALOG_NOTE",
    "CONFIRM_CATALOG_LABEL",
    "group_rows",
    "LICENSED_RESOURCES",
    "KEGG_LABEL",
    "KEGG_NOTE",
    "optional_model_links",
    "ROW_REPAIR_NOTE",
    "ROW_REPAIR_TITLE",
    "render",
    "status_rows",
    "sudo_lines",
    "summary_from_checks",
    "tail_lines",
]
def _render_links(st: Any) -> None:
    st.markdown(tr("📘 Guía de instalación: [docs/INSTALL.md]({url})").format(
        url=INSTALL_DOCS_URL))
    st.markdown(tr("🐳 Docker: [docs/INSTALL_DOCKER.md]({url})").format(
        url=INSTALL_DOCKER_URL))
    st.caption(tr(OPTIONAL_NOTE))


# ---------------------------------------------------------------------------
# API pública
# ---------------------------------------------------------------------------
def render(data_root: Any, out_root: Any, *, navigate: Any = None) -> None:
    """Página completa **Sistema → Estado**.

    ``data_root`` y ``out_root`` son las carpetas reales de la app.
    ``navigate(page_key)`` es opcional (``shell.go_to``); si falta, la página
    solo omite los botones que navegan.
    """
    st = _streamlit()
    st.markdown(f"## {tr(TITLE)}")
    st.caption(tr(INTRO))

    if callable(navigate):
        if st.button("🏠 " + tr("Volver al inicio"), key="status_go_home",
                     width="stretch"):
            navigate("home")

    doctor = _load_doctor()
    onboarding = _load_onboarding()
    if doctor is None:
        st.warning(tr(
            "El diagnóstico interno (`python -m webapp.doctor`) no está "
            "disponible en esta copia; revisa a mano los datos y las "
            "herramientas."))
    checks = _ensure_checks(st, doctor, data_root, out_root)
    summary = _ensure_summary(st, doctor, checks)
    _render_metrics(st, summary)

    rows = status_rows(checks)
    if rows:
        _render_table(st, rows)
        _render_repair_rows(st, checks, data_root)
    else:
        st.info(tr(
            "No hay comprobaciones que mostrar. Usa «Volver a comprobar» "
            "cuando la instalación haya cambiado."))

    st.divider()
    _render_repair(st, checks, data_root)
    st.divider()
    _render_catalog_download(st)
    st.divider()
    _render_actions(st, onboarding, data_root, out_root)
    st.divider()
    _render_tools(st, checks)
    _render_recent(st, out_root, navigate=navigate)
    st.divider()
    _render_licensed_resources(st, out_root)
    st.divider()
    _render_links(st)


__all__ = [
    "CONFIRM_DOWNLOAD_LABEL",
    "DOWNLOAD_LABEL",
    "INSTALL_DOCKER_URL",
    "INSTALL_DOCS_URL",
    "PANELS_LABEL",
    "RECHECK_LABEL",
    "CONFIRM_MODEL_DOWNLOAD_LABEL",
    "MODEL_DOWNLOAD_LABEL",
    "MODEL_DOWNLOAD_NOTE",
    "REPAIR_LABEL",
    "REPAIR_NOTE",
    "REPAIR_TITLE",
    "SETUP_COMMAND",
    "STATUS_LABELS",
    "TITLE",
    "CATALOG_LABEL",
    "CATALOG_NOTE",
    "CONFIRM_CATALOG_LABEL",
    "group_rows",
    "LICENSED_RESOURCES",
    "KEGG_LABEL",
    "KEGG_NOTE",
    "optional_model_links",
    "ROW_REPAIR_NOTE",
    "ROW_REPAIR_TITLE",
    "render",
    "status_rows",
    "sudo_lines",
    "summary_from_checks",
    "tail_lines",
]
