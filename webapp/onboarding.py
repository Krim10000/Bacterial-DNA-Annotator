"""Primera vez en la GUI: estado del sistema y trazabilidad de capas.

Por qué existe este módulo
--------------------------
Instalar el anotador y anotar el primer FASTA son dos cosas distintas. La app
funciona sin datos del catálogo, pero muchas capas quedan **omitidas** con un
motivo; antes, el usuario solo veía una anotación más pobre y no sabía qué
faltaba ni cómo activarlo. Aquí viven dos piezas:

- ``render_system_status`` (pestaña de anotar): un expander colapsado
  «🩺 Estado del sistema (primera vez)» que muestra el diagnóstico de
  ``webapp.doctor`` y permite descargar los datos o instalar los paneles
  incluidos **con un botón**, sin copiar comandos a mano. Los comandos que
  requieren ``sudo`` solo se muestran como texto: la app nunca ejecuta ``sudo``.
- ``render_layer_status`` (resultado de un FASTA): un resumen honesto de qué
  capas se ejecutaron, cuáles se omitieron, por qué y cómo activarlas.

Los *helpers* ``layer_rows``/``layer_summary``/``status_rows`` son puros (no
importan Streamlit ni pandas): se prueban con diccionarios. ``run_setup`` es el
único punto que ejecuta un subproceso y **nunca lanza**: devuelve código de
salida y las últimas líneas de la salida. Streamlit, ``webapp.doctor`` y
``pandas`` se importan de forma perezosa, así importar este módulo es barato y
sirve también fuera de la app.

Contrato de datos
-----------------
- ``res["layer_status"]``: ``{capa: status}`` (lo produce
  ``webapp.pipeline_adapter.run_in_memory``).
- cada ``res["<capa>"]``: dict con ``ok``/``status``/``reason`` (no siempre).
- ``res["degraded"]``: lista de ``{layer, option, status, reason}`` para las
  opciones que se apagaron porque faltaba una herramienta.

Los textos visibles pasan siempre por ``tr()``; las traducciones es→en/zh las
integra el catálogo de ``webapp/locales`` (este módulo no lo toca).
"""
from __future__ import annotations

import inspect
import subprocess
import sys
from collections.abc import Mapping, Sequence
from pathlib import Path
from typing import Any

try:  # import plano: la app corre con ``webapp/`` en sys.path
    from i18n import tr
except ImportError:  # paquete ``webapp.*``
    from webapp.i18n import tr

#: Etiqueta del expander de primera vez (clave exacta del catálogo i18n).
EXPANDER_LABEL = "🩺 Estado del sistema (primera vez)"
DOWNLOAD_LABEL = "⬇️ Descargar Swiss-Prot/Rhea/ORCA (~220 MB)"
PANELS_LABEL = "Instalar paneles incluidos (sin red)"
CONFIRM_DOWNLOAD_LABEL = "Entiendo que descarga ~220 MB"
RECHECK_LABEL = "🔄 Volver a comprobar"
#: Textos que no dependen de datos y explican los límites del resumen.
LAYER_NOTE = (
    "Un FASTA nuevo no tiene catálogo, taxonomía local ni TSS/TTS "
    "precalculados; la función y el metabolismo requieren herramientas y "
    "datos descargados una vez."
)
SYSTEM_NOTE = (
    "Nada se descarga sin pulsar un botón. Los comandos con `sudo` solo se "
    "muestran: la app no los ejecuta."
)

#: Ficha de cada capa: nombre visible, qué aporta y cómo activarla.
#: Se rellena al final de este bloque con las capas de la anotación base, que
#: solo aparecen en ``res["degraded"]``.
#:
#: El alias ``*_LABELS`` apunta al mismo dict para que
#: ``tools/extract_ui_strings.py`` descubra estos textos (solo recorre
#: diccionarios cuyos nombres terminan en ``*_LABEL(S)``). No duplica datos.
LAYER_INFO_LABELS = LAYER_INFO = {
    "ncrna": {
        "name": "ncRNA (panel Rfam)",
        "gives": "ARNs no codificantes: rRNA, tRNA, sRNA y otros motivos Rfam.",
        "fix": (
            "Se activa con los paneles incluidos: "
            "`python -m webapp.setup_data --data-root data --panels`."
        ),
    },
    "taxonomy": {
        "name": "Taxonomía local",
        "gives": "Linaje precalculado del genoma (tabla taxonomy/).",
        "fix": (
            "No se calcula para un FASTA nuevo: solo existe para genomas del "
            "catálogo. Un genoma nuevo se puede colocar por k-mers, de forma "
            "aproximada."
        ),
    },
    "functional": {
        "name": "Función (DIAMOND + Swiss-Prot)",
        "gives": "Parecidos con Swiss-Prot y rutas funcionales A/B/C.",
        "fix": (
            "Descarga Swiss-Prot con el botón de arriba: "
            "`python -m webapp.setup_data --data-root data`."
        ),
    },
    "domains": {
        "name": "Dominios C (HMMER + panel Pfam)",
        "gives": "Dominios Pfam del camino C para las proteínas.",
        "fix": "Requiere anotación funcional y el panel de dominios (`--panels`).",
    },
    "context_c": {
        "name": "Contexto C (señal/hidropatía/lipobox)",
        "gives": "Señal péptido, hidropatía y lipobox por proteína.",
        "fix": (
            "Requiere anotación funcional; TMHMM es opcional y la app lo usa "
            "si está instalado."
        ),
    },
    "structural_b": {
        "name": "Estado estructural B",
        "gives": "Modelos estructurales locales disponibles para las proteínas.",
        "fix": (
            "Requiere anotación funcional y modelos AFDB locales del proyecto "
            "(no se descargan desde la app)."
        ),
    },
    "structural_b_filters": {
        "name": "Filtros estructurales F1–F5",
        "gives": "Filtros computacionales sobre modelos locales; no confirman función.",
        "fix": "Requiere anotación funcional y una base Foldseek local (opcional).",
    },
    "complexes": {
        "name": "Complejos",
        "gives": "Complejos curados, modelo K-12 y transferencia por ortología.",
        "fix": "Requiere anotación funcional y los datos de complejos del proyecto.",
    },
    "regulation": {
        "name": "Regulación (reglas)",
        "gives": "Operones y promotores putativos por reglas de distancia.",
        "fix": "Solo necesita CDS: activa CDS en la barra lateral y vuelve a anotar.",
    },
    "tss_tts": {
        "name": "TSS/TTS precalculados",
        "gives": "Sitios de inicio y terminación de transcripción ya calculados.",
        "fix": (
            "Solo existe para genomas del catálogo. Un FASTA nuevo no tiene "
            "TSS/TTS y la app no los predice."
        ),
    },
    "membrane": {
        "name": "Membrana y transporte",
        "gives": (
            "Señal péptido, dominios transmembrana, lipobox y posibles "
            "transportadores."
        ),
        "fix": "Requiere CDS/GFF y el panel de membrana incluido (`--panels`).",
    },
    "oric": {
        "name": "OriC (origen de replicación)",
        "gives": "Predicción del origen con ORCA, GC skew y cajas DnaA.",
        "fix": (
            "Requiere el modelo ORCA (~37 MB) del botón de descarga; DoriC "
            "solo si el genoma está en el catálogo."
        ),
    },
    "metabolic": {
        "name": "Metabolismo (opcional)",
        "gives": "Red metabólica, brechas de reacción y transporte.",
        "fix": "Actívalo en la barra lateral; requiere Swiss-Prot y los datos de Rhea.",
    },
    # --- capas de la anotación base: solo se ven cuando se degradan ---
    "annotate": {
        "name": "Anotación base",
        "gives": "Genes (CDS), tRNA y rRNA del FASTA.",
        "fix": "Instala las herramientas que falten: ver la guía de instalación.",
    },
    "cds": {
        "name": "CDS (pyrodigal)",
        "gives": "Genes que producen proteína.",
        "fix": (
            "Instala pyrodigal (`pip install pyrodigal`); viene con "
            "requirements-annotator.txt."
        ),
    },
    "trna": {
        "name": "tRNA (tRNAscan-SE)",
        "gives": "ARN de transferencia.",
        "fix": "Instala tRNAscan-SE (`sudo apt install trnascan-se`).",
    },
    "rrna": {
        "name": "rRNA (barrnap)",
        "gives": "ARN ribosómico.",
        "fix": "Instala barrnap o Infernal (`sudo apt install barrnap`).",
    },
    "esm": {
        "name": "ESM-2 (sentido biológico)",
        "gives": "Puntuación de si una secuencia parece una proteína real.",
        "fix": (
            "Opcional y pesado: instala torch y fair-esm "
            "(requirements-esm.txt)."
        ),
    },
}

#: Orden de las capas en la tabla (secuencia real del pipeline).
LAYER_ORDER: tuple[str, ...] = (
    "ncrna", "taxonomy", "functional", "domains", "context_c",
    "structural_b", "structural_b_filters", "complexes", "regulation",
    "tss_tts", "membrane", "oric", "metabolic",
)

#: Orden de las capas que solo aparecen en ``degraded``.
DEGRADED_ORDER: tuple[str, ...] = ("cds", "trna", "rrna", "esm", "annotate")

#: Estados que, sin el flag ``ok`` del diccionario, cuentan como completados.
OK_STATUSES = frozenset({
    "ok", "done", "completed", "present", "presente", "available", "partial",
    "validated", "consensus", "lineage_specific", "anomalous", "success",
    "evaluated", "evaluated_local_foldseek", "evaluated_local_foldseek_partial",
})

#: Estados que cuentan como fallo (el resto de los no-ok quedan omitidos).
ERROR_STATUSES = frozenset({"error", "invalid", "failed", "failure", "broken"})

ICON_OK = "✅"
ICON_SKIP = "⏭️"
ICON_WARN = "⚠️"
ICON_FAIL = "❌"

#: Texto del motivo cuando la capa no informa de nada.
REASON_FALLBACK = "no disponible"

#: Estado de doctor → icono y etiqueta corta visibles.
DOCTOR_STATUS_ICONS = {
    "ok": ICON_OK,
    "warn": ICON_WARN,
    "optional": ICON_SKIP,
    "missing": ICON_FAIL,
    "error": ICON_FAIL,
}

#: Comando de referencia si doctor no entrega arreglos (no se ejecuta nunca).
TOOLS_APT_COMMAND = (
    "sudo apt install trnascan-se infernal hmmer diamond-aligner "
    "barrnap ncbi-blast+"
)

#: Instalación de datos y paneles: el comando real que ejecutan los botones.
SETUP_MODULE = "webapp.setup_data"
SETUP_TIMEOUT_S = 1800
OUTPUT_TAIL_CHARS = 4000
INSTALL_DOCS_URL = (
    "https://github.com/Krim10000/Bacterial-DNA-Annotator/blob/main/"
    "dna_poc/docs/INSTALL.md"
)

#: Raíz del proyecto; los comandos ``python -m webapp.*`` se ejecutan aquí para
#: que funcionen aunque la app se lance desde otro directorio.
PROJECT_ROOT = Path(__file__).resolve().parents[1]

#: Claves de ``st.session_state`` (una entrada de diagnóstico por raíz de datos).
_CHECKS_STATE = "onboarding_checks"
_LAST_SETUP_STATE = "onboarding_last_setup"


# ---------------------------------------------------------------------------
# Acceso tolerante a datos de formas distintas
# ---------------------------------------------------------------------------
def _as_mapping(value: Any) -> Mapping[str, Any]:
    """Devuelve ``value`` si es un mapping; si no, un dict vacío."""
    return value if isinstance(value, Mapping) else {}


def _field(obj: Any, name: str, default: Any = "") -> Any:
    """Lee un campo de un dict o de un objeto (Check de doctor), sin lanzar."""
    if isinstance(obj, Mapping):
        return obj.get(name, default)
    return getattr(obj, name, default)


def _layer_info(layer: str) -> dict[str, str]:
    """Ficha de una capa; una capa desconocida usa la de anotación base."""
    return LAYER_INFO.get(layer) or LAYER_INFO["annotate"]


def _layer_payload(res: Mapping[str, Any], layer: str) -> Mapping[str, Any]:
    """Diccionario de una capa, con el alias ``<capa>_status`` como respaldo."""
    payload = res.get(layer)
    if isinstance(payload, Mapping):
        return payload
    alias = res.get(f"{layer}_status")
    return alias if isinstance(alias, Mapping) else {}


def _degraded_entries(res: Mapping[str, Any]) -> list[Mapping[str, Any]]:
    raw = res.get("degraded")
    if not isinstance(raw, Sequence) or isinstance(raw, (str, bytes)):
        return []
    return [entry for entry in raw if isinstance(entry, Mapping)]


def _status_icon(status: Any, ok_flag: Any = None) -> str:
    """Traduce un estado técnico a ✅/⏭️/❌.

    Si la capa trae ``ok`` booleano manda ese flag (así ``anomalous`` de oriC
    cuenta como ejecutado, no como omitido); si no, se usa el catálogo de
    estados.
    """
    text = str(status or "").strip().lower()
    if isinstance(ok_flag, bool):
        if ok_flag:
            return ICON_OK
        return ICON_FAIL if text in ERROR_STATUSES else ICON_SKIP
    if text in ERROR_STATUSES:
        return ICON_FAIL
    if text in OK_STATUSES:
        return ICON_OK
    return ICON_SKIP


def _reason_for(res: Mapping[str, Any], layer: str,
                payload: Mapping[str, Any],
                degraded: list[Mapping[str, Any]]) -> str:
    """Motivo de una capa: ``reason`` propio, ``degraded`` o "no disponible"."""
    reason = str(payload.get("reason") or payload.get("message") or "").strip()
    if reason:
        return reason
    reasons: list[str] = []
    for entry in degraded:
        layer_name = str(entry.get("layer") or "")
        option = str(entry.get("option") or "")
        if layer not in (layer_name, option):
            continue
        text = str(entry.get("reason") or "").strip()
        if text and text not in reasons:
            reasons.append(text)
    return " · ".join(reasons) if reasons else REASON_FALLBACK


# ---------------------------------------------------------------------------
# Capas del resultado de un FASTA (helpers puros)
# ---------------------------------------------------------------------------
def _layer_row(res: Mapping[str, Any], layer: str, status: Any,
               degraded: list[Mapping[str, Any]]) -> dict[str, Any]:
    info = _layer_info(layer)
    payload = _layer_payload(res, layer)
    ok_flag = payload.get("ok") if isinstance(payload, Mapping) else None
    return {
        "layer": layer,
        "name": info["name"],
        "status": _status_icon(status, ok_flag),
        "reason": _reason_for(res, layer, payload, degraded),
        "fix": info["fix"],
    }


def layer_rows(res: Any) -> list[dict[str, Any]]:
    """Filas ``{layer, name, status, reason, fix}`` del resultado de anotar.

    Recorre ``res["layer_status"]`` en el orden real del pipeline, añade una
    fila por cada entrada de ``res["degraded"]`` que no esté representada (las
    capas de anotación base, p. ej. CDS) y nunca lanza: un ``res`` incompleto
    devuelve solo las filas que se puedan construir.
    """
    if not isinstance(res, Mapping):
        return []
    layer_status = _as_mapping(res.get("layer_status"))
    degraded = _degraded_entries(res)
    rows: list[dict[str, Any]] = []
    seen: set[str] = set()

    # Un res mínimo puede traer el objeto de la capa sin layer_status.
    def _has_payload(layer: str) -> bool:
        return bool(_layer_payload(res, layer))

    ordered = [
        layer for layer in LAYER_ORDER
        if layer in layer_status or _has_payload(layer)
    ]
    ordered += sorted(
        layer for layer in layer_status if layer not in LAYER_ORDER
    )

    for layer in ordered:
        if layer in seen:
            continue
        payload = _layer_payload(res, layer)
        status = layer_status.get(layer) or payload.get("status")
        rows.append(_layer_row(res, layer, status, degraded))
        seen.add(layer)

    # Capas que solo constan en degraded (p. ej. cds sin pyrodigal).
    fallback_order = [key for key in DEGRADED_ORDER if key in LAYER_INFO]
    for entry in degraded:
        layer_name = str(entry.get("layer") or "")
        option = str(entry.get("option") or "")
        key = option if option in LAYER_INFO else layer_name
        if key not in LAYER_INFO:
            key = "annotate"
        reason = str(entry.get("reason") or "").strip()
        if key in seen:
            row = next((item for item in rows if item["layer"] == key), None)
            if row is not None and reason and row["reason"] in ("", REASON_FALLBACK):
                # La capa no informó motivo propio: se usa el de degraded.
                row["reason"] = reason
            continue
        status = entry.get("status") or "not_available"
        info = _layer_info(key)
        rows.append({
            "layer": key,
            "name": info["name"],
            "status": _status_icon(status, False),
            "reason": reason or REASON_FALLBACK,
            "fix": info["fix"],
        })
        seen.add(key)

    # Orden final de las capas de anotación base, al final de la tabla.
    rank = {key: index for index, key in enumerate(fallback_order)}
    rows.sort(key=lambda row: (
        1 if row["layer"] in rank else 0,
        rank.get(row["layer"], 0),
    ))
    return rows


def layer_summary(res: Any) -> dict[str, int]:
    """Resumen de la tabla: ``{ok, omitidas, errores, total}``."""
    rows = layer_rows(res)
    ok = sum(1 for row in rows if row["status"] == ICON_OK)
    errors = sum(1 for row in rows if row["status"] == ICON_FAIL)
    return {
        "ok": ok,
        "omitidas": len(rows) - ok - errors,
        "errores": errors,
        "total": len(rows),
    }


# ---------------------------------------------------------------------------
# Diagnóstico de doctor (helpers puros)
# ---------------------------------------------------------------------------
def status_rows(checks: Any) -> list[dict[str, Any]]:
    """Filas de la tabla de estado de ``webapp.doctor``.

    Acepta objetos ``Check`` (o cualquier objeto con esos atributos) y dicts.
    Una lista vacía, ``None`` o entradas inválidas devuelven una tabla vacía;
    nunca se lanza por un check raro.
    """
    if not isinstance(checks, Sequence) or isinstance(checks, (str, bytes)):
        return []
    rows: list[dict[str, Any]] = []
    for check in checks:
        if check is None:
            continue
        status = str(_field(check, "status", "") or "").strip().lower()
        rows.append({
            "category": str(_field(check, "category", "") or ""),
            "status": status,
            "icon": DOCTOR_STATUS_ICONS.get(status, ICON_WARN),
            "label": str(_field(check, "label", "") or ""),
            "detail": str(_field(check, "detail", "") or ""),
            "fix": str(_field(check, "fix", "") or ""),
            "required": bool(_field(check, "required", False)),
        })
    return rows


def _doctor_status_label(status: str) -> str:
    """Etiqueta corta y traducible de un estado de doctor."""
    if status == "ok":
        return tr("correcto")
    if status == "warn":
        return tr("aviso")
    if status == "optional":
        return tr("opcional")
    if status == "missing":
        return tr("falta")
    if status == "error":
        return tr("error")
    return status


def _fallback_summary(rows: list[dict[str, Any]]) -> dict[str, Any]:
    """Resumen calculado a partir de las filas si doctor no da ``summary``."""
    summary: dict[str, Any] = {
        "ok": 0, "missing": 0, "warn": 0, "optional": 0, "error": 0,
        "total": len(rows), "required_missing": [],
    }
    for row in rows:
        status = row["status"]
        if status in summary and isinstance(summary[status], int):
            summary[status] += 1
        if status == "missing" and row["required"]:
            summary["required_missing"].append(row["label"])
    return summary


# ---------------------------------------------------------------------------
# Instalación guiada: único punto que ejecuta un subproceso
# ---------------------------------------------------------------------------
def _tail(text: str, limit: int = OUTPUT_TAIL_CHARS) -> str:
    """Últimas ``limit`` letras de la salida, sin espacios sobrantes."""
    text = str(text or "").strip()
    if len(text) <= limit:
        return text
    return text[-limit:]


def run_setup(data_root: Path | str, *, panels: bool) -> dict[str, Any]:
    """Ejecuta ``webapp.setup_data`` y devuelve ``{ok, code, output, command}``.

    ``panels=True`` instala solo los paneles incluidos en el repositorio (sin
    red); ``panels=False`` descarga Swiss-Prot, Rhea y el modelo ORCA. Nunca
    lanza: un fallo, un ``OSError`` o un tiempo de espera se devuelven como
    resultado con ``ok=False`` y el motivo en ``output``.
    """
    command = [
        sys.executable, "-m", SETUP_MODULE,
        "--data-root", str(data_root),
    ]
    if panels:
        command.append("--panels")
    result: dict[str, Any] = {
        "ok": False, "code": None, "output": "", "command": command,
    }
    try:
        proc = subprocess.run(
            command, capture_output=True, text=True, timeout=SETUP_TIMEOUT_S,
            cwd=str(PROJECT_ROOT),
        )
    except subprocess.TimeoutExpired:
        result["output"] = tr(
            "Tiempo de espera agotado: el comando tardó más de {minutes} "
            "minutos. Revisa la salida en una terminal."
        ).format(minutes=SETUP_TIMEOUT_S // 60)
        return result
    except (OSError, ValueError) as exc:
        result["output"] = (
            tr("No se pudo ejecutar el comando:") + " "
            + f"{type(exc).__name__}: {exc}"
        )
        return result

    stdout = str(getattr(proc, "stdout", "") or "")
    stderr = str(getattr(proc, "stderr", "") or "")
    combined = stdout
    if stderr.strip():
        combined = (combined.rstrip() + "\n" + stderr).strip()
    code = getattr(proc, "returncode", None)
    result.update(ok=code == 0, code=code, output=_tail(combined))
    return result


# ---------------------------------------------------------------------------
# doctor: import perezoso y tolerante
# ---------------------------------------------------------------------------
def _load_doctor() -> Any:
    """Importa ``webapp.doctor`` (o ``doctor``) sin romper si no está."""
    try:
        if __package__:
            from . import doctor as module  # noqa: PLC0415
        else:
            import doctor as module  # noqa: PLC0415
        return module
    except Exception:  # noqa: BLE001 - doctor puede no existir todavía
        pass
    try:
        from webapp import doctor as module  # noqa: PLC0415
        return module
    except Exception:  # noqa: BLE001
        return None


def _doctor_run_checks(doctor: Any, data_root: Path,
                       out_root: Path) -> list[Any]:
    """Llama a ``doctor.run_checks`` adaptándose a su firma real."""
    run_checks = getattr(doctor, "run_checks", None)
    if not callable(run_checks):
        raise AttributeError("doctor.run_checks no existe")
    roots = {"data_root": data_root, "out_root": out_root}
    try:
        params = inspect.signature(run_checks).parameters
    except (TypeError, ValueError):
        return list(run_checks(data_root, out_root))

    kwargs: dict[str, Any] = {}
    for name, param in params.items():
        if param.kind in (inspect.Parameter.VAR_POSITIONAL,
                          inspect.Parameter.VAR_KEYWORD):
            continue
        lowered = name.lower()
        if "out" in lowered:
            kwargs[name] = out_root
        elif "data" in lowered or lowered in ("root", "project_root", "base"):
            kwargs[name] = data_root
        elif param.default is not inspect.Parameter.empty:
            continue
        else:  # firma desconocida: se intenta la posición clásica
            return list(run_checks(data_root, out_root))
    try:
        return list(run_checks(**kwargs))
    except TypeError:  # firma inesperada: último recurso posicional
        return list(run_checks(data_root, out_root))


def _doctor_summary(doctor: Any, checks: list[Any],
                    rows: list[dict[str, Any]]) -> dict[str, Any]:
    """``doctor.summary(checks)`` con respaldo calculado localmente."""
    summary = getattr(doctor, "summary", None)
    if callable(summary):
        try:
            value = summary(checks)
        except Exception:  # noqa: BLE001 - el diagnóstico no tumba la GUI
            value = None
        if isinstance(value, Mapping):
            return dict(value)
    return _fallback_summary(rows)


# ---------------------------------------------------------------------------
# Streamlit (import perezoso)
# ---------------------------------------------------------------------------
def _streamlit() -> Any:
    import streamlit as st  # noqa: PLC0415 - la app ya lo tiene

    return st


def _as_path(value: Any, fallback: str) -> Path:
    try:
        return Path(value)
    except (TypeError, ValueError):
        return Path(fallback)


def _data_root_key(data_root: Path, out_root: Path) -> str:
    return f"{_CHECKS_STATE}::{data_root}::{out_root}"


def _checks_table(rows: list[dict[str, Any]]) -> list[dict[str, str]]:
    """Convierte las filas de ``status_rows`` en la tabla visible."""
    table: list[dict[str, str]] = []
    for row in rows:
        table.append({
            tr("Categoría"): tr(row["category"]) if row["category"] else tr("Otros"),
            tr("Estado"): (
                f"{row['icon']} {_doctor_status_label(row['status'])}"
            ),
            tr("Comprobación"): tr(row["label"]),
            tr("Detalle"): tr(row["detail"]) or "—",
            tr("Arreglo"): tr(row["fix"]) or "—",
        })
    return table


def _checks_summary(st: Any, summary: Mapping[str, Any]) -> None:
    """Línea de resumen del diagnóstico + aviso de obligatorios faltantes."""
    def _count(key: str) -> int:
        value = summary.get(key)
        return value if isinstance(value, int) and not isinstance(value, bool) else 0

    parts = [
        tr("✅ {n} correctos").format(n=_count("ok")),
        tr("❌ {n} faltan").format(n=_count("missing")),
        tr("⚠️ {n} avisos").format(n=_count("warn")),
        tr("⏭️ {n} opcionales").format(n=_count("optional")),
        tr("Total: {n}").format(n=_count("total")),
    ]
    st.markdown(" · ".join(parts))
    required = summary.get("required_missing")
    if isinstance(required, Sequence) and not isinstance(required, (str, bytes)):
        labels = [str(item) for item in required if item]
        if labels:
            st.warning(tr("Faltan recursos obligatorios:") + " " + ", ".join(labels))
    elif isinstance(required, int) and not isinstance(required, bool) and required > 0:
        st.warning(tr("{n} recursos obligatorios faltan.").format(n=required))


def _setup_result(st: Any, outcome: Mapping[str, Any]) -> None:
    """Resultado del último comando de instalación (código + últimas líneas)."""
    if not isinstance(outcome, Mapping) or not outcome:
        return
    code = outcome.get("code")
    if outcome.get("ok"):
        st.success(tr("Comando completado (código {code}).").format(code=code))
    elif code is None:
        st.error(tr("No se pudo ejecutar el comando."))
    else:
        st.error(tr("El comando falló (código {code}).").format(code=code))
    command = outcome.get("command")
    if isinstance(command, Sequence) and not isinstance(command, (str, bytes)):
        st.caption(tr("Comando:") + " " + " ".join(str(part) for part in command))
    output = str(outcome.get("output") or "").strip()
    st.code(output or tr("(sin salida)"), language="text")


def _sudo_commands(checks: Sequence[Any]) -> list[str]:
    """Comandos ``sudo`` que propone doctor (o el comando de referencia)."""
    commands: list[str] = []
    for check in checks or []:
        fix = str(_field(check, "fix", "") or "").strip()
        if fix.startswith("sudo ") and fix not in commands:
            commands.append(fix)
    return commands or [TOOLS_APT_COMMAND]


def render_system_status(data_root: Any, out_root: Any) -> None:
    """Expander colapsado con el estado del sistema y la instalación guiada.

    Se pinta una vez en el modo Anotar. El diagnóstico se guarda en
    ``st.session_state`` para no repetirlo en cada rerun; «🔄 Volver a
    comprobar» lo invalida. Si ``webapp.doctor`` no está disponible, se avisa y
    los botones de instalación siguen funcionando.
    """
    st = _streamlit()
    data_root = _as_path(data_root, "data")
    out_root = _as_path(out_root, "out")
    checks_key = _data_root_key(data_root, out_root)

    with st.expander(tr(EXPANDER_LABEL), expanded=False):
        st.caption(tr(SYSTEM_NOTE))
        doctor = _load_doctor()
        checks = st.session_state.get(checks_key)
        if checks is None and doctor is not None:
            try:
                checks = _doctor_run_checks(doctor, data_root, out_root)
                st.session_state[checks_key] = checks
            except Exception as exc:  # noqa: BLE001 - aviso, no traza
                st.warning(
                    tr("No se pudo ejecutar el diagnóstico:")
                    + f" {type(exc).__name__}: {exc}"
                )
                checks = []
        if doctor is None:
            st.warning(
                tr(
                    "El diagnóstico interno (`python -m webapp.doctor`) no "
                    "está disponible en esta copia; revisa a mano los datos y "
                    "las herramientas."
                )
            )
        checks = list(checks or [])
        rows = status_rows(checks)
        if rows:
            _checks_summary(st, _doctor_summary(doctor, checks, rows))
            st.dataframe(_checks_table(rows), hide_index=True, width="stretch")
        st.divider()

        # --- datos descargables -------------------------------------------
        st.markdown("#### 💾 " + tr("Datos de la primera vez"))
        st.caption(
            tr(
                "Swiss-Prot, Rhea y el modelo ORCA (~220 MB, requiere red) se "
                "guardan en {root}. Los paneles incluidos no necesitan red.",
            ).format(root=data_root)
        )
        confirmed = st.checkbox(
            tr(CONFIRM_DOWNLOAD_LABEL), key="onboarding_confirm_download",
        )
        if st.button(
            tr(DOWNLOAD_LABEL), disabled=not confirmed,
            key="onboarding_download_data",
        ):
            with st.spinner(tr("Descargando datos (puede tardar varios minutos)…")):
                st.session_state[_LAST_SETUP_STATE] = run_setup(
                    data_root, panels=False,
                )
        if st.button(tr(PANELS_LABEL), key="onboarding_install_panels"):
            with st.spinner(tr("Instalando paneles incluidos (sin red)…")):
                st.session_state[_LAST_SETUP_STATE] = run_setup(
                    data_root, panels=True,
                )
        _setup_result(st, st.session_state.get(_LAST_SETUP_STATE) or {})
        if st.button(tr(RECHECK_LABEL), key="onboarding_recheck"):
            st.session_state.pop(checks_key, None)
            st.session_state.pop(_LAST_SETUP_STATE, None)
            st.rerun()
        st.caption(
            tr(
                "No se descarga Pfam-A (~600 MB) ni Rfam.cm (~315 MB): los "
                "paneles incluidos cubren las capas de dominio, membrana, "
                "ncRNA y rRNA."
            )
        )
        st.divider()

        # --- herramientas del sistema: solo se muestran -------------------
        st.markdown("#### 🧰 " + tr("Herramientas del sistema"))
        st.caption(
            tr("La app no ejecuta comandos sudo: cópialos en una terminal.")
        )
        st.code("\n".join(_sudo_commands(checks)), language="bash")
        st.markdown(
            tr("📘 Guía completa de instalación: [docs/INSTALL.md]({url})").format(
                url=INSTALL_DOCS_URL,
            )
        )


def _layer_gives(layer: str) -> str:
    info = _layer_info(layer)
    return info.get("gives", "")


def render_layer_status(res: Any) -> None:
    """Resumen de capas de un resultado de FASTA (antes de las pestañas).

    Muestra un ``st.caption`` con «N capas ok · M omitidas» y, solo si hay
    omisiones, la tabla de capas omitidas con motivo y cómo activarlas. No
    afirma nada que el pipeline no haya calculado.
    """
    rows = layer_rows(res)
    if not rows:
        return
    st = _streamlit()
    summary = layer_summary(res)
    ok = summary["ok"]
    omitted = summary["omitidas"]
    errors = summary["errores"]
    total = summary["total"]

    parts = [
        tr("{ok} capas ok").format(ok=ok),
        tr("{n} omitidas").format(n=omitted),
    ]
    if errors:
        parts.append(tr("{n} con error").format(n=errors))
    st.caption(" · ".join(parts))

    pending = [row for row in rows if row["status"] != ICON_OK]
    if not pending:
        st.caption(tr("✅ Todas las capas se ejecutaron sin omisiones."))
        return

    st.caption(tr(LAYER_NOTE))
    table = []
    for row in pending:
        table.append({
            tr("Capa"): tr(row["name"]),
            tr("Estado"): row["status"],
            tr("Motivo"): tr(row["reason"]) or tr("no disponible"),
            tr("Qué aporta"): tr(_layer_gives(row["layer"])) or "—",
            tr("Cómo activarla"): tr(row["fix"]) or "—",
        })
    st.dataframe(table, hide_index=True, width="stretch")
    st.caption(tr("Total de capas evaluadas: {total}.").format(total=total))


__all__ = [
    "CONFIRM_DOWNLOAD_LABEL",
    "DEGRADED_ORDER",
    "DOWNLOAD_LABEL",
    "EXPANDER_LABEL",
    "ICON_FAIL",
    "ICON_OK",
    "ICON_SKIP",
    "ICON_WARN",
    "LAYER_INFO",
    "LAYER_NOTE",
    "LAYER_ORDER",
    "PANELS_LABEL",
    "RECHECK_LABEL",
    "SYSTEM_NOTE",
    "layer_rows",
    "layer_summary",
    "render_layer_status",
    "render_system_status",
    "run_setup",
    "status_rows",
]
