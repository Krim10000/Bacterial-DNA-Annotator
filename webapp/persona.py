"""Perfil de audiencia de la GUI: Estudiante o Investigación.

El perfil **no cambia la ciencia**: elige qué se muestra por defecto, con qué
densidad y con qué vocabulario, y decide si la sección *Avanzado* existe para
esa persona. Igual que el idioma, se persiste en ``.cache/ui_config.json`` y se
puede cambiar en cualquier momento desde la cabecera.

Uso típico::

    import persona
    persona.ensure_profile()
    persona.get_profile()          # "estudiante" | "investigacion"
    persona.is_research()          # True/False
    opts = persona.preset("guiado")  # opciones de anotación recomendadas

El módulo no importa Streamlit al cargarse (las funciones de persistencia
funcionan en tests) salvo en :func:`profile_selector`, que se llama desde la
GUI.
"""
from __future__ import annotations

import json
from pathlib import Path
from typing import Any

PROJECT_ROOT = Path(__file__).resolve().parents[1]
UI_CFG = PROJECT_ROOT / ".cache" / "ui_config.json"

#: Perfiles disponibles, en el orden del selector. El profesor/investigador es
#: el valor por defecto para no esconder funciones a usuarios existentes; el
#: perfil estudiante se activa explícitamente.
PROFILES = ("investigacion", "estudiante")
DEFAULT_PROFILE = "investigacion"

LABELS = {
    "investigacion": "🔬 Investigación",
    "estudiante": "🎓 Estudiante",
}
SHORT_LABELS = {
    "investigacion": "Investigación",
    "estudiante": "Estudiante",
}
HELP = {
    "investigacion": (
        "Muestra evidencia completa, parámetros, manifiestos, exportaciones y "
        "la sección Avanzado. Recomendado para investigación."),
    "estudiante": (
        "Explicaciones claras, sin parámetros, con foco en qué se encontró y "
        "qué NO prueba. Recomendado para enseñanza media."),
}

#: Presets de anotación. Las claves coinciden con ``pipeline_adapter.DEFAULT_OPTIONS``.
PRESETS: dict[str, dict[str, Any]] = {
    "guiado": {
        "cds": True, "trna": True, "rrna": True, "ghost": True,
        "deserts": True, "esm": False, "esm_top": 0,
        "ncrna": True, "taxonomy": True, "functional": True,
        "domains": True, "context": True, "structural_b": True,
        "structural_b_filters": True, "complexes": True, "regulation": True,
        "membrane": True, "oric": True, "metabolic": False,
        "min_region_len": 150, "min_aa": 60,
    },
    "completo": {
        "cds": True, "trna": True, "rrna": True, "ghost": True,
        "deserts": True, "esm": False, "esm_top": 0,
        "ncrna": True, "taxonomy": True, "functional": True,
        "domains": True, "context": True, "structural_b": True,
        "structural_b_filters": True, "complexes": True, "regulation": True,
        "membrane": True, "oric": True, "metabolic": True,
        "min_region_len": 150, "min_aa": 60,
    },
}

PRESET_LABELS = {
    "guiado": "Análisis guiado (recomendado)",
    "completo": "Análisis completo",
    "personalizado": "Personalizado",
}


# ---------------------------------------------------------------------------
# Persistencia (misma convención que i18n)
# ---------------------------------------------------------------------------
def _load_ui() -> dict[str, Any]:
    try:
        data = json.loads(UI_CFG.read_text(encoding="utf-8"))
        return data if isinstance(data, dict) else {}
    except (OSError, ValueError):
        return {}


def _save_ui(values: dict[str, Any]) -> None:
    try:
        current = _load_ui()
        current.update(values)
        UI_CFG.parent.mkdir(parents=True, exist_ok=True)
        tmp = UI_CFG.with_suffix(".tmp")
        tmp.write_text(json.dumps(current, ensure_ascii=False), encoding="utf-8")
        tmp.replace(UI_CFG)
    except OSError:
        pass


def _state() -> dict[str, Any] | None:
    """session_state si Streamlit está activo; ``None`` en tests/CLI."""
    try:
        import streamlit as st  # type: ignore

        return st.session_state
    except Exception:  # noqa: BLE001 - sin Streamlit
        return None


# ---------------------------------------------------------------------------
# API
# ---------------------------------------------------------------------------
def get_profile() -> str:
    """Perfil activo (por defecto ``investigacion``)."""
    state = _state()
    if state is not None:
        value = state.get("perfil")
        if value in PROFILES:
            return value
    value = _load_ui().get("perfil")
    return value if value in PROFILES else DEFAULT_PROFILE


def set_profile(profile: str) -> str:
    """Fija y persiste el perfil; devuelve el perfil efectivo."""
    if profile not in PROFILES:
        return get_profile()
    state = _state()
    if state is not None:
        state["perfil"] = profile
        state.pop("expert_mode", None)  # el cambio de perfil replantea Avanzado
    _save_ui({"perfil": profile})
    return profile


def ensure_profile() -> str:
    """Inicializa session_state desde el archivo (idempotente)."""
    profile = get_profile()
    state = _state()
    if state is not None and state.get("perfil") not in PROFILES:
        state["perfil"] = profile
    return profile


def is_research() -> bool:
    return get_profile() == "investigacion"


def is_student() -> bool:
    return get_profile() == "estudiante"


def is_expert() -> bool:
    """Modo experto: solo dentro de Investigación (oculto para estudiantes)."""
    if not is_research():
        return False
    state = _state()
    return bool(state.get("expert_mode")) if state is not None else False


def set_expert(enabled: bool) -> bool:
    if not is_research():
        enabled = False
    state = _state()
    if state is not None:
        state["expert_mode"] = bool(enabled)
    return bool(enabled)


def can_see_audience(audience: str) -> bool:
    """¿El perfil activo puede ver una sección/página con esa audiencia?"""
    if audience in ("", "all", None):
        return True
    if audience == "investigacion":
        return is_research()
    if audience == "experto":
        return is_research() and is_expert()
    return True


def preset(name: str = "guiado") -> dict[str, Any]:
    """Copia de un preset de anotación (nunca el dict original)."""
    return dict(PRESETS.get(name, PRESETS["guiado"]))


def default_result_level() -> int:
    """Nivel de resultado abierto por defecto: 2 investigación, 1 estudiante."""
    return 2 if is_research() else 1


def label() -> str:
    return SHORT_LABELS.get(get_profile(), get_profile())


def profile_selector() -> str:
    """Selector compacto para la cabecera; devuelve el perfil efectivo."""
    try:
        import streamlit as st  # type: ignore
    except Exception:  # pragma: no cover - sin Streamlit
        return get_profile()
    from i18n import tr  # import local para evitar ciclos

    current = get_profile()
    options = list(PROFILES)
    chosen = st.selectbox(
        "👤 " + tr("Perfil"),
        options,
        index=options.index(current),
        format_func=lambda p: tr(LABELS.get(p, p)),
        key="perfil_selector",
        help=tr("El perfil cambia la densidad y el vocabulario, nunca los "
                "resultados."),
    )
    if chosen != current:
        set_profile(chosen)
        st.rerun()
    return chosen


__all__ = [
    "DEFAULT_PROFILE", "HELP", "LABELS", "PRESETS", "PRESET_LABELS",
    "PROFILES", "SHORT_LABELS", "can_see_audience", "default_result_level",
    "ensure_profile", "get_profile", "is_expert", "is_research", "is_student",
    "label", "preset", "profile_selector", "set_expert", "set_profile",
]
