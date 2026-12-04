"""Página consolidada de Estructura (Fase 2 del rediseño).

Reúne pockets, metales, modelo mecánico y modelo 3D en una página. Antes eran
dos modos separados (Estructura y Metales) más pestañas propias. Los modos
antiguos redirigen aquí con la subvista correcta.
"""
from __future__ import annotations

from pathlib import Path

try:  # paquete
    from .i18n import tr
except ImportError:  # app.py con webapp/ en sys.path
    from i18n import tr  # type: ignore

SUBVIEWS: tuple[tuple[str, str], ...] = (
    ("pockets", "Pockets (P2Rank)"),
    ("metales", "Metales"),
    ("mecanico", "Modelo mecánico"),
    ("3d", "Modelo 3D"),
)
DEFAULT_SUBVIEW = "pockets"
SESSION_KEY = "subview_structure"


def subview_labels() -> list[str]:
    return [label for _, label in SUBVIEWS]


def normalize_subview(value: str | None) -> str:
    keys = {key for key, _ in SUBVIEWS}
    return value if value in keys else DEFAULT_SUBVIEW


def render(data_root: Path | str, out_root: Path | str, genome: str,
           subview: str | None = None, navigate=None) -> None:
    """Dibuja la página de estructura y delega en la vista activa."""
    import streamlit as st

    if subview:
        st.session_state[SESSION_KEY] = normalize_subview(subview)
    current = normalize_subview(st.session_state.get(SESSION_KEY))
    st.subheader("🕳️ " + tr("Estructura de la especie activa"))
    st.caption(tr(
        "Estructuras, bolsillos, metales y modelos de la especie activa. Un "
        "bolsillo no es una función: cada subvista declara su límite."))
    labels = dict(SUBVIEWS)
    chosen = st.radio(
        tr("Ver"), [key for key, _ in SUBVIEWS],
        index=[key for key, _ in SUBVIEWS].index(current),
        format_func=lambda key: tr(labels.get(key, key)), horizontal=True,
        key="struct_subview_radio", label_visibility="collapsed")
    st.session_state[SESSION_KEY] = chosen
    if chosen == "pockets":
        import pockets_view

        pockets_view.render(Path(data_root), genome)
    elif chosen == "metales":
        import metals_view

        metals_view.render(Path(data_root), genome=genome)
    elif chosen == "mecanico":
        import mechanistic_view

        mechanistic_view.render(Path(data_root))
    else:
        import mechanistic_3d_view

        mechanistic_3d_view.render(Path(data_root))


__all__ = ["DEFAULT_SUBVIEW", "SESSION_KEY", "SUBVIEWS", "normalize_subview",
           "render", "subview_labels"]
