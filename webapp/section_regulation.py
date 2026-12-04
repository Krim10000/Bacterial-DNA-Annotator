"""Página consolidada de Regulación (Fase 2 del rediseño).

Reúne en una sola página por pregunta lo que antes estaba repartido en cuatro
modos (Sigma, Etiquetas, Regulón y Ciclos regulatorios). La ciencia no cambia:
cada subvista delega en su módulo de siempre. Los modos antiguos redirigen aquí
con la subvista correspondiente.
"""
from __future__ import annotations

from pathlib import Path

try:  # paquete
    from .i18n import tr
except ImportError:  # app.py con webapp/ en sys.path
    from i18n import tr  # type: ignore

SUBVIEWS: tuple[tuple[str, str], ...] = (
    ("sigma", "Sigma y promotores"),
    ("sigma_3d", "Sigma: 3D y bolsillos"),
    ("etiquetas", "Etiquetas funcionales"),
    ("regulon", "Regulón y motivos"),
    ("ciclos", "Ciclos regulatorios"),
)
DEFAULT_SUBVIEW = "sigma"
SESSION_KEY = "subview_regulacion"


def subview_labels() -> list[str]:
    return [label for _, label in SUBVIEWS]


def normalize_subview(value: str | None) -> str:
    keys = {key for key, _ in SUBVIEWS}
    return value if value in keys else DEFAULT_SUBVIEW


def render(data_root: Path | str, out_root: Path | str, genome: str,
           subview: str | None = None, navigate=None) -> None:
    """Dibuja la página de regulación y delega en la vista activa."""
    import streamlit as st

    if not genome:
        st.warning(tr("No hay genoma abierto. Sube un FASTA o abre uno del "
                      "catálogo."))
        return
    if subview:
        st.session_state[SESSION_KEY] = normalize_subview(subview)
    current = normalize_subview(st.session_state.get(SESSION_KEY))
    st.subheader("🧩 " + tr("Regulación"))
    st.caption(tr(
        "Operones, promotores, factores sigma, reguladores y ciclos en una "
        "sola página. Cada pestaña es una fuente de evidencia distinta: no "
        "las mezcles como si fueran lo mismo."))
    labels = dict(SUBVIEWS)
    chosen = st.radio(
        tr("Ver"), [key for key, _ in SUBVIEWS],
        index=[key for key, _ in SUBVIEWS].index(current),
        format_func=lambda key: tr(labels.get(key, key)), horizontal=True,
        key="reg_subview_radio", label_visibility="collapsed")
    st.session_state[SESSION_KEY] = chosen
    if chosen == "sigma":
        import sigma_view

        sigma_view.render(Path(data_root), genome)
    elif chosen == "sigma_3d":
        import sigma_pockets_view

        sigma_pockets_view.render(Path(data_root), genome=genome)
    elif chosen == "etiquetas":
        import labels_view

        labels_view.render(Path(data_root), genome)
    elif chosen == "regulon":
        import regulatory_view

        regulatory_view.render(Path(data_root), genome)
    else:
        import control_view

        control_view.render(Path(data_root), genome)


__all__ = ["DEFAULT_SUBVIEW", "SESSION_KEY", "SUBVIEWS", "normalize_subview",
           "render", "subview_labels"]
