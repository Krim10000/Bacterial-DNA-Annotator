"""Representación complementaria de loop de ADN para la Infografía.

No es una pestaña ni un selector de casos: se muestra **solo** cuando la
infografía de Lazos de control está mostrando el loop que tiene un caso de
ADN curado (hoy, LacI). No reemplaza el grafo causal.
"""
from __future__ import annotations

import sys
from pathlib import Path
from typing import Any

import streamlit as st
import streamlit.components.v1 as components

WEBAPP = Path(__file__).resolve().parent
if str(WEBAPP) not in sys.path:
    sys.path.insert(0, str(WEBAPP))
ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from i18n import tr  # noqa: E402

from modules.dna_topology.view2d import laci_loop_case  # noqa: E402
from modules.dna_topology.view2d_design import (  # noqa: E402
    render_laci_design_svg,
)

#: Casos de loop físico disponibles, indexados por el `loop_id` de control_loops.
#: Solo se agregan casos con datos verificados/derivados documentados.
DNA_LOOP_CASES = {
    "lac": laci_loop_case,
}


def case_key_for_subject(subject: Any) -> str | None:
    """Devuelve la clave del caso de ADN para el sujeto de la infografía.

    No adivina por texto libre: usa el ``loop_id`` de control_loops y, como
    respaldo, el label exacto ``lacZYA``. Un operón/regulón no es un loop.
    """
    if str(getattr(subject, "kind", "")) != "loop":
        return None
    loop_id = str(getattr(subject, "loop_id", "") or "").strip().lower()
    if loop_id in DNA_LOOP_CASES:
        return loop_id
    label = str(getattr(subject, "operon_label", "") or "").strip().lower()
    if label == "laczya":
        return "lac"
    return None


def _case_allowed_for_genome(key: str, genome: str) -> bool:
    """Evita mostrar el caso LacI de K-12 en otra especie."""
    if key == "lac":
        return not genome or genome == "ecoli_k12"
    return True


def build_svg_for_subject(subject: Any) -> tuple[str, int, str] | None:
    """SVG del loop complementario, o ``None`` si el sujeto no tiene caso."""
    key = case_key_for_subject(subject)
    if key is None:
        return None
    genome = str(getattr(subject, "genome", "") or "").strip()
    if not _case_allowed_for_genome(key, genome):
        return None
    if key == "lac":
        svg = render_laci_design_svg(laci_loop_case())
        caption = (
            "Caso ilustrativo LacI O1–O3, no un loop detectado. Solo O1 tiene "
            "coordenada verificada; O2/O3 están not_located y el promotor es "
            "aproximado. La geometría no demuestra el loop; es una figura de "
            "estudio basada en literatura. No reemplaza el grafo causal."
        )
        return svg, 900, caption
    return None


def render_complementary(subject: Any, data_root: Path | None = None,
                         genome: str | None = None) -> bool:
    """Muestra el loop de ADN del mismo sujeto, si existe. Devuelve si mostró."""
    payload = build_svg_for_subject(subject)
    if payload is None:
        return False
    svg, height, caption = payload
    with st.expander("🧬 " + tr("Caso ilustrativo de loop de ADN"),
                     expanded=True):
        st.caption(caption)
        components.html(
            '<div style="background:#ffffff;border-radius:10px;overflow:auto">'
            + svg + "</div>",
            height=height, scrolling=True,
        )
        st.download_button(
            "⬇️ " + tr("Descargar SVG"), svg.encode("utf-8"),
            file_name="loop_dna_lac.svg", mime="image/svg+xml",
            key="loop_design_download",
        )
        st.caption(
            "Representación física complementaria. No es loop extrusion, no es "
            "una simulación 3D y no calcula ángulos de bending."
        )
    return True
