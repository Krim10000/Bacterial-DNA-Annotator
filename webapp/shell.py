"""Shell de la GUI: cabecera, contexto, perfil, idioma y navegación por tareas.

Este módulo concentra lo que antes estaba repartido en ``app.py``: la cabecera
persistente, el sector de "Mi genoma / Catálogo", el selector de perfil, el
selector de idioma y el menú lateral de 7 secciones.

Reglas:

- El contexto se resuelve aquí y en :mod:`context`; ``app.py`` solo lo consume.
- La navegación se deriva de :mod:`pages` (``SECTIONS``/``SECTION_PAGES``); no
  hay listas de modos escritas a mano.
- Los modos históricos (``?modo=``) se resuelven en ``app.py``; este módulo
  navega entre páginas canónicas.
- No ejecuta ciencia ni lee datos de resultados.
"""
from __future__ import annotations

from pathlib import Path
from typing import Any

try:  # paquete (webapp.shell)
    from . import context, pages, persona
    from .i18n import language_selector, tr
except ImportError:  # ejecución con webapp/ en sys.path (app.py)
    import context  # type: ignore
    import pages  # type: ignore
    import persona  # type: ignore
    from i18n import language_selector, tr  # type: ignore


def go_to(page_key: str, *, rerun: bool = False) -> None:
    """Navega a una página canónica y mantiene la URL y el estado alineados."""
    import streamlit as st

    page = pages.get_page(page_key)
    if page is None:
        return
    st.session_state["mode_key"] = page_key
    st.session_state["nav_page"] = page_key
    try:
        st.session_state["mode_sel"] = page.label()
    except Exception:  # noqa: BLE001
        pass
    try:
        st.query_params["modo"] = pages.MODE_QUERY_VALUES.get(page_key, page_key)
        st.session_state["_mode_from_url"] = st.query_params.get("modo")
        genome = context.context_genome()
        if genome:
            st.query_params["contexto"] = f"mi_genoma:{genome}"
    except Exception:  # noqa: BLE001 - sin query params
        pass
    if rerun:
        st.rerun()


# ---------------------------------------------------------------------------
# Cabecera
# ---------------------------------------------------------------------------
def _context_chip(data_root: str | Path) -> None:
    """Chip del contexto con selector; ``Catálogo`` es solo lectura."""
    import streamlit as st

    data_root = Path(data_root)
    ctx = context.get_context()
    if ctx.is_open:
        title = f"🦠 {ctx.genome} · {context.origin_label(ctx)}"
    else:
        title = "🦠 " + tr("Abrir un genoma")
    with st.popover(title, help=tr(
            "Genoma que usan las vistas de especie. El catálogo es solo "
            "lectura y no cambia este contexto.")):
        ctx = context.get_context()
        st.caption(tr("Contexto activo:"))
        st.markdown(
            f"**{ctx.genome or tr('ninguno')}** · "
            f"{context.origin_label(ctx)}")
        if ctx.is_uploaded:
            st.caption(tr("Genoma subido en esta u otra sesión (datos "
                          "temporales guardados en `out/genomas/`)."))
        if ctx.is_open and st.button("📋 " + tr("Abrir resumen"),
                                     key="ctx_open_summary",
                                     width="stretch"):
            go_to("resumen", rerun=True)
        st.divider()
        genomes = context.catalog_genomes(data_root)
        if genomes:
            picked = st.selectbox(
                tr("Abrir un genoma del catálogo"), genomes,
                key="ctx_catalog_pick", index=0,
                help=tr("Abrirlo aquí lo convierte en Mi genoma. Navegar el "
                        "catálogo no cambia el contexto por sí solo."))
            if st.button("🦠 " + tr("Abrir como mi genoma"),
                         key="ctx_open_catalog", width="stretch"):
                context.open_catalog_genome(picked, data_root)
                st.rerun()
        else:
            st.caption(tr("No hay genomas anotados en `data/regulation/`. "
                          "Sube un FASTA o descarga/genera los datos del "
                          "catálogo."))
        demo_genes = Path(__file__).resolve().parent / "demo" / "genes.tsv"
        if demo_genes.exists():
            if st.button("🧬 " + tr("Usar el genoma de demostración"),
                         key="ctx_open_demo", width="stretch"):
                context.open_demo(data_root)
                st.rerun()
        if ctx.is_open and st.button("✖️ " + tr("Cerrar contexto"),
                                     key="ctx_close", width="stretch"):
            context.close_context()
            st.rerun()


def _status_summary(data_root: str | Path, out_root: str | Path) -> dict[str, Any]:
    """Resumen cacheado del doctor para el punto de estado de la cabecera."""
    import streamlit as st

    cached = st.session_state.get("_doctor_summary")
    if isinstance(cached, dict):
        return cached
    try:
        from .doctor import run_checks, summary

        value = summary(run_checks(data_root, out_root))
    except Exception:  # noqa: BLE001 - el doctor es opcional
        value = {}
    st.session_state["_doctor_summary"] = value
    return value


def _status_badge(data_root: str | Path, out_root: str | Path) -> None:
    import streamlit as st

    summary = _status_summary(data_root, out_root)
    missing = int(summary.get("required_missing", 0) or 0)
    icon = "🟢" if summary and missing == 0 else ("🟡" if summary else "⚪")
    with st.popover(icon + " " + tr("Estado"), help=tr(
            "Diagnóstico de instalación: paquetes, herramientas, datos y "
            "paneles.")):
        if not summary:
            st.caption(tr("Diagnóstico no disponible."))
        else:
            st.markdown(
                f"✅ {summary.get('ok', 0)} · "
                f"❌ {summary.get('missing', 0)} · "
                f"⚠️ {summary.get('warn', 0)} · "
                f"⏭️ {summary.get('optional', 0)}")
            if missing:
                st.warning(tr("Faltan {n} requisitos obligatorios.").format(n=missing))
            st.caption(tr("Los datos y herramientas opcionales se pueden "
                          "instalar cuando haga falta."))
        if st.button("🩺 " + tr("Ver estado completo"),
                     key="status_open_page", width="stretch"):
            go_to("status", rerun=True)


def _help_popover() -> None:
    import streamlit as st

    with st.popover("❓ " + tr("Ayuda")):
        st.markdown("**" + tr("Cómo leer los resultados") + "**")
        st.caption(tr(
            "Un **candidato** no es un cierre; una **hipótesis** no es una "
            "confirmación. Cada tabla conserva su fuente, su estado y sus "
            "límites."))
        if st.button("🩺 " + tr("Estado y glosario completo"),
                     key="help_go_status", width="stretch"):
            go_to("status", rerun=True)
        if st.button("🙏 " + tr("Créditos y herramientas"),
                     key="help_go_credits", width="stretch"):
            go_to("credits", rerun=True)


def _render_language_selector() -> None:
    """Selector de idioma tolerante a un ``i18n`` viejo en memoria.

    Streamlit reejecuta el script en cada rerun, pero no recarga módulos ya
    importados. Si el servidor se arrancó antes de que ``language_selector``
    aceptara ``container``, la llamada nueva daría ``TypeError``. En ese caso
    se cae al selector clásico de la barra lateral: la app sigue funcionando
    (y al reiniciar el servidor se recupera la cabecera completa).
    """
    import streamlit as st

    try:
        language_selector(container=st)
    except TypeError:
        language_selector()


def render_header(data_root: str | Path, out_root: str | Path) -> None:
    """Cabecera persistente: identidad, contexto, perfil, idioma y estado."""
    import streamlit as st

    c1, c2, c3, c4, c5, c6 = st.columns([2.6, 2.3, 1.7, 1.5, 0.9, 0.9],
                                        vertical_alignment="center")
    with c1:
        st.markdown("### 🧬 " + tr("Anotador de ADN bacteriano"))
    with c2:
        _context_chip(data_root)
    with c3:
        persona.profile_selector()
    with c4:
        _render_language_selector()
    with c5:
        _status_badge(data_root, out_root)
    with c6:
        _help_popover()


# ---------------------------------------------------------------------------
# Navegación lateral
# ---------------------------------------------------------------------------
def render_navigation(current_page: str, data_root: str | Path) -> str:
    """Dibuja las 7 secciones y devuelve la página activa."""
    import streamlit as st

    profile = persona.get_profile()
    current_section = pages.section_for_page(current_page) or "inicio"
    st.sidebar.markdown("### 🧭 " + tr("Navegación"))
    for section in pages.sections(profile):
        is_open = section["id"] == current_section
        st.sidebar.markdown(
            f"**{tr(section.get('nav_label') or section['title'])}**")
        if is_open:
            st.sidebar.caption(tr(section.get("caption", "")))
        for page in pages.pages_for_section(
                section["id"], profile, expert=persona.is_expert()):
            st.sidebar.button(
                tr(page.label()),
                key=f"nav_{page.key}",
                type="primary" if page.key == current_page else "secondary",
                width="stretch",
                on_click=go_to,
                args=(page.key,),
            )
    st.sidebar.divider()
    if persona.is_research():
        expert = st.sidebar.toggle(
            "🧪 " + tr("Modo experto"),
            value=persona.is_expert(),
            help=tr("Muestra módulos, ramas y benchmarks experimentales."),
            key="expert_mode_toggle",
        )
        if expert != persona.is_expert():
            persona.set_expert(expert)
            st.rerun()
    st.sidebar.caption(tr(
        "Perfil") + f": {tr(persona.label())} · "
        + tr("contexto") + f": {context.context_genome() or '—'}")
    return current_page


def current_page_key() -> str:
    """Página activa según el estado, con respaldo por sección."""
    state = _state()
    page = str((state or {}).get("mode_key") or "")
    return page if pages.get_page(page) else "home"


def _state() -> dict[str, Any] | None:
    try:
        import streamlit as st

        return st.session_state
    except Exception:  # noqa: BLE001
        return None


__all__ = ["current_page_key", "go_to", "render_header", "render_navigation"]
