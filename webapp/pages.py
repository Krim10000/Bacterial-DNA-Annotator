"""Registro declarativo de páginas y modos de la GUI.

Este módulo mueve, **sin cambiar comportamiento**, los datos de navegación que
hoy viven en ``webapp/app.py``:

- ``MODE_LABELS``  → clave de modo → clave de texto en ``webapp/textos.py``.
- ``MENU_GROUPS``  → bloques del menú lateral (id, título, icono, descripción
  y modos, en el orden en que se muestran).
- ``MODE_QUERY_ALIASES`` / ``MODE_QUERY_VALUES`` → compatibilidad de enlaces
  ``?modo=``: alias históricos y valor canónico que se escribe en la URL.
- ``MODE_REQUIREMENTS`` → requisito funcional de cada modo
  (``species`` = especie activa, ``catalog`` = tablas del catálogo,
  ``none`` = no necesita datos de especie).
- ``PAGE_BRANCHES`` → ramas de ``modules/branches.py`` asociadas a cada
  pantalla (la coherencia se prueba en ``tests/test_pages.py``).

La lista de páginas (``PAGES``) se deriva de esos datos: no hay una tercera
copia que mantener. ``app.py`` puede sustituir sus dicts y funciones de
navegación por imports de aquí; hasta que lo haga, este módulo solo se usa en
tests y en ``webapp/module_ui.py`` para mostrar la pantalla asociada a una rama.

Nota de migración (requisitos)
------------------------------
``MODE_REQUIREMENTS`` declara el requisito del despacho real de ``app.py``:
``control`` exige especie activa (su rama lo comprueba) y ``metals`` lee el
catálogo. Los conjuntos de banner que usa ``app.py`` hoy (``_species_modes`` /
``_catalog_modes``) no incluyen esas dos claves; al migrar conviene usar
``requirement_for()`` para no duplicar la decisión.

Este módulo no importa Streamlit y no ejecuta nada al importarse.
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import Any, Mapping

#: Emoji/etiqueta del modo árbol: hoy no se usa en el menú (la etiqueta sale
#: de ``textos.py``); se conserva para no perder el dato al migrar app.py.
TREE_MODE_LABEL = "🌳 Árbol de vida"

# ---------------------------------------------------------------------------
# Etiquetas de modo (clave canónica -> clave de webapp/textos.py)
# ---------------------------------------------------------------------------
MODE_LABELS: dict[str, str] = {
    "annotate": "mode_annotate",
    "browser": "mode_browser",
    "sigma": "mode_sigma",
    "labels": "mode_labels",
    "regulatory": "mode_regulatory",
    "control": "mode_control",
    "tree": "mode_tree",
    "pathways": "mode_pathways",
    "metabolism": "mode_metabolism",
    "autopoiesis": "mode_autopoiesis",
    "structure": "mode_structure",
    "metals": "mode_metals",
    "composition": "mode_composition",
    "modules": "mode_modules",
    "reports": "mode_reports",
    "hypotheses": "mode_hypotheses",
    "credits": "mode_credits",
    "references": "mode_references",
    "regulacion": "mode_regulacion",
    "catalogo": "mode_catalogo",
    "descargas": "mode_descargas",
    "benchmarks": "mode_benchmarks",
    "api": "mode_api",
    # Pantallas nuevas del rediseño (Fase 0/1)
    "home": "mode_home",
    "resumen": "mode_resumen",
    "runs": "mode_runs",
    "status": "mode_status",
    "usabilidad": "mode_usabilidad",
    "plegado_local": "mode_plegado_local",
}

#: Etiquetas de respaldo si ``textos.py`` no tuviera la clave (no debería
#: ocurrir; son las que usaba ``app._mode_labels``).
MODE_LABEL_FALLBACK: dict[str, str] = {
    "metabolism": "🗺️ Metabolismo",
    "tree": "🌳 Árbol de vida",
    "regulatory": "🧩 Regulación",
    "control": "🕸️ Lazos de control",
    "pathways": "🧪 Rutas metabólicas",
}

# ---------------------------------------------------------------------------
# Secciones por TAREA (rediseño 2026-12): la navegación se deriva de aquí.
# ---------------------------------------------------------------------------
#: Secciones visibles del shell, en orden. ``audience`` limita la sección al
#: perfil indicado (``all`` = ambos).
SECTIONS: tuple[dict[str, Any], ...] = (
    {"id": "inicio", "title": "Inicio", "icon": "🏠", "nav_label": "🏠 Inicio", "audience": "all",
     "caption": "Qué quieres hacer, continuar un análisis y estado."},
    {"id": "empezar", "title": "Empezar", "icon": "🚀", "nav_label": "🚀 Empezar", "audience": "all",
     "caption": "Anotar un FASTA nuevo (uno o varios genomas)."},
    {"id": "mi_genoma", "title": "Mi genoma", "icon": "🦠", "nav_label": "🦠 Mi genoma", "audience": "all",
     "caption": "Resumen, genes, regulación, metabolismo, estructura y composición del genoma abierto."},
    {"id": "descubrir", "title": "Descubrir", "icon": "🔎", "nav_label": "🔎 Descubrir", "audience": "all",
     "caption": "Catálogo de 400 genomas, comparación, árbol y referencias."},
    {"id": "resultados", "title": "Resultados", "icon": "📥", "nav_label": "📥 Resultados", "audience": "all",
     "caption": "Mis análisis y descargas."},
    {"id": "avanzado", "title": "Avanzado", "icon": "🧰", "nav_label": "🧰 Avanzado", "audience": "investigacion",
     "caption": "Módulos y ramas, benchmarks e hipótesis estructurales."},
    {"id": "sistema", "title": "Sistema", "icon": "⚙️", "nav_label": "⚙️ Sistema", "audience": "all",
     "caption": "Estado de la instalación, ayuda/glosario y créditos."},
)

#: Páginas de cada sección, en el orden de navegación.
SECTION_PAGES: dict[str, tuple[str, ...]] = {
    "inicio": ("home",),
    "empezar": ("annotate",),
    "mi_genoma": ("resumen", "browser", "regulacion", "structure",
                  "metabolism", "autopoiesis", "composition"),
    "descubrir": ("catalogo", "tree", "pathways"),
    "resultados": ("runs", "descargas"),
    "avanzado": ("modules", "hypotheses", "plegado_local", "benchmarks",
                  "api"),
    "sistema": ("status", "usabilidad", "credits"),
}

#: Páginas antiguas consolidadas en una página por pregunta (Fase 2).
#: ``modo`` -> (página canónica, subvista inicial).
LEGACY_REDIRECTS: dict[str, tuple[str, str]] = {
    "sigma": ("regulacion", "sigma"),
    "labels": ("regulacion", "etiquetas"),
    "regulatory": ("regulacion", "regulon"),
    "control": ("regulacion", "ciclos"),
    "metals": ("structure", "metales"),
    "references": ("catalogo", "referencia"),
    "reports": ("descargas", "proyecto"),
}

#: Audiencia por página cuando difiere de la sección (modo experto).
PAGE_AUDIENCE: dict[str, str] = {
    "benchmarks": "experto",
    "api": "experto",
}

#: Etiqueta de respaldo para modos que aún no están en ``textos.py``.
MODE_LABEL_FALLBACK.update({
    "home": "🏠 Inicio",
    "resumen": "📋 Resumen",
    "runs": "🗂️ Mis análisis",
    "status": "🩺 Estado",
})

#: Compatibilidad: ``MENU_GROUPS`` se deriva de ``SECTIONS`` + ``SECTION_PAGES``.
MENU_GROUPS: tuple[dict[str, Any], ...] = tuple(
    {**section, "modes": SECTION_PAGES.get(section["id"], ())}
    for section in SECTIONS
)


def sections(profile: str | None = None) -> tuple[dict[str, Any], ...]:
    """Secciones visibles para un perfil (todas si no se indica)."""
    if profile is None:
        return SECTIONS
    if profile == "investigacion":
        return SECTIONS
    return tuple(s for s in SECTIONS if s.get("audience", "all") == "all")


def section_for_page(page_key: str) -> str | None:
    for section_id, pages in SECTION_PAGES.items():
        if page_key in pages:
            return section_id
    return None


def pages_for_section(section_id: str, profile: str | None = None,
                      expert: bool = False) -> tuple[Page, ...]:
    """Páginas de una sección filtradas por perfil y modo experto."""
    by_key = {page.key: page for page in PAGES}
    out: list[Page] = []
    for key in SECTION_PAGES.get(section_id, ()):
        page = by_key.get(key)
        if page is None:
            continue
        if profile == "estudiante" and page.audience == "investigacion":
            continue
        if page.audience == "experto" and not expert:
            continue
        out.append(page)
    return tuple(out)


def section(section_id: str) -> dict[str, Any] | None:
    return next((s for s in SECTIONS if s["id"] == section_id), None)


# ---------------------------------------------------------------------------
# Enlaces ?modo=: alias históricos y valor canónico
# ---------------------------------------------------------------------------
#: Valores de ``?modo=`` aceptados. Los primeros son los históricos: no se
#: eliminan para no romper enlaces compartidos.
MODE_QUERY_ALIASES: dict[str, str] = {
    "navegador": "browser",
    "browser": "browser",
    "sigmas": "sigma",
    "sigma": "sigma",
    "etiquetas": "labels",
    "labels": "labels",
    "regulacion": "regulacion",
    "regulatory": "regulatory",
    "regulon": "regulatory",
    "catalogo": "catalogo",
    "descargas": "descargas",
    "benchmarks": "benchmarks",
    "api": "api",
    "control": "control",
    "lazos": "control",
    "rutas": "pathways",
    "hipotesis": "hypotheses",
    "metales": "metals",
    "metals": "metals",
    "hipótesis": "hypotheses",
    "hypotheses": "hypotheses",
    "referencias": "references",
    "references": "references",
    "creditos": "credits",
    "créditos": "credits",
    "reportes": "reports",
    "modulos": "modules",
    "módulos": "modules",
    "modules": "modules",
    "estructura": "structure",
    "structure": "structure",
    "metabolismo": "metabolism",
    "metabolism": "metabolism",
    "autopoiesis": "autopoiesis",
    "composicion": "composition",
    "composición": "composition",
    "composition": "composition",
    "anotar": "annotate",
    "arbol": "tree",
    "árbol": "tree",
    "tree": "tree",
    "inicio": "home",
    "home": "home",
    "resumen": "resumen",
    "analisis": "runs",
    "runs": "runs",
    "estado": "status",
    "status": "status",
    "usabilidad": "usabilidad",
    "plegado_local": "plegado_local",
    "plegado-local": "plegado_local",
    "esmfold_cpu": "plegado_local",
    "folding_everywhere": "plegado_local",
}

#: Valor canónico que se escribe en la URL al navegar desde el menú.
MODE_QUERY_VALUES: dict[str, str] = {
    "annotate": "anotar",
    "browser": "navegador",
    "sigma": "sigmas",
    "labels": "etiquetas",
    "regulatory": "regulon",
    "control": "control",
    "tree": "arbol",
    "pathways": "rutas",
    "structure": "estructura",
    "metabolism": "metabolismo",
    "composition": "composicion",
    "modules": "modulos",
    "reports": "reportes",
    "hypotheses": "hipotesis",
    "metals": "metales",
    "credits": "creditos",
    "references": "referencias",
    "regulacion": "regulacion",
    "catalogo": "catalogo",
    "descargas": "descargas",
    "benchmarks": "benchmarks",
    "api": "api",
    "home": "inicio",
    "resumen": "resumen",
    "runs": "analisis",
    "status": "estado",
    "usabilidad": "usabilidad",
    "plegado_local": "plegado-local",
    "autopoiesis": "autopoiesis",
}

# ---------------------------------------------------------------------------
# Requisitos por modo y ramas asociadas
# ---------------------------------------------------------------------------
#: Requisitos admitidos por modo.
REQUIREMENTS = ("species", "catalog", "none")

#: Requisito funcional del despacho de cada modo (ver nota del docstring).
MODE_REQUIREMENTS: dict[str, str] = {
    "annotate": "none",       # el usuario sube el FASTA
    "browser": "species",
    "sigma": "species",
    "labels": "species",
    "regulatory": "species",
    "control": "species",
    "tree": "species",
    "pathways": "catalog",
    "metabolism": "species",
    "autopoiesis": "species",
    "structure": "species",
    "metals": "catalog",
    "composition": "species",
    "modules": "none",        # vista de herramientas; la especie es opcional
    "reports": "none",
    "hypotheses": "none",
    "credits": "none",
    "references": "catalog",
    "regulacion": "species",
    "catalogo": "catalog",
    "descargas": "none",
    "benchmarks": "none",
    "api": "none",
    "home": "none",
    "resumen": "species",
    "runs": "none",
    "status": "none",
    "usabilidad": "none",
    "plegado_local": "none",
}

#: Ramas (``modules/branches.py``) que alimentan cada pantalla. Las claves son
#: claves de página; los ids deben existir y su ``Branch.screen`` debe coincidir
#: (lo comprueba ``tests/test_pages.py``, para que no haya dos fuentes de verdad
#: divorciadas).
PAGE_BRANCHES: dict[str, tuple[str, ...]] = {
    "annotate": ("anotar_fasta", "post_anotacion"),
    "regulacion": ("red_regulacion", "integracion_ir", "sigmas_promotores"),
    "metabolism": ("metabolismo",),
    "structure": ("estructura_bolsillos",),
    "modules": ("candidatos_operon", "validacion"),
    "composition": ("composicion_proteoma",),
}


def _aliases_by_key() -> dict[str, tuple[str, ...]]:
    """Alias históricos de cada modo, excluyendo su valor canónico."""
    out: dict[str, list[str]] = {}
    for alias, key in MODE_QUERY_ALIASES.items():
        if alias != MODE_QUERY_VALUES.get(key):
            out.setdefault(key, []).append(alias)
    return {key: tuple(values) for key, values in out.items()}


@dataclass(frozen=True)
class Page:
    """Una pantalla/modo de la GUI, derivada del registro declarativo."""

    key: str
    label_key: str
    group: str
    icon: str
    query: str
    aliases: tuple[str, ...] = ()
    requirement: str = "none"
    branches: tuple[str, ...] = ()
    section: str = ""
    audience: str = "all"
    task: str = ""
    hidden: bool = False
    redirect: str = ""
    subview: str = ""

    @property
    def title(self) -> str:
        """Etiqueta visible en el idioma activo (con respaldo en español)."""
        return self.label()

    def label(self, labels: Mapping[str, str] | None = None) -> str:
        """Etiqueta del modo, traducida si ``textos.py`` está disponible."""
        if labels is not None:
            return labels.get(self.key, MODE_LABEL_FALLBACK.get(
                self.key, self.label_key))
        try:  # import perezoso: el registro no depende de textos/i18n
            from textos import T  # type: ignore[import-not-found]

            value = T.get(self.label_key)
            if value:
                return value
        except Exception:  # noqa: BLE001 - sin textos se usa el respaldo
            pass
        return MODE_LABEL_FALLBACK.get(self.key, self.label_key)

    def as_dict(self) -> dict[str, Any]:
        return {
            "key": self.key,
            "label_key": self.label_key,
            "group": self.group,
            "icon": self.icon,
            "query": self.query,
            "aliases": list(self.aliases),
            "requirement": self.requirement,
            "branches": list(self.branches),
        }


def _audience_for(page_key: str) -> str:
    """Audiencia mínima de una página (página > sección)."""
    if page_key in PAGE_AUDIENCE:
        return PAGE_AUDIENCE[page_key]
    section_id = section_for_page(page_key)
    value = section(section_id) if section_id else None
    return str((value or {}).get("audience", "all"))


def visible_pages(profile: str | None = None,
                  expert: bool = False) -> tuple[Page, ...]:
    """Páginas visibles para un perfil, en orden de sección."""
    out: list[Page] = []
    for section_value in sections(profile):
        out.extend(pages_for_section(section_value["id"], profile, expert=expert))
    return tuple(out)


def get_page(page_key: str) -> Page | None:
    return _PAGES_BY_KEY.get(str(page_key or "").strip())


def canonical_page(page_key: str) -> tuple[Page | None, str]:
    """Resuelve una página antigua a su página canónica y subvista.

    Devuelve ``(página, subvista)``. Para una página normal la subvista es "".
    """
    page = get_page(page_key)
    if page is None:
        return None, ""
    if page.hidden and page.redirect:
        target = get_page(page.redirect)
        return (target or page), page.subview
    return page, ""


def is_visible(page_key: str) -> bool:
    page = get_page(page_key)
    return bool(page and not page.hidden)


def _build_pages() -> tuple[Page, ...]:
    """Deriva ``PAGES`` de los datos declarativos (una sola fuente)."""
    group_of: dict[str, str] = {}
    group_icon: dict[str, str] = {}
    for group in MENU_GROUPS:
        group_icon[group["id"]] = group.get("icon", "")
        for mode in group["modes"]:
            group_of.setdefault(mode, group["id"])
    aliases = _aliases_by_key()
    pages: list[Page] = []
    for key, label_key in MODE_LABELS.items():
        gid = group_of.get(key, "")
        pages.append(Page(
            key=key,
            label_key=label_key,
            group=gid,
            icon=group_icon.get(gid, ""),
            query=MODE_QUERY_VALUES.get(key, ""),
            aliases=aliases.get(key, ()),
            requirement=MODE_REQUIREMENTS.get(key, "none"),
            branches=tuple(PAGE_BRANCHES.get(key, ())),
            section=section_for_page(key) or "",
            audience=_audience_for(key),
            task=section_for_page(key) or "",
            hidden=key in LEGACY_REDIRECTS,
            redirect=LEGACY_REDIRECTS.get(key, ("", ""))[0],
            subview=LEGACY_REDIRECTS.get(key, ("", ""))[1],
        ))
    return tuple(pages)


#: Todas las páginas, en el orden de ``MODE_LABELS`` (estable para tests/GUI).
PAGES: tuple[Page, ...] = _build_pages()

_PAGES_BY_KEY: dict[str, Page] = {page.key: page for page in PAGES}


# ---------------------------------------------------------------------------
# API de compatibilidad con app.py
# ---------------------------------------------------------------------------
def flat_menu_modes() -> tuple[str, ...]:
    """Todas las claves de modo, en el orden en que se muestran."""
    return tuple(mode for group in MENU_GROUPS for mode in group["modes"])


def menu_group_for(mode_key: str) -> str | None:
    """Bloque del menú al que pertenece una clave de modo."""
    for group in MENU_GROUPS:
        if mode_key in group["modes"]:
            return group["id"]
    return None


def mode_from_query(value: str | None) -> str | None:
    """Traduce ``?modo=`` a clave canónica; ``None`` si no se reconoce."""
    if not value:
        return None
    return MODE_QUERY_ALIASES.get(str(value).strip().lower())


def page(key: str | None) -> Page | None:
    """Página por clave canónica; ``None`` si no existe (no lanza)."""
    if not key:
        return None
    return _PAGES_BY_KEY.get(str(key).strip())


def all_pages() -> tuple[Page, ...]:
    """Todas las páginas del registro."""
    return PAGES


def group(group_id: str) -> dict[str, Any] | None:
    """Bloque del menú por id; ``None`` si no existe."""
    wanted = str(group_id or "").strip()
    return next((g for g in MENU_GROUPS if g["id"] == wanted), None)


def pages_for_group(group_id: str) -> tuple[Page, ...]:
    """Páginas de un bloque del menú, en el orden del bloque."""
    block = group(group_id)
    if block is None:
        return ()
    return tuple(p for key in block["modes"] if (p := page(key)) is not None)


def label_key_for(mode_key: str) -> str | None:
    """Clave de ``textos.py`` de un modo (sin traducir)."""
    return MODE_LABELS.get(str(mode_key or "").strip())


def requirement_for(mode_key: str) -> str:
    """Requisito del modo: ``species``, ``catalog`` o ``none``."""
    return MODE_REQUIREMENTS.get(str(mode_key or "").strip(), "none")


def modes_with_requirement(requirement: str) -> tuple[str, ...]:
    """Claves de modo que comparten un requisito, en orden de menú."""
    wanted = str(requirement or "").strip()
    return tuple(key for key in MODE_LABELS
                 if requirement_for(key) == wanted)


def branches_for_page(key: str) -> tuple[str, ...]:
    """Ids de rama asociados a una página (vacío si no tiene)."""
    value = page(key)
    return value.branches if value is not None else ()


def validate() -> list[str]:
    """Problemas de coherencia interna del registro (lista vacía = ok).

    No comprueba las ramas: eso requiere ``modules.discover()`` y lo cubre
    ``tests/test_pages.py`` junto con ``modules.branches.validate_branches``.
    """
    issues: list[str] = []
    flat = flat_menu_modes()
    if len(flat) != len(set(flat)):
        issues.append(f"modos repetidos en MENU_GROUPS: {flat}")
    visible = {key for key in MODE_LABELS if key not in LEGACY_REDIRECTS}
    if set(flat) != visible:
        issues.append(
            "MENU_GROUPS no cubre las páginas visibles: "
            f"faltan={sorted(visible - set(flat))} "
            f"sobran={sorted(set(flat) - visible)}")
    for key in MODE_LABELS:
        if key in LEGACY_REDIRECTS:
            target, subview = LEGACY_REDIRECTS[key]
            if get_page(target) is None:
                issues.append(f"{key}: redirige a página desconocida {target!r}")
            if not subview.strip():
                issues.append(f"{key}: redirección sin subvista")
            continue
        if menu_group_for(key) is None:
            issues.append(f"{key}: fuera de todos los bloques del menú")
    if set(MODE_QUERY_VALUES) != set(MODE_LABELS):
        issues.append("MODE_QUERY_VALUES no cubre todos los modos")
    values = list(MODE_QUERY_VALUES.values())
    if len(values) != len(set(values)):
        issues.append(f"?modo= canónicos repetidos: {values}")
    for alias, key in MODE_QUERY_ALIASES.items():
        if key not in MODE_LABELS:
            issues.append(f"alias {alias!r} apunta a modo desconocido {key!r}")
    for page_value in PAGES:
        if page_value.requirement not in REQUIREMENTS:
            issues.append(
                f"{page_value.key}: requisito inválido "
                f"{page_value.requirement!r}")
        if not page_value.hidden and \
                page_value.group != menu_group_for(page_value.key):
            issues.append(f"{page_value.key}: grupo inconsistente")
        if page_value.query != MODE_QUERY_VALUES.get(page_value.key):
            issues.append(f"{page_value.key}: ?modo= inconsistente")
        if mode_from_query(page_value.query) != page_value.key:
            issues.append(
                f"{page_value.key}: valor canónico {page_value.query!r} no "
                "resuelve al modo")
        for branch_id in page_value.branches:
            if not str(branch_id).strip():
                issues.append(f"{page_value.key}: id de rama vacío")
    if len(_PAGES_BY_KEY) != len(PAGES):
        issues.append("claves de página duplicadas")
    return issues


__all__ = [
    "MENU_GROUPS", "MODE_LABELS", "MODE_LABEL_FALLBACK", "MODE_QUERY_ALIASES",
    "MODE_QUERY_VALUES", "MODE_REQUIREMENTS", "PAGES", "PAGE_BRANCHES",
    "Page", "REQUIREMENTS", "TREE_MODE_LABEL", "all_pages", "branches_for_page",
    "flat_menu_modes", "group", "label_key_for", "menu_group_for",
    "mode_from_query", "modes_with_requirement", "page", "pages_for_group",
    "requirement_for", "validate",
]
