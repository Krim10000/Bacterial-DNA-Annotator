"""Pruebas del registro declarativo de páginas (``webapp/pages.py``).

Comprueban que los datos movidos desde ``app.py`` son coherentes con
``webapp/textos.py`` y con las ramas de ``modules/branches.py``, sin arrancar
Streamlit ni importar ``app.py``.
"""
from __future__ import annotations

import json

import pytest

import i18n
import pages
from textos import T


@pytest.fixture(autouse=True)
def _spanish():
    i18n.set_language("es")
    yield
    i18n.set_language("es")


@pytest.fixture(scope="module")
def branches():
    from modules.branches import BRANCHES

    return BRANCHES


# ---------------------------------------------------------------------------
# Etiquetas de modo → textos.py
# ---------------------------------------------------------------------------
def test_every_mode_has_label_in_textos():
    for key, label_key in pages.MODE_LABELS.items():
        assert T.get(label_key), (
            f"{key}: falta la clave {label_key!r} en webapp/textos.py")


def test_page_label_resolves_from_textos():
    for page in pages.PAGES:
        label = page.label()
        assert label and label != page.label_key
    assert "Anotar" in pages.page("annotate").label()


# ---------------------------------------------------------------------------
# Estructura del menú
# ---------------------------------------------------------------------------
def test_pages_cover_every_visible_mode_once():
    flat = pages.flat_menu_modes()
    visible = {k for k in pages.MODE_LABELS if k not in pages.LEGACY_REDIRECTS}
    assert len(flat) == len(set(flat))
    assert set(flat) == visible
    assert len(pages.PAGES) == len(pages.MODE_LABELS)
    assert len({page.key for page in pages.PAGES}) == len(pages.PAGES)


def test_menu_groups_are_coherent():
    group_ids = [group["id"] for group in pages.MENU_GROUPS]
    assert len(group_ids) == len(set(group_ids))
    for group in pages.MENU_GROUPS:
        assert group["title"].strip()
        assert group["icon"].strip()
        assert group["caption"].strip()
        assert group["modes"]
        for mode in group["modes"]:
            assert mode in pages.MODE_LABELS, mode
    assert [group["id"] for group in pages.MENU_GROUPS] == [
        "inicio", "empezar", "mi_genoma", "descubrir", "resultados",
        "avanzado", "sistema"]


def test_every_page_belongs_to_its_group():
    for page in pages.PAGES:
        if page.hidden:
            assert pages.menu_group_for(page.key) is None
            assert page.redirect and pages.get_page(page.redirect)
            assert page.subview
            continue
        assert pages.menu_group_for(page.key) == page.group
        assert page in pages.pages_for_group(page.group)
    assert pages.menu_group_for("no-existe") is None
    assert pages.group("no-existe") is None
    assert pages.pages_for_group("no-existe") == ()


# ---------------------------------------------------------------------------
# ?modo=: aliases y valores canónicos
# ---------------------------------------------------------------------------
def test_canonical_query_values_are_unique_and_roundtrip():
    assert set(pages.MODE_QUERY_VALUES) == set(pages.MODE_LABELS)
    values = list(pages.MODE_QUERY_VALUES.values())
    assert len(values) == len(set(values)), "?modo= canónicos repetidos"
    for mode_key, value in pages.MODE_QUERY_VALUES.items():
        assert pages.mode_from_query(value) == mode_key
    for page in pages.PAGES:
        assert page.query == pages.MODE_QUERY_VALUES[page.key]
        assert page.query not in page.aliases


def test_aliases_are_valid_modes():
    for alias, mode_key in pages.MODE_QUERY_ALIASES.items():
        assert alias == alias.lower()
        assert pages.mode_from_query(alias) == mode_key
        assert mode_key in pages.MODE_LABELS
    assert pages.mode_from_query(None) is None
    assert pages.mode_from_query("") is None
    assert pages.mode_from_query("no-existe") is None


def test_legacy_query_urls_keep_working():
    assert pages.mode_from_query("navegador") == "browser"
    assert pages.mode_from_query("rutas") == "pathways"
    assert pages.mode_from_query("modulos") == "modules"
    assert pages.mode_from_query("hipótesis") == "hypotheses"
    assert pages.mode_from_query("árbol") == "tree"


# ---------------------------------------------------------------------------
# Requisitos por modo
# ---------------------------------------------------------------------------
def test_requirements_are_declared_and_valid():
    assert set(pages.MODE_REQUIREMENTS) == set(pages.MODE_LABELS)
    for page in pages.PAGES:
        assert page.requirement in pages.REQUIREMENTS, page.key
        assert pages.requirement_for(page.key) == page.requirement
    assert pages.requirement_for("no-existe") == "none"
    assert pages.requirement_for("control") == "species"
    assert pages.requirement_for("metals") == "catalog"
    assert pages.requirement_for("annotate") == "none"


def test_modes_with_requirement_partition_the_menu():
    species = set(pages.modes_with_requirement("species"))
    catalog = set(pages.modes_with_requirement("catalog"))
    none = set(pages.modes_with_requirement("none"))
    assert species | catalog | none == set(pages.MODE_LABELS)
    assert species.isdisjoint(catalog) and species.isdisjoint(none)
    assert catalog.isdisjoint(none)
    assert "control" in species
    assert "pathways" in catalog and "references" in catalog
    assert "annotate" in none and "credits" in none


# ---------------------------------------------------------------------------
# Coherencia con modules/branches.py
# ---------------------------------------------------------------------------
def test_every_branch_screen_is_a_page(branches):
    for branch in branches:
        page = pages.page(branch.screen)
        assert page is not None, (
            f"{branch.id}: pantalla {branch.screen!r} no registrada")
        assert branch.id in page.branches, (
            f"{branch.id}: no asociada a la página {branch.screen}")


def test_page_branches_exist_and_point_to_that_page(branches):
    by_id = {branch.id: branch for branch in branches}
    for page in pages.PAGES:
        for branch_id in page.branches:
            branch = by_id.get(branch_id)
            assert branch is not None, (
                f"{page.key}: rama desconocida {branch_id!r}")
            assert branch.screen == page.key, (
                f"{page.key}: la rama {branch_id} declara pantalla "
                f"{branch.screen!r}")
    assoc = {branch_id for page in pages.PAGES for branch_id in page.branches}
    assert assoc == set(by_id), "toda rama debe estar asociada a su pantalla"


def test_known_screen_associations(branches):
    assert pages.branches_for_page("annotate") == (
        "anotar_fasta", "post_anotacion")
    assert pages.branches_for_page("regulacion") == (
        "red_regulacion", "integracion_ir", "sigmas_promotores")
    assert pages.branches_for_page("control") == ()
    assert "metabolismo" in pages.branches_for_page("metabolism")
    assert "estructura_bolsillos" in pages.branches_for_page("structure")
    assert "candidatos_operon" in pages.branches_for_page("modules")
    assert pages.branches_for_page("no-existe") == ()


# ---------------------------------------------------------------------------
# API pura
# ---------------------------------------------------------------------------
def test_page_lookup_and_serialization():
    assert pages.page(None) is None
    assert pages.page("") is None
    assert pages.page("no-existe") is None
    annotate = pages.page("annotate")
    assert annotate.key == "annotate"
    assert annotate.label_key == "mode_annotate"
    assert annotate.group == "empezar"
    assert annotate.icon
    data = annotate.as_dict()
    assert data["key"] == "annotate"
    json.dumps(data)
    assert pages.page("control").aliases == ("lazos",)


def test_label_key_for_and_all_pages():
    assert pages.label_key_for("modules") == "mode_modules"
    assert pages.label_key_for("no-existe") is None
    assert pages.all_pages() == pages.PAGES


def test_registry_validates_clean():
    assert pages.validate() == []


# ---------------------------------------------------------------------------
# Rediseño 2026-12: secciones por tarea y audiencia
# ---------------------------------------------------------------------------
def test_sections_cover_all_pages_once():
    section_ids = [s["id"] for s in pages.SECTIONS]
    assert section_ids == [s["id"] for s in pages.MENU_GROUPS]
    seen = []
    for section in pages.SECTIONS:
        assert section["audience"] in ("all", "investigacion")
        seen.extend(pages.SECTION_PAGES[section["id"]])
    visible = {k for k in pages.MODE_LABELS if k not in pages.LEGACY_REDIRECTS}
    assert len(seen) == len(set(seen))
    assert set(seen) == visible
    for page in pages.PAGES:
        if page.hidden:
            assert page.section == ""
            assert pages.section_for_page(page.key) is None
            continue
        assert page.section in section_ids
        assert pages.section_for_page(page.key) == page.section


def test_student_profile_hides_advanced_section():
    research = [s["id"] for s in pages.sections("investigacion")]
    student = [s["id"] for s in pages.sections("estudiante")]
    assert "avanzado" in research and "avanzado" not in student
    assert student == [s for s in research if s != "avanzado"]
    for page in pages.pages_for_section("avanzado", "estudiante"):
        assert page.key not in ("modules", "hypotheses")
    assert {p.key for p in pages.pages_for_section("avanzado", "investigacion")} == {
        "modules", "hypotheses", "plegado_local"}


def test_legacy_modes_redirect_to_consolidated_pages():
    expected = {
        "sigma": ("regulacion", "sigma"),
        "labels": ("regulacion", "etiquetas"),
        "regulatory": ("regulacion", "regulon"),
        "control": ("regulacion", "ciclos"),
        "metals": ("structure", "metales"),
        "references": ("catalogo", "referencia"),
        "reports": ("descargas", "proyecto"),
    }
    assert pages.LEGACY_REDIRECTS == expected
    for legacy, (target, subview) in expected.items():
        page = pages.page(legacy)
        assert page is not None and page.hidden
        canonical, resolved = pages.canonical_page(legacy)
        assert canonical.key == target and not canonical.hidden
        assert resolved == subview
    assert len({s for _, s in expected.values()}) == len(expected)
    assert len(pages.PAGES) == len(pages.MODE_LABELS)


def test_new_pages_and_legacy_aliases():
    for key in ("home", "resumen", "runs", "status"):
        assert pages.page(key) is not None
        assert pages.MODE_QUERY_VALUES[key]
        assert pages.mode_from_query(pages.MODE_QUERY_VALUES[key]) == key
    assert pages.mode_from_query("inicio") == "home"
    assert pages.mode_from_query("analisis") == "runs"
    assert pages.mode_from_query("estado") == "status"
    assert pages.requirement_for("resumen") == "species"
    assert pages.requirement_for("home") == "none"


def test_visible_pages_respect_profile_and_expert_mode():
    research = pages.visible_pages("investigacion")
    expert = pages.visible_pages("investigacion", expert=True)
    student = pages.visible_pages("estudiante")
    assert {p.key for p in student} < {p.key for p in research}
    assert {p.key for p in research} - {p.key for p in student} == {
        "modules", "hypotheses", "plegado_local"}
    assert {p.key for p in expert} - {p.key for p in research} == {
        "benchmarks", "api"}
    assert {p.key for p in expert} - {p.key for p in student} == {
        "modules", "hypotheses", "plegado_local", "benchmarks", "api"}
    # El orden del menú es el de las secciones.
    order = [s["id"] for s in pages.SECTIONS]
    positions = [order.index(p.section) for p in expert]
    assert positions == sorted(positions)


def test_expert_pages_are_marked_and_gated():
    for key in ("benchmarks", "api"):
        page = pages.page(key)
        assert page.audience == "experto"
        assert page.section == "avanzado"
        assert key not in {p.key for p in pages.visible_pages("investigacion")}
        assert key in {p.key for p in pages.visible_pages("investigacion",
                                                          expert=True)}
    assert pages.pages_for_section("avanzado", "investigacion",
                                   expert=True)[-2:] == (
        pages.page("benchmarks"), pages.page("api"))
