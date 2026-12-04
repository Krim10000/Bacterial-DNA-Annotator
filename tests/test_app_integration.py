"""La navegación de la GUI tiene una sola fuente de verdad (``webapp/pages.py``).

``app.py`` fue durante mucho tiempo el coordinador de ~3000 líneas con los
dicts de menú, etiquetas y ``?modo=`` duplicados. Este test evita que vuelvan
a duplicarse: los datos viven en ``webapp/pages.py`` y ``app.py`` solo los
importa.
"""
from __future__ import annotations

import ast
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
WEBAPP = ROOT / "webapp"
if str(WEBAPP) not in sys.path:
    sys.path.insert(0, str(WEBAPP))

import pages  # noqa: E402

APP = WEBAPP / "app.py"
FUENTE = APP.read_text(encoding="utf-8")
ARBOL = ast.parse(FUENTE)


def _nombres_asignados_en_modulo() -> set[str]:
    """Nombres de primer nivel que ``app.py`` asigna (no los de ``pages.py``)."""
    nombres: set[str] = set()
    for node in ARBOL.body:
        if isinstance(node, ast.Assign):
            for target in node.targets:
                if isinstance(target, ast.Name):
                    nombres.add(target.id)
        elif isinstance(node, ast.AnnAssign) and isinstance(node.target, ast.Name):
            nombres.add(node.target.id)
    return nombres


def _importa_de_pages() -> set[str]:
    importados: set[str] = set()
    for node in ARBOL.body:
        if isinstance(node, ast.ImportFrom) and node.module == "pages":
            importados.update(alias.name for alias in node.names)
    return importados


def test_app_importa_la_navegacion_de_pages():
    importados = _importa_de_pages()
    for nombre in ("MODE_LABELS", "MENU_GROUPS", "MODE_QUERY_ALIASES",
                   "MODE_QUERY_VALUES", "flat_menu_modes", "menu_group_for",
                   "mode_from_query"):
        assert nombre in importados, f"app.py no importa {nombre} de pages.py"


def test_app_no_redefine_la_navegacion():
    asignados = _nombres_asignados_en_modulo()
    for nombre in ("MODE_LABELS", "MENU_GROUPS", "MODE_QUERY_ALIASES",
                   "MODE_QUERY_VALUES", "flat_menu_modes", "menu_group_for",
                   "mode_from_query"):
        assert nombre not in asignados, (
            f"app.py vuelve a definir {nombre}; debe venir de pages.py")


def test_registro_de_paginas_coherente():
    assert pages.validate() == []
    assert len(pages.PAGES) >= 17
    # Toda página tiene etiqueta en textos.py.
    from textos import T

    for page in pages.PAGES:
        assert page.label_key in T, f"{page.key}: falta {page.label_key} en textos.py"


def test_ramas_apuntan_a_pantallas_existentes():
    sys.path.insert(0, str(ROOT))
    from modules.branches import list_branches

    claves = {page.key for page in pages.PAGES}
    for branch in list_branches():
        assert branch.screen in claves, (
            f"rama {branch.id}: pantalla desconocida {branch.screen!r}")


def test_ids_de_modo_estables_para_enlaces_compartidos():
    # Los alias históricos de ?modo= no se retiran.
    assert pages.mode_from_query("navegador") == "browser"
    assert pages.mode_from_query("lazos") == "control"
    assert pages.mode_from_query("modulos") == "modules"
    assert pages.mode_from_query("no-existe") is None
    assert pages.MODE_QUERY_VALUES["annotate"] == "anotar"
