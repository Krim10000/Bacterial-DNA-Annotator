"""Página «Descubrir → Catálogo»: explorar, comparar y genomas de referencia.

Fase 3 del rediseño de la GUI. Una sola página con tres subvistas:

- **Explorar el catálogo**: métricas de disponibilidad, búsqueda y filtros,
  tabla de los genomas ya anotados y acciones sobre el genoma elegido
  (abrir como «Mi genoma», añadirlo a la comparación, ver el árbol).
- **Comparar genomas**: selección múltiple, tabla comparativa, gráfico de
  genes/operones y descarga TSV.
- **Genomas de referencia**: delega en :mod:`webapp.reference_genomes` (panel
  curado de benchmark) para no duplicar la lista.

Contrato de integración con ``webapp/app.py``::

    render(data_root, out_root, *, subview=None, navigate=None)

- ``subview``: subvista pedida (``"explorar"``, ``"comparar"``,
  ``"referencia"``) o ``None``. Las redirecciones (``?vista=comparar``) la
  pasan explícitamente; si no, manda ``st.session_state["subview_catalogo"]``.
- ``navigate(page_key)``: cambia de página (``"resumen"``, ``"tree"``…). Puede
  ser ``None``: la vista sigue funcionando y solo omite la navegación.

Regla dura del rediseño: **navegar el catálogo nunca cambia «Mi genoma»**;
abrir uno es un botón explícito (``context.open_catalog_genome``).

El módulo no importa Streamlit al cargarse: lo hace dentro de ``render`` y de
los helpers que dibujan, de modo que tests/CLI pueden importarlo sin
arrancar la interfaz.
"""
from __future__ import annotations

from pathlib import Path
from typing import Any, Callable, Iterable, Mapping, Sequence

try:  # paquete (webapp.catalog_view)
    from . import catalog, context
    from .i18n import tr
except ImportError:  # app.py con webapp/ en sys.path
    import catalog  # type: ignore
    import context  # type: ignore
    from i18n import tr  # type: ignore

#: Subvistas de la página, en el orden del selector. Texto = clave de ``tr()``.
SUBVIEWS: tuple[tuple[str, str], ...] = (
    ("explorar", "Explorar el catálogo"),
    ("comparar", "Comparar genomas"),
    ("referencia", "Genomas de referencia"),
)

DEFAULT_SUBVIEW = "explorar"

#: Clave de sesión que lee ``app.py`` y que comparten las redirecciones.
SESSION_KEY = "subview_catalogo"

#: Estado del widget ``st.radio`` (separado de la clave de sesión para poder
#: forzar la subvista desde una redirección sin romper la selección del
#: usuario; se sincroniza en :func:`_resolve_subview`).
RADIO_KEY = "catalog_subview_radio"
_SYNC_KEY = "_catalog_subview_synced"

#: Lista de genomas recordados para comparar (lista única, tope propio).
COMPARE_KEY = "catalog_compare"
COMPARE_WIDGET_KEY = "catalog_compare_multiselect"

#: Tope de genomas que se recuerdan desde «Explorar» (la API admite 8).
MAX_COMPARE_SESSION = 6

#: Columnas de la tabla/TSV: (clave de las filas, etiqueta estable en español).
COLUMNS: tuple[tuple[str, str], ...] = (
    ("genome", "Genoma"),
    ("organism", "Organismo"),
    ("phylum", "Filo"),
    ("genes", "Genes"),
    ("operons", "Operones"),
    ("operon_genes", "Genes en operones"),
    ("sigma_factors", "Factores sigma"),
    ("sigma_validated", "Sigma validados"),
    ("size_mb", "Tamaño (Mb)"),
    ("gc", "GC (%)"),
    ("has_labels", "Etiquetas"),
)

NavCall = Callable[[str], None]


# ---------------------------------------------------------------------------
# Helpers puros (testeables sin Streamlit)
# ---------------------------------------------------------------------------
def subview_labels() -> list[str]:
    """Etiquetas visibles de las subvistas (sin traducir)."""
    return [label for _, label in SUBVIEWS]


def normalize_subview(value: str | None) -> str:
    """Devuelve una subvista válida; cualquier otro valor cae a ``explorar``.

    >>> normalize_subview("comparar")
    'comparar'
    >>> normalize_subview("no-existe")
    'explorar'
    >>> normalize_subview(None)
    'explorar'
    """
    keys = {key for key, _ in SUBVIEWS}
    return value if value in keys else DEFAULT_SUBVIEW


def add_to_compare(current: Iterable[str] | None, genome: str,
                   max_items: int = MAX_COMPARE_SESSION) -> list[str]:
    """Añade ``genome`` a la lista de comparación sin duplicados y con tope.

    >>> add_to_compare([], "g1")
    ['g1']
    >>> add_to_compare(["g1"], "g1")
    ['g1']
    >>> add_to_compare(["g1", "g2"], "g3", max_items=2)
    ['g1', 'g2']
    >>> add_to_compare(["g1", "g2"], "g3", max_items=3)
    ['g1', 'g2', 'g3']
    """
    items = [str(item).strip() for item in (current or ()) if str(item).strip()]
    name = str(genome or "").strip()
    if not name or name in items:
        return items
    if len(items) >= max(1, int(max_items)):
        return items
    return items + [name]


def compare_download_tsv(rows: Sequence[Mapping[str, Any]]) -> str:
    """TSV de la comparación con cabeceras estables en español.

    La cabecera no se traduce a propósito: el fichero es un contrato de datos
    que debe poder procesarse igual en cualquier idioma de la interfaz.

    >>> lines = compare_download_tsv([{"genome": "g1", "genes": 2}]).splitlines()
    >>> lines[0].startswith("Genoma")
    True
    >>> lines[1].startswith("g1")
    True
    """
    lines = ["\t".join(label for _, label in COLUMNS)]
    for row in rows:
        values: list[str] = []
        for key, _ in COLUMNS:
            value = row.get(key, "")
            if isinstance(value, bool):
                value = "1" if value else "0"
            values.append(str(value))
        lines.append("\t".join(values))
    return "\n".join(lines) + "\n"


# ---------------------------------------------------------------------------
# Helpers de Streamlit
# ---------------------------------------------------------------------------
def _resolve_subview(st: Any, explicit: str | None) -> str:
    """Resuelve y sincroniza la subvista activa antes de crear el ``radio``.

    Prioridad: un cambio del usuario en el widget manda sobre la sesión; si la
    sesión/``subview`` cambió por una redirección, se fuerza en el widget. Así
    ``?vista=comparar`` funciona aunque la página ya estuviera abierta y la
    selección manual no se revierte en cada rerun.
    """
    session_value = normalize_subview(
        explicit if explicit is not None
        else st.session_state.get(SESSION_KEY))
    widget_value = st.session_state.get(RADIO_KEY)
    synced = st.session_state.get(_SYNC_KEY)
    if widget_value is None or synced is None:
        value = session_value
    elif widget_value != synced:
        value = normalize_subview(widget_value)  # el usuario cambió el radio
    else:
        value = session_value  # manda la sesión/redirección
    st.session_state[RADIO_KEY] = value
    st.session_state[_SYNC_KEY] = value
    st.session_state[SESSION_KEY] = value
    return value


def _frame(rows: Sequence[Mapping[str, Any]]) -> Any:
    """DataFrame de las filas con columnas traducidas (pandas perezoso).

    Tamaño y GC se formatean como texto: hay genomas de referencia sin ese
    dato y una columna mixta número/vacío rompe la serialización Arrow de
    Streamlit.
    """
    import pandas as pd

    data: dict[str, list[Any]] = {}
    for key, label in COLUMNS:
        values: list[Any] = []
        for row in rows:
            value = row.get(key, "")
            if key in ("size_mb", "gc") and isinstance(value, (int, float)):
                value = f"{value:g}"
            values.append(_display(value))
        data[tr(label)] = values
    return pd.DataFrame(data)


def _display(value: Any) -> Any:
    """Valor de celda legible: booleanos ✓/—, ``None`` vacío."""
    if isinstance(value, bool):
        return "✓" if value else "—"
    if value is None:
        return ""
    if isinstance(value, (list, tuple, dict)):
        return "; ".join(map(str, value)) if value else ""
    return value


def _stored_compare(st: Any, known: Sequence[str]) -> list[str]:
    """Lista recordada para comparar, filtrada a genomas que existen."""
    known_set = set(known)
    stored = [str(item) for item in (st.session_state.get(COMPARE_KEY) or [])
              if str(item) in known_set]
    return stored[:MAX_COMPARE_SESSION]


def _remember_in_compare(st: Any, genome: str) -> tuple[list[str], bool]:
    """Añade ``genome`` a la lista de sesión; devuelve ``(lista, cambió)``."""
    current = [str(item) for item in (st.session_state.get(COMPARE_KEY) or [])]
    updated = add_to_compare(current, genome)
    changed = updated != current
    if changed:
        st.session_state[COMPARE_KEY] = updated
        # Solo se toca el widget mientras no está instanciado en este run
        # (solo ocurre en «Explorar», porque el multiselect vive en «Comparar»).
        st.session_state[COMPARE_WIDGET_KEY] = list(updated)
    return updated, changed


def _compare_caption(st: Any) -> None:
    """Caption con el estado de la lista de comparación."""
    current = [str(item) for item in (st.session_state.get(COMPARE_KEY) or [])]
    shown = ", ".join(current) if current else tr("ninguno")
    st.caption(tr("En comparación ({n}/{max}): {genomes}").format(
        n=len(current), max=MAX_COMPARE_SESSION, genomes=shown))


def _metric_row(st: Any, summary: Mapping[str, int]) -> None:
    """Métricas de disponibilidad del catálogo (con definición en ``help``)."""
    columns = st.columns(5)
    columns[0].metric(
        tr("Genomas"), int(summary["n_genomes"]),
        help=tr("Directorios con genes.tsv en data/regulation."))
    columns[1].metric(
        tr("Con genes"), int(summary["with_genes"]),
        help=tr("Al menos una fila en genes.tsv."))
    columns[2].metric(
        tr("Con operones"), int(summary["with_operons"]),
        help=tr("Al menos un operón predicho en operons.tsv."))
    columns[3].metric(
        tr("Con sigma"), int(summary["with_sigma"]),
        help=tr("Tiene sigma_summary.json; puede no haber factores "
                "identificados."))
    columns[4].metric(
        tr("Con etiquetas"), int(summary["with_labels"]),
        help=tr("Existe labels/gene_evidence/<genoma>.tsv."))


def _filters(st: Any) -> dict[str, Any]:
    """Búsqueda y filtros de «Explorar»; devuelve los valores normalizados."""
    c1, c2, c3 = st.columns([2, 1, 1])
    search = c1.text_input(
        tr("Buscar por genoma u organismo"), key="catalog_search",
        placeholder=tr("p. ej. escherichia"))
    min_genes = c2.number_input(
        tr("Genes mínimos"), min_value=0, step=100, key="catalog_min_genes")
    min_operons = c3.number_input(
        tr("Operones mínimos"), min_value=0, step=100,
        key="catalog_min_operons")
    only_complete = st.checkbox(
        tr("Solo genomas completos (con genes y operones)"),
        key="catalog_only_complete")
    return {
        "search": str(search or ""),
        "min_genes": int(min_genes or 0),
        "min_operons": int(min_operons or 0),
        "only_complete": bool(only_complete),
    }


def _button_open_as_my_genome(st: Any, genome: str, data_root: Path,
                              navigate: NavCall | None, *, key: str) -> None:
    """Botón explícito «Abrir como mi genoma» (no navega el catálogo solo)."""
    if not st.button(tr("🧬 Abrir como mi genoma"), key=key, type="primary"):
        return
    context.open_catalog_genome(genome, data_root)
    st.success(tr("«{genome}» abierto como Mi genoma.").format(genome=genome))
    if callable(navigate):
        navigate("resumen")


def _select_genome(st: Any, rows: Sequence[Mapping[str, Any]], *,
                   key: str) -> str:
    """Selectbox de genoma mostrando ``genoma · organismo`` si existe."""
    labels = {
        str(row.get("genome", "")): (
            f"{row.get('genome', '')} · {row['organism']}"
            if row.get("organism") else str(row.get("genome", "")))
        for row in rows
    }
    return st.selectbox(
        tr("Abrir un genoma"), list(labels), key=key,
        format_func=lambda genome: labels.get(genome, genome))


def _go_to_subview(st: Any, subview: str) -> None:
    """Cambia de subvista dentro de la página y vuelve a ejecutar."""
    st.session_state[SESSION_KEY] = normalize_subview(subview)
    st.rerun()


# ---------------------------------------------------------------------------
# Subvistas
# ---------------------------------------------------------------------------
def _render_explore(st: Any, data_root: Path, navigate: NavCall | None) -> None:
    """Explorar: métricas, búsqueda/filtros, tabla y acciones."""
    summary = catalog.availability_summary(data_root)
    _metric_row(st, summary)

    options = _filters(st)
    rows = catalog.catalog_table(data_root, **options)
    st.caption(tr("Mostrando {shown} de {total} genomas.").format(
        shown=len(rows), total=summary["n_genomes"]))
    st.caption(tr(
        "Organismo, filo, tamaño y GC vienen de la tabla id→organismo "
        "`data/catalog/genome_ids.tsv` (regenerable con "
        "`python3 tools/catalog/build_id_table.py --write`)."))
    if not rows:
        st.info(tr("No hay genomas que coincidan con la búsqueda y los "
                   "filtros. Prueba a quitar alguno."))
        return
    st.dataframe(_frame(rows), width="stretch", hide_index=True, height=380)

    genome = _select_genome(st, rows, key="catalog_open_select")

    c1, c2, c3 = st.columns(3)
    with c1:
        _button_open_as_my_genome(st, genome, data_root, navigate,
                                  key="catalog_open_button")
    with c2:
        if st.button(tr("➕ Añadir a comparación"),
                     key="catalog_add_compare"):
            updated, changed = _remember_in_compare(st, genome)
            if genome in updated and not changed:
                st.info(tr("«{genome}» ya está en la comparación.").format(
                    genome=genome))
            elif not changed:
                st.warning(tr("La comparación ya tiene {n} genomas "
                              "(máximo).").format(n=MAX_COMPARE_SESSION))
            else:
                st.success(tr("«{genome}» añadido a la comparación.").format(
                    genome=genome))
    with c3:
        if st.button(tr("🌳 Ver árbol de vida"), key="catalog_tree_button"):
            if callable(navigate):
                navigate("tree")
            else:
                st.info(tr("La navegación no está disponible en este "
                           "contexto."))
    st.caption(tr("El árbol de los genomas coloca un FASTA nuevo por k-mers; "
                  "no es ANI ni identificación taxonómica."))

    _compare_caption(st)
    if st.button(tr("→ Ir a comparar"), key="catalog_go_compare"):
        _go_to_subview(st, "comparar")


def _render_compare(st: Any, data_root: Path, navigate: NavCall | None) -> None:
    """Comparar: multiselección, tabla, gráfico, descarga y abrir uno."""
    known = catalog.catalog_genomes(data_root)
    if not known:
        st.warning(tr("No hay genomas anotados en data/regulation: ejecuta "
                      "primero el pipeline del catálogo."))
        return

    stored = _stored_compare(st, known)
    default = stored or known[:3]
    selected = st.multiselect(
        tr("Genomas a comparar"), known, default=default,
        max_selections=catalog.MAX_COMPARE, key=COMPARE_WIDGET_KEY)
    st.session_state[COMPARE_KEY] = list(selected)[:MAX_COMPARE_SESSION]
    rows = catalog.compare(data_root, selected)
    if len(rows) < 2:
        st.info(tr("Elige al menos dos genomas para comparar."))
    if not rows:
        return
    st.dataframe(_frame(rows), width="stretch", hide_index=True)
    if len(rows) >= 2:
        import pandas as pd

        chart = pd.DataFrame(
            {tr("Genes"): [int(row["genes"]) for row in rows],
             tr("Operones"): [int(row["operons"]) for row in rows]},
            index=[row["genome"] for row in rows])
        st.bar_chart(chart, height=320)
    st.caption(tr("Los conteos son filas de los TSV del pipeline (genes, "
                  "operones y enlaces operón↔gen): sirven para comparar "
                  "tamaños, no como métrica científica."))
    st.download_button(
        tr("⬇️ Descargar comparación (TSV)"),
        data=compare_download_tsv(rows),
        file_name="comparacion_genomas.tsv",
        mime="text/tab-separated-values",
        key="catalog_compare_download")

    genome = _select_genome(st, rows, key="catalog_compare_open_select")
    _button_open_as_my_genome(st, genome, data_root, navigate,
                              key="catalog_compare_open_button")


def _render_reference(st: Any, data_root: Path, out_root: Path) -> None:
    """Referencia: delega en el panel curado de benchmark."""
    st.caption(tr("Panel curado y separado del catálogo libre: sirve para "
                  "comparar la anotación del sistema contra una anotación "
                  "de referencia, no para entrenar."))
    try:  # paquete (webapp.catalog_view)
        from . import reference_genomes
    except ImportError:  # app.py con webapp/ en sys.path
        import reference_genomes  # type: ignore
    reference_genomes.render(Path(data_root), Path(out_root))


# ---------------------------------------------------------------------------
# Entrada de la página
# ---------------------------------------------------------------------------
def render(data_root: str | Path, out_root: str | Path, *,
           subview: str | None = None,
           navigate: NavCall | None = None) -> None:
    """Dibuja la página del catálogo con la subvista activa.

    ``subview`` explícito (redirecciones) manda; si es ``None``, se usa
    ``st.session_state["subview_catalogo"]`` y, por defecto, ``"explorar"``.
    ``navigate`` es opcional: sin él la vista se puede probar o incrustar.
    """
    import streamlit as st

    data_root, out_root = Path(data_root), Path(out_root)
    # Deja la subvista resuelta en ``st.session_state[RADIO_KEY]``; no se pasa
    # ``index`` al widget para no duplicar el valor por defecto (Streamlit
    # avisa si un widget con clave recibe además un default explícito).
    _resolve_subview(st, subview)
    labels = dict(SUBVIEWS)
    keys = [key for key, _ in SUBVIEWS]
    st.subheader("🔎 " + tr("Catálogo de genomas"))
    st.caption(tr("Genomas ya anotados por el pipeline. Navegar el catálogo "
                  "no cambia Mi genoma: abrirlo es una acción explícita."))
    chosen = st.radio(
        tr("Ver"), keys,
        format_func=lambda key: tr(labels.get(key, key)), horizontal=True,
        key=RADIO_KEY, label_visibility="collapsed")
    st.session_state[SESSION_KEY] = chosen
    st.session_state[_SYNC_KEY] = chosen

    if chosen == "comparar":
        _render_compare(st, data_root, navigate)
    elif chosen == "referencia":
        _render_reference(st, data_root, out_root)
    else:
        _render_explore(st, data_root, navigate)


__all__ = [
    "COLUMNS", "COMPARE_KEY", "DEFAULT_SUBVIEW", "MAX_COMPARE_SESSION",
    "RADIO_KEY", "SESSION_KEY", "SUBVIEWS", "add_to_compare",
    "compare_download_tsv", "normalize_subview", "render", "subview_labels",
]

if __name__ == "__main__":  # pragma: no cover - utilidad de documentación
    import doctest

    raise SystemExit(doctest.testmod())
