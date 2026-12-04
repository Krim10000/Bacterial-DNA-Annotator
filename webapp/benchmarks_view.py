"""Página **Avanzado → Benchmarks y validación** (modo experto).

Lee el registro declarativo ``benchmarks/registry.tsv`` (columnas
``module,status,dataset,metric,value,source``) y lo presenta sin interpretarlo
de más:

- métricas por estado (``validated``, ``partial``, ``descriptive``, ``no_gold``),
- filtro por estado y búsqueda por módulo,
- tabla y descarga TSV del subconjunto filtrado,
- enlaces a la documentación del método.

No ejecuta benchmarks ni recalcula métricas: los estados los declara el
proyecto en el TSV y esta página solo los muestra. Un ``validated`` significa
que hay una verdad de referencia contra la que se midió, **no** que el módulo
esté validado de forma externa y universal.

Reglas de implementación:

- ``registry_rows`` y ``status_counts`` son helpers puros (sin Streamlit) y
  tolerantes: fichero ausente, columnas raras o filas incompletas no lanzan.
- ``render`` importa Streamlit de forma perezosa; importar este módulo no
  arranca la app.
- Import dual paquete/plano (``webapp.benchmarks_view`` / ``benchmarks_view``)
  y textos visibles con :func:`webapp.i18n.tr`.
"""
from __future__ import annotations

import csv
import io
from collections.abc import Iterable, Mapping, Sequence
from pathlib import Path
from typing import Any

try:  # paquete (webapp.benchmarks_view)
    from .i18n import tr
except ImportError:  # ejecución con webapp/ en sys.path (app.py)
    from i18n import tr  # type: ignore

# ---------------------------------------------------------------------------
# Constantes
# ---------------------------------------------------------------------------
PROJECT_ROOT = Path(__file__).resolve().parents[1]
#: Ruta del registro, relativa al directorio del proyecto.
REGISTRY_RELPATH = "benchmarks/registry.tsv"
REGISTRY_PATH = PROJECT_ROOT / REGISTRY_RELPATH

#: Columnas canónicas del registro (mismo orden que ``check_benchmarks.py``).
COLUMNS: tuple[str, ...] = (
    "module", "status", "dataset", "metric", "value", "source",
)

#: Estados que reconoce el proyecto, en el orden en que se muestran.
STATUS_ORDER: tuple[str, ...] = ("validated", "partial", "descriptive", "no_gold")

#: Etiqueta legible (texto en español: clave de ``tr()``).
STATUS_LABELS: dict[str, str] = {
    "validated": "Validado",
    "partial": "Parcial",
    "descriptive": "Descriptivo",
    "no_gold": "Sin gold",
}
STATUS_ICONS: dict[str, str] = {
    "validated": "✅",
    "partial": "🟡",
    "descriptive": "📊",
    "no_gold": "⚪",
}

#: Explicación honesta de cada estado (expander «Cómo leer los estados»).
STATUS_HELP: dict[str, str] = {
    "validated": (
        "Existe una verdad de referencia (gold) y la métrica se midió contra "
        "ella. Sigue siendo una validación interna del proyecto: no demuestra "
        "un rendimiento universal en otros genomas ni frente a herramientas "
        "externas."),
    "partial": (
        "Hay benchmark real, pero con gold parcial, subconjunto limitado o "
        "cobertura incompleta. El número es honesto dentro de ese alcance y no "
        "se extrapola fuera de él."),
    "descriptive": (
        "Solo se reportan conteos o cobertura; no hay verdad de referencia ni "
        "métrica de acierto. No es un benchmark de precisión."),
    "no_gold": (
        "No existe gold curado para este módulo. Se presenta como no calibrado "
        "y no se usa como evidencia positiva."),
}

#: Etiqueta para filas con un estado desconocido (no debería ocurrir).
UNKNOWN_STATUS = "sin_estado"
UNKNOWN_LABEL = "Sin estado declarado"

TITLE = "📊 Benchmarks y validación"
INTRO = (
    "Registro interno de benchmarks por módulo: qué se evaluó, con qué datos, "
    "qué métrica y qué declara el proyecto sobre su estado. Esta página solo "
    "muestra el registro; no ejecuta benchmarks ni recalcula nada."
)
HONEST_NOTE = (
    "Honestidad sobre los estados: los declara el propio proyecto en "
    "`benchmarks/registry.tsv`. No son una validación externa universal y "
    "`validated` se refiere solo al alcance declarado (ver la columna "
    "`dataset`); un módulo sin gold aparece como `no_gold` y no se usa como "
    "evidencia positiva."
)
REGISTRY_NOTE = (
    "Fuente: `benchmarks/registry.tsv` ({n} módulos con fila de benchmark). "
    "La regla del proyecto es que un número sin etiqueta oficial no es un "
    "benchmark."
)
METRICS_CAPTION = "Módulos por estado declarado en el registro."
FILTERS_TITLE = "Filtros"
STATUS_FILTER_LABEL = "Filtrar por estado"
SEARCH_LABEL = "Buscar por módulo"
SEARCH_PLACEHOLDER = "p. ej. annotation, oric, metabolism"
TABLE_TITLE = "Registro filtrado"
NO_RESULTS = (
    "Ningún módulo coincide con el filtro. Quita algún estado o borra la "
    "búsqueda para ver más filas."
)
DOWNLOAD_LABEL = "⬇️ Descargar TSV filtrado ({n} filas)"
HELP_TITLE = "Cómo leer los estados"
HELP_CAPTION = (
    "Los estados describen lo que el proyecto puede afirmar hoy; no son una "
    "certificación. Un benchmark con n pequeño se reporta como descriptivo."
)
DOCS_TITLE = "Documentación y método"
DOCS_CAPTION = (
    "`docs/BENCHMARK.md` compara con proyectos similares; "
    "`docs/BENCHMARK_ENV.md` documenta la receta Docker del benchmark externo "
    "(no construida ni ejecutada en este repositorio). El estado de cada "
    "módulo está en `docs/BENCHMARK_REGISTRY.md`."
)

#: Documentos enlazados desde la página.
DOCS: tuple[str, ...] = (
    "BENCHMARK_REGISTRY.md", "BENCHMARK.md", "BENCHMARK_ENV.md",
)

#: Base de los enlaces a docs (mismo patrón que ``status_view``/``home``).
DOCS_BASE = ("https://github.com/Krim10000/Bacterial-DNA-Annotator/"
             "blob/main/dna_poc/docs/")

TABLE_COLUMNS: tuple[str, ...] = (
    "Módulo", "Estado", "Dataset", "Métrica", "Valor", "Fuente",
)


# ---------------------------------------------------------------------------
# Helpers puros (sin Streamlit)
# ---------------------------------------------------------------------------
def _cell(value: Any) -> str:
    """Valor de celda como texto limpio; ``None`` -> cadena vacía."""
    return "" if value is None else str(value).strip()


def _status_of(row: Mapping[str, Any]) -> str:
    """Estado normalizado de una fila (minúsculas); vacío -> ``UNKNOWN_STATUS``."""
    status = _cell(row.get("status")).lower()
    return status or UNKNOWN_STATUS


def _status_label(status: str) -> str:
    """Etiqueta visible de un estado (con respaldo para estados desconocidos)."""
    return tr(STATUS_LABELS.get(status, UNKNOWN_LABEL))


def _status_icon(status: str) -> str:
    return STATUS_ICONS.get(status, "•")


def registry_rows(path: Any = None) -> list[dict[str, str]]:
    """Filas del registro de benchmarks como dicts de strings.

    ``path`` por defecto es ``<proyecto>/benchmarks/registry.tsv``. Se ignoran
    las líneas vacías y las mal formadas (sin ``module`` o sin ``status``);
    las celdas que falten quedan como cadena vacía. Fichero ausente o cabecera
    sin las columnas ``module``/``status`` devuelven ``[]``. Nunca lanza.
    """
    registry = Path(path) if path is not None else REGISTRY_PATH
    try:
        handle = registry.open("r", encoding="utf-8", newline="")
    except OSError:
        return []
    with handle:
        reader = csv.DictReader(handle, delimiter="\t")
        names = [str(name).strip() for name in (reader.fieldnames or [])]
        if "module" not in names or "status" not in names:
            return []
        rows: list[dict[str, str]] = []
        for raw in reader:
            if not isinstance(raw, dict):
                continue
            module = _cell(raw.get("module"))
            status = _cell(raw.get("status")).lower()
            if not module or not status:
                continue
            row = {column: _cell(raw.get(column)) for column in COLUMNS}
            row["module"] = module
            row["status"] = status
            rows.append(row)
        return rows


def status_counts(rows: Iterable[Mapping[str, Any]] | None) -> dict[str, int]:
    """Conteo de filas por estado declarado.

    Devuelve siempre las cuatro claves de :data:`STATUS_ORDER` (aunque valgan
    ``0``) y añade cualquier estado extra que aparezca en las filas. Las filas
    sin estado se cuentan bajo ``UNKNOWN_STATUS``. Nunca lanza.
    """
    counts: dict[str, int] = {status: 0 for status in STATUS_ORDER}
    for row in rows or []:
        if not isinstance(row, Mapping):
            continue
        status = _status_of(row)
        counts[status] = counts.get(status, 0) + 1
    return counts


def filter_rows(rows: Iterable[Mapping[str, Any]] | None,
                statuses: Sequence[str] | None = None,
                search: str = "") -> list[dict[str, str]]:
    """Subconjunto del registro filtrado por estado y búsqueda por módulo.

    ``statuses=None`` no filtra por estado (``[]`` no devuelve ninguna fila).
    La búsqueda es por subcadena del id del módulo, sin distinguir mayúsculas.
    """
    allowed: set[str] | None = None
    if statuses is not None:
        allowed = {_cell(status).lower() for status in statuses if _cell(status)}
    needle = _cell(search).casefold()
    selected: list[dict[str, str]] = []
    for row in rows or []:
        if not isinstance(row, Mapping):
            continue
        status = _status_of(row)
        if allowed is not None and status not in allowed:
            continue
        if needle and needle not in _cell(row.get("module")).casefold():
            continue
        selected.append({column: _cell(row.get(column)) for column in COLUMNS})
    return selected


def _clean_cell(value: Any) -> str:
    """Celda apta para TSV: sin tabuladores ni saltos de línea."""
    return _cell(value).replace("\t", " ").replace("\r", " ").replace("\n", " ")


def rows_to_tsv(rows: Iterable[Mapping[str, Any]] | None) -> str:
    """TSV con cabecera y las filas indicadas (mismo orden de columnas)."""
    buffer = io.StringIO()
    writer = csv.DictWriter(
        buffer, fieldnames=list(COLUMNS), delimiter="\t",
        lineterminator="\n", extrasaction="ignore",
    )
    writer.writeheader()
    for row in rows or []:
        if isinstance(row, Mapping):
            writer.writerow({column: _clean_cell(row.get(column))
                             for column in COLUMNS})
    return buffer.getvalue()


def docs_url(name: str) -> str:
    """URL absoluta de un documento de ``docs/`` (los enlaces relativos de
    Markdown no funcionan dentro de Streamlit)."""
    return DOCS_BASE + str(name or "").strip()


# ---------------------------------------------------------------------------
# Imports perezosos
# ---------------------------------------------------------------------------
def _streamlit() -> Any:
    import streamlit as st  # noqa: PLC0415 - solo dentro de la app

    return st


# ---------------------------------------------------------------------------
# Render por bloques
# ---------------------------------------------------------------------------
def _render_metrics(st: Any, counts: Mapping[str, int]) -> None:
    st.markdown("### " + tr("Métricas por estado"))
    columns = st.columns(len(STATUS_ORDER))
    for column, status in zip(columns, STATUS_ORDER):
        label = f"{_status_icon(status)} {_status_label(status)}"
        column.metric(label, int(counts.get(status, 0)),
                      help=tr(STATUS_HELP[status]))
    st.caption(tr(METRICS_CAPTION))
    extras = [status for status in counts
              if status not in STATUS_ORDER and counts.get(status)]
    if extras:
        st.caption(tr("Estados no reconocidos en el registro: {values}").format(
            values=", ".join(
                f"{status} ({counts[status]})" for status in sorted(extras))))


def _render_controls(st: Any, counts: Mapping[str, int],
                     total: int) -> tuple[list[str], str]:
    st.markdown("### " + tr(FILTERS_TITLE))
    options = [status for status in STATUS_ORDER if counts.get(status)]
    options.extend(sorted(status for status in counts
                          if status not in STATUS_ORDER and counts.get(status)))
    selected = st.multiselect(
        tr(STATUS_FILTER_LABEL),
        options=options,
        default=options,
        format_func=lambda value: f"{_status_icon(value)} {_status_label(value)}",
        key="benchmarks_status_filter",
    )
    search = st.text_input(
        tr(SEARCH_LABEL),
        placeholder=tr(SEARCH_PLACEHOLDER),
        key="benchmarks_module_search",
    )
    st.caption(tr(REGISTRY_NOTE).format(n=total))
    return list(selected or []), str(search or "")


def _render_table(st: Any, rows: list[dict[str, str]]) -> None:
    st.markdown("### " + tr(TABLE_TITLE))
    if not rows:
        st.info(tr(NO_RESULTS))
        return
    table: list[dict[str, str]] = []
    for row in rows:
        status = _status_of(row)
        table.append({
            tr(TABLE_COLUMNS[0]): row.get("module", ""),
            tr(TABLE_COLUMNS[1]): (
                f"{_status_icon(status)} {_status_label(status)}"),
            tr(TABLE_COLUMNS[2]): row.get("dataset", "") or "—",
            tr(TABLE_COLUMNS[3]): row.get("metric", "") or "—",
            tr(TABLE_COLUMNS[4]): row.get("value", "") or "—",
            tr(TABLE_COLUMNS[5]): row.get("source", "") or "—",
        })
    st.dataframe(table, hide_index=True, width="stretch")
    st.download_button(
        tr(DOWNLOAD_LABEL).format(n=len(rows)),
        data=rows_to_tsv(rows),
        file_name="benchmarks_filtrado.tsv",
        mime="text/tab-separated-values",
        key="benchmarks_download",
    )


def _render_help(st: Any) -> None:
    with st.expander(tr(HELP_TITLE)):
        for status in STATUS_ORDER:
            st.markdown(
                f"**{_status_icon(status)} {_status_label(status)}** — "
                f"{tr(STATUS_HELP[status])}")
        st.caption(tr(HELP_CAPTION))


def _render_docs(st: Any) -> None:
    st.markdown("### " + tr(DOCS_TITLE))
    for name in DOCS:
        st.markdown(f"- [docs/{name}]({docs_url(name)})")
    st.caption(tr(DOCS_CAPTION))


# ---------------------------------------------------------------------------
# API pública
# ---------------------------------------------------------------------------
def render(data_root: Any, out_root: Any, *, navigate: Any = None) -> None:
    """Página completa **Avanzado → Benchmarks y validación**.

    ``data_root`` y ``out_root`` se aceptan por el contrato de páginas de la
    GUI, pero el registro vive en ``benchmarks/`` (raíz del proyecto) y no se
    leen datos del catálogo. ``navigate(page_key)`` es opcional; si falta, la
    página solo omite el botón que navega.
    """
    st = _streamlit()
    st.markdown(f"## {tr(TITLE)}")
    st.caption(tr(INTRO))
    st.caption(tr(HONEST_NOTE))

    rows = registry_rows()
    if not rows:
        st.warning(tr(
            "No se pudo leer `benchmarks/registry.tsv` o está vacío. "
            "Comprueba la ruta `benchmarks/registry.tsv` en la raíz del "
            "proyecto."))
        _render_docs(st)
        return

    counts = status_counts(rows)
    _render_metrics(st, counts)
    st.divider()
    selected, search = _render_controls(st, counts, len(rows))
    filtered = filter_rows(rows, selected, search)
    _render_table(st, filtered)
    st.divider()
    _render_help(st)
    st.divider()
    _render_docs(st)

    if callable(navigate):
        st.divider()
        if st.button("🧰 " + tr("Ir a Módulos y ramas"), key="benchmarks_go_modules",
                     width="stretch"):
            navigate("modules")


__all__ = [
    "COLUMNS",
    "DOCS",
    "PROJECT_ROOT",
    "REGISTRY_PATH",
    "REGISTRY_RELPATH",
    "STATUS_HELP",
    "STATUS_ICONS",
    "STATUS_LABELS",
    "STATUS_ORDER",
    "TABLE_COLUMNS",
    "TITLE",
    "UNKNOWN_STATUS",
    "docs_url",
    "filter_rows",
    "registry_rows",
    "render",
    "rows_to_tsv",
    "status_counts",
]
