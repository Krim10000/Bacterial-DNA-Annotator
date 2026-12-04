"""Pantalla **Inicio** y **Resumen de Mi genoma** (rediseño GUI, Fase 0/1).

Dos piezas en un módulo, ambas sin ciencia:

- :func:`render` — página ``home``: saludo distinto por perfil, tarjetas de
  tarea, aviso de requisitos obligatorios ausentes, bienvenida de primera vez y
  lista corta de corridas recientes.
- :func:`render_context_summary` — página ``resumen``: ficha del genoma abierto
  (origen, ``data_root``), métricas de genes/operones/última corrida y accesos a
  las vistas de especie.

Los *helpers* :func:`home_cards` y :func:`context_summary` son puros (no
importan Streamlit ni pandas) y tolerantes: si no hay contexto devuelven una
ficha vacía; si faltan tablas, cuentan 0; si ``webapp.runs`` no existe, la
última corrida es ``None``. Las tarjetas y la tabla de corridas usan
``webapp.runs`` con import tolerante porque ese módulo se crea en paralelo.

Reglas del rediseño que se respetan aquí: una tarjeta = una tarea con una frase
de qué se obtiene; el perfil cambia la presentación, nunca la ciencia; nada de
acciones falsas (si falta la demo o las tablas se avisa, no se finge).

Import dual: funciona como ``webapp.home`` (paquete) y con ``webapp/`` en
``sys.path`` (``app.py``). Streamlit, ``webapp.doctor`` y ``webapp.runs`` se
importan de forma perezosa.
"""
from __future__ import annotations

from pathlib import Path
from typing import Any

try:  # paquete (webapp.home)
    from . import context, pages, persona
    from .i18n import tr
except ImportError:  # ejecución con webapp/ en sys.path (app.py)
    import context  # type: ignore
    import pages  # type: ignore
    import persona  # type: ignore
    from i18n import tr  # type: ignore

#: Módulo de corridas creado en paralelo (Fase 1): puede no existir todavía.
try:
    if __package__:
        from . import runs  # type: ignore
    else:
        import runs  # type: ignore
except ImportError:  # pragma: no cover - depende del estado del árbol
    runs = None  # type: ignore[assignment]

PROJECT_ROOT = Path(__file__).resolve().parents[1]
DEMO_DIR = Path(__file__).resolve().parent / "demo"

#: Ids especiales de tarjeta (no navegan como una página normal).
DEMO_CARD_ID = "demo"
HELP_CARD_ID = "help"
CONTINUE_CARD_ID = "continue"

#: Textos del hero: distintos por perfil, traducidos en el render.
HERO_LABELS = {
    "estudiante": {
        "title": "🧬 Tu genoma, explicado paso a paso",
        "caption": (
            "Elige una tarea y la app te guía. No necesitas instalar nada: la "
            "demo incluida ya trae un genoma anotado para explorar."
        ),
    },
    "investigacion": {
        "title": "🔬 Del FASTA a la evidencia",
        "caption": (
            "Anota uno o varios genomas, reabre la última corrida y audita la "
            "evidencia. El motor científico no cambia: cambia lo que ves "
            "primero."
        ),
    },
}
CARDS_TITLE = "¿Qué quieres hacer?"
RECENT_TITLE = "Últimos análisis"
FIRST_TIME_TITLE = "Primera vez aquí"
FIRST_TIME_TEXT = (
    "La app funciona aunque falten datos o herramientas opcionales: las capas "
    "que no se pueden calcular quedan omitidas con su motivo. Revisa el estado "
    "de la instalación o la guía de instalación antes de anotar tu primer FASTA."
)
INSTALL_DOCS_URL = (
    "https://github.com/Krim10000/Bacterial-DNA-Annotator/blob/main/"
    "dna_poc/docs/INSTALL.md"
)
INSTALL_DOCKER_URL = (
    "https://github.com/Krim10000/Bacterial-DNA-Annotator/blob/main/"
    "dna_poc/docs/INSTALL_DOCKER.md"
)
UPLOAD_WARNING = (
    "Este genoma se subió como FASTA: sus datos son temporales y viven en "
    "`out/genomas/…`. Si borras la carpeta de salidas, el contexto se queda "
    "sin tablas; el FASTA original no se guarda como genoma del catálogo."
)
NO_TABLES_WARNING = (
    "Aún no hay tablas para este genoma (`regulation/<genoma>/genes.tsv`). "
    "Anótalo para ver genes, operones y regulación."
)
DEMO_MISSING = (
    "La demo no está incluida en esta copia (`webapp/demo/genes.tsv`). Anota "
    "un FASTA propio para empezar."
)

#: Campos tolerantes de una corrida (``webapp.runs`` puede variar de forma).
_RUN_ID_FIELDS = ("id", "run_id", "runid", "name")
_RUN_CREATED_FIELDS = ("created_at", "created", "started_at", "started",
                       "timestamp", "date")
_RUN_STATUS_FIELDS = ("status", "state", "result")
_RUN_ELAPSED_FIELDS = ("elapsed", "elapsed_s", "duration", "duration_s",
                       "seconds", "time_s")
_RUN_GENOME_FIELDS = ("genome", "genoma", "context_genome", "genome_id")

#: Tablas del genoma que se cuentan (archivo TSV → clave del resumen).
_TABLE_FILES = (
    ("genes", "genes.tsv"),
    ("operons", "operons.tsv"),
    ("operon_genes", "operon_genes.tsv"),
)


# ---------------------------------------------------------------------------
# Acceso tolerante (dict u objeto)
# ---------------------------------------------------------------------------
def _field(obj: Any, names: tuple[str, ...], default: Any = None) -> Any:
    """Primer valor no vacío de ``names`` en un mapping o en un objeto."""
    for name in names:
        if isinstance(obj, dict):
            value = obj.get(name)
        else:
            value = getattr(obj, name, None)
        if value is not None and value != "":
            return value
    return default


def _as_mapping(value: Any) -> dict[str, Any]:
    return dict(value) if isinstance(value, dict) else {}


def _text(value: Any) -> str:
    if value is None:
        return ""
    return str(value).strip()


# ---------------------------------------------------------------------------
# Helpers puros: tarjetas por perfil
# ---------------------------------------------------------------------------
def home_cards(profile: str) -> list[dict[str, Any]]:
    """Tarjetas de tarea de Inicio para un perfil (lista nueva y mutable).

    Cada tarjeta es ``{id, title, caption, page, audience}``:

    - ``id``: identificador estable (``demo``, ``annotate``, ``help``,
      ``continue``, …).
    - ``page``: clave de página de :mod:`pages` a la que navega; ``""`` para la
      demo y ``"help"`` para el glosario incrustado.
    - ``audience``: ``estudiante``, ``investigacion`` o ``all``.

    No importa Streamlit ni lee datos: el render decide la acción.
    """
    if profile == "estudiante":
        cards = [
            {
                "id": DEMO_CARD_ID,
                "title": "Probar con la demo",
                "caption": (
                    "Abre un genoma bacteriano ya anotado y explóralo sin "
                    "instalar nada ni subir archivos."),
                "page": "",
                "audience": "estudiante",
            },
            {
                "id": "annotate",
                "title": "Anotar mi FASTA",
                "caption": (
                    "Sube el FASTA de tu bacteria y obtén genes, tRNA, rRNA y "
                    "las primeras conclusiones."),
                "page": "annotate",
                "audience": "estudiante",
            },
            {
                "id": HELP_CARD_ID,
                "title": "¿Qué significa esto?",
                "caption": (
                    "Glosario corto de los términos que aparecen en los "
                    "resultados, en lenguaje llano."),
                "page": "help",
                "audience": "estudiante",
            },
            {
                "id": "runs",
                "title": "Ver mis análisis",
                "caption": (
                    "Retoma una anotación anterior y descarga sus resultados."),
                "page": "runs",
                "audience": "all",
            },
        ]
        return cards
    # Perfil por defecto: investigación (igual que persona.DEFAULT_PROFILE).
    return [
        {
            "id": "annotate",
            "title": "Analizar FASTA o lote",
            "caption": (
                "Anota un genoma o varios en lote con las capas y parámetros "
                "que elijas."),
            "page": "annotate",
            "audience": "all",
        },
        {
            "id": CONTINUE_CARD_ID,
            "title": "Continuar último análisis",
            "caption": (
                "Reabre la corrida más reciente sin recalcular: estado, "
                "manifiesto y descargas."),
            "page": "runs",
            "audience": "investigacion",
        },
        {
            "id": "summary",
            "title": "Mi genoma: resumen",
            "caption": (
                "Ficha del genoma abierto: genes, operones, regulación y "
                "accesos a las vistas de especie."),
            "page": "resumen",
            "audience": "all",
        },
        {
            "id": "catalog",
            "title": "Catálogo y comparación",
            "caption": (
                "Explora genomas ya anotados y compara rutas metabólicas, "
                "árbol y referencias."),
            "page": "pathways",
            "audience": "all",
        },
        {
            "id": "status",
            "title": "Estado del sistema",
            "caption": (
                "Diagnóstico de instalación: qué falta, cómo se arregla y qué "
                "se puede descargar con un botón."),
            "page": "status",
            "audience": "all",
        },
    ]


# ---------------------------------------------------------------------------
# Helpers puros: resumen del contexto
# ---------------------------------------------------------------------------
def _count_tsv_lines(path: Path) -> int:
    """Filas de datos de un TSV (líneas − 1); 0 si no existe o no se lee."""
    try:
        with path.open("r", encoding="utf-8", errors="replace") as handle:
            return max(sum(1 for _ in handle) - 1, 0)
    except OSError:
        return 0


def _tables_dir(data_root: Path, genome: str, origin: str) -> Path:
    """Carpeta de tablas del genoma; la demo empaquetada es la excepción.

    El contexto demo abre ``genome="demo"`` pero sus tablas viven en
    ``webapp/demo/``, no en ``data/regulation/demo/``. Solo en ese caso se usa
    la demo empaquetada; para cualquier otro genoma manda ``data_root``.
    """
    base = data_root / "regulation" / genome if genome else data_root
    if genome and (base / "genes.tsv").is_file():
        return base
    if genome and (origin == "demo" or genome == "demo"):
        if (DEMO_DIR / "genes.tsv").is_file():
            return DEMO_DIR
    return base


#: Origen inferido cuando la URL ``?contexto=`` pierde el origen real.
_ORIGIN_LABELS = {"demo": "Demo", "subida": "FASTA subido",
                  "catalogo": "Catálogo"}


def _origin_label(origin: str) -> str:
    """Etiqueta legible de un origen (``context.origin_label`` si se puede)."""
    if not origin:
        return ""
    try:
        return _text(context.origin_label(context.Context(origin=origin)))
    except Exception:  # noqa: BLE001 - sin context se usa el mapa local
        return _ORIGIN_LABELS.get(origin, origin)


def _infer_origin(origin: str, genome: str, data_root: Path,
                  tables_dir: Path) -> tuple[str, bool]:
    """Origen efectivo y bandera ``uploaded``, tolerando un origen perdido.

    ``app._apply_url_state`` fija ``origin="catalogo"`` al aplicar
    ``?contexto=``; si el genoma venía de una subida o de la demo, el origen
    real se pierde en el primer rerun. Se reconstruye sin mentir:

    - ``data_root`` dentro de ``.../genomas/...`` ⇒ FASTA subido (temporal);
    - ``genome == "demo"`` leyendo ``webapp/demo`` ⇒ demo;
    - en cualquier otro caso manda el contexto.
    """
    uploaded = origin == "subida"
    if not uploaded:
        try:
            uploaded = "genomas" in Path(str(data_root)).parts
        except (TypeError, ValueError):
            uploaded = False
    if uploaded:
        return "subida", True
    if genome == "demo" and Path(str(tables_dir)) == DEMO_DIR:
        return "demo", False
    return origin, False


def _check_context() -> Any:
    """Contexto activo; un ``Context`` vacío si algo falla (tests/CLI)."""
    try:
        return context.get_context()
    except Exception:  # noqa: BLE001 - el resumen nunca tumba la página
        return context.Context()


def _normalize_run(run: Any) -> dict[str, Any] | None:
    """Normaliza una corrida a ``{id, created_at, status, elapsed}`` o ``None``."""
    if run is None:
        return None
    if isinstance(run, (str, int)):
        return {"id": str(run), "created_at": "", "status": "", "elapsed": None}
    run_id = _text(_field(run, _RUN_ID_FIELDS, ""))
    created = _text(_field(run, _RUN_CREATED_FIELDS, ""))
    status = _text(_field(run, _RUN_STATUS_FIELDS, ""))
    elapsed = _field(run, _RUN_ELAPSED_FIELDS)
    if not (run_id or created or status or elapsed not in (None, "")):
        return None
    return {
        "id": run_id,
        "created_at": created,
        "status": status,
        "elapsed": elapsed if elapsed not in (None, "") else None,
    }


def _out_arg(out_root: Any) -> Any:
    return str(out_root) if out_root not in (None, "") else None


def _try_calls(attempts: tuple[Any, ...]) -> Any:
    """Primera llamada que no falle por firma; ``None`` si todas fallan.

    ``webapp.runs`` declara ``out_root`` como *keyword-only*; la API asumida en
    el rediseño lo admitía posicional. Se prueban ambas formas y, al final, sin
    ``out_root`` (raíz por defecto), de modo que el módulo real y un doble de
    pruebas funcionan igual.
    """
    for attempt in attempts:
        try:
            return attempt()
        except TypeError:  # firma distinta: se prueba la siguiente variante
            continue
        except Exception:  # noqa: BLE001 - corridas opcionales/corruptas
            return None
    return None


def _find_run_for_genome(genome: str, out_root: Any) -> Any:
    if runs is None or not genome:
        return None
    finder = getattr(runs, "find_run_for_genome", None)
    if not callable(finder):
        return None
    out = _out_arg(out_root)
    attempts: list[Any] = [
        lambda: finder(genome, out_root=out),
        lambda: finder(genome, out_root=None),
    ]
    if out is not None:
        attempts.append(lambda: finder(genome, out))
    attempts.append(lambda: finder(genome))
    return _try_calls(tuple(attempts))


def _latest_run(out_root: Any) -> Any:
    if runs is None:
        return None
    latest = getattr(runs, "latest_run", None)
    if not callable(latest):
        return None
    out = _out_arg(out_root)
    attempts: list[Any] = [
        lambda: latest(out_root=out),
        lambda: latest(out_root=None),
    ]
    if out is not None:
        attempts.append(lambda: latest(out))
    attempts.append(latest)
    return _try_calls(tuple(attempts))


def _find_last_run(genome: str, out_root: Any) -> dict[str, Any] | None:
    """Última corrida **del genoma** (o la global si no hay genoma abierto).

    No se mezclan genomas: si el genoma abierto no tiene corridas propias, la
    ficha no muestra la última corrida de otro genoma. Inicio usa
    :func:`latest_run` para «continuar el último análisis», que sí es global.
    """
    if runs is None:
        return None
    if genome:
        run = _find_run_for_genome(genome, out_root)
        return _normalize_run(run)
    return _normalize_run(_latest_run(out_root))


def latest_run(out_root: Any = None) -> dict[str, Any] | None:
    """Corrida más reciente (global), normalizada; ``None`` si no hay."""
    recent = recent_runs(out_root, limit=1)
    return recent[0] if recent else None


def context_summary(data_root: Any = None, out_root: Any = None) -> dict[str, Any]:
    """Ficha del contexto activo + conteos de tablas (puro y tolerante).

    Devuelve::

        {
          "genome": str, "origin": str, "label": str, "data_root": str,
          "genes": int, "operons": int, "operon_genes": int,
          "has_tables": bool, "has_data": bool, "tables_dir": str,
          "display_origin": str, "uploaded": bool,
          "run_id": str, "last_run": {id, created_at, status, elapsed} | None,
        }

    ``has_data`` es el indicador de que el genoma ya tiene tablas
    (``regulation/<genoma>/genes.tsv``); sin contexto todo queda vacío/0.
    """
    ctx = _check_context()
    root = Path(data_root) if data_root else _project_data_root()
    genome = _text(getattr(ctx, "genome", ""))
    origin = _text(getattr(ctx, "origin", ""))
    tables = _tables_dir(root, genome, origin) if genome else root
    genes = operons = operon_genes = 0
    has_tables = False
    if genome:
        for key, filename in _TABLE_FILES:
            path = tables / filename
            if path.is_file() and filename == "genes.tsv":
                has_tables = True
            count = _count_tsv_lines(path)
            if key == "genes":
                genes = count
            elif key == "operons":
                operons = count
            else:
                operon_genes = count
    effective_origin, uploaded = _infer_origin(origin, genome, root, tables)
    label = _text(getattr(ctx, "label", ""))
    if not label:
        label = _origin_label(effective_origin) if genome else ""
    return {
        "genome": genome,
        "origin": origin,
        "display_origin": effective_origin,
        "uploaded": uploaded,
        "label": label,
        "data_root": str(root),
        "genes": genes,
        "operons": operons,
        "operon_genes": operon_genes,
        "has_tables": has_tables,
        "has_data": has_tables,
        "tables_dir": str(tables),
        "run_id": _text(getattr(ctx, "run_id", "")),
        "last_run": _find_last_run(genome, out_root),
    }


def _project_data_root() -> Path:
    try:
        return Path(context.project_data_root())
    except Exception:  # noqa: BLE001
        return PROJECT_ROOT / "data"


def _project_out_root() -> Path:
    try:
        return Path(context.project_out_root())
    except Exception:  # noqa: BLE001
        return PROJECT_ROOT / "out_fl"


# ---------------------------------------------------------------------------
# Corridas recientes (helper tolerante para Inicio y Estado)
# ---------------------------------------------------------------------------
def recent_runs(out_root: Any = None, limit: int = 3) -> list[dict[str, Any]]:
    """Hasta ``limit`` corridas recientes normalizadas; ``[]`` si no aplica.

    Usa ``runs.list_runs`` con import tolerante: el módulo de corridas puede no
    existir todavía y eso no es un error.
    """
    if runs is None or limit <= 0:
        return []
    lister = getattr(runs, "list_runs", None)
    if not callable(lister):
        return []
    out = _out_arg(out_root)
    attempts: list[Any] = [
        lambda: lister(out_root=out, limit=limit),
        lambda: lister(out_root=None, limit=limit),
    ]
    if out is not None:
        attempts.append(lambda: lister(out, limit=limit))
    attempts.extend((lambda: lister(limit=limit), lister))
    values: Any = _try_calls(tuple(attempts))
    if values is None:
        return []
    try:
        values = list(values or [])
    except TypeError:
        return []
    result: list[dict[str, Any]] = []
    for value in values[:limit]:
        normalized = _normalize_run(value)
        if not normalized:
            continue
        normalized["genome"] = _text(_field(value, _RUN_GENOME_FIELDS, ""))
        result.append(normalized)
    return result


def _elapsed_text(value: Any) -> str:
    """Texto legible de una duración (segundos o ya formateada)."""
    if value in (None, ""):
        return ""
    if isinstance(value, (int, float)) and not isinstance(value, bool):
        return f"{float(value):.1f} s"
    return str(value)


def _page_label(page_key: str, fallback: str) -> str:
    """Etiqueta traducida de una página del registro (con respaldo)."""
    try:
        page = pages.get_page(page_key)
        if page is not None:
            label = page.label()
            if label:
                return tr(label)
    except Exception:  # noqa: BLE001 - el registro es opcional
        pass
    return tr(fallback)


# ---------------------------------------------------------------------------
# Streamlit perezoso y navegación
# ---------------------------------------------------------------------------
def _streamlit() -> Any:
    import streamlit as st  # noqa: PLC0415 - solo dentro de la app

    return st


def _rerun_if_needed() -> None:
    """Reinicia la app si el ``navigate`` inyectado no lo hizo ya.

    ``streamlit`` lanza ``RerunException`` (no es ``Exception``), así que si
    ``navigate`` ya reinició, este código nunca se ejecuta. Sin contexto de
    script (tests en modo bare) no se hace nada.
    """
    try:
        import streamlit as st  # noqa: PLC0415

        from streamlit.runtime.scriptrunner import (  # noqa: PLC0415
            get_script_run_ctx,
        )
        if get_script_run_ctx() is None:
            return
        st.rerun()
    except Exception:  # noqa: BLE001 - un rerun fallido no rompe la página
        return


def _go(navigate: Any, page_key: str) -> bool:
    """Navega con el ``navigate`` inyectado o, si falta, con el shell."""
    if not page_key:
        return False
    if callable(navigate):
        try:
            navigate(page_key)
        except Exception:  # noqa: BLE001
            return False
        _rerun_if_needed()
        return True
    try:
        if __package__:
            from .shell import go_to  # noqa: PLC0415
        else:
            from shell import go_to  # type: ignore  # noqa: PLC0415
    except ImportError:
        return False
    try:
        go_to(page_key, rerun=True)
        return True
    except Exception:  # noqa: BLE001
        return False


def _doctor_summary(data_root: Any, out_root: Any) -> dict[str, Any]:
    """Resumen del doctor cacheado en ``session_state`` (tolerante)."""
    st = _streamlit()
    cached = st.session_state.get("_doctor_summary")
    if isinstance(cached, dict) and cached:
        return cached
    try:
        if __package__:
            from . import doctor  # noqa: PLC0415
        else:
            import doctor  # type: ignore  # noqa: PLC0415
        value = doctor.summary(doctor.run_checks(data_root, out_root))
    except Exception:  # noqa: BLE001 - el doctor es opcional
        value = {}
    if isinstance(value, dict) and value:
        st.session_state["_doctor_summary"] = value
        return value
    return {}


def _demo_available() -> bool:
    return (DEMO_DIR / "genes.tsv").is_file()


def _open_demo(data_root: Any) -> bool:
    """Abre la demo incluida como Mi genoma; ``False`` si no está."""
    if not _demo_available():
        return False
    context.open_demo(data_root)
    return True


def _open_run_action(run: dict[str, Any], *, open_run: Any, navigate: Any,
                     data_root: Any) -> bool:
    """Abre una corrida con ``open_run`` o, si falta, fija el contexto."""
    run_id = _text(run.get("id"))
    if callable(open_run):
        for argument in (run_id, run):
            try:
                open_run(argument)
            except TypeError:  # firma distinta: se prueba el otro argumento
                continue
            except Exception:  # noqa: BLE001 - se intenta el otro argumento
                continue
            _rerun_if_needed()  # ``open_run`` navega pero no reinicia la app
            return True
        return False
    genome = _text(run.get("genome")) or _text(
        getattr(_check_context(), "genome", ""))
    if not genome:
        return _go(navigate, "runs")
    current = _check_context()
    origin = _text(getattr(current, "origin", "")) or "catalogo"
    try:
        context.set_context(genome, origin=origin, data_root=data_root,
                            run_id=run_id)
    except Exception:  # noqa: BLE001 - contexto opcional
        pass
    return _go(navigate, "resumen")


# ---------------------------------------------------------------------------
# Render: Inicio
# ---------------------------------------------------------------------------
def _hero() -> tuple[str, str]:
    profile = persona.get_profile()
    value = HERO_LABELS.get(profile, HERO_LABELS["investigacion"])
    return tr(value["title"]), tr(value["caption"])


def _render_help_card(st: Any) -> None:
    """Glosario incrustado en Inicio para «¿Qué significa esto?»."""
    with st.expander("📖 " + tr("Glosario de términos"), expanded=False):
        try:
            if __package__:
                from .requirements_ui import render_glossary  # noqa: PLC0415
            else:
                from requirements_ui import render_glossary  # type: ignore
            render_glossary()
        except Exception:  # noqa: BLE001 - el glosario es opcional
            st.caption(tr(
                "El glosario no está disponible en esta copia; consulta "
                "docs/GLOSSARY.md del proyecto."))


def _render_card(st: Any, card: dict[str, Any], *, primary: bool,
                 navigate: Any, open_run: Any, data_root: Any, out_root: Any,
                 summary: dict[str, Any]) -> None:
    """Dibuja una tarjeta de tarea y su acción."""
    card_id = _text(card.get("id"))
    st.markdown(f"**{tr(card.get('title', ''))}**")
    caption = _text(card.get("caption"))
    if caption:
        st.caption(tr(caption))

    if card_id == DEMO_CARD_ID:
        if st.button("🧬 " + tr("Probar con la demo"), key="home_open_demo",
                     type="primary" if primary else "secondary",
                     width="stretch"):
            if _open_demo(data_root):
                _go(navigate, "resumen")
            else:
                st.warning(tr(DEMO_MISSING))
        return

    if card_id == HELP_CARD_ID:
        _render_help_card(st)
        return

    if card_id == CONTINUE_CARD_ID:
        last_run = latest_run(out_root) or {}
        if last_run:
            parts = [part for part in (
                _text(last_run.get("status")),
                _text(last_run.get("created_at")),
                _elapsed_text(last_run.get("elapsed")),
            ) if part]
            if parts:
                st.caption(" · ".join(parts))
            if st.button("▶️ " + tr("Abrir el último análisis"),
                         key="home_open_last_run",
                         type="primary" if primary else "secondary",
                         width="stretch"):
                _open_run_action(
                    {**last_run, "genome": summary.get("genome", "")},
                    open_run=open_run, navigate=navigate, data_root=data_root)
            return
        st.caption(tr("Todavía no hay corridas registradas."))

    page_key = _text(card.get("page"))
    label = _page_label(page_key, _text(card.get("title")))
    if st.button(label or tr("Abrir"), key=f"home_card_{card_id or page_key}",
                 type="primary" if primary else "secondary",
                 width="stretch"):
        _go(navigate, page_key)


def _render_cards(st: Any, cards: list[dict[str, Any]], *, navigate: Any,
                  open_run: Any, data_root: Any, out_root: Any,
                  summary: dict[str, Any]) -> None:
    st.markdown(f"### {tr(CARDS_TITLE)}")
    columns = st.columns(2)
    for index, card in enumerate(cards):
        with columns[index % 2]:
            with st.container(border=True):
                _render_card(
                    st, card, primary=index == 0, navigate=navigate,
                    open_run=open_run, data_root=data_root, out_root=out_root,
                    summary=summary,
                )


def _render_requirements_warning(st: Any, summary: dict[str, Any],
                                 *, navigate: Any) -> None:
    missing = summary.get("required_missing") if isinstance(summary, dict) else 0
    try:
        missing = int(missing or 0)
    except (TypeError, ValueError):
        missing = 0
    if missing <= 0:
        return
    st.warning(tr(
        "Faltan {n} requisitos obligatorios para anotar tu propio FASTA. "
        "Puedes revisarlos e instalarlos desde Estado."
    ).format(n=missing))
    if st.button("🩺 " + tr("Revisar el estado del sistema"),
                 key="home_go_status", width="stretch"):
        _go(navigate, "status")


def _render_recent_runs(st: Any, recent: list[dict[str, Any]], *,
                        open_run: Any, navigate: Any, data_root: Any) -> None:
    if not recent:
        return
    st.markdown(f"### 🗂️ {tr(RECENT_TITLE)}")
    for index, run in enumerate(recent):
        run_id = _text(run.get("id")) or f"run_{index + 1}"
        columns = st.columns([4, 1], vertical_alignment="center")
        with columns[0]:
            st.markdown(f"**{run_id}**")
            parts = [part for part in (
                _text(run.get("status")),
                _text(run.get("created_at")),
                _elapsed_text(run.get("elapsed")),
            ) if part]
            if parts:
                st.caption(" · ".join(parts))
        with columns[1]:
            if st.button("📂 " + tr("Abrir"), key=f"home_recent_{index}",
                         width="stretch"):
                _open_run_action(run, open_run=open_run, navigate=navigate,
                                 data_root=data_root)


def _render_first_time(st: Any, *, navigate: Any) -> None:
    st.info(tr(FIRST_TIME_TEXT))
    columns = st.columns(2)
    with columns[0]:
        if st.button("🩺 " + tr("Abrir el estado del sistema"),
                     key="home_first_status", width="stretch"):
            _go(navigate, "status")
    with columns[1]:
        st.markdown(tr("📘 Guía de instalación: [docs/INSTALL.md]({url})").format(
            url=INSTALL_DOCS_URL))


def render(data_root: Any, out_root: Any, *, navigate: Any,
           open_run: Any = None) -> None:
    """Página **Inicio**: hero, tarjetas, aviso de doctor y corridas recientes.

    ``navigate(page_key)`` la inyecta ``app.py`` (normalmente
    ``shell.go_to``). ``open_run`` es opcional: si existe una corrida se abre
    con ella; si no, se fija el contexto y se navega a ``resumen``.
    """
    st = _streamlit()
    title, caption = _hero()
    st.markdown(f"## {title}")
    st.caption(caption)

    summary = context_summary(data_root, out_root)
    doctor_data = _doctor_summary(data_root, out_root)
    _render_requirements_warning(st, doctor_data, navigate=navigate)

    cards = home_cards(persona.get_profile())
    _render_cards(st, cards, navigate=navigate, open_run=open_run,
                  data_root=data_root, out_root=out_root, summary=summary)

    recent = recent_runs(out_root, limit=3)
    if not recent and not summary.get("has_data"):
        st.divider()
        _render_first_time(st, navigate=navigate)

    if recent:
        st.divider()
        _render_recent_runs(st, recent, open_run=open_run, navigate=navigate,
                            data_root=data_root)


# ---------------------------------------------------------------------------
# Render: Resumen de Mi genoma
# ---------------------------------------------------------------------------
def _render_empty_summary(st: Any, *, navigate: Any, data_root: Any) -> None:
    st.info(tr(
        "Aún no hay un genoma abierto. Empieza con la demo incluida o anota tu "
        "propio FASTA; cuando lo abras, esta página mostrará su resumen."))
    columns = st.columns(2)
    with columns[0]:
        if st.button("🧬 " + tr("Probar con la demo"), key="summary_open_demo",
                     type="primary", width="stretch"):
            if _open_demo(data_root):
                _go(navigate, "resumen")
            else:
                st.warning(tr(DEMO_MISSING))
    with columns[1]:
        if st.button("🔼 " + tr("Anotar mi FASTA"), key="summary_go_annotate",
                     width="stretch"):
            _go(navigate, "annotate")
    st.markdown(tr("📘 Si es tu primera vez: [docs/INSTALL.md]({url})").format(
        url=INSTALL_DOCS_URL))


def _render_context_card(st: Any, summary: dict[str, Any]) -> None:
    genome = _text(summary.get("genome"))
    with st.container(border=True):
        st.markdown(f"### 🦠 {genome}")
        origin = _text(summary.get("label")) or "sin contexto"
        row = [
            f"{tr('Origen')}: **{tr(origin)}**",
            f"{tr('Ruta de datos')}: `{summary.get('data_root', '')}`",
        ]
        st.markdown(" · ".join(row))
        tables_dir = _text(summary.get("tables_dir"))
        if tables_dir and tables_dir != _text(summary.get("data_root")):
            st.caption(f"{tr('Tablas del genoma')}: `{tables_dir}`")
        if summary.get("run_id"):
            st.caption(f"{tr('Corrida asociada')}: `{summary['run_id']}`")


def _render_context_metrics(st: Any, summary: dict[str, Any]) -> None:
    last_run = summary.get("last_run") or {}
    run_value = _text(last_run.get("status")) or "—"
    help_parts = [part for part in (
        _text(last_run.get("created_at")),
        _elapsed_text(last_run.get("elapsed")),
    ) if part]
    columns = st.columns(3)
    columns[0].metric(tr("Genes"), int(summary.get("genes", 0) or 0),
                      help=tr("Filas de `regulation/<genoma>/genes.tsv`."))
    columns[1].metric(tr("Operones"), int(summary.get("operons", 0) or 0),
                      help=tr("Filas de `regulation/<genoma>/operons.tsv`."))
    columns[2].metric(tr("Última corrida"), run_value,
                      help=" · ".join(help_parts) or tr(
                          "Sin corridas registradas todavía."))


def _render_context_warnings(st: Any, summary: dict[str, Any], *,
                             navigate: Any) -> None:
    if summary.get("uploaded") or summary.get("origin") == "subida":
        st.warning(tr(UPLOAD_WARNING))
    if not summary.get("has_tables"):
        st.info(tr(NO_TABLES_WARNING))
        if st.button("🔼 " + tr("Anotar este genoma"),
                     key="summary_missing_tables", width="stretch"):
            _go(navigate, "annotate")


def _render_context_nav(st: Any, *, navigate: Any) -> None:
    st.markdown(f"### 🧭 {tr('Explorar el genoma')}")
    columns = st.columns(3)
    views = (
        ("browser", "Genes y proteínas"),
        ("regulatory", "Regulación"),
        ("metabolism", "Metabolismo"),
        ("structure", "Estructura"),
        ("composition", "Composición"),
    )
    for index, (page_key, fallback) in enumerate(views):
        with columns[index % 3]:
            if st.button(_page_label(page_key, fallback),
                         key=f"summary_nav_{page_key}", width="stretch"):
                _go(navigate, page_key)
    if st.button("🗂️ " + tr("Ver todos mis análisis"), key="summary_go_runs",
                 width="stretch"):
        _go(navigate, "runs")


def render_context_summary(data_root: Any, out_root: Any, *,
                           navigate: Any) -> None:
    """Página **Resumen de Mi genoma**.

    Sin contexto: estado vacío con demo/anotar. Con contexto: ficha, métricas,
    avisos honestos (datos temporales de una subida, tablas ausentes) y
    accesos a las vistas de especie.
    """
    st = _streamlit()
    summary = context_summary(data_root, out_root)
    ctx = _check_context()
    st.markdown(f"## 📋 {tr('Resumen de mi genoma')}")
    if not getattr(ctx, "is_open", False):
        _render_empty_summary(st, navigate=navigate, data_root=data_root)
        return

    st.caption(tr(
        "Qué tiene y qué se puede concluir del genoma abierto. El contexto se "
        "cambia desde la cabecera; navegar el catálogo no lo cambia."))
    _render_context_card(st, summary)
    _render_context_metrics(st, summary)
    _render_context_warnings(st, summary, navigate=navigate)
    st.divider()
    _render_context_nav(st, navigate=navigate)
    st.caption(tr(
        "Las rutas de comparación y el árbol de vida están en Descubrir; los "
        "detalles técnicos, en cada vista."))


__all__ = [
    "CARDS_TITLE",
    "CONTINUE_CARD_ID",
    "DEMO_CARD_ID",
    "DEMO_DIR",
    "DEMO_MISSING",
    "FIRST_TIME_TEXT",
    "HELP_CARD_ID",
    "HERO_LABELS",
    "INSTALL_DOCKER_URL",
    "INSTALL_DOCS_URL",
    "NO_TABLES_WARNING",
    "RECENT_TITLE",
    "UPLOAD_WARNING",
    "context_summary",
    "home_cards",
    "latest_run",
    "recent_runs",
    "render",
    "render_context_summary",
]
