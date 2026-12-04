"""Página **Avanzado → API y CLI para expertos** (modo experto).

Documenta en la GUI los comandos reales del proyecto y el contrato mínimo de
un módulo. **La página no ejecuta nada**: no lanza subprocess, no usa red y no
instala nada. Los comandos se muestran como texto para copiar en una terminal
desde el directorio ``dna_poc/``.

Secciones:

- comandos de CLI (anotar un FASTA, módulos, doctor, instalación, benchmarks y
  datos),
- ejemplo del manifiesto de ejecución ``run_manifest.json``,
- contrato mínimo de ``modules.base.Module`` y de dónde salen los créditos,
- enlaces a ``docs/MODULE_CONTRACT.md``, ``docs/MODULE_REGISTRY.md`` y
  ``docs/DATA_LAYOUT.md``.

Reglas de implementación:

- ``commands()`` y ``manifest_example()`` son helpers puros (sin Streamlit).
- ``render`` importa Streamlit de forma perezosa; importar este módulo no
  arranca la app.
- Import dual paquete/plano y textos visibles con :func:`webapp.i18n.tr`.
"""
from __future__ import annotations

from typing import Any

try:  # paquete (webapp.api_view)
    from .i18n import tr
except ImportError:  # ejecución con webapp/ en sys.path (app.py)
    from i18n import tr  # type: ignore

# ---------------------------------------------------------------------------
# Constantes
# ---------------------------------------------------------------------------
TITLE = "🔌 API y CLI para expertos"
INTRO = (
    "Comandos reales del proyecto para repetir fuera de la GUI: anotar un "
    "FASTA, inspeccionar módulos, diagnosticar la instalación, validar el "
    "registro de benchmarks y preparar datos."
)
NO_EXECUTE_NOTE = (
    "Esta página es solo documentación: la GUI **no ejecuta** estos comandos "
    "aquí. Cópialos en una terminal; no se lanza ningún subproceso ni se "
    "descarga nada desde esta vista."
)
PATH_NOTE = (
    "Ejecuta los comandos desde la raíz del proyecto (`dna_poc/`, la carpeta "
    "que contiene `install.sh`). Las rutas `results/`, `data/`, `out/` y los "
    "nombres de archivo son relativos a esa carpeta; usa el intérprete del "
    "entorno virtual (`.venv/bin/python`) si la app corre dentro de él."
)

COMMANDS_TITLE = "Comandos de CLI"
MANIFEST_TITLE = "Manifiesto de ejecución (`run_manifest.json`)"
MANIFEST_NOTE = (
    "Ejemplo ilustrativo del esquema; no proviene de una ejecución real. Los "
    "`null` significan «no medido» y la lista de créditos está recortada. Cada "
    "corrida escribe el archivo real en `out/<módulo>/<genoma>/run_manifest.json` "
    "(`modules/store.py`), que añade `schema`, `ok`, `elapsed_s`, "
    "`started_at`/`finished_at`, `warnings`, `error` y `contract`; aquí "
    "`options` es la configuración (`config` en el archivo real) y "
    "`created_at` resume `started_at`/`finished_at`."
)
CONTRACT_TITLE = "Contrato mínimo de un módulo"
CONTRACT_NOTE = (
    "Un módulo es `modules/<id>/` con `module.py` que exporta una instancia de "
    "`modules.base.Module`. El contrato serializable completo lo expone "
    "`Module.contract()` y queda registrado en `run_manifest.json`."
)
DOCS_TITLE = "Documentación"
DOCS_CAPTION = (
    "El contrato se deriva del código, no se inventa: si un dato no está en "
    "`module.py`, en el `run_fn` o en el registro de artefactos, no se declara."
)

#: Base de los enlaces a docs (mismo patrón que ``status_view``/``home``).
DOCS_BASE = ("https://github.com/Krim10000/Bacterial-DNA-Annotator/"
             "blob/main/dna_poc/docs/")

#: Documentos enlazados desde la página.
DOCS: tuple[str, ...] = (
    "MODULE_CONTRACT.md", "MODULE_REGISTRY.md", "DATA_LAYOUT.md",
)

#: Comandos del proyecto (id, etiqueta visible, comando real, descripción).
#: Se declaran como tuplas para que ``commands()`` devuelva copias mutables
#: sin exponer el estado del módulo.
_COMMANDS: tuple[dict[str, str], ...] = (
    {
        "id": "pipeline-run",
        "label": "🧬 Anotar un FASTA desde cero",
        "command": "python -m webapp.pipeline <fasta> --outdir results/",
        "description": (
            "Anota un genoma (GFF, proteínas, capas derivadas e informe). "
            "Sustituye `<fasta>` por tu archivo; `--outdir` es relativo a "
            "`dna_poc/`. Añade `--esm`, `--no-*` o `--reference` para ajustar "
            "las capas."),
    },
    {
        "id": "pipeline-help",
        "label": "🧭 Ver todas las opciones del anotador",
        "command": "python -m webapp.pipeline --help",
        "description": (
            "Lista las opciones reales del pipeline (capas, hilos, ESM, "
            "referencia, estructura externa). Es la fuente de verdad de los "
            "flags; no los adivines de la documentación."),
    },
    {
        "id": "modules-list",
        "label": "🧩 Listar módulos y su estado",
        "command": "python -m modules --list",
        "description": (
            "Recorre los módulos descubiertos y muestra estado, scope, modos "
            "implementados, nombre y número de opciones. No ejecuta ningún "
            "módulo."),
    },
    {
        "id": "modules-describe",
        "label": "🔎 Ficha JSON de un módulo",
        "command": "python -m modules --describe annotation",
        "description": (
            "Imprime en JSON el contrato y el estado de un módulo (id, scope, "
            "modos, opciones, estimación). El CLI no tiene un `--json` global: "
            "la salida JSON se pide con `--describe <id>`."),
    },
    {
        "id": "modules-selftest",
        "label": "✅ Autoprueba de todos los módulos",
        "command": "python -m modules --selftest all",
        "description": (
            "Ejecuta la autoprueba de cada módulo que la declare y devuelve "
            "código de salida distinto de cero si alguna falla. No es un "
            "benchmark de precisión: comprueba que el módulo arranca."),
    },
    {
        "id": "doctor",
        "label": "🩺 Diagnóstico de la instalación (JSON)",
        "command": "python -m webapp.doctor --json",
        "description": (
            "Comprueba Python, paquetes, binarios, datos y paneles, y devuelve "
            "un JSON con el estado y el comando de arreglo de cada "
            "comprobación. Usa `--strict` para código de salida 1 si falta "
            "algo obligatorio."),
    },
    {
        "id": "install",
        "label": "📦 Instalación completa",
        "command": "bash install.sh --full",
        "description": (
            "Instala herramientas del sistema (pide sudo), datos de red y "
            "paneles incluidos. Para solo el diagnóstico usa "
            "`bash install.sh --check`; para ver el plan, `--dry-run --full`."),
    },
    {
        "id": "benchmarks",
        "label": "📊 Validar el registro de benchmarks",
        "command": "python3 tools/benchmarks/check_benchmarks.py --strict",
        "description": (
            "Comprueba que cada módulo tenga fila en "
            "`benchmarks/registry.tsv`, que el estado sea válido, que la "
            "fuente exista y que el README del módulo tenga sección "
            "`## Benchmark`. Con `--strict` falla si el registro no está."),
    },
    {
        "id": "setup-data",
        "label": "💾 Instalar paneles incluidos (sin red)",
        "command": "python -m webapp.setup_data --data-root data --panels",
        "description": (
            "Descomprime y verifica los paneles curados que ya vienen en el "
            "repositorio. Es idempotente y no usa red; sin `--panels` el mismo "
            "comando instala los recursos de descarga (~220 MB)."),
    },
)

#: Contrato mínimo de ``Module`` (campo, qué declara). El orden es el de la
#: documentación de referencia (``docs/MODULE_CONTRACT.md``).
MODULE_CONTRACT_FIELDS: tuple[tuple[str, str], ...] = (
    ("id", "Identidad estable; coincide con la carpeta `modules/<id>/` y con "
           "la fila de `benchmarks/registry.tsv`."),
    ("name", "Nombre visible en la GUI."),
    ("category", "Grupo de presentación (general, estructura, regulación…)."),
    ("scope", "Alcance arquitectónico (`species`, `catalog`, "
              "`catalog_species`, `reference_species`, `benchmark`); lo valida "
              "`Module.__post_init__`."),
    ("modes", "Backends implementados: `catalog`, `species`, `comparative` y "
              "`benchmark`."),
    ("input_kind", "Entrada que la GUI entrega: `fasta`, `genome`, "
                   "`proteins`, `structure` o `None`."),
    ("consumes", "Artefactos lógicos que necesita (DAG y planificador)."),
    ("produces", "Artefactos lógicos que entrega; el principal es "
                 "`deliverable`."),
    ("options", "Controles que la GUI dibuja sola (`Option`: key, label, help, "
                "default…)."),
    ("deliverable", "Output principal, uno solo; debe estar en `produces` "
                    "cuando `produces` no está vacío."),
    ("credits", "No es un atributo de `Module`: sale de `@credit(...)` en el "
                "`run_fn` o de `declare()` en `modules/credits.py`, y se "
                "vuelca en el manifiesto."),
)


# ---------------------------------------------------------------------------
# Helpers puros (sin Streamlit)
# ---------------------------------------------------------------------------
def commands() -> list[dict[str, str]]:
    """Comandos documentados, como copias mutables de ``{id,label,command,
    description}``."""
    return [dict(entry) for entry in _COMMANDS]


def manifest_example() -> dict[str, Any]:
    """Ejemplo honesto del esquema de ``run_manifest.json``.

    Los valores son ilustrativos: los métricos son ``None`` (no medidos) para
    no inventar resultados. Devuelve una estructura nueva en cada llamada.
    """
    return {
        "module": "annotation",
        "version": "1.0",
        "genome": "demo",
        "options": {"cds": True, "trna": True, "rrna": True, "esm": False},
        "inputs": {"fasta": "webapp/samples/demo.fna"},
        "outputs": {
            "gff": "out/annotation/demo/demo.gff3",
            "report": "out/annotation/demo/demo.report.md",
        },
        "metrics": {"cds": None, "trna": None, "rrna": None, "bp": None},
        "credits": [{
            "source_id": "SRC:pyrodigal",
            "name": "pyrodigal (Prodigal)",
            "role": "predicción de CDS",
        }],
        "created_at": "2026-12-01T00:00:00+00:00",
    }


def contract_rows() -> list[dict[str, str]]:
    """Filas de la tabla del contrato mínimo (campo + descripción)."""
    return [{tr("Campo"): tr(field), tr("Qué declara"): tr(help_text)}
            for field, help_text in MODULE_CONTRACT_FIELDS]


def docs_url(name: str) -> str:
    """URL absoluta de un documento de ``docs/``."""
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
def _render_commands(st: Any) -> None:
    st.markdown("### " + tr(COMMANDS_TITLE))
    st.caption(tr(PATH_NOTE))
    for entry in commands():
        st.markdown(f"#### {tr(entry['label'])}")
        st.caption(tr(entry["description"]))
        st.code(entry["command"], language="bash")


def _render_manifest(st: Any) -> None:
    st.markdown(f"### {tr(MANIFEST_TITLE)}")
    st.caption(tr(MANIFEST_NOTE))
    st.json(manifest_example())


def _render_contract(st: Any) -> None:
    st.markdown("### " + tr(CONTRACT_TITLE))
    st.caption(tr(CONTRACT_NOTE))
    st.dataframe(contract_rows(), hide_index=True, width="stretch")


def _render_docs(st: Any) -> None:
    st.markdown("### " + tr(DOCS_TITLE))
    for name in DOCS:
        st.markdown(f"- [docs/{name}]({docs_url(name)})")
    st.caption(tr(DOCS_CAPTION))


# ---------------------------------------------------------------------------
# API pública
# ---------------------------------------------------------------------------
def render(data_root: Any, out_root: Any, *, navigate: Any = None) -> None:
    """Página completa **Avanzado → API y CLI para expertos**.

    ``data_root`` y ``out_root`` se aceptan por el contrato de páginas de la
    GUI, pero la página no lee ninguno de los dos (solo documenta comandos y
    esquemas). ``navigate(page_key)`` es opcional.
    """
    st = _streamlit()
    st.markdown(f"## {tr(TITLE)}")
    st.caption(tr(INTRO))
    st.info(tr(NO_EXECUTE_NOTE))
    st.caption(tr(PATH_NOTE))

    st.divider()
    _render_commands(st)
    st.divider()
    _render_manifest(st)
    st.divider()
    _render_contract(st)
    st.divider()
    _render_docs(st)

    if callable(navigate):
        st.divider()
        if st.button("🧰 " + tr("Ir a Módulos y ramas"), key="api_go_modules",
                     width="stretch"):
            navigate("modules")


__all__ = [
    "DOCS",
    "MODULE_CONTRACT_FIELDS",
    "TITLE",
    "commands",
    "contract_rows",
    "docs_url",
    "manifest_example",
    "render",
]
