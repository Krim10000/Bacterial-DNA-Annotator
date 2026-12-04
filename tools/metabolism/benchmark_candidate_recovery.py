#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Benchmark leave-one-out de recuperación de candidatas metabólicas.

Herramienta de evaluación (no un módulo de la GUI) para el módulo
``metabolic_completeness_audit``. Responde una sola pregunta acotada:

    si se oculta la anotación de una enzima *que la red ya tenía*, ¿el módulo
    propone la proteína correcta como candidata y en qué posición?

Diseño
------
1. **Selección determinista de holdouts** (una reacción a la vez):
   - la Rhea está presente en ``out/metabolic_edges/<genoma>/`` con **un único
     gen** no vacío (al quitar sus filas del genoma, el paso desaparece);
   - la Rhea aparece como paso de ``data/kegg/pathway_reactions.tsv`` y su ruta
     conserva **>= 2 pasos presentes adicionales** (anclas de sintenía/operón);
   - el gen tiene anotación funcional ocultable (columna ``ec`` completa o
     ``product`` informativo) y su identidad proteína (``protein_id`` o
     ``gene_id``) cruza con ``proteins.faa``;
   - no es un transporte (EC 7.* o ``TRANSPORT=true`` en
     ``rhea_participants.tsv``);
   - **viabilidad declarada** (criterio adicional): el gen solo participa en
     esa reacción de la red y la Rhea tiene EC completa en ``rhea2ec.tsv``.
     Sin esto el enmascarado no podría devolver el gen al *pool* de proteínas
     no descritas (el módulo lo excluye si sigue en ``metabolic_edges``) ni
     clasificar el paso como ``missing_enzyme`` (sin EC el veredicto es
     ``unknown``); incluirlos solo añadiría ceros estructurales.
   Los candidatos se ordenan por ``(pathway_id, step, proteína)``, se
   deduplican por gen y se muestrean de forma uniforme sobre la lista ordenada
   (paso ``n/k``) para no sesgar el benchmark hacia una sola ruta. ``seed``
   desplaza la fase de ese muestreo (misma semilla/entrada => mismo resultado).

2. **Enmascarado** en ``tempfile.TemporaryDirectory()`` por holdout:
   - ``tmp/data/``: symlinks de solo lectura a ``kegg/`` y ``metabolism/``; en
     ``regulation/<genoma>/`` se enlazan ``proteins.faa``, ``operon_genes.tsv``,
     ``operons.tsv``, ``diamond_swissprot.tsv``, ``domains.tsv`` si existen y
     ``genes.tsv`` se **copia** vaciando ``ec``, ``product`` y ``fam`` **solo**
     de la fila enmascarada (se conservan identificadores y coordenadas);
   - ``tmp/out/``: ``metabolic_edges/<genoma>/reaction_metabolite.tsv`` se
     **copia** sin las filas de la Rhea enmascarada; el resto de entradas
     opcionales (``transport_inference``, ``operon_regulator_candidates``,
     ``genome_ir``, ``pocket_catalog``, ``holo_ligand_evidence``) se enlazan si
     existen. El módulo nunca escribe fuera de ``tmp/``.

3. **Medición**: se localiza la fila ``(pathway_id, step)`` de la Rhea
   enmascarada en ``pathway_completeness.tsv``. Si ``gap_type`` no es
   ``missing_enzyme`` el holdout queda ``evaluable=False`` (se declara el
   motivo y cuenta para la tasa de evaluables, pero **no** entra en el recall).
   Si es evaluable, se busca la proteína (o el gen) enmascarado en
   ``missing_enzyme_candidates.tsv`` de ese paso y se calcula su rank 1-based en
   el orden del TSV, además de ``claim_level``, ``evidence_channels``,
   ``score`` y, si existe ``review_priority.tsv``, ``seed``/``pool``.
   ``recall@k`` (k = 1, 5, 10, 25, 50) es 1 si ``rank <= k``; no aparecer o no
   publicarse cuenta como fallo (0).

Límites honestos
----------------
- El benchmark **oculta una anotación in silico**: mide recuperación del gen
  enmascarado, no función in vivo, actividad enzimática ni flujo metabólico.
- Con ``max_candidates_per_step=10`` (default del módulo) no puede publicarse
  un rank > 10: ``recall@25`` y ``recall@50`` solo son informativos si se sube
  ese límite por configuración.
- El benchmark sube ``max_missing_steps`` al máximo del módulo para que el paso
  oculto entre en la 2ª pasada aunque el default (300) trunque; eso hace que
  cada holdout cueste más que una corrida normal.
- El recall es una **cota optimista** del canal: solo se enmascaran genes
  recuperables en principio y rutas con anclas.
- Un holdout ``no_evaluable`` no es un fallo del módulo: es un caso fuera del
  alcance del benchmark (transporte, suministro por el medio, hueco de
  anotación, etc.).
- Sin red y sin subprocess: solo stdlib + el módulo. Datos/out del proyecto
  solo se leen; los resultados se escriben en ``--out``.

Uso
---
    # desde dna_poc/
    python -m tools.metabolism.benchmark_candidate_recovery \
        --genomes ecoli_k12 subtilis --max-holdouts 10 \
        --out /tmp/bench_metabolic

    # equivalente ejecutable
    python tools/metabolism/benchmark_candidate_recovery.py \
        --genomes ecoli_k12 --max-holdouts 3 --out /tmp/bench_metabolic

Salidas en ``--out``: ``benchmark_leave_one_out.tsv`` (una fila por holdout) y
``benchmark_summary.json`` (parámetros, genomas, agregados, versión del módulo,
fecha ISO, limitaciones y holdouts detallados).
"""
from __future__ import annotations

import argparse
import csv
import json
import re
import shutil
import statistics
import sys
import tempfile
import time
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Iterable, Mapping, Sequence

# ---------------------------------------------------------------------------
# Bootstrap del paquete: permite ejecutar el fichero como script desde dna_poc/
# ---------------------------------------------------------------------------
_HERE = Path(__file__).resolve()
PROJECT_ROOT = _HERE.parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from modules.base import RunContext  # noqa: E402
from modules.metabolic_completeness_audit import module as _mca  # noqa: E402

TOOL_ID = "benchmark_candidate_recovery"
TOOL_VERSION = "0.1.0"
MODULE_ID = "metabolic_completeness_audit"
GENOMES_DEFAULT: tuple[str, ...] = ("ecoli_k12", "subtilis")
DEFAULT_MAX_HOLDOUTS = 10
DEFAULT_SEED = 0
DEFAULT_OUT = Path("out") / MODULE_ID / "benchmark_leave_one_out"
RECALL_KS: tuple[int, ...] = (1, 5, 10, 25, 50)
MIN_OTHER_PRESENT_STEPS = 2
#: Tope del módulo para ``max_missing_steps`` (se usa por defecto en el benchmark).
MAX_MISSING_STEPS_CAP = 100000
#: Máximo de caracteres por celda del TSV de salida.
MAX_CELL = 500

#: Columnas exactas del TSV de salida (una fila por holdout).
TSV_COLUMNS: tuple[str, ...] = (
    "genome",
    "pathway_id",
    "pathway_name",
    "step",
    "rhea",
    "held_out_gene",
    "held_out_protein",
    "gap_type",
    "evaluable",
    "n_candidates_step",
    "rank",
    "hit",
    "recall_at_1",
    "recall_at_5",
    "recall_at_10",
    "recall_at_25",
    "recall_at_50",
    "claim_level",
    "evidence_channels",
    "seed",
    "pool",
    "note",
)

#: Rutas de entrada relativas a ``data_root``.
KEGG_REACTIONS = Path("kegg") / "pathway_reactions.tsv"
RHEA2EC = Path("metabolism") / "tsv" / "rhea2ec.tsv"
RHEA_PARTICIPANTS = Path("metabolism") / "tsv" / "rhea_participants.tsv"
REGULATION = Path("regulation")
#: Ficheros del genoma que se enlazan tal cual al árbol temporal.
REGULATION_LINKED_FILES: tuple[str, ...] = (
    "proteins.faa",
    "operon_genes.tsv",
    "operons.tsv",
    "diamond_swissprot.tsv",
    "domains.tsv",
)
#: Entradas de ``out/`` por genoma que se enlazan si existen.
OUT_LINKED_DIRS: tuple[str, ...] = (
    "transport_inference",
    "operon_regulator_candidates",
    "genome_ir",
    "pocket_catalog",
    "holo_ligand_evidence",
    # Evidencia precalculada de canales (prioridad 2): dominios, homología y
    # bolsillos por genoma. Si el productor no se ha ejecutado, se omite.
    "channel_evidence",
)
METABOLIC_EDGES = Path("metabolic_edges")
EDGES_FILENAME = "reaction_metabolite.tsv"

#: Cabeceras por defecto para las tablas de transporte cuando se enmascara el
#: entorno (se conservan para que el módulo vea las tablas como comprobadas).
TRANSPORT_INFERENCE_HEADER: tuple[str, ...] = (
    "genome", "gene", "protein_id", "metabolite", "direction", "status",
    "score",
)
TRANSPORT_CURATED_HEADER: tuple[str, ...] = (
    "genome", "metabolite", "chebi", "transport_status", "transport_rhea",
    "transporter_acc", "gene", "organism", "source", "evidence", "confidence",
)
#: Ficheros de ``data/metabolism`` que se vacían con ``mask_environment``.
METABOLISM_ENV_FILES: tuple[str, ...] = (
    "transport_curated.tsv",
    "boundaries.json",
)

#: Criterios de selección, en texto, para el JSON y el README.
SELECTION_CRITERIA: tuple[str, ...] = (
    "Rhea presente en out/metabolic_edges/<genoma>/reaction_metabolite.tsv "
    "con exactamente un gen/proteína no vacío.",
    "Rhea presente como paso de data/kegg/pathway_reactions.tsv y ruta con "
    ">= 2 pasos presentes adicionales (anclas).",
    "Gen con anotación funcional ocultable (EC completa o product "
    "informativo) e identidad proteína que cruza con proteins.faa.",
    "Reacción no transportadora: ninguna EC 7.* y TRANSPORT != true en "
    "rhea_participants.tsv.",
    "Viabilidad declarada: el gen solo participa en esa reacción de la red "
    "(para que el enmascarado lo devuelva al pool de no descritas) y la Rhea "
    "tiene EC completa en rhea2ec.tsv (para que el paso pueda ser "
    "missing_enzyme).",
    "Estados no evaluables NO se descartan: se reportan con su gap_type y "
    "solo quedan fuera del recall.",
)
SAMPLING = (
    "Los candidatos se ordenan por (pathway_id, step, proteína), se "
    "deduplican por gen y se muestrean de forma uniforme sobre la lista "
    "ordenada con paso n/k; seed desplaza la fase del muestreo."
)

LIMITS: tuple[str, ...] = (
    "El benchmark oculta una anotación in silico: mide recuperación del gen "
    "enmascarado, no función in vivo, actividad ni flujo metabólico.",
    "Sesgo de selección: solo se enmascaran genes recuperables en principio "
    "(pool de no descritas) y rutas con >= 2 anclas presentes; el recall es "
    "una cota optimista del canal de candidatas.",
    "Con max_candidates_per_step=10 (default del módulo) el rank publicado no "
    "puede pasar de 10: recall@25 y recall@50 solo cambian si se sube ese "
    "límite por configuración.",
    "El benchmark sube max_missing_steps al máximo permitido por el módulo "
    "para que el paso oculto entre en la 2ª pasada; cada holdout cuesta más "
    "que una corrida normal del módulo.",
    "Un holdout no_evaluable (missing_annotation, missing_transport, "
    "environment_supplied, unknown, ...) no es un fallo del módulo: queda "
    "fuera del alcance del benchmark y solo cuenta en la tasa de evaluables.",
    "El benchmark no valida la candidata: solo comprueba si el gen correcto "
    "aparece y en qué posición, sin juzgar el claim_level.",
    "El recall es extremo a extremo: también cuenta como fallo el gen que el "
    "módulo no llega a proponer por su política de pool (p. ej. nombres que no "
    "parecen y-ORF cuando el genoma no tiene products anotados) o porque no se "
    "siembra; el benchmark no separa esas etapas del rank.",
    "No hay red, ni subprocess, ni datos descargados: todo se calcula con las "
    "tablas locales del proyecto.",
)


# ---------------------------------------------------------------------------
# Utilidades de texto y TSV
# ---------------------------------------------------------------------------
def _hkey(key: Any) -> str:
    """Normaliza un encabezado TSV (sin ``#`` inicial ni BOM)."""
    return str(key if key is not None else "").lstrip("\ufeff# ").strip()


def _text(value: Any) -> str:
    return str(value if value is not None else "").strip()


def _clean(value: Any, limit: int = MAX_CELL) -> str:
    """Limpia una celda: sin tabs/saltos y truncada a ``limit`` caracteres."""
    if isinstance(value, bool):
        return "true" if value else "false"
    text = str(value if value is not None else "")
    text = text.replace("\t", " ").replace("\r", " ").replace("\n", " ")
    return text.strip()[:limit]


def _read_raw_tsv(path: Path) -> tuple[list[str], list[list[str]]]:
    """Lee un TSV de forma tolerante conservando cabecera y filas crudas."""
    if not path.is_file():
        return [], []
    try:
        with path.open(encoding="utf-8-sig", errors="replace",
                       newline="") as fh:
            reader = csv.reader(fh, delimiter="\t")
            try:
                header = next(reader)
            except StopIteration:
                return [], []
            rows = [row for row in reader if row]
    except (OSError, csv.Error):
        return [], []
    return header, rows


def _read_tsv(path: Path) -> list[dict[str, str]]:
    """Lee un TSV como lista de diccionarios; ``[]`` si no se puede leer."""
    header, rows = _read_raw_tsv(path)
    keys = [_hkey(name) for name in header]
    out: list[dict[str, str]] = []
    for values in rows:
        width = min(len(keys), len(values))
        out.append({keys[index]: values[index] for index in range(width)})
    return out


def _write_raw_tsv(path: Path, header: Sequence[str],
                   rows: Iterable[Sequence[str]]) -> None:
    """Escribe un TSV determinista (LF) conservando cabecera y orden."""
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t", lineterminator="\n")
        writer.writerow(list(header))
        writer.writerows(rows)


def _write_tsv(path: Path, columns: Sequence[str],
               rows: Sequence[Mapping[str, Any]]) -> None:
    """Escribe un TSV determinista con columnas fijas y celdas limpias."""
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(columns), delimiter="\t",
                                lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({column: _clean(row.get(column))
                             for column in columns})


def _fmt_metric(value: Any, digits: int = 3) -> str:
    """Formatea una métrica (``n/a`` si es ``None``)."""
    if value is None:
        return "n/a"
    return f"{float(value):.{digits}f}"


# ---------------------------------------------------------------------------
# Normalización de Rhea/EC y validación de genoma
# ---------------------------------------------------------------------------
_GENOME_RE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9_.-]{0,127}$")
_RHEA_RE = re.compile(r"(\d+)")
_EC_RE = re.compile(r"^[0-9]+\.[0-9]+\.[0-9]+\.[0-9]+$")
_HYPOTHETICAL_RE = re.compile(
    r"(?i)hypothetical|uncharacterized|putative|DUF|unknown|predicted|"
    r"domain-containing")


def _validate_genome(genome: Any) -> str:
    """Valida un identificador de genoma y rechaza traversal.

    Lanza ``ValueError`` con un mensaje en español si no sirve.
    """
    if not isinstance(genome, str):
        raise ValueError("El genoma debe ser un identificador de texto.")
    gid = genome.strip()
    if not gid:
        raise ValueError("Identificador de genoma vacío.")
    if (".." in gid or "/" in gid or "\\" in gid
            or _GENOME_RE.match(gid) is None):
        raise ValueError(f"Nombre de genoma no válido: {genome!r}.")
    return gid


def _raw_rhea(value: Any) -> str:
    """Parte numérica de una Rhea: ``RHEA:00012`` -> ``12``; ``""`` si no hay."""
    match = _RHEA_RE.search(_text(value))
    if not match:
        return ""
    try:
        return str(int(match.group(1)))
    except (TypeError, ValueError):
        return ""


def _norm_rhea(value: Any) -> str:
    raw = _raw_rhea(value)
    return f"RHEA:{raw}" if raw else ""


def _split_ecs(value: Any) -> tuple[str, ...]:
    """EC completas separadas por ``;`` o ``,`` (ordenadas y sin repetir)."""
    ecs: list[str] = []
    for part in re.split(r"[;,]", _text(value)):
        ec = part.strip()
        if _EC_RE.match(ec) and ec not in ecs:
            ecs.append(ec)
    return tuple(sorted(ecs))


def _informative_product(value: Any) -> bool:
    """¿El ``product`` describe una función (no es hipotético/genérico)?"""
    product = _text(value)
    return bool(product) and _HYPOTHETICAL_RE.search(product) is None


# ---------------------------------------------------------------------------
# Modelo de datos
# ---------------------------------------------------------------------------
@dataclass(frozen=True)
class Holdout:
    """Una reacción/gen anotados que se ocultan para medir su recuperación."""

    genome: str
    pathway_id: str
    pathway_name: str
    step: int
    rhea: str
    protein: str
    gene_label: str
    gene_id: str
    locus_tag: str
    gene_name: str
    ec: str
    product: str
    n_present_other: int
    n_present_pathway: int


@dataclass(frozen=True)
class EdgeNetwork:
    """Red anotada de un genoma indexada por Rhea y por etiqueta."""

    proteins_by_rhea: Mapping[str, frozenset[str]]
    genes_by_rhea: Mapping[str, frozenset[str]]
    labels_by_rhea: Mapping[str, frozenset[str]]
    rheas_by_label: Mapping[str, frozenset[str]]

    def present_rheas(self) -> frozenset[str]:
        return frozenset(self.proteins_by_rhea) | frozenset(self.genes_by_rhea)


@dataclass(frozen=True)
class GeneIndex:
    """Índice de ``genes.tsv``, cabeceras de ``proteins.faa`` y diagnóstico."""

    by_protein: Mapping[str, Mapping[str, str]]
    by_alias: Mapping[str, Mapping[str, str]]
    faa_headers: frozenset[str]
    n_genes: int = 0
    n_cds: int = 0
    n_products: int = 0


# ---------------------------------------------------------------------------
# Lectura de entradas
# ---------------------------------------------------------------------------
def _load_kegg_pathways(path: Path) -> dict[str, list[tuple[int, str, str]]]:
    """Rutas KEGG con pasos numerados en el orden del fichero."""
    if not path.is_file():
        return {}
    grouped: dict[str, list[tuple[int, str, str]]] = {}
    counters: dict[str, int] = {}
    for row in _read_tsv(path):
        pathway_id = _text(row.get("pathway_id"))
        if not pathway_id:
            continue
        counters[pathway_id] = counters.get(pathway_id, 0) + 1
        grouped.setdefault(pathway_id, []).append((
            counters[pathway_id],
            _norm_rhea(row.get("rhea")),
            _text(row.get("pathway_name")) or pathway_id,
        ))
    return grouped


def _load_rhea2ec(path: Path) -> dict[str, tuple[str, ...]]:
    """Rhea -> EC completas (solo pares con EC válida)."""
    if not path.is_file():
        return {}
    mapping: dict[str, set[str]] = {}
    for row in _read_tsv(path):
        rhea = _norm_rhea(row.get("RHEA_ID"))
        ec = _text(row.get("ID"))
        if rhea and _EC_RE.match(ec):
            mapping.setdefault(rhea, set()).add(ec)
    return {key: tuple(sorted(value)) for key, value in mapping.items()}


def _load_transport_flags(path: Path) -> frozenset[str]:
    """Rheas marcadas ``TRANSPORT=true`` en ``rhea_participants.tsv``."""
    if not path.is_file():
        return frozenset()
    transport: set[str] = set()
    for row in _read_tsv(path):
        if _text(row.get("TRANSPORT")).casefold() == "true":
            rhea = _norm_rhea(row.get("RHEA_ID"))
            if rhea:
                transport.add(rhea)
    return frozenset(transport)


def _load_edge_network(path: Path) -> EdgeNetwork:
    """Indexa ``reaction_metabolite.tsv`` por Rhea y por etiqueta gen/proteína."""
    if not path.is_file():
        return EdgeNetwork({}, {}, {}, {})
    proteins: dict[str, set[str]] = {}
    genes: dict[str, set[str]] = {}
    labels: dict[str, set[str]] = {}
    rheas_by_label: dict[str, set[str]] = {}
    for row in _read_tsv(path):
        rhea = _norm_rhea(row.get("rhea_id") or row.get("reaction_id"))
        if not rhea:
            continue
        protein = _text(row.get("protein_id"))
        gene = _text(row.get("gene"))
        row_labels = [label for label in (protein, gene) if label]
        if not row_labels:
            continue
        if protein:
            proteins.setdefault(rhea, set()).add(protein)
        if gene:
            genes.setdefault(rhea, set()).add(gene)
        for label in row_labels:
            labels.setdefault(rhea, set()).add(label)
            rheas_by_label.setdefault(label, set()).add(rhea)
    return EdgeNetwork(
        proteins_by_rhea={k: frozenset(v) for k, v in proteins.items()},
        genes_by_rhea={k: frozenset(v) for k, v in genes.items()},
        labels_by_rhea={k: frozenset(v) for k, v in labels.items()},
        rheas_by_label={k: frozenset(v) for k, v in rheas_by_label.items()},
    )


def _load_gene_index(genes_path: Path, faa_path: Path) -> GeneIndex:
    """Indexa ``genes.tsv`` por identidad proteína y por alias; lee ``proteins.faa``."""
    rows = _read_tsv(genes_path)
    by_protein: dict[str, Mapping[str, str]] = {}
    by_alias: dict[str, Mapping[str, str]] = {}
    n_cds = 0
    n_products = 0
    for row in rows:
        gene_type = _gene_type(row)
        if not gene_type or gene_type.casefold() == "cds":
            n_cds += 1
        if _text(row.get("product")):
            n_products += 1
        protein = _text(row.get("protein_id")) or _text(row.get("gene_id"))
        aliases = [_text(row.get(key))
                   for key in ("gene_id", "locus_tag", "gene_name",
                               "protein_id")]
        if protein:
            by_protein.setdefault(protein, row)
        for alias in aliases:
            if alias:
                by_alias.setdefault(alias, row)
    headers: set[str] = set()
    if faa_path.is_file():
        try:
            with faa_path.open(encoding="utf-8-sig", errors="replace") as fh:
                for line in fh:
                    if line.startswith(">"):
                        token = line[1:].strip().split()
                        if token:
                            headers.add(token[0])
        except OSError:
            headers = set()
    return GeneIndex(by_protein=by_protein, by_alias=by_alias,
                     faa_headers=frozenset(headers), n_genes=len(rows),
                     n_cds=n_cds, n_products=n_products)


def _gene_protein(row: Mapping[str, str]) -> str:
    """Identidad proteína del gen: ``protein_id`` si existe, si no ``gene_id``."""
    return _text(row.get("protein_id")) or _text(row.get("gene_id"))


def _gene_type(row: Mapping[str, str]) -> str:
    """Tipo de gen con los mismos alias que usa el módulo."""
    for key in ("gene_type", "type", "rna_type"):
        value = _text(row.get(key))
        if value:
            return value
    return ""


def _gene_label(row: Mapping[str, str]) -> str:
    """Etiqueta legible del gen (nombre > locus > id > proteína)."""
    for key in ("gene_name", "locus_tag", "gene_id"):
        value = _text(row.get(key))
        if value:
            return value
    return _gene_protein(row)


# ---------------------------------------------------------------------------
# Selección determinista de holdouts
# ---------------------------------------------------------------------------
def _resolve_gene_row(network: EdgeNetwork, gene_index: GeneIndex,
                      rhea: str) -> tuple[Mapping[str, str] | None, str, str]:
    """Resuelve la única identidad de gen de una Rhea a su fila de ``genes.tsv``.

    Devuelve ``(fila, identidad_en_edges, motivo_de_descarte)``.
    """
    proteins = network.proteins_by_rhea.get(rhea, frozenset())
    genes = network.genes_by_rhea.get(rhea, frozenset())
    if proteins:
        if len(proteins) != 1:
            return None, "", "rhea_con_mas_de_un_gen"
        identity = next(iter(proteins))
    elif genes:
        if len(genes) != 1:
            return None, "", "rhea_con_mas_de_un_gen"
        identity = next(iter(genes))
    else:
        return None, "", "rhea_sin_gen"
    row = gene_index.by_protein.get(identity) or gene_index.by_alias.get(identity)
    if row is None:
        return None, identity, "gen_sin_fila_en_genes_tsv"
    return row, identity, ""


def _collect_holdout_candidates(
        data_root: Path, out_root: Path, genome: str,
) -> tuple[list[Holdout], dict[str, Any]]:
    """Genera todos los holdouts viables (antes del muestreo) y metadatos."""
    notes: list[str] = []
    pathways = _load_kegg_pathways(data_root / KEGG_REACTIONS)
    if not pathways:
        notes.append("falta_data/kegg/pathway_reactions.tsv")
    rhea_ec = _load_rhea2ec(data_root / RHEA2EC)
    if not rhea_ec:
        notes.append("falta_data/metabolism/tsv/rhea2ec.tsv")
    transport = _load_transport_flags(data_root / RHEA_PARTICIPANTS)
    genes_path = data_root / REGULATION / genome / "genes.tsv"
    faa_path = data_root / REGULATION / genome / "proteins.faa"
    gene_index = _load_gene_index(genes_path, faa_path)
    if not gene_index.by_protein:
        notes.append(f"falta_data/regulation/{genome}/genes.tsv")
    if not gene_index.faa_headers:
        notes.append(f"falta_data/regulation/{genome}/proteins.faa")
    if gene_index.n_cds and not gene_index.n_products:
        notes.append(
            f"genoma_sin_products_anotados:{genome} tiene 0 de "
            f"{gene_index.n_cds} CDS con 'product' no vacío; el módulo decide "
            f"su pool de candidatas con ese campo, así que el recall debe "
            f"interpretarse como recuperación extremo a extremo, no solo "
            f"como rank.")
    edges_path = out_root / METABOLIC_EDGES / genome / EDGES_FILENAME
    network = _load_edge_network(edges_path)
    if not network.present_rheas():
        notes.append(f"falta_out/metabolic_edges/{genome}/{EDGES_FILENAME}")
    present = network.present_rheas()

    discarded: dict[str, int] = {}

    def discard(reason: str) -> None:
        discarded[reason] = discarded.get(reason, 0) + 1

    holdouts: list[Holdout] = []
    for pathway_id, steps in pathways.items():
        present_steps = [(step, rhea) for step, rhea, _name in steps
                         if rhea and rhea in present]
        if len(present_steps) < MIN_OTHER_PRESENT_STEPS + 1:
            discard("ruta_con_menos_de_3_pasos_presentes")
            continue
        pathway_name = steps[0][2] if steps else pathway_id
        for step, rhea in present_steps:
            ecs = rhea_ec.get(rhea, ())
            if not ecs:
                discard("rhea_sin_ec_completa")
                continue
            if any(ec.startswith("7.") for ec in ecs) or rhea in transport:
                discard("reaccion_de_transporte")
                continue
            row, identity, reason = _resolve_gene_row(network, gene_index,
                                                      rhea)
            if row is None:
                discard(reason or "gen_sin_resolver")
                continue
            protein = _gene_protein(row)
            if not protein or protein not in gene_index.faa_headers:
                discard("gen_sin_proteina_en_faa")
                continue
            gene_type = _gene_type(row)
            if gene_type and gene_type.casefold() != "cds":
                discard("gen_no_cds")
                continue
            if not (_split_ecs(row.get("ec"))
                    or _informative_product(row.get("product"))):
                discard("gen_sin_anotacion_ocultable")
                continue
            aliases = {_text(row.get(key))
                       for key in ("gene_id", "locus_tag", "gene_name",
                                   "protein_id")}
            aliases.add(protein)
            aliases.discard("")
            blocked = any(
                other_rhea != rhea
                for alias in aliases
                for other_rhea in network.rheas_by_label.get(alias, ()))
            if blocked:
                discard("gen_participa_en_otra_reaccion_de_la_red")
                continue
            n_other = sum(1 for _step, other_rhea in present_steps
                          if other_rhea != rhea)
            if n_other < MIN_OTHER_PRESENT_STEPS:
                discard("ruta_sin_anclas_suficientes")
                continue
            holdouts.append(Holdout(
                genome=genome,
                pathway_id=pathway_id,
                pathway_name=pathway_name,
                step=step,
                rhea=rhea,
                protein=protein,
                gene_label=_gene_label(row),
                gene_id=_text(row.get("gene_id")),
                locus_tag=_text(row.get("locus_tag")),
                gene_name=_text(row.get("gene_name")),
                ec=_text(row.get("ec")),
                product=_text(row.get("product")),
                n_present_other=n_other,
                n_present_pathway=len(present_steps),
            ))
    meta = {
        "n_pool_candidates": len(holdouts),
        "discarded": discarded,
        "notes": notes,
    }
    return holdouts, meta


def sample_holdouts(holdouts: Sequence[Holdout], max_holdouts: int,
                    seed: int) -> list[Holdout]:
    """Ordena, deduplica por gen y muestrea de forma uniforme y determinista."""
    ordered = sorted(holdouts, key=lambda holdout: (
        holdout.pathway_id, holdout.step, holdout.protein))
    unique: list[Holdout] = []
    seen: set[str] = set()
    for holdout in ordered:
        if holdout.protein in seen:
            continue
        seen.add(holdout.protein)
        unique.append(holdout)
    total = len(unique)
    if max_holdouts <= 0 or total == 0:
        return []
    count = min(int(max_holdouts), total)
    phase = int(seed) % total
    indices = sorted({(((index * total) // count) + phase) % total
                      for index in range(count)})
    return [unique[index] for index in indices]


def select_holdouts(data_root: Path, out_root: Path, genome: str, *,
                    max_holdouts: int = DEFAULT_MAX_HOLDOUTS,
                    seed: int = DEFAULT_SEED) -> list[Holdout]:
    """Selecciona los holdouts evaluables del genoma (determinista)."""
    gid = _validate_genome(genome)
    candidates, _meta = _collect_holdout_candidates(
        Path(data_root), Path(out_root), gid)
    return sample_holdouts(candidates, max_holdouts, seed)


# ---------------------------------------------------------------------------
# Enmascarado en árbol temporal
# ---------------------------------------------------------------------------
def _link_or_copy(src: Path, dst: Path) -> None:
    """Enlaza un fichero/directorio; si el SO no deja, lo copia."""
    try:
        dst.symlink_to(src.resolve(), target_is_directory=src.is_dir())
    except OSError:
        if src.is_dir():
            shutil.copytree(src, dst)
        else:
            shutil.copy2(src, dst)


def _mask_genes_file(src: Path, dst: Path, holdout: Holdout) -> None:
    """Copia ``genes.tsv`` vaciando ``ec``/``product``/``fam`` de una sola fila."""
    header, rows = _read_raw_tsv(src)
    if not header:
        raise FileNotFoundError(f"No se pudo leer {src}")
    keys = [_hkey(name) for name in header]
    clear_indices = {keys.index(key) for key in ("ec", "product", "fam")
                     if key in keys}
    protein_index = keys.index("protein_id") if "protein_id" in keys else None
    gene_id_index = keys.index("gene_id") if "gene_id" in keys else None
    if protein_index is None and gene_id_index is None:
        raise ValueError(f"{src} no tiene gene_id ni protein_id")
    matched = 0
    for values in rows:
        identity = ""
        for index in (protein_index, gene_id_index):
            if index is not None and index < len(values) and values[index].strip():
                identity = values[index].strip()
                break
        if identity != holdout.protein:
            continue
        for index in clear_indices:
            if index < len(values):
                values[index] = ""
        matched += 1
    if matched != 1:
        raise ValueError(
            f"No se pudo enmascarar exactamente una fila de {src} "
            f"(gen {holdout.protein!r}, coincidencias={matched}).")
    _write_raw_tsv(dst, header, rows)


def _mask_edges_file(src: Path, dst: Path, rhea: str) -> None:
    """Copia ``reaction_metabolite.tsv`` sin las filas de la Rhea enmascarada."""
    header, rows = _read_raw_tsv(src)
    if not header:
        raise FileNotFoundError(f"No se pudo leer {src}")
    keys = [_hkey(name) for name in header]
    rhea_index = keys.index("rhea_id") if "rhea_id" in keys else None
    if rhea_index is None and "reaction_id" in keys:
        rhea_index = keys.index("reaction_id")
    if rhea_index is None:
        raise ValueError(f"{src} no tiene rhea_id ni reaction_id")
    kept = [values for values in rows
            if rhea_index >= len(values)
            or _norm_rhea(values[rhea_index]) != rhea]
    _write_raw_tsv(dst, header, kept)


def _mask_gene_evidence_file(src: Path, dst: Path,
                             holdout: Holdout) -> None:
    """Copia ``gene_evidence`` sin las filas del gen enmascarado.

    El módulo usa GO funcional/proceso para decidir si un gen ya está descrito
    en genomas sin ``product``; al ocultar la anotación hay que ocultar también
    esas filas, o el gen enmascarado seguiría fuera del pool.
    """
    header, rows = _read_raw_tsv(src)
    if not header:
        raise FileNotFoundError(f"No se pudo leer {src}")
    keys = [_hkey(name) for name in header]
    gene_index = keys.index("gene_id") if "gene_id" in keys else None
    protein_index = keys.index("protein_id") if "protein_id" in keys else None
    labels = {holdout.protein, holdout.gene_id, holdout.locus_tag,
              holdout.gene_name, holdout.gene_label}
    labels = {value for value in labels if value}
    kept: list[list[str]] = []
    for values in rows:
        identity = ""
        for index in (gene_index, protein_index):
            if index is not None and index < len(values):
                identity = values[index].strip()
                if identity:
                    break
        normalized = identity.replace("_transcribed", "")
        if identity in labels or normalized in labels:
            continue
        kept.append(values)
    _write_raw_tsv(dst, header, kept)


def _write_environment_empty_tables(metabolism_dir: Path,
                                    out_root: Path, genome: str,
                                    real_data_root: Path,
                                    real_out_root: Path) -> None:
    """Vacíos transitivos de transporte/medio para ``mask_environment``.

    Deja las tablas presentes con cabecera (el módulo las considera
    comprobadas, no "unknown") pero sin evidencia de suministro del entorno,
    de modo que un paso solo puede ser `missing_enzyme` si de verdad no hay
    otra explicación.
    """
    curated = metabolism_dir / "transport_curated.tsv"
    header: list[str] = list(TRANSPORT_CURATED_HEADER)
    real_curated = real_data_root / "metabolism" / "transport_curated.tsv"
    if real_curated.is_file():
        real_header, _rows = _read_raw_tsv(real_curated)
        if real_header:
            header = list(real_header)
    _write_raw_tsv(curated, header, [])
    boundaries = metabolism_dir / "boundaries.json"
    boundaries.write_text(
        json.dumps({"sources": [], "targets": {}}, ensure_ascii=False) + "\n",
        encoding="utf-8")
    inference = out_root / "transport_inference" / genome \
        / "transport_inference.tsv"
    inference_header: list[str] = list(TRANSPORT_INFERENCE_HEADER)
    real_inference = (real_out_root / "transport_inference" / genome
                      / "transport_inference.tsv")
    if real_inference.is_file():
        real_header, _rows = _read_raw_tsv(real_inference)
        if real_header:
            inference_header = list(real_header)
    _write_raw_tsv(inference, inference_header, [])


def _build_masked_tree(real_data_root: Path, real_out_root: Path, genome: str,
                       holdout: Holdout, root: Path,
                       *, mask_environment: bool = False,
                       ) -> tuple[Path, Path, list[str]]:
    """Construye ``root/data`` y ``root/out`` enmascarados para un holdout.

    Con ``mask_environment=True`` además vacía transporte/medio (``boundaries``
    sin fuentes, ``transport_curated`` y ``transport_inference`` solo cabecera)
    para medir recuperación cuando la ausencia no puede explicarse por el
    entorno.
    """
    notes: list[str] = []
    data_root = root / "data"
    out_root = root / "out"
    data_root.mkdir(parents=True, exist_ok=True)
    out_root.mkdir(parents=True, exist_ok=True)

    kegg_src = real_data_root / "kegg"
    if kegg_src.is_dir():
        _link_or_copy(kegg_src, data_root / "kegg")
    else:
        notes.append("entrada_ausente:data/kegg")
    metabolism_src = real_data_root / "metabolism"
    if not metabolism_src.is_dir():
        notes.append("entrada_ausente:data/metabolism")
    elif mask_environment:
        metabolism_dst = data_root / "metabolism"
        metabolism_dst.mkdir(parents=True, exist_ok=True)
        for entry in sorted(metabolism_src.iterdir()):
            if entry.name in METABOLISM_ENV_FILES:
                continue
            _link_or_copy(entry, metabolism_dst / entry.name)
        _write_environment_empty_tables(
            metabolism_dst, out_root, genome, real_data_root, real_out_root)
        notes.append(
            "entorno_enmascarado:boundaries sin fuentes; transport_curated y "
            "transport_inference solo cabecera")
    else:
        _link_or_copy(metabolism_src, data_root / "metabolism")

    genome_dir = data_root / REGULATION / genome
    genome_dir.mkdir(parents=True, exist_ok=True)
    real_genome_dir = real_data_root / REGULATION / genome
    for name in REGULATION_LINKED_FILES:
        src = real_genome_dir / name
        if src.is_file():
            _link_or_copy(src, genome_dir / name)
    genes_src = real_genome_dir / "genes.tsv"
    if not genes_src.is_file():
        raise FileNotFoundError(
            f"Falta {genes_src} (necesario para enmascarar la anotación).")
    _mask_genes_file(genes_src, genome_dir / "genes.tsv", holdout)

    labels_src = real_data_root / "labels"
    if labels_src.is_dir():
        labels_dst = data_root / "labels"
        labels_dst.mkdir(parents=True, exist_ok=True)
        for entry in sorted(labels_src.iterdir()):
            if entry.is_dir() and entry.name == "gene_evidence":
                evidence_dst = labels_dst / "gene_evidence"
                evidence_dst.mkdir(parents=True, exist_ok=True)
                target_file = f"{genome}.tsv"
                for evidence in sorted(entry.iterdir()):
                    destination = evidence_dst / evidence.name
                    if evidence.is_file() and evidence.name == target_file:
                        _mask_gene_evidence_file(evidence, destination, holdout)
                    else:
                        _link_or_copy(evidence, destination)
                notes.append(
                    f"labels/gene_evidence/{genome}.tsv: filas del gen "
                    "enmascarado filtradas")
            else:
                _link_or_copy(entry, labels_dst / entry.name)

    edges_src = real_out_root / METABOLIC_EDGES / genome / EDGES_FILENAME
    if not edges_src.is_file():
        raise FileNotFoundError(
            f"Falta {edges_src} (necesario para enmascarar la reacción).")
    edges_dst = out_root / METABOLIC_EDGES / genome
    edges_dst.mkdir(parents=True, exist_ok=True)
    _mask_edges_file(edges_src, edges_dst / EDGES_FILENAME, holdout.rhea)

    for name in OUT_LINKED_DIRS:
        if mask_environment and name == "transport_inference":
            # Ya se escribió una tabla vacía con cabecera en
            # ``_write_environment_empty_tables``.
            continue
        src = real_out_root / name / genome
        if src.is_dir():
            (out_root / name).mkdir(parents=True, exist_ok=True)
            _link_or_copy(src, out_root / name / genome)
        else:
            notes.append(f"entrada_opcional_ausente:out/{name}/{genome}")
    return data_root, out_root, notes


# ---------------------------------------------------------------------------
# Configuración del módulo
# ---------------------------------------------------------------------------
def _max_missing_steps_allowed() -> int:
    """Máximo permitido por el módulo para ``max_missing_steps``."""
    for option in getattr(_mca.MODULE, "options", ()):
        if getattr(option, "key", "") == "max_missing_steps":
            maximum = getattr(option, "max", None)
            if maximum is not None:
                return int(maximum)
    return MAX_MISSING_STEPS_CAP


def _module_config(config: Mapping[str, Any] | None = None,
                   ) -> tuple[dict[str, Any], list[str]]:
    """Defaults del módulo + overrides válidos.

    Nunca hardcodea el conjunto de claves: parte de ``MODULE.config({})`` y solo
    actualiza claves que el módulo ya conoce (así una opción nueva en paralelo
    no rompe el benchmark). Sube ``max_missing_steps`` para que el paso oculto
    entre en la 2ª pasada.
    """
    warnings: list[str] = []
    defaults = dict(_mca.MODULE.config({}))
    merged = dict(defaults)
    explicit = dict(config or {})
    for key, value in explicit.items():
        if key in merged and value is not None:
            merged[key] = value
        elif key not in merged:
            warnings.append(f"opción ignorada (el módulo no la conoce): {key}")
    cfg = dict(_mca.MODULE.config(merged))
    if "max_missing_steps" in cfg and "max_missing_steps" not in explicit:
        cap = _max_missing_steps_allowed()
        if int(cfg.get("max_missing_steps") or 0) < cap:
            cfg["max_missing_steps"] = cap
            warnings.append(
                f"max_missing_steps subido a {cap} (default del módulo="
                f"{defaults.get('max_missing_steps')}) para que el paso "
                f"oculto entre en la 2ª pasada; cada holdout tarda más.")
    if "claim_rule" in defaults:
        warnings.append(f"claim_rule del módulo: {cfg.get('claim_rule')}")
    return cfg, warnings


# ---------------------------------------------------------------------------
# Ejecución y medición de un holdout
# ---------------------------------------------------------------------------
def _find_pathway_row(rows: Sequence[Mapping[str, str]], holdout: Holdout,
                      ) -> dict[str, str] | None:
    """Localiza la fila ``(pathway_id, step)`` del paso enmascarado."""
    fallback: dict[str, str] | None = None
    for row in rows:
        if _text(row.get("pathway_id")) != holdout.pathway_id:
            continue
        if _text(row.get("step")) != str(holdout.step):
            continue
        if _norm_rhea(row.get("reaction_id")) == holdout.rhea:
            return row
        if fallback is None:
            fallback = row
    return fallback


def _parse_channel_value(evidence: str, key: str) -> str:
    """Extrae ``key=valor`` de ``evidence_channels`` (fallback de seed/pool)."""
    match = re.search(rf"(?:^|;){re.escape(key)}=([^;]+)", _text(evidence))
    return match.group(1).strip() if match else ""


def _evaluate_holdout(module_cfg: Mapping[str, Any], real_data_root: Path,
                      real_out_root: Path, holdout: Holdout,
                      *, mask_environment: bool = False,
                      ) -> dict[str, Any]:
    """Enmascara el holdout, corre el módulo y mide rank/recall."""
    started = time.perf_counter()
    row: dict[str, Any] = {
        "genome": holdout.genome,
        "pathway_id": holdout.pathway_id,
        "pathway_name": holdout.pathway_name,
        "step": holdout.step,
        "rhea": holdout.rhea,
        "held_out_gene": holdout.gene_label,
        "held_out_protein": holdout.protein,
        "gene_id": holdout.gene_id,
        "locus_tag": holdout.locus_tag,
        "original_ec": holdout.ec,
        "original_product": holdout.product,
        "n_present_other": holdout.n_present_other,
        "n_present_pathway": holdout.n_present_pathway,
        "gap_type": "",
        "evaluable": False,
        "n_candidates_step": 0,
        "rank": None,
        "hit": False,
        "claim_level": "",
        "evidence_channels": "",
        "seed": "",
        "pool": "",
        "score": "",
        "note": "",
        "module_ok": False,
        "elapsed_seconds": 0.0,
        "_notes": [],
    }
    with tempfile.TemporaryDirectory(
            prefix=f"bench_{MODULE_ID}_") as tmp:
        tree_notes: list[str] = []
        try:
            data_root, out_root, tree_notes = _build_masked_tree(
                real_data_root, real_out_root, holdout.genome, holdout,
                Path(tmp), mask_environment=mask_environment)
            row["_notes"] = list(tree_notes)
        except (OSError, ValueError) as exc:
            row["note"] = f"enmascarado_fallido:{exc}"
            row["elapsed_seconds"] = round(time.perf_counter() - started, 3)
            return row
        ctx = RunContext(data_root, out_root, dict(module_cfg),
                         log=lambda _message: None)
        result = _mca.MODULE.run(ctx, holdout.genome)
        row["elapsed_seconds"] = round(time.perf_counter() - started, 3)
        if not result.ok:
            row["note"] = f"module_error:{result.error or 'desconocido'}"
            return row
        row["module_ok"] = True
        outdir = out_root / MODULE_ID / holdout.genome

        def _output(key: str, filename: str) -> Path:
            path = result.outputs.get(key) if result.outputs else None
            return Path(path) if path is not None else outdir / filename

        pathway_rows = _read_tsv(_output("pathway_completeness",
                                         "pathway_completeness.tsv"))
        candidate_rows = _read_tsv(_output("missing_enzyme_candidates",
                                           "missing_enzyme_candidates.tsv"))
        review_path = _output("review_priority", "review_priority.tsv")
        review_rows = _read_tsv(review_path)

        matched_row = _find_pathway_row(pathway_rows, holdout)
        if matched_row is None:
            row["note"] = "no_evaluable:paso_ausente_en_pathway_completeness"
            if tree_notes:
                row["note"] += ";" + ";".join(tree_notes[:2])
            return row
        gap_type = _text(matched_row.get("gap_type"))
        row["gap_type"] = gap_type
        if gap_type != "missing_enzyme":
            row["note"] = f"no_evaluable:{gap_type or 'gap_type_vacio'}"
            return row

        row["evaluable"] = True
        step_rows = [candidate for candidate in candidate_rows
                     if _text(candidate.get("pathway_id")) == holdout.pathway_id
                     and _text(candidate.get("step")) == str(holdout.step)]
        row["n_candidates_step"] = len(step_rows)
        labels = {holdout.protein, holdout.gene_id, holdout.locus_tag,
                  holdout.gene_name, holdout.gene_label}
        labels.discard("")
        matched: dict[str, str] | None = None
        rank: int | None = None
        for position, candidate in enumerate(step_rows, start=1):
            candidate_protein = _text(candidate.get("candidate_protein"))
            candidate_gene = _text(candidate.get("candidate_gene"))
            if (candidate_protein == holdout.protein
                    or (candidate_gene and candidate_gene in labels)):
                matched = candidate
                rank = position
                break
        row["rank"] = rank
        row["hit"] = rank is not None
        for k in RECALL_KS:
            row[f"recall_at_{k}"] = (1.0 if rank is not None and rank <= k
                                     else 0.0)
        if matched is not None:
            row["claim_level"] = _text(matched.get("claim_level"))
            row["evidence_channels"] = _text(matched.get("evidence_channels"))
            row["score"] = _text(matched.get("score"))
            seed = ""
            pool = ""
            for review in review_rows:
                if (_text(review.get("pathway_id")) == holdout.pathway_id
                        and _text(review.get("step")) == str(holdout.step)
                        and _text(review.get("candidate_protein"))
                        == holdout.protein):
                    seed = _text(review.get("seed"))
                    pool = _text(review.get("pool"))
                    break
            row["seed"] = seed or _parse_channel_value(
                row["evidence_channels"], "seed")
            row["pool"] = pool or _parse_channel_value(
                row["evidence_channels"], "pool")
            row["note"] = ""
        else:
            row["note"] = ("no_publicada" if step_rows
                           else "sin_candidatas_publicadas")
    return row


def leave_one_out(data_root: Path, out_root: Path, genome: str, *,
                  max_holdouts: int = DEFAULT_MAX_HOLDOUTS,
                  config: Mapping[str, Any] | None = None,
                  seed: int = DEFAULT_SEED,
                  mask_environment: bool = False) -> dict[str, Any]:
    """Ejecuta el benchmark leave-one-out para un genoma.

    Devuelve un diccionario con ``genome``, ``holdouts`` (detalle de cada uno),
    ``aggregate`` (agregados de recall/rank), ``elapsed_seconds``, la
    configuración usada y los metadatos de selección.
    """
    gid = _validate_genome(genome)
    data_root = Path(data_root)
    out_root = Path(out_root)
    started = time.perf_counter()
    module_cfg, config_warnings = _module_config(config)
    candidates, meta = _collect_holdout_candidates(data_root, out_root, gid)
    holdouts = sample_holdouts(candidates, max_holdouts, seed)
    rows: list[dict[str, Any]] = []
    rows_notes: list[str] = []
    for holdout in holdouts:
        measured = _evaluate_holdout(
            module_cfg, data_root, out_root, holdout,
            mask_environment=mask_environment)
        rows_notes.extend(measured.pop("_notes", []) or [])
        rows.append(measured)
    aggregate = _aggregate(rows)
    warnings = list(config_warnings)
    for note in rows_notes:
        if note not in warnings:
            warnings.append(note)
    warnings.extend(meta.get("notes") or [])
    return {
        "genome": gid,
        "holdouts": rows,
        "aggregate": aggregate,
        "elapsed_seconds": round(time.perf_counter() - started, 3),
        "config": dict(module_cfg),
        "selection": {
            "n_pool_candidates": meta.get("n_pool_candidates", 0),
            "n_selected": len(holdouts),
            "discarded": dict(meta.get("discarded") or {}),
            "criteria": list(SELECTION_CRITERIA),
            "sampling": SAMPLING,
        },
        "warnings": warnings,
    }


# ---------------------------------------------------------------------------
# Agregados
# ---------------------------------------------------------------------------
def _aggregate(rows: Sequence[Mapping[str, Any]]) -> dict[str, Any]:
    """Agrega métricas de recall/rank sobre una lista de holdouts medidos."""
    n_holdouts = len(rows)
    evaluable = [row for row in rows if row.get("evaluable")]
    n_evaluable = len(evaluable)
    hits = [row for row in evaluable if row.get("hit")]
    n_hits = len(hits)
    ranks = [int(row["rank"]) for row in hits if row.get("rank") is not None]
    not_evaluable: dict[str, int] = {}
    for row in rows:
        if row.get("evaluable"):
            continue
        gap = _text(row.get("gap_type")) or "sin_gap_type"
        not_evaluable[gap] = not_evaluable.get(gap, 0) + 1
    aggregate: dict[str, Any] = {
        "n_holdouts": n_holdouts,
        "n_evaluable": n_evaluable,
        "evaluable_rate": (round(n_evaluable / n_holdouts, 4)
                           if n_holdouts else None),
        "n_hits": n_hits,
        "hit_rate": round(n_hits / n_evaluable, 4) if n_evaluable else None,
    }
    for k in RECALL_KS:
        if n_evaluable:
            recall = sum(1.0 for row in evaluable
                         if row.get("rank") is not None
                         and int(row["rank"]) <= k) / n_evaluable
            aggregate[f"recall_at_{k}"] = round(recall, 4)
        else:
            aggregate[f"recall_at_{k}"] = None
    aggregate["rank_mean"] = (round(statistics.mean(ranks), 3)
                              if ranks else None)
    aggregate["rank_median"] = (float(statistics.median(ranks))
                                if ranks else None)
    aggregate["not_evaluable_by_gap_type"] = not_evaluable
    aggregate["elapsed_seconds"] = round(
        sum(float(row.get("elapsed_seconds") or 0.0) for row in rows), 3)
    return aggregate


# ---------------------------------------------------------------------------
# Orquestación global, escritura y resumen
# ---------------------------------------------------------------------------
def _iso_now() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def run_benchmark(data_root: Path, out_root: Path,
                  genomes: Sequence[str] | None = None, *,
                  max_holdouts: int = DEFAULT_MAX_HOLDOUTS,
                  config: Mapping[str, Any] | None = None,
                  seed: int = DEFAULT_SEED,
                  mask_environment: bool = False) -> dict[str, Any]:
    """Corre el benchmark para varios genomas y devuelve el resultado global."""
    started = time.perf_counter()
    genome_list = [str(genome) for genome in (genomes or GENOMES_DEFAULT)]
    data_root = Path(data_root)
    out_root = Path(out_root)
    module_cfg, config_warnings = _module_config(config)
    result: dict[str, Any] = {
        "tool": TOOL_ID,
        "version": TOOL_VERSION,
        "generated_at": _iso_now(),
        "module": {
            "id": MODULE_ID,
            "version": str(getattr(_mca.MODULE, "version", "") or ""),
        },
        "params": {
            "genomes": genome_list,
            "max_holdouts": int(max_holdouts),
            "seed": int(seed),
            "mask_environment": bool(mask_environment),
            "data_root": str(data_root),
            "out_root": str(out_root),
            "config": dict(module_cfg),
        },
        "selection": {
            "criteria": list(SELECTION_CRITERIA),
            "sampling": SAMPLING,
            "min_other_present_steps": MIN_OTHER_PRESENT_STEPS,
        },
        "genomes": {},
        "global": {},
        "warnings": list(config_warnings),
        "limits": list(LIMITS),
        "environment_masked": bool(mask_environment),
        "determinism": {
            "tsv": "determinista byte a byte",
            "json": ("determinista salvo generated_at y los campos "
                     "elapsed_seconds"),
        },
    }
    all_rows: list[dict[str, Any]] = []
    for genome in genome_list:
        genome_result = leave_one_out(
            data_root, out_root, genome, max_holdouts=max_holdouts,
            config=dict(module_cfg), seed=seed,
            mask_environment=mask_environment)
        # No duplicar los avisos de configuración del nivel global.
        genome_result["warnings"] = [
            warning for warning in genome_result.get("warnings", ())
            if warning not in result["warnings"]]
        result["genomes"][genome] = genome_result
        all_rows.extend(genome_result["holdouts"])
        for warning in genome_result.get("warnings", ()):
            if warning not in result["warnings"]:
                result["warnings"].append(warning)
    result["global"] = _aggregate(all_rows)
    result["global"]["n_genomes"] = len(genome_list)
    result["global"]["elapsed_seconds"] = round(
        time.perf_counter() - started, 3)
    return result


def write_outputs(result: Mapping[str, Any], out_dir: Path,
                  ) -> dict[str, Path]:
    """Escribe ``benchmark_leave_one_out.tsv`` y ``benchmark_summary.json``."""
    out_path = Path(out_dir)
    out_path.mkdir(parents=True, exist_ok=True)
    tsv_rows: list[dict[str, Any]] = []
    for genome_result in (result.get("genomes") or {}).values():
        tsv_rows.extend(genome_result.get("holdouts") or [])
    tsv_path = out_path / "benchmark_leave_one_out.tsv"
    _write_tsv(tsv_path, TSV_COLUMNS, tsv_rows)
    json_path = out_path / "benchmark_summary.json"
    json_path.write_text(
        json.dumps(result, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8")
    return {"tsv": tsv_path, "json": json_path}


def format_summary(result: Mapping[str, Any]) -> str:
    """Resumen legible (tabla por genoma) para stdout."""
    module = result.get("module") or {}
    params = result.get("params") or {}
    lines = [
        "Benchmark leave-one-out de recuperación de candidatas metabólicas",
        (f"Módulo: {module.get('id', MODULE_ID)} "
         f"v{module.get('version', '?')} | genomas: "
         f"{', '.join(params.get('genomes') or [])} | "
         f"max_holdouts: {params.get('max_holdouts')} | "
         f"seed: {params.get('seed')} | "
         f"mask_environment: {params.get('mask_environment', False)}"),
        (f"claim_rule={params.get('config', {}).get('claim_rule', 'n/a')} | "
         f"max_missing_steps="
         f"{params.get('config', {}).get('max_missing_steps', 'n/a')} | "
         f"max_candidates_per_step="
         f"{params.get('config', {}).get('max_candidates_per_step', 'n/a')}"),
        "",
    ]
    header = ("genoma".ljust(14) + "n".rjust(4) + "eval".rjust(6)
              + "eval_rate".rjust(11) + "hit_rate".rjust(10)
              + "R@1".rjust(8) + "R@5".rjust(8) + "R@10".rjust(8)
              + "R@25".rjust(8) + "R@50".rjust(8)
              + "rank_med".rjust(10) + "t(s)".rjust(9))
    lines.append(header)
    lines.append("-" * len(header))
    rows = [(name, value.get("aggregate") or {})
            for name, value in (result.get("genomes") or {}).items()]
    rows.append(("GLOBAL", result.get("global") or {}))
    for name, aggregate in rows:
        lines.append(
            str(name).ljust(14)
            + str(aggregate.get("n_holdouts", 0)).rjust(4)
            + str(aggregate.get("n_evaluable", 0)).rjust(6)
            + _fmt_metric(aggregate.get("evaluable_rate")).rjust(11)
            + _fmt_metric(aggregate.get("hit_rate")).rjust(10)
            + _fmt_metric(aggregate.get("recall_at_1")).rjust(8)
            + _fmt_metric(aggregate.get("recall_at_5")).rjust(8)
            + _fmt_metric(aggregate.get("recall_at_10")).rjust(8)
            + _fmt_metric(aggregate.get("recall_at_25")).rjust(8)
            + _fmt_metric(aggregate.get("recall_at_50")).rjust(8)
            + _fmt_metric(aggregate.get("rank_median"), 1).rjust(10)
            + _fmt_metric(aggregate.get("elapsed_seconds"), 1).rjust(9))
    warnings = list(result.get("warnings") or ())
    if warnings:
        lines.append("")
        lines.append("Avisos:")
        lines.extend(f"  - {warning}" for warning in warnings)
    lines.append("")
    lines.append("Nota: el benchmark oculta una anotación y mide recuperación "
                 "del gen enmascarado; no mide función in vivo. Un "
                 "no_evaluable no es un fallo del módulo. Con "
                 "max_candidates_per_step=10, recall@25/50 == recall@10.")
    return "\n".join(lines)


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------
def _build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="benchmark_candidate_recovery",
        description=("Benchmark leave-one-out: oculta la anotación de un gen y "
                     "mide si metabolic_completeness_audit lo propone como "
                     "candidata y en qué rank (recall@1/5/10/25/50)."))
    parser.add_argument(
        "--genomes", nargs="+", default=list(GENOMES_DEFAULT),
        metavar="GENOMA", help="Genomas a evaluar (default: ecoli_k12 subtilis).")
    parser.add_argument(
        "--max-holdouts", type=int, default=DEFAULT_MAX_HOLDOUTS,
        metavar="N", help="Máximo de holdouts por genoma (default: 10).")
    parser.add_argument(
        "--out", type=Path, default=DEFAULT_OUT, metavar="DIR",
        help=("Directorio de salida del benchmark "
              f"(default: {DEFAULT_OUT})."))
    parser.add_argument(
        "--seed", type=int, default=DEFAULT_SEED, metavar="SEMILLA",
        help=("Semilla del muestreo de holdouts (default: 0; misma semilla y "
              "entrada => mismo resultado)."))
    parser.add_argument(
        "--data-root", type=Path, default=PROJECT_ROOT / "data",
        metavar="DIR",
        help="Raíz de datos de entrada (default: data/ del proyecto).")
    parser.add_argument(
        "--out-root", type=Path, default=PROJECT_ROOT / "out",
        metavar="DIR",
        help=("Raíz de artefactos de entrada (default: out/ del proyecto; se "
              "usa para leer las tablas de las que se enmascara)."))
    parser.add_argument(
        "--mask-environment", action="store_true",
        help=("Vacía transporte/medio en el árbol enmascarado para que la "
              "ausencia no pueda explicarse por el entorno; mide recuperación "
              "del gen cuando el único hueco es la enzima."))
    parser.add_argument(
        "--quiet", action="store_true",
        help="No imprime el resumen legible por stdout.")
    return parser


def main(argv: Sequence[str] | None = None) -> int:
    """Punto de entrada CLI; devuelve 0 si el benchmark se ejecutó."""
    args = _build_parser().parse_args(list(argv) if argv is not None else None)
    try:
        genomes = [_validate_genome(genome) for genome in args.genomes]
    except ValueError as exc:
        print(f"Error: {exc}", file=sys.stderr)
        return 2
    if args.max_holdouts < 1:
        print("Error: --max-holdouts debe ser >= 1.", file=sys.stderr)
        return 2
    data_root = Path(args.data_root)
    out_root = Path(args.out_root)
    if not (data_root / KEGG_REACTIONS).is_file():
        print(f"Error: falta {data_root / KEGG_REACTIONS}.", file=sys.stderr)
        return 2
    try:
        result = run_benchmark(
            data_root, out_root, genomes,
            max_holdouts=args.max_holdouts, seed=args.seed,
            mask_environment=args.mask_environment)
        paths = write_outputs(result, Path(args.out))
    except (OSError, ValueError) as exc:
        print(f"Error: {exc}", file=sys.stderr)
        return 2
    if not args.quiet:
        print(format_summary(result))
        print()
        print(f"Resultados: {paths['tsv']}")
        print(f"            {paths['json']}")
    return 0


if __name__ == "__main__":  # pragma: no cover
    raise SystemExit(main())
