"""Completitud metabólica paso a paso, sin cerrar rutas.

El módulo audita, para **un genoma**, cada reacción de ``data/kegg/pathway_reactions.tsv``
y distingue por qué falta:

``enzyme_present``
    la reacción está en la red anotada (``out/metabolic_edges``) con gen/proteína.
``missing_annotation``
    la Rhea no está en la red, pero la EC del paso sí está anotada en el genoma:
    el hueco es de mapeo reacción→anotación, no una enzima ausente.
``missing_transport``
    el paso es una reacción de transporte (EC 7.*, ``TRANSPORT=true``) o sus
    participantes tienen evidencia de transporte: el metabolito puede venir del
    medio en lugar de fabricarse.
``environment_supplied``
    el producto del paso aparece como importable/suministrado por el medio.
``auxotrophy_candidate``
    la ruta no tiene ningún paso enzimático presente y su producto final es
    suministrable: hipótesis de auxotrofía, no cierre.
``missing_enzyme``
    paso ausente con todos los canales comprobados y sin evidencia de anotación,
    transporte ni medio.
``unknown``
    no se pudo comprobar (falta una tabla, una Rhea no mapeada, etc.). Nunca se
    convierte en ``missing_enzyme``.

Una segunda pasada, acotada por ``max_missing_steps`` y ``max_candidates_per_step``,
propone proteínas candidatas para los pasos ``missing_enzyme``: proteínas **no
descritas** y, como semilla adicional declarada, proteínas **parcialmente
descritas** cuya EC anotada pertenece a la misma clase (p. ej. ``1.1.1.2`` para
un paso ``1.1.1.3``). Cada candidata suma canales independientes (secuencia,
contexto genómico, familia, estructura, reacción parcial) y recibe
``candidate`` (≥2 grupos), ``weak_candidate`` (1 grupo) o ``no_candidate``
(0 grupos). El canal que siembra una candidata se declara y puede coincidir con
uno de los canales evaluados: hay sesgo de selección, y ``candidate`` significa
«≥2 tipos de evidencia», no confirmación independiente. El ``score`` ordena la
revisión. **Ningún candidato es función demostrada** y un candidato no cambia
el veredicto de la primera pasada.

Límites honestos que forman parte del contrato:

- ``missing_enzyme`` = no hay evidencia en la red anotada; **no** prueba que la
  enzima no exista (puede no estar anotada, ser divergente o faltar de la base).
- ``missing_annotation`` ≠ ruta incompleta: el problema puede ser de mapeo.
- Una ruta sin huecos es una hipótesis de presencia de enzimas, no metabolismo
  activo.
- ``candidate`` es una prioridad de validación, no una anotación confirmada.
- La segunda pasada no modifica la primera: una ruta incompleta sigue incompleta.
"""
from __future__ import annotations

import csv
import json
import re
import statistics
from bisect import bisect_left
from collections import defaultdict
from dataclasses import dataclass, field
from operator import sub
from pathlib import Path
from typing import Any, Iterable, Mapping, Sequence

from modules.base import Module, ModuleResult, ModuleStatus, Option, RunContext
from modules.credits import credit

MODULE_ID = "metabolic_completeness_audit"
VERSION = "0.1.0"

#: Columnas exactas de la tabla principal (en este orden).
PATHWAY_COLUMNS: tuple[str, ...] = (
    "genome",
    "pathway_id",
    "pathway_name",
    "step",
    "reaction_id",
    "ec",
    "gene",
    "protein_id",
    "status",
    "gap_type",
    "missing",
    "evidence",
)

#: Columnas exactas de la tabla de candidatos (en este orden).
CANDIDATE_COLUMNS: tuple[str, ...] = (
    "genome",
    "pathway_id",
    "step",
    "ec",
    "candidate_gene",
    "candidate_protein",
    "candidate_family",
    "sequence_length",
    "composition",
    "domains",
    "synteny",
    "operon_context",
    "pocket",
    "ligand",
    "structural_match",
    "evidence_channels",
    "score",
    "claim_level",
    "status",
    "missing",
)

#: Estados de la primera pasada (orden canónico para métricas y documentación).
STATUSES: tuple[str, ...] = ("present", "incomplete", "supplied", "unknown")

#: Clases de hueco (orden canónico).
GAP_TYPES: tuple[str, ...] = (
    "enzyme_present",
    "missing_enzyme",
    "missing_annotation",
    "missing_transport",
    "environment_supplied",
    "auxotrophy_candidate",
    "unknown",
)

#: Niveles de reclamo de la segunda pasada (orden canónico). Nunca hay "confirmed".
CLAIM_LEVELS: tuple[str, ...] = ("candidate", "weak_candidate", "no_candidate")

#: Peso de cada canal en el score (suma ponderada, NO probabilidad).
CHANNEL_WEIGHTS: dict[str, float] = {
    "homology": 2.0,
    "domains": 1.5,
    "partial_ec": 2.0,
    "synteny": 1.0,
    "operon_context": 1.0,
    "ligand": 1.0,
    "pocket": 1.0,
    "structural_match": 2.0,
    "sequence_length": 0.25,
    "composition": 0.25,
}

#: Grupo de independencia de cada canal. Dos canales del mismo grupo cuentan una vez.
CHANNEL_GROUPS: dict[str, str] = {
    "sequence_length": "sequence",
    "composition": "sequence",
    "synteny": "genomic_context",
    "operon_context": "genomic_context",
    "ligand": "genomic_context",
    "domains": "family",
    "homology": "family",
    "pocket": "structure",
    "structural_match": "structure",
    "partial_ec": "reaction",
}

#: Canales con evidencia funcional específica (no solo forma o contexto).
#: ``pocket`` NO es fuerte por sí solo: un bolsillo predicho no asigna reacción.
#: ``structural_match`` sí (exige identidad/features informativas).
STRONG_CHANNELS: frozenset[str] = frozenset({
    "homology", "domains", "structural_match", "partial_ec",
})

#: Niveles del canal ``partial_ec`` que cuentan como canal fuerte.
STRONG_PARTIAL_LEVELS: frozenset[str] = frozenset({"reaccion", "clase3"})

#: Canal que representa cada semilla de la segunda pasada. Sirve para no
#: confundir el canal que sembró una candidata con evidencia independiente.
SEED_CHANNELS: dict[str, str] = {
    "vecindad": "synteny",
    "operon": "operon_context",
    "ligando": "ligand",
    "ec_parcial": "partial_ec",
    "homologia": "homology",
    "bolsillo": "pocket",
}

#: Columnas de la tabla auxiliar de priorización (no sustituye a la canónica).
REVIEW_COLUMNS: tuple[str, ...] = (
    "genome",
    "pathway_id",
    "step",
    "ec",
    "candidate_gene",
    "candidate_protein",
    "candidate_kind",
    "claim_level",
    "priority",
    "strong_channels",
    "weak_channels",
    "seed",
    "pool",
    "missing",
    "recommendation",
)

#: Orden estable de los canales dentro de ``evidence_channels``.
CHANNEL_ORDER: tuple[str, ...] = (
    "homology",
    "domains",
    "partial_ec",
    "synteny",
    "operon_context",
    "ligand",
    "pocket",
    "structural_match",
    "sequence_length",
    "composition",
)

#: Umbral del canal ``composition`` (distancia L1/2 de frecuencias de aminoácido).
COMPOSITION_THRESHOLD = 0.10
#: Ventana de longitud plausible frente a la mediana de enzimas presentes.
LENGTH_MIN_FACTOR = 0.5
LENGTH_MAX_FACTOR = 2.0
#: Máximo de caracteres por celda TSV (el evidence no debe explotar).
MAX_CELL = 300

_GENOME_RE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9_.-]{0,127}$")
_HYPOTHETICAL_RE = re.compile(
    r"(?i)hypothetical|uncharacterized|putative|DUF|unknown|predicted|domain-containing")
_CONFLICT_RE = re.compile(
    r"(?i)transporter|regulator|chaperone|toxin|pilin|flagell|ribosomal|leader peptide")
_Y_ORF_RE = re.compile(r"^y[a-z]{2}[A-Z]?$")
_EC_RE = re.compile(r"^[0-9]+\.[0-9]+\.[0-9]+\.[0-9]+$")
_RHEA_RE = re.compile(r"(\d+)")
_AA_ORDER = "ACDEFGHIKLMNPQRSTVWY"
#: Metabolitos ubicuos que no discriminan en el canal ligand (moneda energética,
#: protones/agua). Se documenta en el README; solo afecta al canal ligand.
_UBIQUITOUS = frozenset({
    "h(+)", "h+", "h2o", "water", "proton", "phosphate", "diphosphate",
    "atp", "adp", "amp", "nad(+)", "nadh", "nadp(+)", "nadph",
    "coa", "coenzyme a",
})

#: Rutas relativas a ``data_root``.
KEGG_REACTIONS = Path("kegg") / "pathway_reactions.tsv"
RHEA2EC = Path("metabolism") / "tsv" / "rhea2ec.tsv"
RHEA_PARTICIPANTS = Path("metabolism") / "tsv" / "rhea_participants.tsv"
RHEA2UNIPROT = Path("metabolism") / "tsv" / "rhea2uniprot_sprot.tsv"
CHEBI_NAMES = Path("metabolism") / "tsv" / "chebiId_name.tsv"
TRANSPORT_CURATED = Path("metabolism") / "transport_curated.tsv"
BOUNDARIES = Path("metabolism") / "boundaries.json"
TARGETS = Path("metabolism") / "targets" / "targets.tsv"
TARGET_REFS = Path("metabolism") / "targets" / "refs.tsv"
GENE_EVIDENCE = Path("labels") / "gene_evidence"

#: Opciones por defecto (espejo de :data:`MODULE` para uso interno).
OPTION_DEFAULTS: dict[str, Any] = {
    "max_missing_steps": 300,
    "max_candidates_per_step": 10,
    "include_candidates": True,
    "include_rejected": False,
    "neighbor_genes": 5,
    "use_homology_table": True,
    "claim_rule": "strict",
}

LIMITS: tuple[str, ...] = (
    "missing_enzyme = sin evidencia en la red anotada; NO prueba de ausencia "
    "de la enzima.",
    "missing_annotation ≠ ruta incompleta: la enzima puede estar anotada con "
    "otra reacción/EC.",
    "supplied y auxotrophy_candidate son hipótesis de suministro por el medio, "
    "no demuestran captación ni crecimiento.",
    "Los candidatos de la segunda pasada no son función demostrada: "
    "candidate/weak_candidate son prioridades de validación.",
    "La segunda pasada no modifica la primera: una ruta incompleta sigue "
    "incompleta aunque tenga candidatos.",
    "El canal sequence (longitud/composición) es una heurística débil.",
    "El cruce GenomeIR solo añade evidencia a pasos ya presentes; no rellena "
    "pasos ausentes.",
    "No se predice transporte, ni se simula FBA, ni se demuestra flujo "
    "metabólico.",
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
    text = str(value if value is not None else "")
    text = text.replace("\t", " ").replace("\r", " ").replace("\n", " ")
    return text.strip()[:limit]


def _to_int(value: Any) -> int | None:
    try:
        return int(float(str(value).strip()))
    except (TypeError, ValueError):
        return None


def _norm_rhea(value: Any) -> str:
    """Normaliza ``RHEA:n`` / ``n`` / ``RHEA:00012`` a ``RHEA:<int>``."""
    text = _text(value)
    if not text:
        return ""
    match = _RHEA_RE.search(text)
    if not match:
        return ""
    try:
        return f"RHEA:{int(match.group(1))}"
    except (TypeError, ValueError):
        return ""


def _wanted_raw_rheas(wanted: Iterable[str]) -> frozenset[str]:
    """IDs numéricos (como texto) de las Rhea que interesan, para filtrar rápido."""
    raw: set[str] = set()
    for rhea in wanted:
        digits = _text(rhea).rsplit(":", 1)[-1]
        if digits.isdigit():
            raw.add(str(int(digits)))
    return frozenset(raw)


def _rhea_from_raw(value: str) -> str:
    """Normaliza una columna RHEA_ID numérica sin regex (camino rápido)."""
    text = value.strip()
    if text.isdigit():
        return f"RHEA:{int(text)}"
    return _norm_rhea(text)


def _norm_ec(value: Any) -> str:
    """Normaliza una EC completa; devuelve ``""`` si no lo es."""
    text = _text(value)
    return text if _EC_RE.match(text) else ""


def _split_ecs(value: Any) -> tuple[str, ...]:
    """Separa EC por ``;`` o ``,`` y conserva solo EC completas, ordenadas."""
    ecs: list[str] = []
    for part in re.split(r"[;,]", _text(value)):
        ec = _norm_ec(part)
        if ec and ec not in ecs:
            ecs.append(ec)
    return tuple(sorted(ecs))


def _ec_class(ec: str) -> str:
    """Clase EC de dos componentes: ``1.1.1.1`` → ``1.1``."""
    parts = _text(ec).split(".")
    return ".".join(parts[:2]) if len(parts) >= 2 else ""


def _join(values: Iterable[Any], sep: str = ";") -> str:
    seen: list[str] = []
    for value in values:
        text = _text(value)
        if text and text not in seen:
            seen.append(text)
    return sep.join(seen)


def _fmt(value: float, digits: int = 2) -> str:
    """Formato numérico estable (evita ``-0.00``)."""
    text = f"{value:.{digits}f}"
    return "0." + "0" * digits if text in {"-0." + "0" * digits} else text


def _evidence(pairs: Iterable[tuple[str, str]]) -> str:
    """Construye ``k=v;k=v`` omitiendo valores vacíos."""
    parts: list[str] = []
    for key, value in pairs:
        text = _clean(value)
        if text:
            parts.append(f"{key}={text}")
    return _clean(";".join(parts))


def _read_tsv(path: Path) -> list[dict[str, str]]:
    """Lee un TSV de forma tolerante; devuelve ``[]`` si no se puede leer."""
    if not path.is_file():
        return []
    rows: list[dict[str, str]] = []
    try:
        with path.open(encoding="utf-8-sig", errors="replace", newline="") as fh:
            reader = csv.reader(fh, delimiter="\t")
            try:
                header = next(reader)
            except StopIteration:
                return []
            keys = [_hkey(name) for name in header]
            for values in reader:
                if not values:
                    continue
                width = min(len(keys), len(values))
                rows.append({keys[index]: values[index]
                             for index in range(width)})
    except (OSError, csv.Error):
        return []
    return rows


def _iter_tsv(path: Path) -> Iterable[tuple[list[str], list[str]]]:
    """Itera ``(cabecera_normalizada, valores)`` sin construir dicts."""
    if not path.is_file():
        return
    try:
        with path.open(encoding="utf-8-sig", errors="replace", newline="") as fh:
            reader = csv.reader(fh, delimiter="\t")
            try:
                header = next(reader)
            except StopIteration:
                return
            keys = [_hkey(name) for name in header]
            for values in reader:
                if values:
                    yield keys, values
    except (OSError, csv.Error):
        return


def _has_header_column(path: Path, column: str) -> bool:
    """¿El TSV declara esa columna en su cabecera? (aunque no tenga filas)."""
    if not path.is_file():
        return False
    try:
        with path.open(encoding="utf-8-sig", errors="replace") as fh:
            header = fh.readline()
    except OSError:
        return False
    return column in {_hkey(name) for name in header.rstrip("\r\n").split("\t")}


def _write_tsv(path: Path, columns: Sequence[str],
               rows: Sequence[Mapping[str, Any]]) -> None:
    """Escribe un TSV determinista (LF, columnas fijas, celdas limpias)."""
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(columns), delimiter="\t",
                                lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({column: _clean(row.get(column))
                             for column in columns})


def _first(row: Mapping[str, Any], *keys: str) -> str:
    for key in keys:
        value = _text(row.get(key))
        if value:
            return value
    return ""


def _composition(sequence: str) -> tuple[float, ...]:
    """Frecuencia de los 20 aminoácidos canónicos (en orden ``_AA_ORDER``)."""
    total = sum(1 for aa in sequence if aa in _AA_ORDER)
    if not total:
        return ()
    return tuple(sequence.count(aa) / total for aa in _AA_ORDER)


# ---------------------------------------------------------------------------
# Modelo de datos
# ---------------------------------------------------------------------------
@dataclass(frozen=True)
class PathwayStep:
    """Una reacción (Rhea) de una ruta KEGG, en el orden del fichero."""

    pathway_id: str
    pathway_name: str
    step: int
    rhea: str
    order: int


@dataclass(frozen=True)
class Participants:
    """Participantes de una Rhea (solo CHEBI, sin nombres)."""

    substrates: tuple[str, ...]
    products: tuple[str, ...]
    transport: bool


@dataclass(frozen=True)
class Edges:
    """Red metabólica anotada del genoma (``out/metabolic_edges``)."""

    present: dict[str, tuple[tuple[str, ...], tuple[str, ...]]]
    ec_labels: dict[str, tuple[str, ...]]
    ec_proteins: dict[str, tuple[str, ...]]
    gene_labels: frozenset[str]
    proteins: frozenset[str]
    n_rows: int


@dataclass(frozen=True)
class Gene:
    """Anotación de un gen del genoma consultado."""

    protein: str
    gene_id: str
    locus_tag: str
    name: str
    product: str
    ecs: tuple[str, ...]
    fam: str
    gene_type: str
    contig: str
    start: int | None
    end: int | None


@dataclass(frozen=True)
class DiamondHit:
    """Hit de DIAMOND del genoma (tabla precalculada, sin ejecutar DIAMOND)."""

    query: str
    acc: str
    evalue: str
    bitscore: str
    stitle: str
    pident: str = ""
    qcov: str = ""


@dataclass(frozen=True)
class PocketRow:
    """Fila del catálogo de bolsillos (P2Rank/Foldseek precalculados)."""

    rank: str
    score: str
    foldseek_top: str
    features: str
    ligand: str

    @property
    def informative(self) -> bool:
        return (bool(self.foldseek_top) and self.foldseek_top != "not_available") \
            or (bool(self.features) and self.features != "not_available")


@dataclass
class CandidateGene:
    """Proteína candidata con su evidencia estática ya resuelta."""

    protein: str
    label: str
    locus_tag: str
    name: str
    product: str
    ecs: tuple[str, ...]
    fam: str
    contig: str
    start: int | None
    length: int | None
    composition: tuple[float, ...] | None
    operon: str
    domains: tuple[tuple[str, str], ...]
    diamond: DiamondHit | None
    pockets: tuple[PocketRow, ...]


@dataclass
class PathwayInfo:
    """Contexto agregado de una ruta para la primera y la segunda pasada."""

    pathway_id: str
    pathway_name: str
    steps: tuple[PathwayStep, ...]
    n_present: int
    present_proteins: tuple[str, ...]
    present_protein_set: frozenset[str]
    anchor_positions: tuple[tuple[str, int, str, str], ...]
    anchors_by_contig: dict[str, tuple[tuple[int, ...], tuple[str, ...],
                                        tuple[str, ...]]]
    anchor_operons: dict[str, str]
    median_length: float | None
    mean_composition: tuple[float, ...] | None
    target_supply: tuple[str, str] | None


@dataclass(frozen=True)
class StepContext:
    """Datos del paso ausente que la segunda pasada necesita."""

    rhea: str
    ecs: tuple[str, ...]
    classes: tuple[str, ...]
    parts: Participants | None
    participant_names: frozenset[str]
    participant_chebis: tuple[str, ...]


@dataclass
class AuditData:
    """Todo lo cargado para auditar un genoma (con banderas de disponibilidad)."""

    data_root: Path
    out_root: Path
    genome: str
    cfg: dict[str, Any]
    pathways: list[PathwayStep] = field(default_factory=list)
    rhea2ec: dict[str, tuple[str, ...]] = field(default_factory=dict)
    ec_rheas: dict[str, tuple[str, ...]] = field(default_factory=dict)
    rhea2ec_loaded: bool = False
    participants: dict[str, Participants] = field(default_factory=dict)
    participants_loaded: bool = False
    chebi_names: dict[str, str] = field(default_factory=dict)
    chebi_loaded: bool = False
    edges: Edges = field(default_factory=lambda: Edges({}, {}, {}, frozenset(),
                                                       frozenset(), 0))
    genes: list[Gene] = field(default_factory=list)
    genes_loaded: bool = False
    genes_ec_loaded: bool = False
    genes_by_protein: dict[str, Gene] = field(default_factory=dict)
    genes_by_name: dict[str, Gene] = field(default_factory=dict)
    gene_order: dict[str, list[str]] = field(default_factory=dict)
    position: dict[str, tuple[str, int]] = field(default_factory=dict)
    ti_loaded: bool = False
    ti_info: dict[str, dict[str, str]] = field(default_factory=dict)
    ti_import: frozenset[str] = frozenset()
    ti_transport: frozenset[str] = frozenset()
    tc_loaded: bool = False
    tc_info: dict[str, dict[str, str]] = field(default_factory=dict)
    tc_names: frozenset[str] = frozenset()
    tc_chebis: frozenset[str] = frozenset()
    boundaries_loaded: bool = False
    boundary_sources: frozenset[str] = frozenset()
    operon_loaded: bool = False
    operon_by_protein: dict[str, str] = field(default_factory=dict)
    operon_members: dict[str, tuple[tuple[str, str], ...]] = field(default_factory=dict)
    operon_labels: dict[str, str] = field(default_factory=dict)
    om_loaded: bool = False
    om_by_rhea: dict[str, tuple[str, ...]] = field(default_factory=dict)
    om_by_name: dict[str, tuple[str, ...]] = field(default_factory=dict)
    om_rows: dict[str, tuple[tuple[str, str], ...]] = field(default_factory=dict)
    diamond_loaded: bool = False
    diamond_by_query: dict[str, DiamondHit] = field(default_factory=dict)
    diamond_by_acc: dict[str, tuple[str, ...]] = field(default_factory=dict)
    rhea2uniprot: dict[str, tuple[str, ...]] = field(default_factory=dict)
    rhea2uniprot_loaded: bool = False
    acc_rheas: dict[str, tuple[str, ...]] = field(default_factory=dict)
    acc_classes: dict[str, frozenset[str]] = field(default_factory=dict)
    acc_ecs: dict[str, frozenset[str]] = field(default_factory=dict)
    expected_domains_by_rhea: dict[str, frozenset[str]] = field(
        default_factory=dict)
    expected_domains_by_ec: dict[str, frozenset[str]] = field(
        default_factory=dict)
    expected_domains_loaded: bool = False
    domains_loaded: bool = False
    domains_by_protein: dict[str, tuple[tuple[str, str], ...]] = field(default_factory=dict)
    pockets_loaded: bool = False
    pockets_by_protein: dict[str, tuple[PocketRow, ...]] = field(default_factory=dict)
    ir_loaded: bool = False
    ir_pairs: frozenset[tuple[str, str]] = frozenset()
    ir_rheas: frozenset[str] = frozenset()
    holo_loaded: bool = False
    holo_rows: int = 0
    holo_with_ligand: int = 0
    proteins_loaded: bool = False
    protein_len: dict[str, int] = field(default_factory=dict)
    protein_comp: dict[str, tuple[float, ...]] = field(default_factory=dict)
    pool: dict[str, str] = field(default_factory=dict)
    described_genes: frozenset[str] = frozenset()
    gene_evidence_loaded: bool = False
    partial_by_class: dict[str, tuple[str, ...]] = field(default_factory=dict)
    partial_proteins: frozenset[str] = frozenset()
    cand_cache: dict[str, CandidateGene] = field(default_factory=dict)
    static_cache: dict[tuple[str, str], dict[str, Any]] = field(default_factory=dict)


# ---------------------------------------------------------------------------
# Carga de datos
# ---------------------------------------------------------------------------
def _load_pathways(path: Path) -> list[PathwayStep]:
    steps: list[PathwayStep] = []
    counters: dict[str, int] = defaultdict(int)
    for order, row in enumerate(_read_tsv(path)):
        pathway_id = _text(row.get("pathway_id"))
        if not pathway_id:
            continue
        counters[pathway_id] += 1
        steps.append(PathwayStep(
            pathway_id=pathway_id,
            pathway_name=_text(row.get("pathway_name")) or pathway_id,
            step=counters[pathway_id],
            rhea=_norm_rhea(row.get("rhea")),
            order=order,
        ))
    return steps


def _load_rhea2ec(path: Path) -> tuple[dict[str, tuple[str, ...]], bool]:
    if not path.is_file():
        return {}, False
    mapping: dict[str, set[str]] = defaultdict(set)
    for row in _read_tsv(path):
        rhea = _norm_rhea(row.get("RHEA_ID"))
        ec = _norm_ec(row.get("ID"))
        if rhea and ec:
            mapping[rhea].add(ec)
    return {key: tuple(sorted(value)) for key, value in mapping.items()}, True


def _load_participants(path: Path,
                       wanted_rheas: Iterable[str] = ()
                       ) -> tuple[dict[str, Participants], bool]:
    if not path.is_file():
        return {}, False
    wanted = _wanted_raw_rheas(wanted_rheas)
    substrates: dict[str, set[str]] = defaultdict(set)
    products: dict[str, set[str]] = defaultdict(set)
    transport: set[str] = set()
    rhea_index = role_index = chebi_index = transport_index = -1
    try:
        with path.open(encoding="utf-8-sig", errors="replace") as fh:
            header = fh.readline().rstrip("\r\n").split("\t")
            keys = [_hkey(name) for name in header]
            rhea_index = keys.index("RHEA_ID") if "RHEA_ID" in keys else -1
            role_index = keys.index("ROLE") if "ROLE" in keys else -1
            chebi_index = keys.index("CHEBI_ID") if "CHEBI_ID" in keys else -1
            transport_index = (keys.index("TRANSPORT")
                               if "TRANSPORT" in keys else -1)
            if min(rhea_index, role_index, chebi_index) < 0:
                return {}, False
            width_ok = max(rhea_index, role_index, chebi_index)
            for line in fh:
                if not line.strip():
                    continue
                values = line.rstrip("\r\n").split("\t")
                if width_ok >= len(values):
                    continue
                raw_rhea = values[rhea_index].strip()
                if wanted and (not raw_rhea.isdigit()
                               or str(int(raw_rhea)) not in wanted):
                    continue
                rhea = _rhea_from_raw(raw_rhea)
                if not rhea:
                    continue
                role = values[role_index].strip().casefold()
                chebi = values[chebi_index].strip()
                if (transport_index >= 0 and transport_index < len(values)
                        and values[transport_index].strip().casefold() == "true"):
                    transport.add(rhea)
                if not chebi:
                    continue
                if role == "substrates":
                    substrates[rhea].add(chebi)
                elif role == "products":
                    products[rhea].add(chebi)
    except OSError:
        return {}, False
    out: dict[str, Participants] = {}
    for rhea in sorted(set(substrates) | set(products) | transport):
        out[rhea] = Participants(
            substrates=tuple(sorted(substrates.get(rhea, ()))),
            products=tuple(sorted(products.get(rhea, ()))),
            transport=rhea in transport,
        )
    return out, True


def _load_chebi_names(path: Path) -> tuple[dict[str, str], bool]:
    """Tabla sin cabecera: ``CHEBI:<id>\\t<name>`` por línea."""
    if not path.is_file():
        return {}, False
    names: dict[str, str] = {}
    try:
        with path.open(encoding="utf-8-sig", errors="replace") as fh:
            for line in fh:
                parts = line.rstrip("\n").split("\t")
                if len(parts) < 2:
                    continue
                chebi = parts[0].strip()
                name = parts[1].strip()
                if chebi and name:
                    names.setdefault(chebi, name)
    except OSError:
        return {}, False
    return names, True


def _load_edges(path: Path) -> tuple[Edges, bool]:
    if not path.is_file():
        return Edges({}, {}, {}, frozenset(), frozenset(), 0), False
    genes_by_rhea: dict[str, set[str]] = defaultdict(set)
    proteins_by_rhea: dict[str, set[str]] = defaultdict(set)
    ec_labels: dict[str, set[str]] = defaultdict(set)
    ec_proteins: dict[str, set[str]] = defaultdict(set)
    gene_labels: set[str] = set()
    proteins: set[str] = set()
    rows = _read_tsv(path)
    for row in rows:
        rhea = _norm_rhea(row.get("rhea_id") or row.get("reaction_id"))
        gene = _text(row.get("gene"))
        protein = _text(row.get("protein_id"))
        ec = _norm_ec(row.get("ec"))
        if gene:
            gene_labels.add(gene)
        if protein:
            proteins.add(protein)
        if ec:
            label = gene or protein
            if label:
                ec_labels[ec].add(label)
            if protein:
                ec_proteins[ec].add(protein)
        if not rhea:
            continue
        if gene:
            genes_by_rhea[rhea].add(gene)
        if protein:
            proteins_by_rhea[rhea].add(protein)
    present: dict[str, tuple[tuple[str, ...], tuple[str, ...]]] = {}
    for rhea in sorted(set(genes_by_rhea) | set(proteins_by_rhea)):
        present[rhea] = (tuple(sorted(genes_by_rhea.get(rhea, ()))),
                         tuple(sorted(proteins_by_rhea.get(rhea, ()))))
    return Edges(
        present=present,
        ec_labels={key: tuple(sorted(value)) for key, value in ec_labels.items()},
        ec_proteins={key: tuple(sorted(value)) for key, value in ec_proteins.items()},
        gene_labels=frozenset(gene_labels),
        proteins=frozenset(proteins),
        n_rows=len(rows),
    ), True


def _load_genes(path: Path) -> tuple[list[Gene], bool, bool]:
    """Devuelve (genes, cargado, columna_ec_presente)."""
    if not path.is_file():
        return [], False, False
    rows = _read_tsv(path)
    ec_column = (any("ec" in row for row in rows) if rows
                 else _has_header_column(path, "ec"))
    genes: list[Gene] = []
    for row in rows:
        protein = _first(row, "protein_id", "gene_id")
        gene_id = _first(row, "gene_id")
        if not protein:
            continue
        genes.append(Gene(
            protein=protein,
            gene_id=gene_id,
            locus_tag=_first(row, "locus_tag"),
            name=_first(row, "gene_name", "name"),
            product=_text(row.get("product")),
            ecs=_split_ecs(row.get("ec")),
            fam=_first(row, "fam", "family"),
            gene_type=_first(row, "gene_type", "type", "rna_type"),
            contig=_first(row, "contig", "chromosome", "seq_id"),
            start=_to_int(row.get("start")),
            end=_to_int(row.get("end")),
        ))
    return genes, True, ec_column


def _load_transport_inference(path: Path) -> tuple[dict[str, dict[str, str]],
                                                   frozenset[str],
                                                   frozenset[str], bool]:
    if not path.is_file():
        return {}, frozenset(), frozenset(), False
    info: dict[str, dict[str, str]] = {}
    imports: set[str] = set()
    transport: set[str] = set()
    for row in _read_tsv(path):
        name = _text(row.get("metabolite"))
        if not name:
            continue
        low = name.casefold()
        direction = _text(row.get("direction"))
        status = _text(row.get("status"))
        score = _text(row.get("score"))
        evidence = _is_transport_evidence(direction, status)
        rank = 2 if evidence else (1 if direction else 0)
        previous = info.get(low)
        if previous is None or rank > int(previous.get("_rank") or 0):
            info[low] = {"direction": direction, "status": status,
                         "score": score, "_rank": str(rank)}
        if "import" in direction.casefold():
            imports.add(low)
        if evidence:
            transport.add(low)
    return info, frozenset(imports), frozenset(transport), True


def _is_transport_evidence(direction: str, status: str) -> bool:
    direction_low = direction.casefold()
    status_low = status.casefold()
    if "import" in direction_low or "export" in direction_low:
        return True
    return status_low in {"import_candidate", "export_candidate",
                          "transport_candidate"}


def _load_transport_curated(path: Path) -> tuple[dict[str, dict[str, str]],
                                                 frozenset[str],
                                                 frozenset[str], bool]:
    if not path.is_file():
        return {}, frozenset(), frozenset(), False
    info: dict[str, dict[str, str]] = {}
    names: set[str] = set()
    chebis: set[str] = set()
    for row in _read_tsv(path):
        name = _text(row.get("metabolite"))
        chebi = _text(row.get("chebi"))
        if not name and not chebi:
            continue
        detail = _text(row.get("transport_status")) or "transport_curated"
        if name:
            low = name.casefold()
            names.add(low)
            info.setdefault(low, {"name": name, "detail": detail,
                                  "chebi": chebi})
        if chebi:
            chebis.add(chebi)
    return info, frozenset(names), frozenset(chebis), True


def _load_boundaries(path: Path) -> tuple[frozenset[str], bool]:
    if not path.is_file():
        return frozenset(), False
    try:
        payload = json.loads(path.read_text(encoding="utf-8",
                                            errors="replace"))
    except (OSError, ValueError):
        return frozenset(), False
    sources = payload.get("sources") if isinstance(payload, dict) else None
    if not isinstance(sources, list):
        return frozenset(), True
    return frozenset(str(item).strip().casefold() for item in sources
                     if str(item).strip()), True


def _load_operons(genome_dir: Path) -> tuple[dict[str, str],
                                             dict[str, tuple[tuple[str, str], ...]],
                                             dict[str, str], bool]:
    members_path = genome_dir / "operon_genes.tsv"
    operons_path = genome_dir / "operons.tsv"
    labels: dict[str, str] = {}
    for row in _read_tsv(operons_path):
        operon_id = _text(row.get("operon_id"))
        if operon_id:
            labels[operon_id] = _text(row.get("label")) or _text(row.get("gene_names"))
    if not members_path.is_file():
        return {}, {}, labels, False
    by_protein: dict[str, str] = {}
    members: dict[str, list[tuple[str, str]]] = defaultdict(list)
    for row in _read_tsv(members_path):
        operon_id = _text(row.get("operon_id"))
        protein = _first(row, "gene_id", "protein_id")
        name = _first(row, "gene_name", "name")
        if not operon_id or not protein:
            continue
        by_protein.setdefault(protein, operon_id)
        if name:
            by_protein.setdefault(name, operon_id)
        members[operon_id].append((protein, name))
    return (by_protein,
            {key: tuple(sorted(value, key=lambda item: (item[0], item[1])))
             for key, value in members.items()},
            labels, True)


def _load_operon_metabolites(path: Path) -> tuple[dict[str, tuple[str, ...]],
                                                  dict[str, tuple[str, ...]],
                                                  dict[str, tuple[tuple[str, str], ...]],
                                                  bool]:
    if not path.is_file():
        return {}, {}, {}, False
    by_rhea: dict[str, set[str]] = defaultdict(set)
    by_name: dict[str, set[str]] = defaultdict(set)
    rows: dict[str, list[tuple[str, str]]] = defaultdict(list)
    for row in _read_tsv(path):
        operon_id = _text(row.get("operon_id"))
        metabolite = _text(row.get("metabolite"))
        reaction = _norm_rhea(row.get("reaction"))
        if not operon_id:
            continue
        rows[operon_id].append((metabolite, reaction))
        if reaction:
            by_rhea[reaction].add(operon_id)
        if metabolite:
            by_name[metabolite.casefold()].add(operon_id)
    return ({key: tuple(sorted(value)) for key, value in by_rhea.items()},
            {key: tuple(sorted(value)) for key, value in by_name.items()},
            {key: tuple(value) for key, value in rows.items()},
            True)


def _load_rhea2uniprot(path: Path,
                       wanted_rheas: set[str],
                       wanted_accs: frozenset[str] = frozenset()
                       ) -> tuple[dict[str, tuple[str, ...]], bool]:
    """Rhea → accesiones UniProt, restringido a Rhea de rutas o accesiones con hit."""
    if not path.is_file():
        return {}, False
    mapping: dict[str, set[str]] = defaultdict(set)
    wanted_raw = _wanted_raw_rheas(wanted_rheas)
    try:
        with path.open(encoding="utf-8-sig", errors="replace") as fh:
            keys = [_hkey(name) for name in
                    fh.readline().rstrip("\r\n").split("\t")]
            rhea_index = keys.index("RHEA_ID") if "RHEA_ID" in keys else -1
            acc_index = keys.index("ID") if "ID" in keys else -1
            if rhea_index < 0 or acc_index < 0:
                return {}, False
            width_ok = max(rhea_index, acc_index)
            for line in fh:
                if not line.strip():
                    continue
                values = line.rstrip("\r\n").split("\t")
                if width_ok >= len(values):
                    continue
                raw_rhea = values[rhea_index].strip()
                acc = values[acc_index].strip()
                rhea_wanted = (raw_rhea.isdigit()
                               and str(int(raw_rhea)) in wanted_raw)
                acc_wanted = bool(wanted_accs) and acc in wanted_accs
                if not (rhea_wanted or acc_wanted):
                    continue
                if not raw_rhea.isdigit():
                    continue
                rhea = f"RHEA:{int(raw_rhea)}"
                if acc:
                    mapping[rhea].add(acc)
    except OSError:
        return {}, False
    return {key: tuple(sorted(value)) for key, value in mapping.items()}, True


def _load_diamond(path: Path) -> tuple[dict[str, DiamondHit],
                                      dict[str, tuple[str, ...]], bool]:
    """Lee ``diamond_swissprot.tsv`` (puede no tener cabecera)."""
    if not path.is_file():
        return {}, {}, False
    by_query: dict[str, DiamondHit] = {}
    by_acc: dict[str, set[str]] = defaultdict(set)
    try:
        with path.open(encoding="utf-8-sig", errors="replace") as fh:
            lines = fh.readlines()
    except OSError:
        return {}, {}, False
    for index, line in enumerate(lines):
        fields = line.rstrip("\n").split("\t")
        if index == 0 and fields and fields[0].strip().casefold() == "query":
            continue
        if len(fields) < 12:
            continue
        query = fields[0].strip()
        subject = fields[1].strip()
        if not query or not subject:
            continue
        parts = subject.split("|")
        acc = parts[1].strip() if len(parts) >= 2 else subject
        if not acc:
            continue
        evalue = fields[10].strip()
        bitscore = fields[11].strip()
        stitle = fields[12].strip() if len(fields) > 12 else ""
        pident = fields[2].strip()
        qcov = ""
        try:
            qstart, qend, length = (int(float(fields[6])),
                                    int(float(fields[7])),
                                    int(float(fields[3])))
            if length > 0 and qend >= qstart:
                qcov = _fmt((qend - qstart + 1) / length, 4)
        except (ValueError, IndexError):
            qcov = ""
        hit = DiamondHit(query=query, acc=acc, evalue=evalue,
                         bitscore=bitscore, stitle=stitle,
                         pident=pident, qcov=qcov)
        by_query.setdefault(query, hit)
        by_acc[acc].add(query)
    return (by_query,
            {key: tuple(sorted(value)) for key, value in by_acc.items()},
            True)


def _acc_rheas(diamond_by_acc: Mapping[str, Any],
               rhea2uniprot: Mapping[str, Sequence[str]]) -> dict[str, tuple[str, ...]]:
    """Invierte el mapa Rhea→accesión solo para las accesiones con hit DIAMOND."""
    wanted = set(diamond_by_acc)
    out: dict[str, set[str]] = defaultdict(set)
    for rhea, accs in rhea2uniprot.items():
        for acc in accs:
            if acc in wanted:
                out[acc].add(rhea)
    return {key: tuple(sorted(value)) for key, value in out.items()}


def _acc_classes(diamond_by_acc: Mapping[str, Any],
                 acc_rheas: Mapping[str, Sequence[str]],
                 rhea2ec: Mapping[str, Sequence[str]]) -> dict[str, frozenset[str]]:
    """Clases EC asociadas a cada accesión con hit DIAMOND (para conflictos)."""
    out: dict[str, frozenset[str]] = {}
    for acc in diamond_by_acc:
        classes: set[str] = set()
        for rhea in acc_rheas.get(acc, ()):
            for ec in rhea2ec.get(rhea, ()):
                klass = _ec_class(ec)
                if klass:
                    classes.add(klass)
        out[acc] = frozenset(classes)
    return out


def _load_domains(path: Path) -> tuple[dict[str, tuple[tuple[str, str], ...]], bool]:
    if not path.is_file():
        return {}, False
    mapping: dict[str, list[tuple[str, str]]] = defaultdict(list)
    for row in _read_tsv(path):
        protein = _first(row, "protein_id", "gene_id", "query", "id")
        if not protein:
            continue
        domain = _first(row, "domain", "pfam", "name", "domain_id", "accession")
        evalue = _first(row, "evalue", "e_value", "e")
        if not domain:
            continue
        item = (domain, evalue)
        if item not in mapping[protein]:
            mapping[protein].append(item)
    return ({key: tuple(sorted(value))
             for key, value in mapping.items()}, True)


def _load_pockets(path: Path) -> tuple[dict[str, tuple[PocketRow, ...]], bool]:
    if not path.is_file():
        return {}, False
    mapping: dict[str, list[PocketRow]] = defaultdict(list)
    for row in _read_tsv(path):
        protein = _first(row, "protein_id", "accession")
        if not protein:
            continue
        mapping[protein].append(PocketRow(
            rank=_first(row, "pocket_rank", "rank"),
            score=_first(row, "score"),
            foldseek_top=_first(row, "foldseek_top"),
            features=_first(row, "uniprot_feature_types", "features"),
            ligand=_first(row, "ligand"),
        ))
    out: dict[str, tuple[PocketRow, ...]] = {}
    for protein, rows in mapping.items():
        rows.sort(key=lambda row: (_to_int(row.rank) or 10 ** 9, row.score))
        out[protein] = tuple(rows)
    return out, True


def _load_ir(path: Path) -> tuple[frozenset[tuple[str, str]], frozenset[str], bool]:
    """Pares (gen, Rhea) del IR con ``edge_type=gene_reaction``."""
    if not path.is_file():
        return frozenset(), frozenset(), False
    pairs: set[tuple[str, str]] = set()
    rheas: set[str] = set()
    for row in _read_tsv(path):
        if _text(row.get("edge_type")) != "gene_reaction":
            continue
        evidence = _text(row.get("evidence"))
        source = _text(row.get("source"))
        source_gene = source.split(":", 1)[1] if source.startswith("gene:") else ""
        for chunk in evidence.split("|"):
            gene = ""
            rhea = ""
            for token in chunk.split(";"):
                key, _, value = token.partition("=")
                key = key.strip()
                if key == "gene":
                    gene = value.strip()
                elif key == "rhea":
                    rhea = _norm_rhea(value)
            if not gene:
                gene = source_gene
            if gene and rhea:
                pairs.add((gene, rhea))
                if source_gene:
                    pairs.add((source_gene, rhea))
                rheas.add(rhea)
    return frozenset(pairs), frozenset(rheas), True


def _load_holo(path: Path) -> tuple[bool, int, int]:
    if not path.is_file():
        return False, 0, 0
    rows = _read_tsv(path)
    with_ligand = sum(1 for row in rows
                      if _text(row.get("ligand_name")) or _text(row.get("ligand_code")))
    return True, len(rows), with_ligand


def _load_proteins(path: Path) -> tuple[dict[str, int], dict[str, tuple[float, ...]], bool]:
    if not path.is_file():
        return {}, {}, False
    lengths: dict[str, int] = {}
    comps: dict[str, tuple[float, ...]] = {}
    current = ""
    chunks: list[str] = []

    def flush() -> None:
        if not current:
            return
        sequence = "".join(chunks)
        if not sequence:
            return
        lengths[current] = len(sequence)
        comp = _composition(sequence)
        if comp:
            comps[current] = comp

    try:
        with path.open(encoding="utf-8-sig", errors="replace") as fh:
            for line in fh:
                line = line.strip()
                if not line:
                    continue
                if line.startswith(">"):
                    flush()
                    header = line[1:].strip()
                    current = header.split()[0] if header else ""
                    chunks = []
                else:
                    chunks.append(line.replace("*", "").upper())
        flush()
    except OSError:
        return {}, {}, False
    return lengths, comps, True


# ---------------------------------------------------------------------------
# Construcción del contexto
# ---------------------------------------------------------------------------
def _strict_bool(key: str, value: Any) -> bool:
    """Bool estricto para configuración; no convierte cualquier texto en True."""
    if isinstance(value, bool):
        return value
    if isinstance(value, (int, float)) and value in (0, 1):
        return bool(value)
    if isinstance(value, str):
        text = value.strip().casefold()
        if text in {"true", "1", "yes", "si", "sí"}:
            return True
        if text in {"false", "0", "no"}:
            return False
    raise ValueError(f"{key} debe ser booleano (true/false)")


def _read_options(config: Mapping[str, Any] | None) -> dict[str, Any]:
    raw = dict(config or {})
    unknown = sorted(set(raw) - set(OPTION_DEFAULTS))
    if unknown:
        raise ValueError(f"opciones desconocidas: {unknown}")
    cfg: dict[str, Any] = dict(OPTION_DEFAULTS)
    for key, default in OPTION_DEFAULTS.items():
        if key not in raw or raw[key] is None:
            continue
        value = raw[key]
        if key == "claim_rule":
            value = str(value).strip()
            if value not in {"strict", "two_groups"}:
                raise ValueError(
                    "claim_rule debe ser 'strict' o 'two_groups'")
            cfg[key] = value
        elif isinstance(default, bool):
            cfg[key] = _strict_bool(key, value)
        else:
            try:
                cfg[key] = int(value)
            except (TypeError, ValueError) as exc:
                raise ValueError(f"{key} debe ser un entero") from exc
    if not 0 <= cfg["max_missing_steps"] <= 100000:
        raise ValueError("max_missing_steps debe estar entre 0 y 100000")
    if not 1 <= cfg["max_candidates_per_step"] <= 100:
        raise ValueError("max_candidates_per_step debe estar entre 1 y 100")
    if not 1 <= cfg["neighbor_genes"] <= 50:
        raise ValueError("neighbor_genes debe estar entre 1 y 50")
    return cfg


def _genome_dir(data_root: Path, genome: str) -> Path:
    return data_root / "regulation" / genome


def _out_input(data_root: Path, out_root: Path, *parts: str) -> Path:
    """Ruta de una entrada bajo ``out/``.

    Se prefiere ``out_root`` (permite pruebas con un ``out_root`` temporal que
    contiene sus propias entradas); si no existe, se usa el ``out/`` del
    proyecto derivado de ``data_root`` (``data_root.parent/out``), que es el
    caso de una corrida real que escribe salidas en un directorio temporal.
    Las salidas nunca se escriben aquí: solo se leen entradas.
    """
    primary = out_root.joinpath(*parts)
    if primary.is_file():
        return primary
    fallback = data_root.parent.joinpath("out", *parts)
    return fallback if fallback.is_file() else primary


def _channel_path(data_root: Path, out_root: Path, genome: str, name: str,
                  fallback: Path) -> Path:
    """Evidencia precalculada de canal en ``out/channel_evidence``; si no, fallback.

    El productor ``tools/metabolism/precompute_channel_evidence.py`` escribe
    dominios/homología/bolsillos por genoma en ``out/channel_evidence``. Si esa
    tabla no existe se conserva la ruta histórica (``data/regulation/...`` y
    ``out/pocket_catalog``), de modo que el módulo degrada sin romper.
    """
    preferred = _out_input(data_root, out_root, "channel_evidence", genome,
                           name)
    return preferred if preferred.is_file() else fallback


def _index_genes(data: AuditData) -> None:
    by_protein: dict[str, Gene] = {}
    by_name: dict[str, Gene] = {}
    for gene in data.genes:
        if gene.protein:
            by_protein.setdefault(gene.protein, gene)
        for key in (gene.name, gene.locus_tag, gene.gene_id, gene.protein):
            if key:
                by_name.setdefault(key, gene)
    data.genes_by_protein = by_protein
    data.genes_by_name = by_name
    order: dict[str, list[tuple[int, str]]] = defaultdict(list)
    for gene in data.genes:
        if not gene.protein or not gene.contig or gene.start is None:
            continue
        if gene.gene_type and gene.gene_type.casefold() != "cds":
            continue
        order[gene.contig].append((gene.start, gene.protein))
    data.gene_order = {contig: [protein for _start, protein in sorted(items)]
                       for contig, items in order.items()}
    position: dict[str, tuple[str, int]] = {}
    for contig, proteins in data.gene_order.items():
        for index, protein in enumerate(proteins):
            position.setdefault(protein, (contig, index))
    data.position = position


def _build_pool(data: AuditData) -> None:
    """Proteínas CDS no descritas (sin EC, fuera de la red y sin función)."""
    cds = [gene for gene in data.genes
           if not gene.gene_type or gene.gene_type.casefold() == "cds"]
    all_products_empty = all(not gene.product for gene in cds) if cds else True
    pool: dict[str, str] = {}
    partial: dict[str, set[str]] = defaultdict(set)
    for gene in cds:
        if not gene.protein:
            continue
        if gene.ecs:
            for ec in gene.ecs:
                klass = _ec_class(ec)
                if klass:
                    partial[klass].add(gene.protein)
            continue
        if (gene.protein in data.edges.proteins
                or gene.name in data.edges.gene_labels
                or gene.locus_tag in data.edges.gene_labels
                or gene.protein in data.edges.gene_labels):
            continue
        if all_products_empty:
            # Genoma sin product: descrita si tiene GO funcional/proceso. Si no
            # hay tabla GO, se conserva la convención conservadora y-ORF (no se
            # asume que todo gen con nombre es desconocido).
            identities = {value for value in (
                gene.gene_id, gene.protein, gene.name, gene.locus_tag) if value}
            if identities & data.described_genes:
                continue
            if not data.gene_evidence_loaded:
                if gene.name and not _Y_ORF_RE.match(gene.name):
                    continue
        else:
            if gene.product and not _HYPOTHETICAL_RE.search(gene.product):
                continue
        pool[gene.protein] = gene.protein
    data.pool = pool
    data.partial_by_class = {key: tuple(sorted(value))
                             for key, value in partial.items()}
    data.partial_proteins = frozenset(
        protein for proteins in partial.values() for protein in proteins)


def _load_gene_evidence(path: Path) -> tuple[frozenset[str], bool]:
    """Genes con anotación funcional GO (aspecto F/P) en ``gene_evidence``.

    En genomas sin columna ``product`` (p. ej. B. subtilis), esta evidencia
    permite decidir qué genes ya están descritos sin depender solo del nombre
    y-ORF. Se ignoran términos de localización celular (aspecto C): no
    describen función. ``gene_id`` puede venir con sufijo ``_transcribed``.
    """
    if not path.is_file():
        return frozenset(), False
    described: set[str] = set()
    for row in _read_tsv(path):
        aspect = _text(row.get("aspect")).strip().upper()
        if aspect not in {"F", "P"}:
            continue
        term = _text(row.get("term_id")).strip()
        if not term:
            continue
        for key in ("gene_id", "protein_id"):
            value = _text(row.get(key)).strip()
            if value:
                described.add(value)
                described.add(value.replace("_transcribed", ""))
    return frozenset(described), True


def _load_expected_domains(
        data_root: Path,
        out_root: Path,
        rhea2ec: Mapping[str, Sequence[str]],
) -> tuple[dict[str, frozenset[str]], dict[str, frozenset[str]], bool]:
    """Dominios HMM esperados por Rhea/EC.

    Fuentes (se unen):
    1. ``data/metabolism/targets/targets.tsv`` + ``refs.tsv``: 17 targets
       curados con dominio Pfam explícito.
    2. ``out/channel_evidence/expected_domains.tsv`` (nivel proyecto): el
       productor de canales agrega dominios de enzimas Swiss-Prot de referencia
       por Rhea (soporte ≥0.5, ≥2 refs), lo que cubre muchas más reacciones.

    Sin ninguna de las dos, el canal ``domains`` queda como presencia genérica
    declarada (fallback débil).
    """
    by_rhea: dict[str, set[str]] = defaultdict(set)
    by_ec: dict[str, set[str]] = defaultdict(set)
    targets_path = data_root / TARGETS
    refs_path = data_root / TARGET_REFS
    if targets_path.is_file() and refs_path.is_file():
        target_domains: dict[str, set[str]] = defaultdict(set)
        for row in _read_tsv(refs_path):
            target_id = _text(row.get("target_id"))
            domains = [domain.strip() for domain in
                       _text(row.get("domains")).split(";")
                       if domain.strip()]
            if target_id and domains:
                target_domains[target_id].update(domains)
        for row in _read_tsv(targets_path):
            target_id = _text(row.get("target_id"))
            domains = target_domains.get(target_id)
            if not domains:
                continue
            for rhea in _text(row.get("rhea")).split(";"):
                normalized = _norm_rhea(rhea)
                if normalized:
                    by_rhea[normalized].update(domains)
            for ec in _text(row.get("ec")).split(";"):
                normalized = _norm_ec(ec)
                if normalized:
                    by_ec[normalized].update(domains)
    global_path = _out_input(data_root, out_root, "channel_evidence",
                             "expected_domains.tsv")
    if global_path.is_file():
        for row in _read_tsv(global_path):
            rhea = _norm_rhea(row.get("rhea"))
            domain = _text(row.get("domain")).strip()
            if not (rhea and domain):
                continue
            by_rhea[rhea].add(domain)
            for ec in rhea2ec.get(rhea, ()):
                by_ec[ec].add(domain)
    return ({key: frozenset(value) for key, value in by_rhea.items()},
            {key: frozenset(value) for key, value in by_ec.items()},
            bool(by_rhea or by_ec))


def _load_audit_data(data_root: Path, out_root: Path, genome: str,
                     cfg: dict[str, Any]) -> AuditData:
    data = AuditData(data_root=data_root, out_root=out_root, genome=genome,
                     cfg=cfg)
    data.pathways = _load_pathways(data_root / KEGG_REACTIONS)
    data.rhea2ec, data.rhea2ec_loaded = _load_rhea2ec(data_root / RHEA2EC)
    ec_rheas: dict[str, set[str]] = defaultdict(set)
    for rhea, ecs in data.rhea2ec.items():
        for ec in ecs:
            ec_rheas[ec].add(rhea)
    data.ec_rheas = {ec: tuple(sorted(rheas))
                     for ec, rheas in ec_rheas.items()}
    pathway_rheas = {step.rhea for step in data.pathways if step.rhea}

    edges, _edges_loaded = _load_edges(
        _out_input(data_root, out_root, "metabolic_edges", genome,
                   "reaction_metabolite.tsv"))
    data.edges = edges

    genome_dir = _genome_dir(data_root, genome)
    data.genes, data.genes_loaded, data.genes_ec_loaded = _load_genes(
        genome_dir / "genes.tsv")
    _index_genes(data)
    (data.described_genes,
     data.gene_evidence_loaded) = _load_gene_evidence(
        data_root / GENE_EVIDENCE / f"{genome}.tsv")
    _build_pool(data)

    # Participantes: además de las Rhea de los pasos, las de las EC de genes
    # que comparten clase EC con algún paso (posibles candidatas parciales).
    # Sin esto el nivel ``reaccion`` de partial_ec vería participantes vacíos.
    wanted_rheas = set(pathway_rheas)
    step_classes = {_ec_class(ec)
                    for step in data.pathways
                    for ec in data.rhea2ec.get(step.rhea, ()) if _ec_class(ec)}
    if step_classes:
        for gene in data.genes:
            for ec in gene.ecs:
                if _ec_class(ec) in step_classes:
                    wanted_rheas.update(data.ec_rheas.get(ec, ()))
    data.participants, data.participants_loaded = _load_participants(
        data_root / RHEA_PARTICIPANTS, wanted_rheas)
    data.chebi_names, data.chebi_loaded = _load_chebi_names(data_root / CHEBI_NAMES)

    (data.ti_info, data.ti_import, data.ti_transport,
     data.ti_loaded) = _load_transport_inference(
        _out_input(data_root, out_root, "transport_inference", genome,
                   "transport_inference.tsv"))
    (data.tc_info, data.tc_names, data.tc_chebis,
     data.tc_loaded) = _load_transport_curated(data_root / TRANSPORT_CURATED)
    data.boundary_sources, data.boundaries_loaded = _load_boundaries(
        data_root / BOUNDARIES)

    (data.operon_by_protein, data.operon_members, data.operon_labels,
     data.operon_loaded) = _load_operons(genome_dir)
    (data.om_by_rhea, data.om_by_name, data.om_rows,
     data.om_loaded) = _load_operon_metabolites(
        _out_input(data_root, out_root, "operon_regulator_candidates", genome,
                   "operon_metabolites.tsv"))

    data.protein_len, data.protein_comp, data.proteins_loaded = _load_proteins(
        genome_dir / "proteins.faa")

    diamond_path = _channel_path(
        data_root, out_root, genome, "diamond_swissprot.tsv",
        genome_dir / "diamond_swissprot.tsv")
    (data.diamond_by_query, data.diamond_by_acc,
     data.diamond_loaded) = _load_diamond(diamond_path)
    diamond_accs = frozenset(data.diamond_by_acc)
    (data.rhea2uniprot,
     data.rhea2uniprot_loaded) = _load_rhea2uniprot(
        data_root / RHEA2UNIPROT, pathway_rheas,
        wanted_accs=diamond_accs)
    data.acc_rheas = _acc_rheas(data.diamond_by_acc, data.rhea2uniprot)
    data.acc_classes = _acc_classes(data.diamond_by_acc, data.acc_rheas,
                                    data.rhea2ec)
    acc_ecs: dict[str, frozenset[str]] = {}
    for acc in data.diamond_by_acc:
        ecs: set[str] = set()
        for rhea in data.acc_rheas.get(acc, ()):
            ecs.update(data.rhea2ec.get(rhea, ()))
        acc_ecs[acc] = frozenset(ecs)
    data.acc_ecs = acc_ecs

    domains_path = _channel_path(
        data_root, out_root, genome, "domains.tsv",
        genome_dir / "domains.tsv")
    data.domains_by_protein, data.domains_loaded = _load_domains(
        domains_path)
    pocket_fallback = _out_input(data_root, out_root, "pocket_catalog",
                                 genome, "pockets.tsv")
    pockets_path = _channel_path(
        data_root, out_root, genome, "pockets.tsv", pocket_fallback)
    data.pockets_by_protein, data.pockets_loaded = _load_pockets(
        pockets_path)
    (data.expected_domains_by_rhea, data.expected_domains_by_ec,
     data.expected_domains_loaded) = _load_expected_domains(
        data_root, out_root, data.rhea2ec)
    data.ir_pairs, data.ir_rheas, data.ir_loaded = _load_ir(
        _out_input(data_root, out_root, "genome_ir", genome, "ir_edges.tsv"))
    (data.holo_loaded, data.holo_rows,
     data.holo_with_ligand) = _load_holo(
        _out_input(data_root, out_root, "holo_ligand_evidence", genome,
                   "holo_ligand_evidence.tsv"))
    return data


# ---------------------------------------------------------------------------
# Utilidades biológicas
# ---------------------------------------------------------------------------
def _chebi_name(data: AuditData, chebi: str) -> str:
    return _text(data.chebi_names.get(chebi))


def _names_for_chebis(data: AuditData, chebis: Iterable[str]) -> tuple[str, ...]:
    names: list[str] = []
    for chebi in chebis:
        name = _chebi_name(data, chebi)
        if name and name not in names:
            names.append(name)
    return tuple(names)


def _supply_detail(data: AuditData, name: str) -> str:
    low = name.casefold()
    info = data.ti_info.get(low)
    if info and "import" in info.get("direction", "").casefold():
        return (f"transport_inference(direction={info.get('direction') or 'import'}"
                f";score={info.get('score') or 'na'})")
    if low in data.boundary_sources:
        return f"boundary_source({name})"
    tc = data.tc_info.get(low)
    if tc is not None or low in data.tc_names:
        detail = (tc or {}).get("detail") or "transport_curated"
        return f"transport_curated({detail})"
    return ""


def _supply_from_chebis(data: AuditData,
                        chebis: Iterable[str]) -> tuple[str, str] | None:
    """Producto suministrable por el medio: devuelve (nombre, detalle)."""
    for chebi in chebis:
        name = _chebi_name(data, chebi)
        if not name:
            continue
        low = name.casefold()
        detail = _supply_detail(data, name)
        if detail:
            return name, detail
        if chebi in data.tc_chebis:
            return name, "transport_curated"
    return None


def _transport_from_chebis(data: AuditData,
                           chebis: Iterable[str]) -> tuple[str, str] | None:
    for chebi in chebis:
        name = _chebi_name(data, chebi)
        if not name:
            continue
        low = name.casefold()
        info = data.ti_info.get(low)
        if low in data.ti_transport:
            return name, (f"transport_inference(direction={info.get('direction') or 'na'}"
                          f";status={info.get('status') or 'na'})")
        if low in data.tc_names or chebi in data.tc_chebis:
            tc = data.tc_info.get(low) or {}
            return name, f"transport_curated({tc.get('detail') or 'transport_curated'})"
    return None


def _ir_links(data: AuditData, rhea: str,
              genes: Iterable[str], proteins: Iterable[str]) -> bool:
    if not data.ir_loaded or not rhea:
        return False
    for label in list(genes) + list(proteins):
        if (label, rhea) in data.ir_pairs:
            return True
    return False


def _candidate_gene(data: AuditData, protein: str) -> CandidateGene | None:
    cached = data.cand_cache.get(protein)
    if cached is not None:
        return cached
    gene = data.genes_by_protein.get(protein) or data.genes_by_name.get(protein)
    label = protein
    locus = ""
    name = ""
    product = ""
    ecs: tuple[str, ...] = ()
    fam = ""
    contig = ""
    start: int | None = None
    if gene is not None:
        label = gene.name or gene.locus_tag or gene.protein or protein
        locus = gene.locus_tag
        name = gene.name
        product = gene.product
        ecs = gene.ecs
        fam = gene.fam
        contig = gene.contig
        start = gene.start
    length = data.protein_len.get(protein)
    if length is None and gene is not None and gene.start is not None \
            and gene.end is not None:
        length = abs(gene.end - gene.start) + 1
    composition = data.protein_comp.get(protein)
    operon = (data.operon_by_protein.get(protein)
              or (data.operon_by_protein.get(name) if name else "")
              or (data.operon_by_protein.get(locus) if locus else ""))
    domains = (data.domains_by_protein.get(protein)
               or (data.domains_by_protein.get(name) if name else ())
               or (data.domains_by_protein.get(label) if label else ()))
    diamond = (data.diamond_by_query.get(protein)
               or (data.diamond_by_query.get(name) if name else None)
               or (data.diamond_by_query.get(label) if label else None))
    pockets = (data.pockets_by_protein.get(protein)
               or (data.pockets_by_protein.get(name) if name else ()))
    candidate = CandidateGene(
        protein=protein,
        label=label,
        locus_tag=locus,
        name=name,
        product=product,
        ecs=ecs,
        fam=fam,
        contig=contig,
        start=start,
        length=length,
        composition=composition,
        operon=operon,
        domains=tuple(domains or ()),
        diamond=diamond,
        pockets=tuple(pockets or ()),
    )
    data.cand_cache[protein] = candidate
    return candidate


def _step_products(data: AuditData, step: PathwayStep) -> tuple[str, ...]:
    if not step.rhea:
        return ()
    parts = data.participants.get(step.rhea)
    return parts.products if parts is not None else ()


def _pathway_target_supply(data: AuditData,
                           steps: Sequence[PathwayStep]) -> tuple[str, str] | None:
    """Producto final de la ruta suministrable, si se puede comprobar."""
    if not steps:
        return None
    last = steps[-1]
    parts = data.participants.get(last.rhea) if last.rhea else None
    if parts is not None:
        return _supply_from_chebis(data, parts.products)
    for step in reversed(steps):
        if not step.rhea:
            continue
        candidate = data.participants.get(step.rhea)
        if candidate is None:
            continue
        supply = _supply_from_chebis(data, candidate.products)
        if supply is not None:
            return supply
    return None


def _pathway_info(data: AuditData,
                  steps: Sequence[PathwayStep]) -> PathwayInfo:
    present = [step for step in steps
               if step.rhea and step.rhea in data.edges.present]
    present_proteins: list[str] = []
    anchors: dict[str, tuple[str, str]] = {}
    for step in present:
        _genes, proteins = data.edges.present[step.rhea]
        for protein in proteins:
            if protein not in present_proteins:
                present_proteins.append(protein)
        genes, _proteins = data.edges.present[step.rhea]
        for protein in proteins:
            gene = data.genes_by_protein.get(protein) or data.genes_by_name.get(protein)
            label = (gene.name or gene.locus_tag) if gene is not None else ""
            if not label and genes:
                label = genes[0]
            anchors.setdefault(protein, (protein, label or protein))
    anchor_positions: list[tuple[str, int, str, str]] = []
    anchor_operons: dict[str, str] = {}
    for protein in sorted(anchors):
        _protein, label = anchors[protein]
        operon = data.operon_by_protein.get(protein)
        if operon:
            anchor_operons.setdefault(operon, label)
        position = data.position.get(protein)
        if position is not None:
            anchor_positions.append((position[0], position[1], label, protein))
    by_contig: dict[str, list[tuple[int, str, str]]] = defaultdict(list)
    seen_anchor: set[tuple[str, int]] = set()
    for contig, index, label, protein in anchor_positions:
        key = (contig, index)
        if key in seen_anchor:
            continue
        seen_anchor.add(key)
        by_contig[contig].append((index, label, protein))
    anchors_by_contig: dict[str, tuple[tuple[int, ...], tuple[str, ...],
                                       tuple[str, ...]]] = {}
    for contig, items in by_contig.items():
        items.sort()
        anchors_by_contig[contig] = (
            tuple(index for index, _label, _protein in items),
            tuple(label for _index, label, _protein in items),
            tuple(protein for _index, _label, protein in items))
    lengths = [data.protein_len[protein] for protein in present_proteins
               if protein in data.protein_len]
    comps = [data.protein_comp[protein] for protein in present_proteins
             if protein in data.protein_comp]
    median_length = float(statistics.median(lengths)) if lengths else None
    mean_composition: tuple[float, ...] | None = None
    if comps:
        count = len(comps)
        mean_composition = tuple(sum(values) / count
                                 for values in zip(*comps))
    return PathwayInfo(
        pathway_id=steps[0].pathway_id if steps else "",
        pathway_name=steps[0].pathway_name if steps else "",
        steps=tuple(steps),
        n_present=len(present),
        present_proteins=tuple(present_proteins),
        present_protein_set=frozenset(present_proteins),
        anchor_positions=tuple(anchor_positions),
        anchors_by_contig=anchors_by_contig,
        anchor_operons=anchor_operons,
        median_length=median_length,
        mean_composition=mean_composition,
        target_supply=_pathway_target_supply(data, steps),
    )


# ---------------------------------------------------------------------------
# Primera pasada: clasificación de pasos
# ---------------------------------------------------------------------------
def _base_row(step: PathwayStep, genome: str) -> dict[str, str]:
    return {
        "genome": genome,
        "pathway_id": step.pathway_id,
        "pathway_name": step.pathway_name,
        "step": str(step.step),
        "reaction_id": step.rhea,
    }


def _row(step: PathwayStep, genome: str, *, ecs: Sequence[str], status: str,
         gap_type: str, missing: str, evidence: str,
         genes: Sequence[str] = (), proteins: Sequence[str] = ()) -> dict[str, str]:
    row = _base_row(step, genome)
    row.update({
        "ec": _join(ecs),
        "gene": _join(genes),
        "protein_id": _join(proteins),
        "status": status,
        "gap_type": gap_type,
        "missing": _clean(missing),
        "evidence": _clean(evidence),
    })
    return row


def _annotation_evidence(data: AuditData,
                         ecs: Sequence[str]) -> tuple[tuple[str, ...], tuple[str, ...]]:
    labels: list[str] = []
    proteins: list[str] = []
    for ec in ecs:
        for gene in data.genes_by_protein.values():
            if ec in gene.ecs:
                label = gene.name or gene.locus_tag or gene.protein
                if label and label not in labels:
                    labels.append(label)
                if gene.protein and gene.protein not in proteins:
                    proteins.append(gene.protein)
        for label in data.edges.ec_labels.get(ec, ()):
            if label not in labels:
                labels.append(label)
        for protein in data.edges.ec_proteins.get(ec, ()):
            if protein not in proteins:
                proteins.append(protein)
    return tuple(labels), tuple(proteins)


def _annotated_ecs(data: AuditData) -> set[str]:
    known = set(data.edges.ec_labels)
    if data.genes_ec_loaded:
        for gene in data.genes:
            known.update(gene.ecs)
    return known


def _classify_step(data: AuditData, info: PathwayInfo,
                   annotated: set[str],
                   step: PathwayStep) -> dict[str, str]:
    genome = data.genome
    rhea = step.rhea
    ecs = data.rhea2ec.get(rhea, ()) if rhea else ()
    if not rhea:
        return _row(step, genome, ecs=(), status="unknown", gap_type="unknown",
                    missing="not_checked:sin_reaccion_rhea",
                    evidence=_evidence([("method", "kegg/pathway_reactions.tsv"),
                                        ("motivo", "fila_sin_rhea")]))
    present = data.edges.present.get(rhea)
    if present is not None:
        genes, proteins = present
        pairs: list[tuple[str, str]] = [("reaction", rhea),
                                        ("ec", ";".join(ecs)),
                                        ("method", "reaction_metabolite.tsv")]
        if genes:
            pairs.append(("gene", ";".join(genes)))
        if proteins:
            pairs.append(("protein", ";".join(proteins)))
        if _ir_links(data, rhea, genes, proteins):
            pairs.append(("ir", "gene_reaction"))
        return _row(step, genome, ecs=ecs, status="present",
                    gap_type="enzyme_present", missing="",
                    evidence=_evidence(pairs), genes=genes, proteins=proteins)
    parts = data.participants.get(rhea) if data.participants_loaded else None

    # 1) Hueco de anotación: la EC del paso está anotada en el genoma.
    if ecs and any(ec in annotated for ec in ecs):
        labels, proteins = _annotation_evidence(data, ecs)
        pairs = [("reaction", rhea), ("ec", ";".join(ecs)),
                 ("method", "genes.tsv;metabolic_edges")]
        if labels:
            pairs.append(("gene", ";".join(labels)))
        if proteins:
            pairs.append(("protein", ";".join(proteins)))
        return _row(step, genome, ecs=ecs, status="incomplete",
                    gap_type="missing_annotation",
                    missing="reaction_mapping_missing;ec_annotated_en_genoma",
                    evidence=_evidence(pairs))

    # 2) Hipótesis de auxotrofía: ruta sin enzimas presentes y producto final
    #    suministrable por el medio.
    if info.n_present == 0 and info.target_supply is not None:
        name, detail = info.target_supply
        pairs = [("reaction", rhea), ("ec", ";".join(ecs)),
                 ("route_present", "0"), ("target", name),
                 ("environment", detail)]
        return _row(step, genome, ecs=ecs, status="supplied",
                    gap_type="auxotrophy_candidate", missing="",
                    evidence=_evidence(pairs))

    # 3) Reacción de transporte ausente: el metabolito puede entrar del medio.
    transport_reaction: list[str] = []
    for ec in ecs:
        if ec.startswith("7."):
            transport_reaction.append(f"EC:{ec}")
    if parts is not None and parts.transport:
        transport_reaction.append("TRANSPORT=true")
    if transport_reaction:
        pairs = [("reaction", rhea), ("ec", ";".join(ecs)),
                 ("transport_reaction", ";".join(transport_reaction)),
                 ("method", "rhea2ec;rhea_participants")]
        return _row(step, genome, ecs=ecs, status="supplied",
                    gap_type="missing_transport", missing="",
                    evidence=_evidence(pairs))

    # 4) Producto importable/suministrado por el medio.
    if parts is not None:
        supply = _supply_from_chebis(data, parts.products)
        if supply is not None:
            name, detail = supply
            pairs = [("reaction", rhea), ("ec", ";".join(ecs)),
                     ("product", name), ("environment", detail)]
            return _row(step, genome, ecs=ecs, status="supplied",
                        gap_type="environment_supplied", missing="",
                        evidence=_evidence(pairs))

    # 5) Evidencia de transporte en los participantes (sustrato o producto).
    if parts is not None:
        evidence_transport = _transport_from_chebis(
            data, tuple(parts.substrates) + tuple(parts.products))
        if evidence_transport is not None:
            name, detail = evidence_transport
            pairs = [("reaction", rhea), ("ec", ";".join(ecs)),
                     ("transport", f"{name}:{detail}")]
            return _row(step, genome, ecs=ecs, status="supplied",
                        gap_type="missing_transport", missing="",
                        evidence=_evidence(pairs))

    # 6) Veredicto negativo: solo si todos los canales se comprobaron.
    pending: list[str] = []
    if not data.rhea2ec_loaded:
        pending.append("sin_tabla_rhea2ec")
    elif not ecs:
        pending.append("sin_ec_para_reaccion")
    if not data.genes_ec_loaded:
        pending.append("sin_genes" if not data.genes_loaded else "sin_columna_ec")
    if not data.participants_loaded:
        pending.append("sin_tabla_participantes")
    elif parts is None:
        pending.append("sin_participantes_para_reaccion")
    elif not data.chebi_loaded:
        pending.append("sin_nombres_chebi")
    elif not any(chebi in data.chebi_names
                 for chebi in tuple(parts.substrates) + tuple(parts.products)):
        pending.append("sin_nombre_de_participante")
    if not (data.ti_loaded or data.tc_loaded):
        pending.append("sin_tablas_transporte")
    if pending:
        pairs = [("reaction", rhea), ("ec", ";".join(ecs)),
                 ("checks", ";".join(pending))]
        return _row(step, genome, ecs=ecs, status="unknown", gap_type="unknown",
                    missing="not_checked:" + ";".join(pending),
                    evidence=_evidence(pairs))
    pairs = [("reaction", rhea), ("ec", ";".join(ecs)),
             ("method", "genes.tsv;reaction_metabolite.tsv;transport_inference"),
             ("checks", "ec_anotada;transporte;medio")]
    return _row(step, genome, ecs=ecs, status="incomplete",
                gap_type="missing_enzyme",
                missing="no_ec_annotation;no_transport_evidence;"
                        "no_environment_evidence",
                evidence=_evidence(pairs))


def _audit_pathways(data: AuditData) -> tuple[list[dict[str, str]],
                                              dict[str, PathwayInfo],
                                              list[tuple[PathwayStep, PathwayInfo]]]:
    grouped: dict[str, list[PathwayStep]] = {}
    for step in data.pathways:
        grouped.setdefault(step.pathway_id, []).append(step)
    rows: list[dict[str, str]] = []
    infos: dict[str, PathwayInfo] = {}
    pending: list[tuple[PathwayStep, PathwayInfo]] = []
    annotated = _annotated_ecs(data)
    for pathway_id, steps in grouped.items():
        info = _pathway_info(data, steps)
        infos[pathway_id] = info
        for step in steps:
            row = _classify_step(data, info, annotated, step)
            rows.append(row)
            if row["gap_type"] == "missing_enzyme":
                pending.append((step, info))
    rows.sort(key=lambda row: (row["pathway_id"], int(row["step"])))
    return rows, infos, pending


# ---------------------------------------------------------------------------
# Segunda pasada: candidatos multicanal
# ---------------------------------------------------------------------------
def _step_context(data: AuditData, step: PathwayStep) -> StepContext:
    rhea = step.rhea
    ecs = data.rhea2ec.get(rhea, ()) if rhea else ()
    classes: list[str] = []
    for ec in ecs:
        klass = _ec_class(ec)
        if klass and klass not in classes:
            classes.append(klass)
    parts = data.participants.get(rhea) if data.participants_loaded else None
    chebis: tuple[str, ...] = ()
    names: set[str] = set()
    if parts is not None:
        chebis = tuple(sorted(set(parts.substrates) | set(parts.products)))
        for name in _names_for_chebis(data, chebis):
            if name.casefold() not in _UBIQUITOUS:
                names.add(name.casefold())
    return StepContext(rhea=rhea, ecs=tuple(ecs), classes=tuple(sorted(classes)),
                       parts=parts, participant_names=frozenset(names),
                       participant_chebis=chebis)


def _ligand_operons(data: AuditData, ctx: StepContext) -> tuple[str, ...]:
    operons: set[str] = set(data.om_by_rhea.get(ctx.rhea, ()))
    for name in ctx.participant_names:
        operons.update(data.om_by_name.get(name, ()))
    return tuple(sorted(operons))


def _generate_candidates(data: AuditData, info: PathwayInfo,
                         ctx: StepContext) -> dict[str, str]:
    """Semillas de candidatas según las fuentes acotadas (a)-(f)."""
    seeds: dict[str, str] = {}
    pool = data.pool
    already_present = info.present_protein_set

    def add(protein: str, source: str, *, allow_partial: bool = False) -> None:
        if protein in already_present:
            return
        if protein in pool or (allow_partial and protein in data.partial_proteins):
            seeds.setdefault(protein, source)

    # (a) genes no descritos vecinos de un ancla de la misma ruta.
    neighbor = int(data.cfg.get("neighbor_genes") or 5)
    for contig, index, _label, _protein in info.anchor_positions:
        order = data.gene_order.get(contig, [])
        low = max(0, index - neighbor)
        high = min(len(order), index + neighbor + 1)
        for protein in order[low:high]:
            if protein in pool:
                add(protein, "vecindad")

    # (b) compañeros de operón de un ancla.
    for operon in info.anchor_operons:
        for protein, _name in data.operon_members.get(operon, ()):
            if protein in pool:
                add(protein, "operon")

    # (c) operones con metabolito ligado a la reacción/participantes.
    for operon in _ligand_operons(data, ctx):
        for protein, _name in data.operon_members.get(operon, ()):
            if protein in pool:
                add(protein, "ligando")

    # (d) genes con EC parcial (misma clase, EC completa distinta).
    for klass in ctx.classes:
        for protein in data.partial_by_class.get(klass, ()):
            add(protein, "ec_parcial", allow_partial=True)

    # (e) índice accesión→gen no descrito para homología.
    if (data.cfg.get("use_homology_table", True) and data.diamond_loaded
            and data.rhea2uniprot_loaded):
        wanted = set(data.rhea2uniprot.get(ctx.rhea, ()))
        if wanted:
            for acc, queries in data.diamond_by_acc.items():
                if acc not in wanted:
                    continue
                for query in queries:
                    if query in pool:
                        add(query, "homologia")

    # (f) protein_ids del catálogo de bolsillos.
    for protein in data.pockets_by_protein:
        if protein in pool:
            add(protein, "bolsillo")
    return seeds


def _best_synteny(data: AuditData, info: PathwayInfo, candidate: CandidateGene,
                  neighbor: int) -> tuple[int, str, str] | None:
    position = data.position.get(candidate.protein)
    if position is None or not info.anchors_by_contig:
        return None
    contig, index = position
    anchors = info.anchors_by_contig.get(contig)
    if anchors is None:
        return None
    indexes, labels, proteins = anchors
    insertion = bisect_left(indexes, index)
    best: tuple[int, str, str] | None = None
    for offset in (insertion - 1, insertion):
        if not 0 <= offset < len(indexes):
            continue
        distance = abs(indexes[offset] - index)
        if not 0 < distance <= neighbor:
            continue
        if proteins[offset] == candidate.protein:
            continue
        candidate_key = (distance, labels[offset], contig)
        if best is None or candidate_key < best:
            best = candidate_key
    return best


def _ligand_match(data: AuditData, candidate: CandidateGene,
                  ctx: StepContext) -> str:
    """Detalle del canal ligand: metabolitos del operón que coinciden."""
    if not candidate.operon:
        return ""
    rows = data.om_rows.get(candidate.operon, ())
    for metabolite, reaction in rows:
        if metabolite and metabolite.casefold() in ctx.participant_names:
            return f"metabolite={metabolite};reaction={reaction or 'na'}"
    return ""


def _ec_components(ec: str) -> tuple[str, ...]:
    """Componentes numéricas de una EC: ``1.1.1.1`` → ``("1","1","1","1")``."""
    return tuple(part for part in _text(ec).split(".") if part)


def _partial_ec(data: AuditData, candidate: CandidateGene,
                ctx: StepContext) -> str:
    """EC/reacción parcial del candidato respecto del paso ausente.

    Devuelve ``<ec>;nivel=reaccion|clase3|clase2[;comparte=...]`` o ``""``.
    ``reaccion`` = la EC del candidato mapea a una Rhea con participantes
    (sustrato/producto) compartidos con el paso; ``clase3`` = misma clase EC
    de tres componentes; ``clase2`` = solo comparten las dos primeras.
    """
    if not ctx.ecs:
        return ""
    step_ecs = set(ctx.ecs)
    step_classes = set(ctx.classes)
    step_components = [_ec_components(ec) for ec in ctx.ecs
                       if _ec_components(ec)]
    step_parts = ctx.parts
    best_rank = 0
    best_detail = ""
    for ec in candidate.ecs:
        if ec in step_ecs or _ec_class(ec) not in step_classes:
            continue
        comps = _ec_components(ec)
        level = ""
        shared = ""
        if step_parts is not None and data.participants_loaded:
            step_sub = set(step_parts.substrates)
            step_prod = set(step_parts.products)
            for rhea in data.ec_rheas.get(ec, ()):
                parts = data.participants.get(rhea)
                if parts is None:
                    continue
                sub = step_sub & set(parts.substrates)
                prod = step_prod & set(parts.products)
                if sub or prod:
                    level = "reaccion"
                    if sub and prod:
                        shared = "sustrato+producto"
                    elif sub:
                        shared = "sustrato"
                    else:
                        shared = "producto"
                    break
        if not level:
            same_three = any(
                len(comps) >= 4 and len(step) >= 4 and comps[:3] == step[:3]
                for step in step_components)
            level = "clase3" if same_three else "clase2"
        rank = {"reaccion": 3, "clase3": 2, "clase2": 1}[level]
        detail = f"{ec};nivel={level}"
        if shared:
            detail += f";comparte={shared}"
        if rank > best_rank:
            best_rank = rank
            best_detail = detail
    return best_detail


def _channel_is_strong(channel: str, detail: str) -> bool:
    """¿El canal aporta evidencia funcional específica (no solo forma/contexto)?"""
    if channel not in STRONG_CHANNELS:
        return False
    text = _text(detail)
    if channel == "partial_ec":
        match = re.search(r"nivel=(reaccion|clase3|clase2)", text)
        return bool(match and match.group(1) in STRONG_PARTIAL_LEVELS)
    if channel == "homology":
        level_match = re.search(r"nivel=(reaccion|clase3|clase2)", text)
        if not level_match:
            return False
        level = level_match.group(1)
        try:
            pident = float(re.search(r"pident=([0-9.]+)", text).group(1))
        except (AttributeError, ValueError):
            pident = 0.0
        try:
            qcov = float(re.search(r"qcov=([0-9.]+)", text).group(1))
        except (AttributeError, ValueError):
            qcov = 0.0
        # Solo la homología a la REACCIÓN del paso es fuerte; clase3/clase2
        # son evidencia de familia (contexto), no de la reacción ausente.
        return level == "reaccion" and pident >= 30.0 and qcov >= 0.40
    if channel == "domains":
        # La presencia genérica de dominios es débil; solo el match con el
        # dominio esperado del paso (targets+refs) cuenta como fuerte.
        return "esperado=" in text and "comparte=" in text
    # structural_match solo se añade cuando foldseek/features son informativos.
    return True


def _domain_name(value: str) -> str:
    """``PF00303:ThyA`` → ``PF00303``; conserva el nombre si no hay ``:``."""
    return _text(value).split(":", 1)[0].strip()


def _candidate_kind(candidate: CandidateGene) -> str:
    return "parcialmente_descrita" if candidate.ecs else "no_descrita"


def _recommendation(kind: str, claim: str,
                    strong: Sequence[str], weak: Sequence[str]) -> str:
    """Siguiente paso de revisión sugerido (texto breve, no una promesa)."""
    if claim == "no_candidate":
        return "sin canales suficientes: no priorizar"
    if strong:
        channels = ", ".join(strong)
        return f"validar {channels} (actividad/complementación)"
    if kind == "parcialmente_descrita":
        return "revisar isoenzima/parálógo con EC próxima; validar actividad"
    if weak:
        return ("contexto/forma solamente: caracterización funcional "
                "(purificación/complementación) antes de asignar EC")
    return "revisar manualmente; evidencia insuficiente"


def _homology_conflict(data: AuditData, acc: str,
                       step_ecs: Sequence[str]) -> bool:
    """La accesión del hit mapea a una clase EC distinta de la del paso."""
    step_classes = {_ec_class(ec) for ec in step_ecs if _ec_class(ec)}
    if not step_classes:
        return False
    return any(klass not in step_classes
               for klass in data.acc_classes.get(acc, ()))


def _channel_token(channel: str, detail: str) -> str:
    """Detalle de un canal sin ``;`` (que separa canales en evidence_channels)."""
    text = _clean(detail)
    if channel == "domains":
        return text.replace(";", ",")
    if ";" in text:
        first, *rest = text.split(";")
        return f"{first}({','.join(rest)})"
    return text


def _static_channels(data: AuditData, info: PathwayInfo,
                     candidate: CandidateGene) -> dict[str, Any]:
    """Canales que no dependen del paso (cacheados por ruta y proteína)."""
    key = (info.pathway_id, candidate.protein)
    cached = data.static_cache.get(key)
    if cached is not None:
        return cached
    channels: dict[str, str] = {}
    conflicts: list[str] = []
    notes: list[str] = []
    columns = {
        "sequence_length": "",
        "composition": "",
        "domains": "",
        "synteny": "",
        "operon_context": "",
        "pocket": "",
        "ligand": "",
        "structural_match": "",
    }

    # --- grupo sequence -----------------------------------------------------
    length = candidate.length
    if length:
        columns["sequence_length"] = str(length)
    if length is None or info.median_length is None or info.median_length <= 0:
        notes.append("sequence_length_not_checked")
    else:
        low = LENGTH_MIN_FACTOR * info.median_length
        high = LENGTH_MAX_FACTOR * info.median_length
        if low <= length <= high:
            channels["sequence_length"] = (
                f"len={length};median={int(round(info.median_length))};"
                f"rango=0.5x-2x")
    if candidate.composition and info.mean_composition:
        distance = 0.5 * sum(map(abs, map(sub, candidate.composition,
                                         info.mean_composition)))
        signal = distance <= COMPOSITION_THRESHOLD
        columns["composition"] = (f"dist={_fmt(distance, 3)};"
                                  f"umbral={_fmt(COMPOSITION_THRESHOLD)};"
                                  f"ok={int(signal)}")
        if signal:
            channels["composition"] = (f"dist={_fmt(distance, 3)};"
                                       f"umbral={_fmt(COMPOSITION_THRESHOLD)}")
    else:
        notes.append("composition_not_checked")

    # --- grupo family: dominios --------------------------------------------
    # La presencia de dominios es estática; el *match con el dominio esperado*
    # depende del paso y se evalúa en ``_evaluate_candidate`` (no aquí, porque
    # este resultado se cachea por ruta/proteína).
    if not data.domains_loaded:
        notes.append("domains_not_checked")
    elif candidate.domains:
        columns["domains"] = ";".join(
            f"{domain}:E={evalue}" if evalue else domain
            for domain, evalue in candidate.domains[:8])

    # --- grupo genomic_context: sintenía -----------------------------------
    synteny = _best_synteny(data, info, candidate,
                            int(data.cfg.get("neighbor_genes") or 5))
    if synteny is None:
        if not info.anchor_positions:
            notes.append("synteny_not_checked")
    else:
        distance, anchor_label, contig = synteny
        columns["synteny"] = (f"anchor={anchor_label};distance={distance};"
                              f"contig={contig}")
        channels["synteny"] = f"anchor={anchor_label};distance={distance}"
    if not data.operon_loaded:
        notes.append("operon_not_checked")
    elif candidate.operon and candidate.operon in info.anchor_operons:
        anchor_label = info.anchor_operons[candidate.operon]
        columns["operon_context"] = (f"{candidate.operon};anchor={anchor_label}")
        channels["operon_context"] = columns["operon_context"]

    # --- grupo structure ----------------------------------------------------
    if not data.pockets_loaded:
        notes.append("pocket_not_checked")
        notes.append("structural_match_not_checked")
    elif candidate.pockets:
        best = candidate.pockets[0]
        columns["pocket"] = f"rank={best.rank or 'na'};score={best.score or 'na'}"
        channels["pocket"] = columns["pocket"]
        informative = [row for row in candidate.pockets if row.informative]
        if informative:
            row = informative[0]
            columns["structural_match"] = (
                f"foldseek_top={row.foldseek_top or 'na'};"
                f"features={row.features or 'na'}")
            channels["structural_match"] = columns["structural_match"]

    # --- conflicto por producto informativo --------------------------------
    if candidate.product:
        match = _CONFLICT_RE.search(candidate.product)
        if match:
            conflicts.append("product_"
                             + match.group(0).casefold().replace(" ", "_"))

    result = {"channels": channels, "columns": columns,
              "notes": tuple(notes), "conflicts": tuple(conflicts)}
    data.static_cache[key] = result
    return result


def _homology_expectation(data: AuditData, hit: DiamondHit,
                          ctx: StepContext) -> str:
    """Evidencia de homología con nivel reacción/clase3/clase2 y métricas.

    ``nivel=reaccion`` si la accesión del hit mapea a la Rhea del paso;
    ``clase3`` si comparte las tres primeras componentes EC; ``clase2`` si solo
    las dos primeras (evidencia más débil). ``_channel_is_strong`` decide con
    identidad/cobertura.
    """
    level = ""
    if ctx.rhea and hit.acc in set(data.rhea2uniprot.get(ctx.rhea, ())):
        level = "reaccion"
    if not level:
        for acc_ec in data.acc_ecs.get(hit.acc, ()):
            acc_parts = acc_ec.split(".")
            for step_ec in ctx.ecs:
                if acc_ec == step_ec:
                    level = "reaccion"
                    break
                step_parts = step_ec.split(".")
                if (len(acc_parts) >= 3 and len(step_parts) >= 3
                        and acc_parts[:3] == step_parts[:3]):
                    if level != "clase3":
                        level = "clase3"
                elif (len(acc_parts) >= 2 and len(step_parts) >= 2
                      and acc_parts[:2] == step_parts[:2] and not level):
                    level = "clase2"
            if level == "reaccion":
                break
    if not level:
        return ""
    try:
        pident = float(hit.pident or 0)
    except (TypeError, ValueError):
        pident = 0.0
    try:
        qcov = float(hit.qcov or 0)
    except (TypeError, ValueError):
        qcov = 0.0
    return (f"acc={hit.acc};nivel={level};pident={pident:.1f};"
            f"qcov={qcov:.2f}")


def _evaluate_candidate(data: AuditData, info: PathwayInfo, ctx: StepContext,
                        step: PathwayStep,
                        candidate: CandidateGene,
                        seed: str = "") -> dict[str, Any]:
    static = _static_channels(data, info, candidate)
    channels: dict[str, str] = dict(static["channels"])
    notes: list[str] = list(static["notes"])
    conflicts: list[str] = list(static["conflicts"])
    columns: dict[str, str] = dict(static["columns"])

    # --- grupo family: dominios con expectativa del paso --------------------
    if data.domains_loaded and candidate.domains:
        names = sorted({_domain_name(domain) for domain, _evalue
                        in candidate.domains if _domain_name(domain)})
        expected: set[str] = set()
        if data.expected_domains_loaded:
            if ctx.rhea:
                expected.update(
                    data.expected_domains_by_rhea.get(ctx.rhea, ()))
            for ec in ctx.ecs:
                expected.update(data.expected_domains_by_ec.get(ec, ()))
        if expected:
            shared = sorted(set(names) & expected)
            if shared:
                channels["domains"] = (
                    f"esperado={','.join(sorted(expected)[:6])};"
                    f"comparte={','.join(shared[:6])}")
            else:
                notes.append("domains_sin_match_esperado")
        else:
            # Sin mapa de dominio esperado para este paso: presencia genérica
            # declarada como fallback (se documenta en ``missing``).
            channels["domains"] = "sin_esperado=" + ",".join(names[:8])

    # --- grupo family: homología (depende de la Rhea del paso) --------------
    if not data.cfg.get("use_homology_table", True):
        notes.append("homology_not_checked")
    elif not (data.diamond_loaded and data.rhea2uniprot_loaded):
        notes.append("homology_not_checked")
    elif candidate.diamond is not None:
        hit = candidate.diamond
        detail = _homology_expectation(data, hit, ctx)
        if detail:
            channels["homology"] = detail
        elif _homology_conflict(data, hit.acc, ctx.ecs):
            conflicts.append("homology_other_ec")
        else:
            notes.append("homology_sin_match_de_paso")

    # --- grupo genomic_context: ligando (depende de los participantes) ------
    if not data.om_loaded:
        notes.append("ligand_not_checked")
    else:
        ligand = _ligand_match(data, candidate, ctx)
        if ligand:
            columns["ligand"] = ligand
            channels["ligand"] = ligand

    # --- grupo reaction: EC/reacción parcial (depende del paso) -------------
    if not ctx.ecs:
        notes.append("partial_ec_not_checked")
    elif candidate.ecs:
        partial = _partial_ec(data, candidate, ctx)
        if partial:
            channels["partial_ec"] = partial

    groups = {CHANNEL_GROUPS[channel] for channel in channels}
    strong = [channel for channel in CHANNEL_ORDER
              if channel in channels
              and _channel_is_strong(channel, channels[channel])]
    weak = [channel for channel in CHANNEL_ORDER
            if channel in channels and channel not in strong]
    seed_channel = SEED_CHANNELS.get(seed, "")
    strong_non_seed = [channel for channel in strong
                       if channel != seed_channel]
    rule = str(data.cfg.get("claim_rule") or "strict")
    if conflicts:
        claim = "weak_candidate" if groups else "no_candidate"
    elif rule == "two_groups":
        # Regla antigua (compatibilidad): dos grupos independientes bastan.
        if len(groups) >= 2:
            claim = "candidate"
        elif groups:
            claim = "weak_candidate"
        else:
            claim = "no_candidate"
    else:
        # Regla estricta: dos grupos y al menos un canal fuerte que no sea
        # el que sembró la candidata. Evita leer la semilla como confirmación.
        if len(groups) >= 2 and strong_non_seed:
            claim = "candidate"
        elif groups:
            claim = "weak_candidate"
        else:
            claim = "no_candidate"

    score = round(sum(CHANNEL_WEIGHTS[channel] for channel in channels), 2)
    evidence_channels: list[str] = []
    for channel in CHANNEL_ORDER:
        if channel in channels:
            evidence_channels.append(
                f"{channel}={_channel_token(channel, channels[channel])}")
    for conflict in conflicts:
        evidence_channels.append(f"conflict={conflict}")
    # Trazabilidad de la semilla y del pool: el canal que siembra una
    # candidata puede coincidir con uno evaluado; se declara para que el
    # sesgo de selección sea visible y no se lea como confirmación.
    if evidence_channels:
        if seed:
            evidence_channels.append(f"seed={seed}")
        if candidate.ecs:
            evidence_channels.append(
                "pool=parcialmente_descrita(EC=anotada)")
        else:
            evidence_channels.append("pool=no_descrita")

    family = candidate.fam
    if not family and candidate.product:
        family = candidate.product[:60]
    if not family and candidate.domains:
        family = candidate.domains[0][0]

    missing: list[str] = []
    for note in notes:
        if note not in missing:
            missing.append(note)
    missing.extend(["funcion_no_demostrada", "sin_validacion_experimental"])

    return {
        "genome": data.genome,
        "pathway_id": step.pathway_id,
        "step": str(step.step),
        "ec": _join(ctx.ecs),
        "candidate_gene": candidate.label,
        "candidate_protein": candidate.protein,
        "candidate_family": family,
        "sequence_length": columns["sequence_length"],
        "composition": columns["composition"],
        "domains": columns["domains"],
        "synteny": columns["synteny"],
        "operon_context": columns["operon_context"],
        "pocket": columns["pocket"],
        "ligand": columns["ligand"],
        "structural_match": columns["structural_match"],
        "evidence_channels": _clean(";".join(evidence_channels)),
        "score": _fmt(score),
        "claim_level": claim,
        "status": claim,
        "missing": _join(missing),
        "_score": score,
        "_strong": tuple(strong),
        "_weak": tuple(weak),
        "_kind": _candidate_kind(candidate),
        "_seed": seed,
        "_seed_channel": seed_channel,
        "_groups": tuple(sorted(groups)),
    }


def _candidate_order_key(row: Mapping[str, Any]) -> tuple[Any, ...]:
    """Orden de revisión dentro de un paso (mejor primero).

    Prioriza claim, pool no descrito, canales fuertes ajenos a la semilla y
    score. No es una probabilidad: solo decide qué se publica/lee primero con
    el cap de ``max_candidates_per_step``.
    """
    claim_rank = {"candidate": 0, "weak_candidate": 1,
                  "no_candidate": 2}.get(str(row.get("claim_level")), 3)
    kind_rank = 0 if str(row.get("_kind")) == "no_descrita" else 1
    strong = tuple(row.get("_strong") or ())
    seed_channel = str(row.get("_seed_channel") or "")
    strong_non_seed = tuple(channel for channel in strong
                            if channel != seed_channel)
    try:
        score = float(row.get("_score") or row.get("score") or 0.0)
    except (TypeError, ValueError):
        score = 0.0
    return (claim_rank, kind_rank, -len(strong_non_seed), -len(strong),
            -score, str(row.get("candidate_protein") or ""))


def _audit_candidates(data: AuditData,
                      pending: Sequence[tuple[PathwayStep, PathwayInfo]]
                      ) -> tuple[list[dict[str, Any]],
                                list[dict[str, str]],
                                dict[str, Any]]:
    cfg = data.cfg
    info_metrics: dict[str, Any] = {
        "n_missing_enzyme_steps": len(pending),
        "n_selected_steps": 0,
        "n_skipped_steps": 0,
        "n_candidates_evaluated": 0,
        "n_candidates": 0,
        "by_claim_level": {level: 0 for level in CLAIM_LEVELS},
        "selection": ("rutas con más pasos presentes primero; luego pathway_id "
                      "y número de paso"),
        "truncated": False,
        "claim_rule": str(cfg.get("claim_rule") or "strict"),
        "by_candidate_kind": {"no_descrita": 0, "parcialmente_descrita": 0},
        "n_review_rows": 0,
    }
    if not cfg.get("include_candidates", True) or not pending:
        return [], [], info_metrics

    def order_key(item: tuple[PathwayStep, PathwayInfo]) -> tuple[Any, ...]:
        step, info = item
        return (-info.n_present, step.pathway_id, step.step)

    ordered = sorted(pending, key=order_key)
    limit = int(cfg.get("max_missing_steps") or 0)
    selected = ordered[:limit] if limit else ordered
    info_metrics["n_selected_steps"] = len(selected)
    info_metrics["n_skipped_steps"] = len(ordered) - len(selected)
    info_metrics["truncated"] = bool(limit and len(ordered) > limit)

    rows: list[dict[str, Any]] = []
    evaluated = 0
    excluded_by_claim = 0
    capped = 0
    cap = int(cfg.get("max_candidates_per_step") or 10)
    for step, info in selected:
        ctx = _step_context(data, step)
        seeds = _generate_candidates(data, info, ctx)
        step_rows: list[dict[str, Any]] = []
        for protein, seed in sorted(seeds.items()):
            candidate = _candidate_gene(data, protein)
            if candidate is None:
                continue
            evaluated += 1
            step_rows.append(_evaluate_candidate(data, info, ctx, step,
                                                 candidate, seed=seed))
        step_rows.sort(key=_candidate_order_key)
        if not cfg.get("include_rejected", False):
            before = len(step_rows)
            step_rows = [row for row in step_rows
                         if row["claim_level"] != "no_candidate"]
            excluded_by_claim += before - len(step_rows)
        if len(step_rows) > cap:
            capped += len(step_rows) - cap
        step_rows = step_rows[:cap]
        for row in step_rows:
            row.pop("_score", None)
        rows.extend(step_rows)

    rows.sort(key=lambda row: (row["pathway_id"], int(row["step"]),
                               _candidate_order_key(row)))
    info_metrics["n_candidates_evaluated"] = evaluated
    info_metrics["n_candidates"] = len(rows)
    info_metrics["max_candidates_per_step"] = cap
    info_metrics["n_candidates_capped"] = capped
    info_metrics["n_no_candidate_excluded"] = excluded_by_claim
    claim_weight = {"candidate": 100, "weak_candidate": 60,
                    "no_candidate": 0}
    review_rows: list[dict[str, str]] = []
    for row in rows:
        level = row["claim_level"]
        info_metrics["by_claim_level"][level] = (
            info_metrics["by_claim_level"].get(level, 0) + 1)
        kind = str(row.get("_kind") or "")
        info_metrics["by_candidate_kind"][kind] = (
            info_metrics["by_candidate_kind"].get(kind, 0) + 1)
        strong = list(row.get("_strong") or ())
        weak = list(row.get("_weak") or ())
        priority = (claim_weight.get(level, 0) + 10 * len(strong)
                    + (20 if kind == "no_descrita" else 0)
                    + float(row["score"]))
        review_rows.append({
            "genome": row["genome"],
            "pathway_id": row["pathway_id"],
            "step": row["step"],
            "ec": row["ec"],
            "candidate_gene": row["candidate_gene"],
            "candidate_protein": row["candidate_protein"],
            "candidate_kind": kind,
            "claim_level": level,
            "priority": _fmt(priority, 2),
            "strong_channels": ";".join(strong),
            "weak_channels": ";".join(weak),
            "seed": row.get("_seed", ""),
            "pool": row.get("_kind", ""),
            "missing": row["missing"],
            "recommendation": _recommendation(kind, level, strong, weak),
        })
    review_rows.sort(key=lambda row: (-float(row["priority"]),
                                      row["pathway_id"], int(row["step"]),
                                      row["candidate_protein"]))
    info_metrics["n_review_rows"] = len(review_rows)
    return rows, review_rows, info_metrics


# ---------------------------------------------------------------------------
# Resumen, avisos y contrato
# ---------------------------------------------------------------------------
def _count(rows: Sequence[Mapping[str, Any]], field_name: str,
           keys: Sequence[str]) -> dict[str, int]:
    counts = {key: 0 for key in keys}
    for row in rows:
        value = str(row.get(field_name) or "")
        if value in counts:
            counts[value] += 1
    return counts


def _warnings(data: AuditData, candidate_metrics: Mapping[str, Any]
              ) -> list[str]:
    warnings: list[str] = [
        "missing_enzyme = sin evidencia en la red anotada; NO prueba de "
        "ausencia de la enzima.",
        "missing_annotation ≠ ruta incompleta: puede ser solo un hueco de "
        "mapeo reacción→EC.",
        "Los candidatos (aunque sean candidate) no son función demostrada; "
        "son prioridades de validación.",
        "La segunda pasada no modifica la primera: una ruta incompleta sigue "
        "incompleta.",
    ]
    rule = str(data.cfg.get("claim_rule") or "strict")
    if rule == "strict":
        warnings.append(
            "claim_rule=strict: candidate exige >=2 grupos independientes y "
            "al menos un canal fuerte (dominios/homología/bolsillo/estructura/"
            "EC-reacción) distinto del canal-semilla; el resto queda "
            "weak_candidate (ver review_priority.tsv).")
    else:
        warnings.append(
            "claim_rule=two_groups: regla antigua (>=2 grupos = candidate); "
            "puede contar la semilla como confirmación; usar strict para "
            "revisión.")
    if not data.rhea2ec_loaded:
        warnings.append("Falta metabolism/tsv/rhea2ec.tsv: sin EC no se puede "
                        "mapear la anotación; los pasos quedan unknown.")
    if not data.participants_loaded:
        warnings.append("Falta metabolism/tsv/rhea_participants.tsv: no se "
                        "pueden comprobar transporte ni suministro por el medio.")
    if not data.chebi_loaded:
        warnings.append("Falta metabolism/tsv/chebiId_name.tsv: sin nombres de "
                        "metabolito no se cruza el medio (unknown honesto).")
    if not (data.ti_loaded or data.tc_loaded):
        warnings.append("Sin transport_inference ni transport_curated: no se "
                        "afirma ausencia de transporte (los pasos quedan unknown).")
    if not data.genes_loaded:
        warnings.append("Falta regulation/<genoma>/genes.tsv: no se puede "
                        "comprobar la anotación EC ni generar el pool de "
                        "candidatas.")
    if data.gene_evidence_loaded:
        warnings.append(
            f"Pool de no descritas: {len(data.described_genes)} identidades "
            "con GO funcional/proceso excluidas; en genomas sin product se "
            "admiten genes sin GO aunque tengan nombre (no y-ORF).")
    else:
        warnings.append(
            "Sin data/labels/gene_evidence/<genoma>.tsv: para genomas sin "
            "product se conserva la regla conservadora y-ORF; el pool puede "
            "quedarse corto.")
    if not data.domains_loaded:
        warnings.append("Sin domains.tsv (data/regulation/<g>/ o "
                        "out/channel_evidence/<g>/) para este genoma: canal "
                        "domains no comprobado (no cuenta para claim_level).")
    elif not data.expected_domains_loaded:
        warnings.append("Sin targets.tsv+refs.tsv ni "
                        "out/channel_evidence/expected_domains.tsv: el canal "
                        "domains no puede comprobar dominios esperados; se usa "
                        "presencia genérica declarada (fallback débil).")
    if not (data.diamond_loaded and data.rhea2uniprot_loaded):
        warnings.append("Sin tabla DIAMOND y/o rhea2uniprot_sprot: canal "
                        "homology no comprobado (no cuenta para claim_level).")
    else:
        warnings.append("homology exige umbrales (pident/qcov) y nivel "
                        "reacción/clase3 para contar como canal fuerte; "
                        "clase2 solo es contexto.")
    if not data.pockets_loaded:
        warnings.append("Sin pocket_catalog para este genoma: canales pocket y "
                        "structural_match no comprobados.")
    if not data.operon_loaded:
        warnings.append("Sin operones del genoma: canales operon_context y "
                        "ligand no comprobados.")
    if not data.om_loaded:
        warnings.append("Sin operon_metabolites: canal ligand no comprobado.")
    if data.ir_loaded:
        warnings.append("El cruce GenomeIR solo añade evidencia a pasos ya "
                        "presentes; no rellena pasos ausentes.")
    else:
        warnings.append("Sin out/genome_ir/<genoma>/ir_edges.tsv: sin cruce "
                        "gene_reaction (opcional, no falla).")
    if data.holo_loaded:
        warnings.append(
            f"holo_ligand_evidence leído ({data.holo_rows} filas, "
            f"{data.holo_with_ligand} con ligando) solo como diagnóstico: los "
            f"ligandos holo son de factores de transcripción, no de las "
            f"enzimas candidatas; no puntúa.")
    else:
        warnings.append("Sin holo_ligand_evidence para este genoma (opcional).")
    if candidate_metrics.get("truncated"):
        warnings.append(
            f"Segunda pasada truncada: {candidate_metrics['n_selected_steps']} "
            f"pasos evaluados de "
            f"{candidate_metrics['n_missing_enzyme_steps']} missing_enzyme "
            f"(max_missing_steps={data.cfg.get('max_missing_steps')}).")
    if candidate_metrics.get("n_candidates_capped"):
        warnings.append(
            f"max_candidates_per_step="
            f"{candidate_metrics.get('max_candidates_per_step')}: se "
            f"descartaron {candidate_metrics['n_candidates_capped']} "
            f"candidatas evaluadas además de las "
            f"{candidate_metrics.get('n_candidates')} publicadas; el "
            f"truncamiento se declara en summary.json.")
    if candidate_metrics.get("n_no_candidate_excluded"):
        warnings.append(
            f"include_rejected=False: {candidate_metrics['n_no_candidate_excluded']} "
            f"candidatas no_candidate no se publicaron (evaluadas y "
            f"contadas en summary.json).")
    if not data.cfg.get("include_candidates", True):
        warnings.append("include_candidates=False: segunda pasada omitida; la "
                        "tabla de candidatos queda solo con cabecera.")
    return warnings


def _summary(data: AuditData, pathway_rows: Sequence[Mapping[str, Any]],
             candidate_rows: Sequence[Mapping[str, Any]],
             candidate_metrics: Mapping[str, Any],
             warnings: Sequence[str]) -> dict[str, Any]:
    n_steps = len(pathway_rows)
    n_present = sum(1 for row in pathway_rows
                    if row.get("gap_type") == "enzyme_present")
    return {
        "module": MODULE_ID,
        "version": VERSION,
        "genome": data.genome,
        "options": dict(data.cfg),
        "n_pathways": len({row["pathway_id"] for row in pathway_rows}),
        "n_steps": n_steps,
        "n_present": n_present,
        "n_missing": n_steps - n_present,
        "by_status": _count(pathway_rows, "status", STATUSES),
        "by_gap_type": _count(pathway_rows, "gap_type", GAP_TYPES),
        "second_pass": {
            "include_candidates": bool(data.cfg.get("include_candidates", True)),
            "claim_rule": str(data.cfg.get("claim_rule") or "strict"),
            "by_candidate_kind": dict(candidate_metrics.get(
                "by_candidate_kind", {})),
            "n_review_rows": candidate_metrics.get("n_review_rows", 0),
            "n_missing_enzyme_steps": candidate_metrics.get(
                "n_missing_enzyme_steps", 0),
            "n_selected_steps": candidate_metrics.get("n_selected_steps", 0),
            "n_skipped_steps": candidate_metrics.get("n_skipped_steps", 0),
            "n_candidates_evaluated": candidate_metrics.get(
                "n_candidates_evaluated", 0),
            "n_candidates": len(candidate_rows),
            "by_claim_level": _count(candidate_rows, "claim_level",
                                     CLAIM_LEVELS),
            "selection": candidate_metrics.get("selection", ""),
            "truncated": bool(candidate_metrics.get("truncated", False)),
            "max_candidates_per_step": candidate_metrics.get(
                "max_candidates_per_step", 0),
            "n_candidates_capped": candidate_metrics.get(
                "n_candidates_capped", 0),
            "n_no_candidate_excluded": candidate_metrics.get(
                "n_no_candidate_excluded", 0),
            "channels_not_checked": [
                channel for channel, loaded in (
                    ("domains", data.domains_loaded),
                    ("homology", data.diamond_loaded and data.rhea2uniprot_loaded),
                    ("pocket", data.pockets_loaded),
                    ("structural_match", data.pockets_loaded),
                    ("operon_context", data.operon_loaded),
                    ("ligand", data.om_loaded),
                    ("synteny", bool(data.position)),
                    ("sequence", data.proteins_loaded),
                ) if not loaded],
        },
        "inputs": {
            "kegg_reactions": str(KEGG_REACTIONS),
            "metabolic_edges": f"metabolic_edges/{data.genome}/reaction_metabolite.tsv",
            "rhea2ec": data.rhea2ec_loaded,
            "rhea_participants": data.participants_loaded,
            "chebi_names": data.chebi_loaded,
            "transport_inference": data.ti_loaded,
            "transport_curated": data.tc_loaded,
            "boundaries": data.boundaries_loaded,
            "genes": data.genes_loaded,
            "gene_evidence_go": data.gene_evidence_loaded,
            "proteins": data.proteins_loaded,
            "operons": data.operon_loaded,
            "operon_metabolites": data.om_loaded,
            "diamond_swissprot": data.diamond_loaded,
            "rhea2uniprot_sprot": data.rhea2uniprot_loaded,
            "domains": data.domains_loaded,
            "expected_domains": data.expected_domains_loaded,
            "channel_evidence_dir": "out/channel_evidence/<genoma>/",
            "pocket_catalog": data.pockets_loaded,
            "genome_ir": data.ir_loaded,
            "holo_ligand_evidence": data.holo_loaded,
        },
        "outputs": ["pathway_completeness.tsv",
                    "missing_enzyme_candidates.tsv",
                    "review_priority.tsv",
                    "summary.json"],
        "limits": list(LIMITS),
        "warnings": list(warnings),
    }


def _validate_genome(genome: Any) -> tuple[str, str | None]:
    if not isinstance(genome, str):
        return "", "El genoma debe ser un identificador de texto."
    gid = genome.strip()
    if not gid:
        return "", ("Selecciona un genoma (identificador vacío o no válido).")
    if (".." in gid or "/" in gid or "\\" in gid
            or _GENOME_RE.match(gid) is None):
        return "", f"Nombre de genoma no válido: {genome!r}."
    return gid, None


@credit("SRC:kegg", "SRC:rhea", "SRC:uniprot",
        role="rutas, reacciones, EC y accesiones")
@credit("SRC:chebi", "SRC:diamond", role="nombres de metabolito y homología")
@credit("SRC:p2rank", "SRC:foldseek", role="bolsillos y similitud estructural")
def _run(ctx: RunContext, genome: Any = None) -> ModuleResult:
    """Audita la completitud metabólica de un genoma y genera candidatas."""
    gid, error = _validate_genome(genome)
    if error:
        return ModuleResult(MODULE_ID, False, error=error)
    try:
        cfg = _read_options(ctx.config)
    except ValueError as exc:
        return ModuleResult(MODULE_ID, False,
                            error=f"Opciones no válidas: {exc}")
    data_root = Path(ctx.data_root)
    out_root = Path(ctx.out_root)
    kegg_path = data_root / KEGG_REACTIONS
    edges_path = _out_input(data_root, out_root, "metabolic_edges", gid,
                            "reaction_metabolite.tsv")
    if not kegg_path.is_file():
        return ModuleResult(
            MODULE_ID, False,
            error="Falta data/kegg/pathway_reactions.tsv (mapa de reacciones "
                  "de ruta).")
    if not edges_path.is_file():
        return ModuleResult(
            MODULE_ID, False,
            error=f"Falta out/metabolic_edges/{gid}/reaction_metabolite.tsv "
                  f"(red metabólica anotada del genoma).")
    try:
        data = _load_audit_data(data_root, out_root, gid, cfg)
        pathway_rows, _infos, pending = _audit_pathways(data)
        candidate_rows, review_rows, candidate_metrics = _audit_candidates(
            data, pending)
        warnings = _warnings(data, candidate_metrics)
        summary = _summary(data, pathway_rows, candidate_rows,
                           candidate_metrics, warnings)
        outdir = out_root / MODULE_ID / gid
        outdir.mkdir(parents=True, exist_ok=True)
        pathway_path = outdir / "pathway_completeness.tsv"
        candidates_path = outdir / "missing_enzyme_candidates.tsv"
        review_path = outdir / "review_priority.tsv"
        summary_path = outdir / "summary.json"
        _write_tsv(pathway_path, PATHWAY_COLUMNS, pathway_rows)
        _write_tsv(candidates_path, CANDIDATE_COLUMNS, candidate_rows)
        _write_tsv(review_path, REVIEW_COLUMNS, review_rows)
        summary_path.write_text(
            json.dumps(summary, ensure_ascii=False, indent=2) + "\n",
            encoding="utf-8")
    except (OSError, ValueError) as exc:
        return ModuleResult(MODULE_ID, False,
                            error=f"No se pudo auditar {gid}: {exc}")
    ctx.results[MODULE_ID] = [pathway_path, candidates_path, review_path,
                              summary_path]
    n_steps = len(pathway_rows)
    n_present = sum(1 for row in pathway_rows
                    if row["gap_type"] == "enzyme_present")
    metrics = {
        "n_pathways": summary["n_pathways"],
        "n_steps": n_steps,
        "n_present": n_present,
        "n_missing": n_steps - n_present,
        "by_status": summary["by_status"],
        "by_gap_type": summary["by_gap_type"],
        "n_candidates": len(candidate_rows),
        "by_claim_level": _count(candidate_rows, "claim_level", CLAIM_LEVELS),
        "by_candidate_kind": dict(candidate_metrics["by_candidate_kind"]),
        "claim_rule": candidate_metrics["claim_rule"],
        "n_review_rows": candidate_metrics["n_review_rows"],
        "n_missing_enzyme_steps": candidate_metrics["n_missing_enzyme_steps"],
        "n_selected_steps": candidate_metrics["n_selected_steps"],
        "n_skipped_steps": candidate_metrics["n_skipped_steps"],
        "n_candidates_evaluated": candidate_metrics["n_candidates_evaluated"],
        "max_candidates_per_step": candidate_metrics.get(
            "max_candidates_per_step", 0),
        "n_candidates_capped": candidate_metrics.get(
            "n_candidates_capped", 0),
        "truncated": bool(candidate_metrics["truncated"]),
    }
    return ModuleResult(
        MODULE_ID, True,
        outputs={"pathway_completeness": pathway_path,
                 "missing_enzyme_candidates": candidates_path,
                 "review_priority": review_path,
                 "summary": summary_path},
        metrics=metrics,
        warnings=warnings,
    )


def _status(data_root: Path) -> ModuleStatus:
    root = Path(data_root)
    reasons: list[str] = []
    kegg = root / KEGG_REACTIONS
    if not kegg.is_file():
        reasons.append("Falta data/kegg/pathway_reactions.tsv.")
    out_roots = [root.parent / "out", root / "out"]
    genomes: list[str] = []
    for out_root in out_roots:
        base = out_root / "metabolic_edges"
        if not base.is_dir():
            continue
        genomes.extend(sorted(path.parent.name for path in
                              base.glob("*/reaction_metabolite.tsv")
                              if path.is_file()))
    genomes = sorted(set(genomes))
    if not genomes:
        reasons.append("Falta out/metabolic_edges/<genoma>/"
                       "reaction_metabolite.tsv (ejecuta antes metabolic_edges).")
    detail = {"kegg": str(kegg), "n_genomes": len(genomes),
              "genomes": genomes[:10]}
    if reasons:
        return ModuleStatus(False, tuple(reasons), detail)
    return ModuleStatus(True, detail=detail)


def _selftest() -> str:
    """Autoprueba rápida con datos sintéticos en un directorio temporal."""
    import tempfile

    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        data_root = root / "data"
        out_root = root / "out"
        for path, text in (
            (data_root / KEGG_REACTIONS,
             "pathway_id\tpathway_name\trhea\n"
             "mapX\tRuta X\tRHEA:1\n"),
            (data_root / RHEA2EC,
             "RHEA_ID\tDIRECTION\tMASTER_ID\tID\n"
             "1\tUN\t1\t1.1.1.1\n"),
            (data_root / RHEA_PARTICIPANTS,
             "# RHEA_ID\tDIRECTION_TYPE\tROLE\tCHEBI_ID\tTRANSPORT\tMASTER_ID\n"
             "1\tUN\tproducts\tCHEBI:1\ttrue\t1\n"),
            (data_root / CHEBI_NAMES, "CHEBI:1\tmetabolito X\n"),
            (data_root / "regulation" / "g1" / "genes.tsv",
             "genome\tcontig\tstart\tend\tstrand\tgene_id\tlocus_tag\t"
             "gene_name\tproduct\tec\n"
             "g1\tc\t1\t300\t+\tP1\tb0001\tenz\tproteína hipotética\t\n"),
            (data_root / "regulation" / "g1" / "proteins.faa",
             ">P1\n" + "M" * 300 + "\n"),
            (out_root / "metabolic_edges" / "g1"
             / "reaction_metabolite.tsv",
             "genome\tgene\tprotein_id\tec\trhea_id\n"
             "g1\tenz\tP1\t1.1.1.1\tRHEA:1\n"),
            (out_root / "transport_inference" / "g1"
             / "transport_inference.tsv",
             "genome\tgene\tprotein_id\tmetabolite\tdirection\n"),
        ):
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(text, encoding="utf-8")
        module = MODULE
        ctx = RunContext(data_root, out_root, module.config({}),
                         log=lambda _message: None)
        result = _run(ctx, "g1")
        assert result.ok, result.error
        assert result.metrics["n_steps"] == 1
        assert result.metrics["n_present"] == 1
        assert result.outputs["pathway_completeness"].is_file()
        assert result.outputs["missing_enzyme_candidates"].is_file()
        assert result.outputs["review_priority"].is_file()
        assert result.outputs["summary"].is_file()
        review_header = result.outputs["review_priority"].read_text(
            encoding="utf-8").splitlines()[0].split("\t")
        assert tuple(review_header) == REVIEW_COLUMNS
        header = result.outputs["pathway_completeness"].read_text(
            encoding="utf-8").splitlines()[0].split("\t")
        assert tuple(header) == PATHWAY_COLUMNS
        self_check = _run(ctx, "../fuera")
        assert not self_check.ok
    return ("KEGG + Rhea + participantes + red + genes OK; contrato y "
            "columnas válidas; genoma inválido rechazado (sin red, datos "
            "sintéticos).")


def _estimate(config: Mapping[str, Any] | None = None) -> str:
    cfg = dict(OPTION_DEFAULTS)
    try:
        cfg.update(_read_options(config))
    except ValueError:
        pass
    limit = cfg.get("max_missing_steps") or "sin límite"
    return (f"~10–20 s por genoma (solo tablas; 2ª pasada acotada a {limit} "
            f"pasos ausentes)")


MODULE = Module(
    id=MODULE_ID,
    name="Completitud metabólica",
    summary="Audita paso a paso rutas metabólicas: distingue enzima presente, "
            "hueco de anotación, enzima no detectada, transporte y suministro "
            "del medio; propone proteínas no descritas como candidatas con "
            "evidencia multicanal, sin cerrar rutas.",
    order=93,
    category="metabolismo",
    scope="species",
    modes=("species",),
    version=VERSION,
    experimental=True,
    consumes=("metabolic_edges", "transport_inference", "genes", "operons",
              "operon_genes", "rhea_panel", "pocket_catalog",
              "holo_ligand_evidence"),
    produces=("pathway_completeness", "missing_enzyme_candidates"),
    deliverable="pathway_completeness",
    docs="modules/metabolic_completeness_audit/README.md",
    input_kind="genome",
    run_label="Auditar completitud metabólica",
    options=(
        Option("max_missing_steps",
               "Máximo de pasos ausentes en la 2ª pasada (0 = sin límite)",
               "int", 300, min=0, max=100000,
               help="Limita cuántos pasos missing_enzyme entran a la búsqueda "
                    "de candidatas; no limita la tabla principal."),
        Option("max_candidates_per_step", "Máximo de candidatas por paso",
               "int", 10, min=1, max=100,
               help="Corta la lista ordenada por score de cada paso ausente."),
        Option("include_candidates", "Buscar candidatas (2ª pasada)", "bool",
               True,
               help="Si se desactiva, la tabla de candidatas queda solo con "
                    "cabecera; la primera pasada no cambia."),
        Option("include_rejected", "Incluir candidatas descartadas", "bool",
               False,
               help="Escribe también las filas no_candidate (0 canales)."),
        Option("neighbor_genes", "Genes vecinos por ancla", "int", 5,
               min=1, max=50, advanced=True,
               help="Ventana de sintenía alrededor de una enzima presente."),
        Option("use_homology_table", "Usar homología DIAMOND/Swiss-Prot",
               "bool", True, advanced=True,
               help="Cruza diamond_swissprot.tsv con rhea2uniprot_sprot.tsv; "
                    "no ejecuta DIAMOND."),
        Option("claim_rule", "Regla de claim para candidatas", "select",
               "strict", choices=("strict", "two_groups"),
               help="strict: candidate exige >=2 grupos y un canal fuerte no "
                    "derivado de la semilla (recomendado). two_groups: regla "
                    "anterior (>=2 grupos = candidate)."),
    ),
    run_fn=_run,
    selftest_fn=_selftest,
    status_fn=_status,
    estimate_fn=_estimate,
)
