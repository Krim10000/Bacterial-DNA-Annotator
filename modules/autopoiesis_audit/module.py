"""Auditoría de autopoiesis por subsistemas.

En la formulación de Maturana, Varela y Uribe (1974) un sistema autopoiético es
una **red de procesos** que produce continuamente los componentes que la
constituyen y mantiene un límite frente al entorno. La autopoiesis es una
propiedad de la red, no de una lista de genes: por eso este módulo **no calcula
un score único** ni declara «autopoiético / no autopoiético».

Qué hace
--------
Audita seis subsistemas por separado y publica, por componente, el estado y la
evidencia disponible:

``precursor_metabolism``
    biosíntesis de aminoácidos, nucleótidos, cofactores y precursores centrales.
``energy_redox``
    glucólisis, TCA, anaplerosis, cadena respiratoria, quinonas, glutatión.
``membrane_transport``
    lípidos/pared/LPS/amino azúcares y maquinaria de transporte.
``information``
    replicación, transcripción, traducción/ribosoma, aminoacil-tRNA, plegamiento.
``regulation_homeostasis``
    regulación transcripcional, transducción de señal, estrés, metales.
``repair_replication``
    reparación de ADN, recombinación y división celular.

Estados permitidos (solo estos cuatro)
--------------------------------------
``self_maintaining``
    los componentes auditables del subsistema están presentes en la anotación.
``partial``
    hay componentes presentes y ausentes; no se cierra con lo auditado.
``requires_environment``
    hay evidencia local de suministro desde el entorno (transporte/medio).
``unknown``
    no hay datos suficientes para decidir; **la ausencia no está demostrada**.

Reglas de honestidad
--------------------
- La ausencia de anotación no demuestra ausencia de función: se reporta
  ``unknown``/``partial``, nunca «no autopoiético».
- Ser auxótrofo, simbionte o parásito no implica «no autopoiético»: cambia qué
  componentes sostiene la red con lo que fabrica y qué importa del entorno.
- ``requires_environment`` exige una condición/medio declarado y evidencia de
  suministro; sin medio no se puede afirmar que el entorno cubra una ausencia.
- Los estados de los componentes son límites de evidencia, no veredictos.
- ``self_maintaining`` significa «los componentes auditables están anotados»,
  no «la bacteria está viva» ni «el subsistema funciona».

Salidas
-------
``out/autopoiesis_audit/<genoma>/autopoiesis_subsystems.tsv``
``out/autopoiesis_audit/<genoma>/autopoiesis_summary.tsv``
``out/autopoiesis_audit/<genoma>/summary.json``

El módulo solo lee tablas locales: no usa red, subprocess ni bases externas.
"""
from __future__ import annotations

import csv
import json
import re
import tempfile
import unicodedata
from collections import Counter, defaultdict
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Iterable, Mapping

from modules.base import Module, ModuleResult, ModuleStatus, Option, RunContext
from modules.credits import credit

MODULE_ID = "autopoiesis_audit"
VERSION = "0.1.0"
DELIVERABLE = "autopoiesis_subsystems"

SUBSYSTEMS: tuple[str, ...] = (
    "precursor_metabolism",
    "energy_redox",
    "membrane_transport",
    "information",
    "regulation_homeostasis",
    "repair_replication",
)
STATUSES: tuple[str, ...] = (
    "self_maintaining",
    "partial",
    "requires_environment",
    "unknown",
)

SUBSYSTEM_COLUMNS: tuple[str, ...] = (
    "genome", "subsystem", "component", "status", "missing", "evidence",
)
SUMMARY_COLUMNS: tuple[str, ...] = (
    "genome", "subsystem", "n_components", "n_present", "n_missing",
    "status", "notes",
)
OUTPUT_SUBSYSTEMS = "autopoiesis_subsystems.tsv"
OUTPUT_SUMMARY = "autopoiesis_summary.tsv"
OUTPUT_JSON = "summary.json"

#: Tope de longitud por celda de evidencia/missing (el contrato pide <=300).
MAX_CELL = 300
GENOME_RE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9_.-]{0,127}$")

#: Rutas de energía/redox por identificador de mapa KEGG.
ENERGY_MAPS = frozenset({
    "map00010", "map00020", "map00030", "map00620",
    "map00190", "map00130", "map00480", "map00630",
})
ENVELOPE_NAME_RE = re.compile(
    r"(?i)lipopolysaccharide|peptidoglycan|lipid|membrane|teichoic|"
    r"amino sugar")

#: Nombres normalizados que NO acreditan suministro del entorno por sí solos:
#: son co-sustratos universales (agua, protones, iones, cofactores de
#: transferencia) y aparecerían en casi cualquier reacción. Se excluyen tanto
#: del nombre del target como de los participantes de una Rhea.
IGNORE_ENV_PARTICIPANTS = frozenset({
    "water", "proton", "hydrogen", "oxygen", "carbondioxide", "hydron",
    "h2o", "h", "o2", "co2", "ammonium", "ammonia", "phosphate",
    "diphosphate", "sulfate", "atp", "adp", "amp", "gtp", "gdp", "nad",
    "nadh", "nadp", "nadph", "coa", "coenzymea", "fad", "fadh2", "fmn",
    "iron", "sodium", "potassium", "chloride", "magnesium", "calcium",
    "manganese", "zinc", "copper",
})

#: Familias génicas de respaldo (documentadas en el README). Solo se usan si
#: no hay anotación GO disponible o ``include_go=false``.
FAMILIES: dict[str, tuple[str, ...]] = {
    "dna_replication": (
        "dnaA", "dnaB", "dnaE", "dnaG", "dnaN", "dnaQ", "polA", "gyrA",
        "gyrB", "topA", "ligA", "ssb", "priA",
    ),
    "rna_transcription": (
        "rpoA", "rpoB", "rpoC", "rpoD", "rho", "nusA", "nusG", "rpoS",
        "rpoH",
    ),
    "translation_ribosome": (
        "tsf", "tufA", "tufB", "fusA", "infA", "infB", "infC",
    ),
    "trna_aminoacylation": (
        "alaS", "argS", "asnS", "aspS", "cysS", "glnS", "gluS", "glyS",
        "hisS", "ileS", "leuS", "lysS", "metG", "pheS", "pheT", "proS",
        "serS", "thrS", "trpS", "tyrS", "valS",
    ),
    "protein_folding": (
        "groEL", "groES", "dnaK", "dnaJ", "grpE", "clpB", "htpG", "tig",
        "ibpA", "ibpB",
    ),
    "transcriptional_regulation": (),
    "signal_transduction": (
        "envZ", "ompR", "phoR", "phoB", "cheA", "cheY", "cheB", "cheW",
        "cpxA", "cpxR", "kdpD", "kdpE", "comP", "comA", "spo0A", "degS",
        "degU", "resD", "resE", "liaS", "liaR",
    ),
    "stress_response": (
        "rpoS", "rpoH", "rpoE", "sigB", "sigE", "oxyR", "soxR", "soxS",
        "perR", "ohrR", "spx", "katE", "ahpC", "trxA", "trxB", "gor",
    ),
    "metal_homeostasis": (
        "fur", "zur", "mntR", "mntH", "copA", "zntA", "znuA", "feoA",
        "feoB", "entA", "entB", "fepA", "tonB", "exbB", "exbD",
    ),
    "dna_repair": (
        "recA", "recB", "recC", "recD", "ruvA", "ruvB", "ruvC", "mutS",
        "mutL", "mutH", "mutY", "uvrA", "uvrB", "uvrC", "ada", "alkA",
        "alkB", "nth", "xth", "fpg", "mutM", "mutT", "ung",
    ),
    "recombination": (
        "recA", "recB", "recC", "recD", "recF", "recG", "recJ", "recN",
        "recO", "recQ", "recR", "ruvA", "ruvB", "ruvC", "ssb",
    ),
    "cell_division": (
        "ftsZ", "ftsA", "ftsI", "ftsW", "ftsQ", "ftsL", "ftsK", "minC",
        "minD", "minE", "zipA", "sepF", "divIVA", "divIB", "divIC", "ezrA",
        "mreB", "mreC", "mreD",
    ),
}

#: Umbral mínimo de familias presentes para ``self_maintaining``. Aproxima el
#: 60 % de la familia documentada; se declara explícito para que sea auditable.
FAMILY_MIN: dict[str, int] = {
    "dna_replication": 8,
    "rna_transcription": 6,
    "translation_ribosome": 8,
    "trna_aminoacylation": 12,
    "protein_folding": 5,
    "transcriptional_regulation": 20,
    "signal_transduction": 8,
    "stress_response": 7,
    "metal_homeostasis": 6,
    "dna_repair": 10,
    "recombination": 8,
    "cell_division": 8,
}

#: Regex de respaldo para genes ribosomales (rps/rpl/rpm) además de la lista
#: explícita de ``translation_ribosome``.
RIBOSOMAL_RE = re.compile(r"^rp[sml][a-z]", re.IGNORECASE)


@dataclass(frozen=True)
class EvidenceComponent:
    """Componente evaluado con GO y, como respaldo, con familias génicas."""

    subsystem: str
    component: str
    go_terms: tuple[str, ...]
    min_go: int
    families: tuple[str, ...]
    min_family: int
    tf_candidates: bool = False


#: Catálogo curado de componentes de información/regulación/reparación.
#: Cambiarlo es cambiar la definición operativa del módulo: está documentado en
#: el README y debe actualizarse allí.
EVIDENCE_COMPONENTS: tuple[EvidenceComponent, ...] = (
    EvidenceComponent(
        "information", "dna_replication",
        ("GO:0006260", "GO:0006270"), 10,
        FAMILIES["dna_replication"], FAMILY_MIN["dna_replication"]),
    EvidenceComponent(
        "information", "rna_transcription",
        ("GO:0006351", "GO:0003899"), 10,
        FAMILIES["rna_transcription"], FAMILY_MIN["rna_transcription"]),
    EvidenceComponent(
        "information", "translation_ribosome",
        ("GO:0006412", "GO:0005840"), 10,
        FAMILIES["translation_ribosome"], FAMILY_MIN["translation_ribosome"]),
    EvidenceComponent(
        "information", "trna_aminoacylation",
        ("GO:0006418", "GO:0004812"), 3,
        FAMILIES["trna_aminoacylation"],
        FAMILY_MIN["trna_aminoacylation"]),
    EvidenceComponent(
        "information", "protein_folding",
        ("GO:0006457", "GO:0051082"), 5,
        FAMILIES["protein_folding"], FAMILY_MIN["protein_folding"]),
    EvidenceComponent(
        "regulation_homeostasis", "transcriptional_regulation",
        ("GO:0006355", "GO:0003700"), 20,
        FAMILIES["transcriptional_regulation"],
        FAMILY_MIN["transcriptional_regulation"], tf_candidates=True),
    EvidenceComponent(
        "regulation_homeostasis", "signal_transduction",
        ("GO:0007165", "GO:0000155", "GO:0000160"), 10,
        FAMILIES["signal_transduction"], FAMILY_MIN["signal_transduction"]),
    EvidenceComponent(
        "regulation_homeostasis", "stress_response",
        ("GO:0006950", "GO:0006979"), 8,
        FAMILIES["stress_response"], FAMILY_MIN["stress_response"]),
    EvidenceComponent(
        "regulation_homeostasis", "metal_homeostasis",
        ("GO:0010038", "GO:0006826", "GO:0030001"), 4,
        FAMILIES["metal_homeostasis"], FAMILY_MIN["metal_homeostasis"]),
    EvidenceComponent(
        "repair_replication", "dna_repair",
        ("GO:0006281", "GO:0006302"), 10,
        FAMILIES["dna_repair"], FAMILY_MIN["dna_repair"]),
    EvidenceComponent(
        "repair_replication", "recombination",
        ("GO:0006310", "GO:0006312"), 8,
        FAMILIES["recombination"], FAMILY_MIN["recombination"]),
    EvidenceComponent(
        "repair_replication", "cell_division",
        ("GO:0051301", "GO:0000910"), 5,
        FAMILIES["cell_division"], FAMILY_MIN["cell_division"]),
)

#: Reglas de diseño que se publican también en ``summary.json``.
RULES: tuple[str, ...] = (
    "La autopoiesis se audita por subsistemas: no se colapsa en un score único.",
    "No se declara autopoiesis global sin medio/condición experimental validada.",
    "La ausencia de anotación no demuestra ausencia de función: se reporta "
    "unknown/partial.",
    "Ser auxótrofo, simbionte o parásito no implica «no autopoiético»: la red "
    "puede sostener componentes con lo que importa del entorno.",
    "requires_environment exige evidencia local de suministro (transporte "
    "inferido/curado o medio declarado).",
)

LIMITATIONS: tuple[str, ...] = (
    "Audita componentes anotados; no demuestra que el subsistema funcione "
    "in vivo.",
    "GO es evidencia de anotación, no de actividad; su ausencia no es "
    "ausencia.",
    "Las familias génicas de respaldo son una heurística por nombre/producto, "
    "no una prueba.",
    "No hay medio experimental por genoma: boundaries.json es el medio del "
    "proyecto.",
    "self_maintaining significa «los componentes auditables están anotados», "
    "no «la bacteria está viva».",
)

BASE_WARNINGS: tuple[str, ...] = (
    "No se declara autopoiesis global: falta medio/condición experimental "
    "validada.",
    "No se usa un score único ni una suma ponderada: cada subsistema y "
    "componente se evalúa por separado.",
    "La ausencia de anotación no prueba ausencia de función: unknown/partial "
    "son límites de evidencia, no negaciones.",
)


# ---------------------------------------------------------------------------
# Utilidades de lectura y formato
# ---------------------------------------------------------------------------
def _text(value: Any) -> str:
    if value is None:
        return ""
    return str(value).strip()


def _first(row: Mapping[str, Any], *keys: str) -> str:
    """Primer valor no vacío de ``row``; tolera cabeceras con otro caso."""
    for key in keys:
        value = row.get(key)
        if value is not None:
            text = str(value).strip()
            if text:
                return text
    lowered = {str(k).strip().casefold(): v for k, v in row.items()}
    for key in keys:
        value = lowered.get(key.strip().casefold())
        if value is not None:
            text = str(value).strip()
            if text:
                return text
    return ""


def _iter_tsv(path: Path | None) -> Iterable[dict[str, str]]:
    """Itera un TSV con cabecera; si no existe, no produce filas."""
    if path is None or not Path(path).is_file():
        return
    try:
        with Path(path).open(encoding="utf-8-sig", errors="replace",
                             newline="") as fh:
            reader = csv.DictReader(fh, delimiter="\t")
            for row in reader:
                yield {str(k): v for k, v in row.items()}
    except OSError:
        return


def _read_tsv(path: Path | None) -> list[dict[str, str]]:
    return list(_iter_tsv(path))


def _read_json(path: Path | None) -> dict[str, Any]:
    if path is None or not Path(path).is_file():
        return {}
    try:
        data = json.loads(Path(path).read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return {}
    return data if isinstance(data, dict) else {}


def _write_tsv(path: Path, columns: Iterable[str],
               rows: Iterable[Mapping[str, Any]]) -> None:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(columns), delimiter="\t",
                                lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({column: row.get(column, "") for column in columns})


def _clip(value: Any, limit: int = MAX_CELL) -> str:
    """Texto de una celda: sin tabs/saltos y con tope de longitud."""
    text = re.sub(r"[\t\r\n]+", " ", str(value or ""))
    text = re.sub(r"\s+", " ", text).strip()
    if len(text) > limit:
        text = text[: max(0, limit - 3)].rstrip() + "..."
    return text


def _clean_value(value: Any) -> str:
    text = re.sub(r"[\t\r\n]+", " ", _text(value))
    return text.replace(";", ",")


def _pairs(items: Iterable[tuple[str, Any]]) -> str:
    """Pares ``clave=valor`` separados por ``;``, recortados a ``MAX_CELL``."""
    parts: list[str] = []
    for key, value in items:
        key_text = _clean_value(key)
        value_text = _clean_value(value)
        if not key_text or not value_text:
            continue
        pair = f"{key_text}={value_text}"
        candidate = ";".join([*parts, pair])
        if len(candidate) > MAX_CELL and parts:
            break
        parts.append(pair)
    return _clip(";".join(parts))


def _display(path: Path | None, project_root: Path) -> str:
    """Ruta legible: relativa al proyecto cuando sea posible."""
    if path is None:
        return ""
    try:
        return str(Path(path).resolve().relative_to(Path(project_root).resolve()))
    except (OSError, ValueError):
        return str(path)


def _safe_genome(genome: Any) -> str:
    value = _text(genome)
    if not value:
        raise ValueError("Nombre de genoma vacío.")
    if (not GENOME_RE.match(value) or ".." in value
            or "/" in value or "\\" in value):
        raise ValueError(f"Nombre de genoma no válido: {value!r}")
    return value


def _strip_transcribed(gene_id: str) -> str:
    suffix = "_transcribed"
    text = _text(gene_id)
    return text[: -len(suffix)] if text.endswith(suffix) else text


def _split_list(value: Any) -> tuple[str, ...]:
    text = _text(value)
    if not text:
        return ()
    return tuple(part for part in re.split(r"[;,\s]+", text) if part)


def _norm_rhea(value: Any) -> str:
    text = _text(value)
    if not text:
        return ""
    if text.isdigit():  # atajo para tablas con el id desnudo (participantes)
        return f"RHEA:{text}"
    text = text.upper()
    match = re.search(r"(\d+)", text)
    return f"RHEA:{match.group(1)}" if match else text


def _norm_ec(value: Any) -> str:
    text = _text(value)
    return text if re.fullmatch(r"\d+\.\d+\.\d+\.\d+", text) else ""


def _norm_name(value: Any) -> str:
    """Minúsculas, sin acentos, espacios ni puntuación (para comparar nombres)."""
    text = unicodedata.normalize(
        "NFKD", _text(value)).encode("ascii", "ignore").decode("ascii")
    return re.sub(r"[^a-z0-9]+", "", text.casefold())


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


def _normalize_config(config: Mapping[str, Any] | None) -> dict[str, Any]:
    raw = dict(config or {})
    unknown = sorted(set(raw) - {"include_go", "include_environment",
                                 "max_components"})
    if unknown:
        raise ValueError(f"opciones desconocidas: {unknown}")
    include_go = _strict_bool("include_go", raw.get("include_go", True))
    include_environment = _strict_bool(
        "include_environment", raw.get("include_environment", True))
    try:
        max_components = int(raw.get("max_components", 0) or 0)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"max_components no es entero: {exc}") from exc
    if not 0 <= max_components <= 10000:
        raise ValueError("max_components debe estar entre 0 y 10000.")
    return {
        "include_go": include_go,
        "include_environment": include_environment,
        "max_components": max_components,
    }


def _project_root(data_root: Path) -> Path:
    root = Path(data_root)
    return root.parent if root.name == "data" else root


def _artifact_roots(data_root: Path, out_root: Path) -> list[Path]:
    """Raíces donde leer tablas derivadas: ``<proyecto>/out`` y ``out_root``."""
    roots = [_project_root(data_root) / "out", Path(out_root)]
    unique: list[Path] = []
    for root in roots:
        if root not in unique:
            unique.append(root)
    return unique


# ---------------------------------------------------------------------------
# Modelo de datos interno
# ---------------------------------------------------------------------------
@dataclass(frozen=True)
class Unit:
    """Unidad auditable de una ruta metabólica (target curado o reacción)."""

    kind: str                      # "target" | "reaction"
    name: str
    rheas: tuple[str, ...] = ()
    ecs: tuple[str, ...] = ()
    known_exception: str = ""
    transport: str = ""
    tier: str = ""

    @property
    def checkable(self) -> bool:
        return bool(self.rheas or self.ecs)


@dataclass
class Environment:
    """Suministro del entorno declarado por tablas locales."""

    enabled: bool = False
    names: tuple[str, ...] = ()
    name_set: frozenset[str] = frozenset()
    medium: tuple[str, ...] = ()
    sources: tuple[str, ...] = ()
    condition: str = "no_declarado"
    condition_declared: bool = False
    condition_file: str = ""
    #: ``rhea -> ((nombre_completo_normalizado, tokens_normalizados), ...)``.
    participants: dict[str, tuple[tuple[str, tuple[str, ...]], ...]] = field(
        default_factory=dict)
    warnings: tuple[str, ...] = ()


# ---------------------------------------------------------------------------
# Inventario de fuentes
# ---------------------------------------------------------------------------
def _collect_sources(data_root: Path, out_root: Path,
                     genome: str) -> dict[str, Path | None]:
    """Localiza las fuentes locales; ``None`` cuando no existen."""
    data = Path(data_root)
    artifact_roots = _artifact_roots(data_root, out_root)

    def in_data(relative: str) -> Path | None:
        path = data / relative
        return path if path.is_file() else None

    def in_out(relative: str) -> Path | None:
        for root in artifact_roots:
            path = Path(root) / relative
            if path.is_file():
                return path
        return None

    return {
        "genes": in_data(f"regulation/{genome}/genes.tsv"),
        "metabolic_edges": in_out(
            f"metabolic_edges/{genome}/reaction_metabolite.tsv"),
        "transport_inference": in_out(
            f"transport_inference/{genome}/transport_inference.tsv"),
        "regulatory_network": in_out(
            f"regulatory_network/{genome}/edges.tsv"),
        "essential_pathways": in_data(
            "metabolism/essential/essential_pathways.tsv"),
        "essential_targets": in_data(
            "metabolism/essential/essential_priority_targets.tsv"),
        "essential_exceptions": in_data(
            "metabolism/essential/essential_exceptions.tsv"),
        "kegg_pathway_reactions": in_data("kegg/pathway_reactions.tsv"),
        "gene_evidence": in_data(f"labels/gene_evidence/{genome}.tsv"),
        "transport_curated": in_data("metabolism/transport_curated.tsv"),
        "boundaries": in_data("metabolism/boundaries.json"),
        "tf_candidates": in_data(f"tf_candidates/{genome}/tf_candidates.tsv"),
        "membrane": in_data(f"membrane/{genome}.tsv"),
        "rhea_participants": in_data(
            "metabolism/tsv/rhea_participants.tsv"),
        "chebi_names": in_data("metabolism/tsv/chebiId_name.tsv"),
    }


def _sources_display(paths: Mapping[str, Path | None],
                     project_root: Path) -> dict[str, str]:
    return {key: _display(path, project_root)
            for key, path in paths.items()}


# ---------------------------------------------------------------------------
# Catálogo metabólico y unidades
# ---------------------------------------------------------------------------
def _load_essential_catalog(data_root: Path) -> tuple[list[dict[str, str]], bool]:
    rows = _read_tsv(Path(data_root) / "metabolism" / "essential"
                     / "essential_pathways.tsv")
    return rows, bool(rows)


def _derive_kegg_catalog(data_root: Path) -> list[dict[str, str]]:
    """Fallback: una ruta KEGG por ``pathway_id`` de ``pathway_reactions.tsv``."""
    grouped: dict[str, dict[str, str]] = {}
    for row in _read_tsv(Path(data_root) / "kegg" / "pathway_reactions.tsv"):
        pathway_id = _first(row, "pathway_id", "map_id")
        if not pathway_id:
            continue
        grouped.setdefault(pathway_id, {
            "map_id": pathway_id,
            "pathway": _first(row, "pathway_name", "pathway"),
            "tier": "",
            "biosynthesis_vs_degradation": "",
            "exception": "",
            "medium_dependence": "",
        })
    return [grouped[key] for key in sorted(grouped)]


def _metabolic_subsystem(pathway: Mapping[str, Any]) -> str:
    """Clasifica una ruta en precursor/energía/membrana."""
    bvd = _text(pathway.get("biosynthesis_vs_degradation")).casefold()
    map_id = _text(pathway.get("map_id"))
    name = _text(pathway.get("pathway"))
    if bvd == "envelope" or ENVELOPE_NAME_RE.search(name):
        return "membrane_transport"
    if bvd in {"energy", "redox", "anaplerosis"} or map_id in ENERGY_MAPS:
        return "energy_redox"
    return "precursor_metabolism"


def _load_targets(data_root: Path) -> dict[str, list[dict[str, str]]]:
    grouped: dict[str, list[dict[str, str]]] = defaultdict(list)
    for row in _read_tsv(Path(data_root) / "metabolism" / "essential"
                         / "essential_priority_targets.tsv"):
        map_id = _first(row, "map_id")
        if map_id:
            grouped[map_id].append(row)
    return grouped


def _load_kegg_reactions(data_root: Path) -> dict[str, tuple[str, ...]]:
    grouped: dict[str, set[str]] = defaultdict(set)
    for row in _read_tsv(Path(data_root) / "kegg" / "pathway_reactions.tsv"):
        map_id = _first(row, "pathway_id", "map_id")
        rhea = _norm_rhea(_first(row, "rhea", "rhea_id"))
        if map_id and rhea:
            grouped[map_id].add(rhea)
    return {key: tuple(sorted(value)) for key, value in grouped.items()}


def _load_exceptions(data_root: Path) -> dict[str, tuple[str, ...]]:
    grouped: dict[str, list[str]] = defaultdict(list)
    for row in _read_tsv(Path(data_root) / "metabolism" / "essential"
                         / "essential_exceptions.tsv"):
        map_id = _first(row, "map_id")
        text = _first(row, "exception", "known_exception", "implication",
                      "notes")
        if map_id and text and text not in grouped[map_id]:
            grouped[map_id].append(text)
    return {key: tuple(value) for key, value in grouped.items()}


def _units_for_pathway(
    pathway: Mapping[str, Any],
    targets_by_map: Mapping[str, list[dict[str, str]]],
    kegg_reactions: Mapping[str, tuple[str, ...]],
) -> tuple[Unit, ...]:
    """Unidades de una ruta: targets curados o, si faltan, reacciones KEGG."""
    map_id = _text(pathway.get("map_id"))
    units: list[Unit] = []
    for target in targets_by_map.get(map_id, ()):
        units.append(Unit(
            kind="target",
            name=_first(target, "target", "name") or f"{map_id}:target",
            rheas=tuple(r for r in (_norm_rhea(token) for token in
                                    _split_list(_first(target, "rhea")
                                                or _first(target, "rhea_id")))
                        if r),
            ecs=tuple(r for r in (_norm_ec(token) for token in
                                  _split_list(_first(target, "ec")))
                      if r),
            known_exception=_first(target, "known_exception", "exception"),
            transport=_first(target, "transport"),
            tier=_first(target, "tier") or _text(pathway.get("tier")),
        ))
    if not units:
        for rhea in kegg_reactions.get(map_id, ()):
            units.append(Unit(kind="reaction", name=rhea, rheas=(rhea,)))
    return tuple(units)


def _pathway_exception(pathway: Mapping[str, Any],
                       exceptions_by_map: Mapping[str, tuple[str, ...]],
                       targets_by_map: Mapping[str, list[dict[str, str]]]
                       ) -> str:
    """Texto de excepción documentada de la ruta (si existe)."""
    map_id = _text(pathway.get("map_id"))
    parts: list[str] = []

    def add(value: str) -> None:
        text = _text(value)
        if text and text not in parts:
            parts.append(text)

    add(_first(pathway, "known_exception", "exception"))
    for text in exceptions_by_map.get(map_id, ()):
        add(text)
    for target in targets_by_map.get(map_id, ()):
        add(_first(target, "known_exception", "exception"))
    return " | ".join(parts)


def _load_network(path: Path | None, genome: str) -> tuple[set[str], set[str]]:
    """Rheas presentes con gen/proteína y EC anotadas en la red metabólica."""
    present: set[str] = set()
    annotated_ecs: set[str] = set()
    for row in _iter_tsv(path):
        row_genome = _first(row, "genome")
        if row_genome and row_genome != genome:
            continue
        for token in _split_list(_first(row, "ec", "ec_number")):
            ec = _norm_ec(token)
            if ec:
                annotated_ecs.add(ec)
        gene = _first(row, "gene", "gene_id")
        protein = _first(row, "protein_id", "protein")
        if not gene and not protein:
            continue
        rhea = _norm_rhea(_first(row, "rhea_id", "rhea"))
        if not rhea:
            reaction = _text(_first(row, "reaction_id", "reaction"))
            if reaction.upper().startswith("RHEA:"):
                rhea = _norm_rhea(reaction)
        if rhea:
            present.add(rhea)
    return present, annotated_ecs


def _gene_ecs(genes: Sequence[Mapping[str, Any]]) -> set[str]:
    ecs: set[str] = set()
    for row in genes:
        for token in _split_list(_first(row, "ec", "ec_number")):
            ec = _norm_ec(token)
            if ec:
                ecs.add(ec)
    return ecs


def _unit_state(unit: Unit, present_rheas: set[str],
                annotated_ecs: set[str]) -> str:
    if any(rhea in present_rheas for rhea in unit.rheas):
        return "present"
    if any(ec in annotated_ecs for ec in unit.ecs):
        return "annotation_only"
    if not unit.checkable:
        return "unchecked"
    return "missing"


# ---------------------------------------------------------------------------
# Entorno declarado
# ---------------------------------------------------------------------------
def _load_condition(data_root: Path) -> dict[str, Any]:
    path = Path(data_root) / "metabolism" / "boundaries.json"
    data = _read_json(path)
    sources = [str(value).strip() for value in (data.get("sources") or [])
               if str(value).strip()]
    declared = bool(sources)
    label = "no_declarado"
    if declared:
        label = "mineral_definido" if len(sources) >= 3 else "declarado"
    return {
        "path": path if path.is_file() else None,
        "sources": sources,
        "declared": declared,
        "label": label,
        "validated": False,
    }


def _load_chebi_names(path: Path | None,
                      wanted: set[str]) -> dict[str, str]:
    names: dict[str, str] = {}
    if path is None or not wanted:
        return names
    try:
        with Path(path).open(encoding="utf-8", errors="replace") as fh:
            for line in fh:
                if "\t" not in line:
                    continue
                chebi, name = line.split("\t", 1)
                chebi = chebi.strip()
                if chebi in wanted:
                    names[chebi] = name.strip()
    except OSError:
        return names
    return names


def _load_participant_names(
        data_root: Path, wanted_rheas: set[str]
) -> dict[str, tuple[tuple[str, tuple[str, ...]], ...]]:
    """Nombres normalizados de los **productos** de cada Rhea pedida.

    Solo se comparan productos: importar un sustrato no sustituye una reacción
    ausente. Cada nombre se guarda como nombre completo normalizado y como
    tokens, para comparar por nombre exacto o por palabra completa (no por
    subcadena libre: ``citrate`` no debe cubrir ``homocitrate``). La decisión
    está documentada en el README.
    """
    path = Path(data_root) / "metabolism" / "tsv" / "rhea_participants.tsv"
    if not wanted_rheas or not path.is_file():
        return {}
    rhea_chebi: dict[str, set[str]] = defaultdict(set)
    wanted_chebi: set[str] = set()
    try:
        with path.open(encoding="utf-8-sig", errors="replace",
                       newline="") as fh:
            reader = csv.reader(fh, delimiter="\t")
            header = next(reader, None)
            if not header:
                return {}
            header = [cell.strip() for cell in header]

            def column(*names: str) -> int:
                for name in names:
                    if name in header:
                        return header.index(name)
                return -1

            rhea_index = column("# RHEA_ID", "RHEA_ID", "rhea_id")
            role_index = column("ROLE", "role")
            chebi_index = column("CHEBI_ID", "chebi_id")
            if min(rhea_index, role_index, chebi_index) < 0:
                return {}
            for row in reader:
                if len(row) <= max(rhea_index, role_index, chebi_index):
                    continue
                rhea_id = row[rhea_index].strip()
                rhea = (f"RHEA:{rhea_id}" if rhea_id.isdigit()
                        else _norm_rhea(rhea_id))
                if not rhea or rhea not in wanted_rheas:
                    continue
                if row[role_index].strip().casefold() != "products":
                    continue
                chebi = row[chebi_index].strip()
                if not chebi:
                    continue
                rhea_chebi[rhea].add(chebi)
                wanted_chebi.add(chebi)
    except OSError:
        return {}
    if not rhea_chebi:
        return {}
    names = _load_chebi_names(
        Path(data_root) / "metabolism" / "tsv" / "chebiId_name.tsv",
        wanted_chebi)
    out: dict[str, tuple[tuple[str, tuple[str, ...]], ...]] = {}
    for rhea, chebis in rhea_chebi.items():
        entries: set[tuple[str, tuple[str, ...]]] = set()
        for chebi in chebis:
            raw = names.get(chebi, "")
            full = _norm_name(raw)
            tokens = tuple(sorted({_norm_name(token) for token in
                                   re.split(r"[^A-Za-z0-9]+", raw)
                                   if _norm_name(token)}))
            if full or tokens:
                entries.add((full, tokens))
        out[rhea] = tuple(sorted(entries))
    return out


def _name_tokens(value: Any) -> tuple[str, ...]:
    """Palabras normalizadas del nombre (para comparar sin subcadena libre)."""
    tokens = {_norm_name(token) for token in
              re.split(r"[^A-Za-z0-9]+", _text(value)) if _norm_name(token)}
    return tuple(sorted(tokens))


def _match_env_tokens(full: str, tokens: tuple[str, ...],
                      environment: Environment) -> str:
    """Nombre del entorno que coincide por nombre exacto o palabra completa."""
    if (full and full not in IGNORE_ENV_PARTICIPANTS
            and full in environment.name_set):
        return full
    for token in tokens:
        if (len(token) >= 4 and token not in IGNORE_ENV_PARTICIPANTS
                and token in environment.name_set):
            return token
    return ""


def _unit_environment_match(unit: Unit,
                            environment: Environment) -> str:
    """Evidencia de suministro del entorno para una unidad ausente.

    - Un target curado se cubre si el entorno aporta **el target** (su nombre o
      un alias de sus productos de Rhea que coincida con él), no cualquier
      producto de la reacción.
    - Una reacción de respaldo (sin target curado) se cubre si el entorno
      aporta alguno de sus productos.
    """
    if not environment.enabled or not environment.names:
        return ""
    if unit.kind == "target":
        target_full = _norm_name(unit.name)
        target_tokens = _name_tokens(unit.name)
        aliases: list[tuple[str, tuple[str, ...]]] = [
            (target_full, target_tokens)]
        target_token_set = set(target_tokens)
        for rhea in unit.rheas:
            for full, tokens in environment.participants.get(rhea, ()):
                if (full and full == target_full) or (
                        target_token_set & set(tokens)):
                    aliases.append((full, tokens))
        for full, tokens in aliases:
            matched = _match_env_tokens(full, tokens, environment)
            if matched:
                return f"{unit.name}~{matched}"
        return ""
    for rhea in unit.rheas:
        for full, tokens in environment.participants.get(rhea, ()):
            matched = _match_env_tokens(full, tokens, environment)
            if matched:
                return f"{full or matched}~{matched}"
    return ""


def _load_environment(data_root: Path, out_root: Path, genome: str,
                      paths: Mapping[str, Path | None],
                      config: Mapping[str, Any],
                      needed_rheas: set[str]) -> Environment:
    """Construye el suministro del entorno y el medio declarado."""
    condition = _load_condition(data_root)
    project = _project_root(data_root)
    warnings: list[str] = []
    sources: list[str] = []
    medium = tuple(condition["sources"])
    if not config["include_environment"]:
        return Environment(
            enabled=False,
            medium=medium,
            condition=condition["label"],
            condition_declared=condition["declared"],
            condition_file=_display(condition["path"], project),
            warnings=("include_environment=false: el suministro del entorno no "
                      "se usa para requires_environment.",),
        )

    raw_names: list[str] = []

    transport_inference = paths.get("transport_inference")
    if transport_inference is not None:
        sources.append("transport_inference")
        for row in _iter_tsv(transport_inference):
            row_genome = _first(row, "genome")
            if row_genome and row_genome != genome:
                continue
            direction = _first(row, "direction").casefold()
            if "import" not in direction or direction == "unknown":
                continue
            metabolite = _first(row, "metabolite", "substrate")
            if metabolite:
                raw_names.append(metabolite)
    else:
        warnings.append(
            f"Sin out/transport_inference/{genome}/transport_inference.tsv: "
            "no hay importaciones inferidas para el suministro del entorno.")

    transport_curated = paths.get("transport_curated")
    if transport_curated is not None:
        sources.append("transport_curated")
        for row in _iter_tsv(transport_curated):
            row_genome = _first(row, "genome")
            if row_genome and row_genome != genome:
                continue
            metabolite = _first(row, "metabolite")
            if metabolite:
                raw_names.append(metabolite)

    if condition["declared"]:
        sources.append("boundaries")
        raw_names.extend(medium)
    else:
        warnings.append(
            "Sin data/metabolism/boundaries.json (o sin sources): el medio no "
            "está declarado; requires_environment queda limitado al "
            "transporte.")

    if not sources:
        warnings.append(
            "Sin transporte inferido/curado ni medio declarado: "
            "requires_environment no es evaluable.")

    names = tuple(sorted({_norm_name(value) for value in raw_names
                          if _norm_name(value)}))
    participants: dict[str, tuple[tuple[str, tuple[str, ...]], ...]] = {}
    if needed_rheas:
        participants = _load_participant_names(data_root, needed_rheas)
        if participants:
            sources.append("rhea_participants")
        elif paths.get("rhea_participants") is None:
            warnings.append(
                "Sin data/metabolism/tsv/rhea_participants.tsv: los "
                "participantes de Rhea no se comprueban para suministro del "
                "entorno.")
    return Environment(
        enabled=True,
        names=names,
        name_set=frozenset(names),
        medium=medium,
        sources=tuple(dict.fromkeys(sources)),
        condition=condition["label"],
        condition_declared=condition["declared"],
        condition_file=_display(condition["path"], project),
        participants=participants,
        warnings=tuple(dict.fromkeys(warnings)),
    )


# ---------------------------------------------------------------------------
# Componentes metabólicos
# ---------------------------------------------------------------------------
def _source_label(parts: Iterable[str]) -> str:
    return "+".join(dict.fromkeys(part for part in parts if part))


def _metabolic_component(
    genome: str,
    pathway: Mapping[str, Any],
    subsystem: str,
    units: tuple[Unit, ...],
    states: list[str],
    environment: Environment,
    exception: str,
    catalog_name: str,
    sources_label: str,
) -> dict[str, str]:
    """Convierte una ruta auditada en una fila de componente."""
    map_id = _text(pathway.get("map_id"))
    name = _text(pathway.get("pathway"))
    tier = _text(pathway.get("tier")) or "na"
    present = sum(1 for state in states if state == "present")
    annotation_only = sum(1 for state in states if state == "annotation_only")
    checkable = sum(1 for unit in units if unit.checkable)
    missing_units = [unit for unit, state in zip(units, states)
                     if state != "present"]
    missing_names = [unit.name for unit in missing_units if unit.name]
    coverage: dict[str, str] = {}
    if environment.enabled:
        for unit in missing_units:
            match = _unit_environment_match(unit, environment)
            if match:
                coverage[unit.name] = match

    valid_units = [unit for unit in units if unit.checkable]
    if not units:
        status = "unknown"
        missing = _pairs([
            ("not_checked", f"sin_unidades_para_{map_id or 'ruta'}"),
            ("no_demostrado", "true"),
        ])
    elif not valid_units:
        status = "unknown"
        missing = _pairs([
            ("not_checked", "unidades_sin_rhea_ni_ec"),
            ("no_demostrado", "true"),
        ])
    elif present == len(units):
        status = "self_maintaining"
        missing = ""
    elif present > 0:
        if environment.enabled and missing_units and len(coverage) == len(
                missing_units):
            status = "requires_environment"
            missing = _pairs([
                ("unidades_ausentes", ",".join(missing_names)),
                ("cubiertas_por_entorno",
                 ",".join(sorted(set(coverage.values())))),
            ])
        else:
            status = "partial"
            missing = _pairs([
                ("unidades_ausentes", ",".join(missing_names)),
                ("no_demostrado", "true"),
            ])
    elif environment.enabled and coverage:
        status = "requires_environment"
        coverage_pairs = [
            ("unidades_ausentes", ",".join(missing_names)),
            ("cubiertas_por_entorno",
             ",".join(sorted(set(coverage.values())))),
        ]
        if len(coverage) < len(missing_units):
            coverage_pairs.append(
                ("cobertura_entorno",
                 f"parcial({len(coverage)}/{len(missing_units)})"))
        missing = _pairs(coverage_pairs)
    elif exception:
        status = "unknown"
        missing = _pairs([
            ("unidades_ausentes", ",".join(missing_names)),
            ("excepcion_documentada", "true"),
            ("ausencia_no_demostrada", "true"),
        ])
    else:
        status = "unknown"
        missing = _pairs([
            ("unidades_ausentes", ",".join(missing_names)),
            ("ausencia_no_demostrada", "true"),
        ])

    # Los pares estructurales y las fuentes van primero para sobrevivir al
    # recorte de 300 caracteres; el texto libre queda al final.
    evidence = _pairs([
        ("pathway", map_id),
        ("tier", tier),
        ("catalog", catalog_name),
        ("units", len(units)),
        ("present", present),
        ("annotation_only", annotation_only),
        ("missing_units", len(missing_units)),
        ("environment", "on" if environment.enabled else "off"),
        ("medium", environment.condition if environment.enabled
         and environment.condition_declared else "no_declarado"),
        ("sources", sources_label),
        ("cobertura_entorno",
         ",".join(sorted(set(coverage.values()))[:3]) if coverage else ""),
        ("pathway_name", name),
        ("known_exception", "si" if exception else "no"),
        ("excepcion", exception),
    ])
    return {
        "genome": genome,
        "subsystem": subsystem,
        "component": map_id or _norm_name(name) or "ruta_sin_id",
        "status": status,
        "missing": _clip(missing),
        "evidence": _clip(evidence),
    }


def _unknown_catalog_component(genome: str, subsystem: str) -> dict[str, str]:
    return {
        "genome": genome,
        "subsystem": subsystem,
        "component": "essential_catalog",
        "status": "unknown",
        "missing": _clip(_pairs([
            ("not_checked", "sin_catalogo_de_rutas_ni_kegg"),
            ("no_demostrado", "true"),
        ])),
        "evidence": _clip(_pairs([
            ("sources", "essential_pathways+kegg_pathway_reactions"),
            ("detail", "no hay catalogo curado ni reacciones KEGG locales"),
        ])),
    }


# ---------------------------------------------------------------------------
# Componentes de información / regulación / reparación
# ---------------------------------------------------------------------------
def _go_index(go_rows: Sequence[Mapping[str, Any]], genome: str,
              wanted_terms: set[str]) -> dict[str, set[str]]:
    by_term: dict[str, set[str]] = defaultdict(set)
    for row in go_rows:
        row_genome = _first(row, "genome")
        if row_genome and row_genome != genome:
            continue
        term = _first(row, "term_id", "go_id", "term").upper()
        if term not in wanted_terms:
            continue
        gene = _strip_transcribed(
            _first(row, "gene_id", "protein_id", "gene"))
        if gene:
            by_term[term].add(gene)
    return by_term


def _family_evidence_components(
    genome: str,
    genes: Sequence[Mapping[str, Any]],
    tf_rows: Sequence[Mapping[str, Any]],
) -> tuple[list[dict[str, str]], list[str]]:
    """Respaldo por familias génicas cuando no hay GO utilizable."""
    warnings: list[str] = []
    rows: list[dict[str, str]] = []
    if not genes:
        for definition in EVIDENCE_COMPONENTS:
            rows.append({
                "genome": genome,
                "subsystem": definition.subsystem,
                "component": definition.component,
                "status": "unknown",
                "missing": _clip(_pairs([
                    ("not_checked", "sin_go_ni_genes"),
                    ("no_demostrado", "true"),
                ])),
                "evidence": _clip(_pairs([
                    ("sources", "data/labels/gene_evidence+"
                                "data/regulation/<genoma>/genes.tsv"),
                    ("detail", "no hay GO ni genes.tsv locales"),
                ])),
            })
        warnings.append(
            "Sin GO ni genes.tsv: información/regulación/reparación quedan "
            "unknown (no se puede comprobar ni negar).")
        return rows, warnings

    gene_names = {_first(row, "gene_name", "gene", "name").casefold()
                  for row in genes}
    gene_names.discard("")
    total_genes = len(gene_names) or len(genes)
    product_defined = sum(1 for row in genes
                          if _first(row, "product", "description"))
    quality = round(product_defined / len(genes), 2) if genes else 0.0
    tf_evidence = [
        row for row in tf_rows
        if _first(row, "external_tf").casefold() not in {"", "no", "false",
                                                         "0"}
        or _first(row, "hmm_dbd", "tf_family")
    ]

    for definition in EVIDENCE_COMPONENTS:
        families = definition.families
        matched = len([name for name in families if name.casefold()
                       in gene_names])
        regex_extra = 0
        if definition.component == "translation_ribosome":
            regex_extra = len({name for name in gene_names
                               if RIBOSOMAL_RE.match(name)})
        answer = matched + regex_extra
        threshold = definition.min_family
        source = f"data/regulation/{genome}/genes.tsv"
        extra_items: list[tuple[str, Any]] = []
        if definition.tf_candidates and tf_rows:
            answer = len(tf_evidence)
            source = f"data/tf_candidates/{genome}/tf_candidates.tsv"
            extra_items = [
                ("tf_candidates", len(tf_rows)),
                ("evidencia_tf", len(tf_evidence)),
            ]
        elif definition.tf_candidates and not tf_rows:
            candidates = [
                row for row in genes
                if re.search(r"transcription|regulator|sigma",
                             _first(row, "product", "description").casefold())
            ]
            answer = len(candidates)
            extra_items = [("fallback_producto", "transcription|regulator|sigma")]
        if answer >= threshold:
            status = "self_maintaining"
            missing = ""
        elif answer > 0:
            status = "partial"
            missing = _pairs([
                ("familias_presentes", answer),
                ("min_required", threshold),
                ("no_demostrado", "true"),
            ])
        else:
            status = "unknown"
            missing = _pairs([
                ("familias_ausentes", len(families) or "na"),
                ("ausencia_no_demostrada", "true"),
            ])
        evidence_items: list[tuple[str, Any]] = [
            ("families", f"{matched}/{len(families)}"
                         if families else "na"),
        ]
        if regex_extra:
            evidence_items.append(("ribosomal_extra", regex_extra))
        evidence_items.extend([
            ("match_total", answer),
            ("min_required", threshold),
            ("genes", total_genes),
            ("annotation_quality", f"product_defined_frac={quality}"),
            *extra_items,
            ("sources", source),
        ])
        rows.append({
            "genome": genome,
            "subsystem": definition.subsystem,
            "component": definition.component,
            "status": status,
            "missing": _clip(missing),
            "evidence": _clip(_pairs(evidence_items)),
        })
    warnings.append(
        "Sin GO utilizable: información/regulación/reparación se evalúan con "
        "el respaldo de familias génicas (heurística por nombre/producto).")
    return rows, warnings


def _go_evidence_components(
    genome: str,
    go_rows: Sequence[Mapping[str, Any]],
    go_path: Path,
) -> tuple[list[dict[str, str]], list[str]]:
    wanted = {term for definition in EVIDENCE_COMPONENTS
              for term in definition.go_terms}
    by_term = _go_index(go_rows, genome, wanted)
    warnings: list[str] = []
    rows: list[dict[str, str]] = []
    for definition in EVIDENCE_COMPONENTS:
        genes: set[str] = set()
        for term in definition.go_terms:
            genes |= by_term.get(term, set())
        count = len(genes)
        if count >= definition.min_go:
            status = "self_maintaining"
            missing = ""
        elif count > 0:
            status = "partial"
            missing = _pairs([
                ("genes_with_terms", count),
                ("min_required", definition.min_go),
                ("no_demostrado", "true"),
            ])
        else:
            status = "unknown"
            missing = _pairs([
                ("not_checked", "sin_terminos_go"),
                ("no_demostrado", "true"),
            ])
        rows.append({
            "genome": genome,
            "subsystem": definition.subsystem,
            "component": definition.component,
            "status": status,
            "missing": _clip(missing),
            "evidence": _clip(_pairs([
                ("go_terms", ",".join(definition.go_terms)),
                ("genes_with_terms", count),
                ("min_required", definition.min_go),
                ("sources", str(go_path)),
            ])),
        })
    return rows, warnings


def _evidence_components(genome: str, paths: Mapping[str, Path | None],
                         config: Mapping[str, Any]
                         ) -> tuple[list[dict[str, str]], list[str]]:
    warnings: list[str] = []
    go_path = paths.get("gene_evidence")
    if config["include_go"] and go_path is not None:
        go_rows = _read_tsv(go_path)
        if go_rows:
            return _go_evidence_components(genome, go_rows, go_path)
        warnings.append(
            f"La anotación GO de {go_path} está vacía: se usa el respaldo de "
            "familias génicas (heurística declarada).")
    elif config["include_go"]:
        warnings.append(
            f"Sin data/labels/gene_evidence/{genome}.tsv: se usa el respaldo "
            "de familias génicas (heurística declarada).")
    else:
        warnings.append(
            "include_go=false: se usa el respaldo de familias génicas "
            "(heurística declarada).")
    genes = _read_tsv(paths.get("genes"))
    tf_rows = _read_tsv(paths.get("tf_candidates"))
    return _family_evidence_components(genome, genes, tf_rows)


# ---------------------------------------------------------------------------
# Maquinaria de transporte
# ---------------------------------------------------------------------------
def _transport_machinery_component(
    genome: str,
    paths: Mapping[str, Path | None],
) -> dict[str, str]:
    """Componente ``transport_machinery`` del subsistema de membrana."""
    sources: list[str] = []
    imports = 0
    transporters = 0
    total_transport = 0
    curated_rows = 0
    membrane_transporters = 0
    checked = False

    transport_inference = paths.get("transport_inference")
    if transport_inference is not None:
        checked = True
        sources.append("transport_inference")
        for row in _iter_tsv(transport_inference):
            row_genome = _first(row, "genome")
            if row_genome and row_genome != genome:
                continue
            total_transport += 1
            direction = _first(row, "direction").casefold()
            if "import" in direction and direction != "unknown":
                imports += 1
            gene = _first(row, "gene", "gene_id")
            protein = _first(row, "protein_id", "protein")
            if (gene or protein) and direction not in {"", "unknown"}:
                transporters += 1

    transport_curated = paths.get("transport_curated")
    if transport_curated is not None:
        checked = True
        sources.append("transport_curated")
        for row in _iter_tsv(transport_curated):
            row_genome = _first(row, "genome")
            if row_genome and row_genome != genome:
                continue
            if _first(row, "metabolite"):
                curated_rows += 1

    membrane = paths.get("membrane")
    if membrane is not None:
        checked = True
        sources.append("membrane")
        for row in _iter_tsv(membrane):
            if "transport" in _first(row, "type").casefold():
                membrane_transporters += 1

    evidences = transporters + curated_rows + membrane_transporters
    evidence = _pairs([
        ("transport_inference_rows", total_transport),
        ("import_candidates", imports),
        ("transporters_inferred", transporters),
        ("transport_curated", curated_rows),
        ("membrane_transporters", membrane_transporters),
        ("threshold", 10),
        ("sources", _source_label(sources)),
    ])
    if not checked:
        status = "unknown"
        missing = _pairs([
            ("not_checked", "sin_fuentes_de_transporte"),
            ("no_demostrado", "true"),
        ])
    elif evidences >= 10:
        status = "self_maintaining"
        missing = ""
    elif evidences > 0:
        status = "partial"
        missing = _pairs([
            ("evidencias", evidences),
            ("min_required", 10),
            ("no_demostrado", "true"),
        ])
    else:
        status = "unknown"
        missing = _pairs([
            ("evidencias", 0),
            ("ausencia_no_demostrada", "true"),
        ])
    return {
        "genome": genome,
        "subsystem": "membrane_transport",
        "component": "transport_machinery",
        "status": status,
        "missing": _clip(missing),
        "evidence": _clip(evidence),
    }


# ---------------------------------------------------------------------------
# Construcción pura
# ---------------------------------------------------------------------------
def _aggregate_status(statuses: Sequence[str]) -> str:
    if not statuses:
        return "unknown"
    if all(status == "self_maintaining" for status in statuses):
        return "self_maintaining"
    if any(status == "partial" for status in statuses):
        return "partial"
    if any(status == "requires_environment" for status in statuses):
        return "requires_environment"
    return "unknown"


def _summary_notes(condition: Mapping[str, Any], counts: Mapping[str, int],
                   truncated: bool) -> str:
    if condition["declared"]:
        medium = (f"condicion_medio={condition['label']}"
                  f"({condition['file']};no_validada_experimentalmente)")
    else:
        medium = ("condicion_medio=no_declarado"
                  "(falta data/metabolism/boundaries.json;"
                  "no_validada_experimentalmente)")
    states = ",".join(f"{status}={counts.get(status, 0)}"
                      for status in STATUSES)
    pieces = [
        medium,
        f"estados_componentes={states}",
        "no_declara_autopoiesis_global",
        "ausencia_no_demostrada",
    ]
    if truncated:
        pieces.append("truncado_por_max_components")
    return _clip(";".join(pieces), 600)


def _summary_rows(genome: str, components: Sequence[Mapping[str, str]],
                  condition: Mapping[str, Any],
                  truncated: set[str]) -> list[dict[str, str]]:
    rows: list[dict[str, str]] = []
    for subsystem in SUBSYSTEMS:
        subset = [component for component in components
                  if component["subsystem"] == subsystem]
        counts = Counter(component["status"] for component in subset)
        n_components = len(subset)
        n_present = counts.get("self_maintaining", 0)
        status = _aggregate_status([component["status"]
                                    for component in subset])
        rows.append({
            "genome": genome,
            "subsystem": subsystem,
            "n_components": str(n_components),
            "n_present": str(n_present),
            "n_missing": str(n_components - n_present),
            "status": status,
            "notes": _summary_notes(condition, counts,
                                    subsystem in truncated),
        })
    return rows


def _metrics(components: Sequence[Mapping[str, str]],
             summary: Sequence[Mapping[str, str]],
             condition: Mapping[str, Any]) -> dict[str, Any]:
    counts = Counter(component["status"] for component in components)
    by_subsystem = {
        row["subsystem"]: {
            "n_components": int(row["n_components"]),
            "n_present": int(row["n_present"]),
            "status": row["status"],
        }
        for row in summary
    }
    return {
        "n_components": len(components),
        "n_self_maintaining": counts.get("self_maintaining", 0),
        "n_partial": counts.get("partial", 0),
        "n_requires_environment": counts.get("requires_environment", 0),
        "n_unknown": counts.get("unknown", 0),
        "by_subsystem": by_subsystem,
        "condition": condition["label"],
        "global_status": "not_declared_without_condition",
    }


def _json_payload(genome: str, config: Mapping[str, Any],
                  condition: Mapping[str, Any],
                  components: Sequence[Mapping[str, str]],
                  summary: Sequence[Mapping[str, str]],
                  sources: Mapping[str, str],
                  warnings: Sequence[str],
                  truncated: set[str]) -> dict[str, Any]:
    counts = Counter(component["status"] for component in components)
    return {
        "module": MODULE_ID,
        "version": VERSION,
        "genome": genome,
        "config": dict(config),
        "condition": {
            "label": condition["label"],
            "declared": bool(condition["declared"]),
            "validated_experimentally": False,
            "file": condition["file"],
            "sources": list(condition["sources"]),
        },
        "global_status": "not_declared_without_condition",
        "n_components": len(components),
        "n_subsystems": len(SUBSYSTEMS),
        "states": {status: counts.get(status, 0) for status in STATUSES},
        "subsystems": {
            row["subsystem"]: {
                "n_components": int(row["n_components"]),
                "n_present": int(row["n_present"]),
                "n_missing": int(row["n_missing"]),
                "status": row["status"],
            }
            for row in summary
        },
        "truncated_subsystems": sorted(truncated),
        "sources": dict(sources),
        "warnings": list(warnings),
        "rules": list(RULES),
        "limitations": list(LIMITATIONS),
    }


def build_audit(data_root: Path, out_root: Path, genome: Any,
                config: Mapping[str, Any] | None = None) -> dict[str, Any]:
    """Audita los seis subsistemas de un genoma sin escribir nada.

    Es una función pura (solo lee tablas locales) para poder probarla con
    datos temporales; :func:`_run` se limita a escribir las salidas.
    """
    data_root = Path(data_root)
    out_root = Path(out_root)
    genome_id = _safe_genome(genome)
    cfg = _normalize_config(config)
    warnings: list[str] = []
    paths = _collect_sources(data_root, out_root, genome_id)
    sources = _sources_display(paths, _project_root(data_root))

    genes = _read_tsv(paths.get("genes"))
    network_present, network_ecs = _load_network(
        paths.get("metabolic_edges"), genome_id)
    annotated_ecs = network_ecs | _gene_ecs(genes)

    # --- catálogo metabólico ------------------------------------------------
    catalog, curated_catalog = _load_essential_catalog(data_root)
    catalog_name = "essential"
    if not catalog:
        catalog = _derive_kegg_catalog(data_root)
        catalog_name = "kegg_fallback"
        if catalog:
            warnings.append(
                "Falta data/metabolism/essential/essential_pathways.tsv: se "
                "derivan rutas de data/kegg/pathway_reactions.tsv como "
                "fallback (sin tier ni excepción curada).")
        else:
            warnings.append(
                "Sin catálogo esencial ni reacciones KEGG: los subsistemas "
                "metabólicos quedan unknown.")
    targets_by_map = _load_targets(data_root)
    kegg_reactions = _load_kegg_reactions(data_root)
    exceptions_by_map = _load_exceptions(data_root)

    # --- pasada 1: unidades y estados --------------------------------------
    evaluated: list[dict[str, Any]] = []
    needed_rheas: set[str] = set()
    for pathway in sorted(catalog, key=lambda row: _text(row.get("map_id"))):
        map_id = _text(pathway.get("map_id"))
        if not map_id:
            continue
        subsystem = _metabolic_subsystem(pathway)
        units = _units_for_pathway(pathway, targets_by_map, kegg_reactions)
        states = [_unit_state(unit, network_present, annotated_ecs)
                  for unit in units]
        missing_units = [unit for unit, state in zip(units, states)
                         if state != "present"]
        needed_rheas.update(rhea for unit in missing_units
                            for rhea in unit.rheas)
        exception = _pathway_exception(pathway, exceptions_by_map,
                                       targets_by_map)
        evaluated.append({
            "pathway": pathway,
            "subsystem": subsystem,
            "units": units,
            "states": states,
            "exception": exception,
        })

    environment = _load_environment(data_root, out_root, genome_id, paths,
                                    cfg, needed_rheas)
    warnings.extend(environment.warnings)
    condition = _load_condition(data_root)
    condition["file"] = _display(condition.get("path"),
                                 _project_root(data_root))
    if not condition["declared"] and not environment.enabled:
        warnings.append(
            "Sin medio declarado (data/metabolism/boundaries.json): no se "
            "puede afirmar que el entorno cubra una ausencia.")

    network_sources = [
        "essential_pathways" if curated_catalog else "kegg_pathway_reactions",
        "essential_priority_targets" if targets_by_map else "",
        "reaction_metabolite" if paths.get("metabolic_edges") else "",
    ]
    if environment.enabled:
        network_sources.extend(environment.sources)

    by_subsystem: dict[str, list[dict[str, str]]] = defaultdict(list)
    for item in evaluated:
        by_subsystem[item["subsystem"]].append(_metabolic_component(
            genome_id, item["pathway"], item["subsystem"], item["units"],
            item["states"], environment, item["exception"], catalog_name,
            _source_label(network_sources)))
    if not evaluated:
        for subsystem in ("precursor_metabolism", "energy_redox",
                          "membrane_transport"):
            by_subsystem[subsystem].append(
                _unknown_catalog_component(genome_id, subsystem))

    # --- maquinaria de transporte y componentes de evidencia ---------------
    by_subsystem["membrane_transport"].append(
        _transport_machinery_component(genome_id, paths))
    evidence_rows, evidence_warnings = _evidence_components(
        genome_id, paths, cfg)
    warnings.extend(evidence_warnings)
    for row in evidence_rows:
        by_subsystem[row["subsystem"]].append(row)

    if not paths.get("metabolic_edges"):
        warnings.append(
            f"Sin out/metabolic_edges/{genome_id}/reaction_metabolite.tsv: "
            "la presencia de reacciones metabólicas no está comprobada.")
    if not paths.get("genes"):
        warnings.append(
            f"Sin data/regulation/{genome_id}/genes.tsv: no hay familias "
            "génicas ni EC de genes para el respaldo.")

    # --- límite de componentes y orden estable -----------------------------
    truncated: set[str] = set()
    components: list[dict[str, str]] = []
    limit = cfg["max_components"]
    for subsystem in SUBSYSTEMS:
        rows = by_subsystem.get(subsystem, [])
        if not rows:
            rows = [{
                "genome": genome_id,
                "subsystem": subsystem,
                "component": "sin_componentes",
                "status": "unknown",
                "missing": _clip(_pairs([
                    ("not_checked", "sin_componentes"),
                    ("no_demostrado", "true"),
                ])),
                "evidence": _clip(_pairs([
                    ("detail", "el subsistema no se pudo evaluar"),
                ])),
            }]
        rows.sort(key=lambda row: row["component"])
        if limit and len(rows) > limit:
            truncated.add(subsystem)
            warnings.append(
                f"max_components={limit}: se truncaron "
                f"{len(rows) - limit} componentes en {subsystem} "
                f"(declarado en notes).")
            rows = rows[:limit]
        components.extend(rows)

    summary = _summary_rows(genome_id, components, condition, truncated)
    for status in (row["status"] for row in summary):
        if status not in STATUSES:  # pragma: no cover - defensa
            raise ValueError(f"estado agregado inválido: {status}")

    warnings = list(dict.fromkeys([*BASE_WARNINGS, *warnings]))
    return {
        "genome": genome_id,
        "config": cfg,
        "components": components,
        "summary": summary,
        "sources": sources,
        "warnings": warnings,
        "condition": condition,
        "metrics": _metrics(components, summary, condition),
        "json": _json_payload(genome_id, cfg, condition, components, summary,
                              sources, warnings, truncated),
    }


# ---------------------------------------------------------------------------
# Ejecución del módulo
# ---------------------------------------------------------------------------
@credit("SRC:kegg", "SRC:rhea", role="rutas y reacciones")
@credit("SRC:go", "SRC:goa", role="anotación génica de información/regulación")
@credit("SRC:chebi", role="nombres de metabolitos para el suministro del entorno")
def _run(ctx: RunContext, genome: Any = None) -> ModuleResult:
    """Ejecuta la auditoría y escribe TSV + resumen JSON bajo ``out_root``."""
    try:
        genome_id = _safe_genome(genome)
    except ValueError as exc:
        return ModuleResult(module=MODULE_ID, ok=False, error=str(exc))
    try:
        config = _normalize_config(ctx.config)
    except ValueError as exc:
        return ModuleResult(module=MODULE_ID, ok=False,
                            error=f"Opciones no válidas: {exc}")

    data_root = Path(ctx.data_root)
    out_root = Path(ctx.out_root)
    paths = _collect_sources(data_root, out_root, genome_id)
    if paths.get("genes") is None and paths.get("metabolic_edges") is None:
        return ModuleResult(
            module=MODULE_ID, ok=False,
            error=(f"Nada que auditar para {genome_id}: falta "
                   f"data/regulation/{genome_id}/genes.tsv y no se encontró "
                   f"out/metabolic_edges/{genome_id}/reaction_metabolite.tsv. "
                   "No se inventan componentes."),
        )
    try:
        audit = build_audit(data_root, out_root, genome_id, config)
    except (OSError, ValueError) as exc:
        return ModuleResult(module=MODULE_ID, ok=False, error=str(exc))

    out_dir = out_root / MODULE_ID / genome_id
    out_dir.mkdir(parents=True, exist_ok=True)
    subsystems_path = out_dir / OUTPUT_SUBSYSTEMS
    summary_path = out_dir / OUTPUT_SUMMARY
    json_path = out_dir / OUTPUT_JSON
    _write_tsv(subsystems_path, SUBSYSTEM_COLUMNS, audit["components"])
    _write_tsv(summary_path, SUMMARY_COLUMNS, audit["summary"])
    json_path.write_text(
        json.dumps(audit["json"], ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8")

    ctx.results[MODULE_ID] = [subsystems_path, summary_path]
    try:
        ctx.log(f"[{MODULE_ID}] {genome_id}: "
                f"{audit['metrics']['n_components']} componentes en "
                f"{len(SUBSYSTEMS)} subsistemas; no se declara autopoiesis "
                "global")
    except Exception:  # noqa: BLE001 - el log no debe romper la corrida
        pass

    return ModuleResult(
        module=MODULE_ID,
        ok=True,
        outputs={
            "subsystems": subsystems_path,
            "summary": summary_path,
            "json": json_path,
            # Alias por artefacto lógico para consumidores del DAG/GUI.
            "autopoiesis_subsystems": subsystems_path,
            "autopoiesis_summary": summary_path,
        },
        metrics=audit["metrics"],
        warnings=audit["warnings"],
    )


def run_fn(ctx: RunContext, genome: Any = None) -> ModuleResult:
    """Alias de :func:`_run` sin decoradores (API del paquete)."""
    return _run(ctx, genome)


def _status(data_root: Path) -> ModuleStatus:
    """Disponibilidad: el módulo siempre puede degradar a ``unknown``."""
    root = Path(data_root)
    genomes = sorted(path.parent.name for path in
                     (root / "regulation").glob("*/genes.tsv")
                     if path.is_file()) if (root / "regulation").is_dir() else []
    essential = (root / "metabolism" / "essential"
                 / "essential_pathways.tsv").is_file()
    kegg = (root / "kegg" / "pathway_reactions.tsv").is_file()
    go = (root / "labels" / "gene_evidence")
    detail = {
        "essential_catalog": essential,
        "kegg_fallback": kegg,
        "n_genomes_with_genes": len(genomes),
        "gene_evidence_dir": go.is_dir(),
    }
    if not root.is_dir():
        return ModuleStatus(False, ("data_root no existe o no es un "
                                    "directorio.",), detail)
    if not essential and not kegg:
        return ModuleStatus(
            True,
            ("Sin catálogo esencial ni KEGG: los subsistemas metabólicos "
             "quedarán unknown (no se inventan componentes).",),
            detail)
    return ModuleStatus(True, detail=detail)


def selftest_fn() -> str:
    """Autoprueba rápida con datos temporales: sin red y sin datos reales."""
    with tempfile.TemporaryDirectory(prefix="autopoiesis_audit_") as tmp:
        root = Path(tmp)
        data = root / "data"
        out = root / "out"
        _write_tsv(
            data / "metabolism" / "essential" / "essential_pathways.tsv",
            ("map_id", "pathway", "tier", "biosynthesis_vs_degradation",
             "exception"),
            ({"map_id": "map00230", "pathway": "Purine metabolism",
              "tier": "core", "biosynthesis_vs_degradation": "biosynthesis",
              "exception": ""},))
        _write_tsv(
            data / "metabolism" / "essential"
            / "essential_priority_targets.tsv",
            ("map_id", "pathway", "tier", "target", "rhea", "ec",
             "known_exception"),
            ({"map_id": "map00230", "pathway": "Purine metabolism",
              "tier": "core", "target": "dATP", "rhea": "RHEA:1",
              "ec": "", "known_exception": ""},))
        _write_tsv(
            out / "metabolic_edges" / "g1" / "reaction_metabolite.tsv",
            ("genome", "gene", "protein_id", "rhea_id", "ec"),
            ({"genome": "g1", "gene": "purA", "protein_id": "P1",
              "rhea_id": "RHEA:1", "ec": ""},))
        _write_tsv(
            data / "regulation" / "g1" / "genes.tsv",
            ("genome", "gene_id", "gene_name", "product"),
            ({"genome": "g1", "gene_id": "g1_1", "gene_name": "dnaA",
              "product": "chromosomal replication initiator"},))
        audit = build_audit(data, out, "g1", {})
        assert len(audit["summary"]) == len(SUBSYSTEMS), "faltan subsistemas"
        assert {row["subsystem"] for row in audit["summary"]} == set(
            SUBSYSTEMS), "subsistemas inestables"
        assert all(row["status"] in STATUSES
                   for row in audit["components"]), "estado fuera del catálogo"
        statuses = {row["subsystem"]: row["status"]
                    for row in audit["summary"]}
        assert statuses["precursor_metabolism"] == "self_maintaining", (
            statuses["precursor_metabolism"])
        assert audit["json"]["global_status"] == (
            "not_declared_without_condition")
    return ("auditoría sintética OK: 6 subsistemas, estados válidos, "
            "sin red y sin datos del proyecto")


MODULE = Module(
    id=MODULE_ID,
    name="Auditoría de autopoiesis",
    summary=("Audita la autopoiesis como propiedad por subsistemas "
             "(precursores, energía/redox, membrana/transporte, información, "
             "regulación/homeostasis, reparación/replicación); no usa un "
             "score único ni declara autopoiesis sin medio."),
    order=94,
    category="metabolismo",
    scope="species",
    modes=("species",),
    version=VERSION,
    experimental=True,
    consumes=("genes", "metabolic_edges", "transport_inference",
              "regulatory_network", "tf_candidates", "membrane"),
    produces=("autopoiesis_subsystems", "autopoiesis_summary"),
    deliverable=DELIVERABLE,
    docs="modules/autopoiesis_audit/README.md",
    input_kind="genome",
    options=(
        Option("include_go",
               "Usar anotación GO local como evidencia", "bool", True,
               help=("Si no hay GO (o se desactiva), información, regulación "
                     "y reparación usan familias génicas como respaldo "
                     "declarado.")),
        Option("include_environment",
               "Usar transporte/medio para requires_environment", "bool", True,
               help=("Sin esta evidencia, una ausencia no puede declararse "
                     "cubierta por el entorno.")),
        Option("max_components", "Máximo de componentes por subsistema", "int",
               0, min=0, max=10000,
               help="0 = sin límite; el resumen refleja el subconjunto."),
    ),
    run_fn=_run,
    status_fn=_status,
    selftest_fn=selftest_fn,
    estimate_fn=lambda _cfg=None: ("~2–4 s por genoma con tablas locales "
                                   "(sin red)"),
)
