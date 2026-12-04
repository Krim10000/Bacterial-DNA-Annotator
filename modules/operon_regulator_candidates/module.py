"""Candidatos teóricos de reguladores por operón y su espacio de metabolitos.

Este módulo une, **sin afirmar unión ni cierre regulatorio**, tres capas ya
calculadas:

``data/regulation/<genoma>/operon_genes.tsv``
        operón → gen (y orden interno).
``data/regulation/<genoma>/genes.tsv``
        identificadores alternativos del gen (locus, accesión, producto).
``out/metabolic_edges/<genoma>/reaction_metabolite.tsv``
        gen → reacción → metabolito, con ``role=consume``/``product``.
``data/tf_candidates/<genoma>/tf_candidates.tsv``
        candidatos a TF con dominio DBD, familia, contexto de operón y
        proteínas poco caracterizadas rescatadas por predictor externo.
``out/effector_consensus/<genoma>/tf_effector_edges.tsv``
        ligando/efector conocido declarado por consenso curado/ortólogo.
``out/tf_ligand_evidence/<genoma>/tf_ligand_edges.tsv``
        ligando/bosquillo ya publicado para cada TF.
``out/pocket_catalog/<genoma>/pockets.tsv`` (opcional)
        bolsillos P2Rank ya calculados por proteína.

Salidas por genoma
------------------
``out/operon_regulator_candidates/<genoma>/operon_metabolites.tsv``
        una fila por operón × metabolito × rol, deduplicada.
``out/operon_regulator_candidates/<genoma>/theoretical_regulators.tsv``
        candidatos teóricos de regulador con la evidencia disponible.
``summary.json``
        conteos, procedencia, benchmark ``partial/no_gold`` y límites.

Reglas deliberadas
------------------
* El espacio de ligandos candidatos de un operón son **todos** los
  sustratos/productos de las reacciones de sus genes. No se inventan
  reacciones ni metabolitos.
* Solo se proponen candidatos TF con dominio DBD concreto (``hmm_dbd`` de
  familia no genérica, sin HTH móvil/veto) o con ``tf_candidate=yes``
  (rescate externo/homología). Un TF sin DBD ni rescate no es candidato.
* Un TF con ligando conocido que coincide con un metabolito del operón
  (exacto, normalizado o alias curado) produce ``known_ligand_match`` y
  ``status=candidate``. La coincidencia de nombres es textual: **no** es una
  identidad química demostrada ni una unión. Los ligandos ubicuos
  (``GENERIC_LIGANDS``: ATP, fosfato, CoA, …) no elevan la coincidencia: siguen
  en el espacio de metabolitos, pero no son evidencia específica.
* Un TF con bolsillo/estructura y sin ligando conocido produce
  ``structural_pocket``/``theoretical_candidate`` con ``missing=ligand``.
  Un TF con DBD y sin ligando conocido produce
  ``theoretical_dbd``/``theoretical_candidate`` con ``missing=ligand``.
  Ambos se asocian al operón en el que está codificado el TF
  (``context_operon``), no a un operón que regule: es una hipótesis
  posicional explícita, no una arista regulatoria.
* Si un operón no tiene reacciones/metabolitos, **no produce filas
  teóricas**; su ``missing=metabolites`` queda registrado en ``summary.json``.
* Todo lo publicado es ``claim_level=theoretical_candidate``. El módulo no
  cierra ciclos, no infiere activación/represión y no demuestra unión in vivo.
"""
from __future__ import annotations

import csv
import json
import re
import unicodedata
from collections import Counter, defaultdict
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Iterable, Mapping

from modules.base import Module, ModuleResult, ModuleStatus, Option, RunContext

MODULE_ID = "operon_regulator_candidates"
VERSION = "0.1.0"

#: Contrato exacto de ``operon_metabolites.tsv``, en este orden.
METABOLITE_COLUMNS: tuple[str, ...] = (
    "genome", "operon_id", "operon_label", "gene", "reaction",
    "metabolite", "role", "source",
)

#: Contrato exacto de ``theoretical_regulators.tsv``, en este orden.
REGULATOR_COLUMNS: tuple[str, ...] = (
    "genome", "operon_id", "operon_label", "operon_metabolites",
    "n_metabolites", "candidate_tf", "protein_id", "dbd", "known_ligand",
    "matched_metabolite", "evidence_type", "score", "claim_level", "status",
    "missing",
)

#: Nivel de afirmación de toda la capa. Nunca es una unión ni un cierre.
CLAIM_LEVEL = "theoretical_candidate"

#: Estados de fila.
STATUS_CANDIDATE = "candidate"
STATUS_THEORETICAL = "theoretical_candidate"
STATUSES: tuple[str, ...] = (STATUS_CANDIDATE, STATUS_THEORETICAL)

#: Tipos de evidencia que puede declarar una fila.
EVIDENCE_KNOWN = "known_ligand_match"
EVIDENCE_POCKET = "structural_pocket"
EVIDENCE_DBD = "theoretical_dbd"
EVIDENCE_TYPES: tuple[str, ...] = (
    EVIDENCE_KNOWN, EVIDENCE_POCKET, EVIDENCE_DBD,
)
EVIDENCE_PRIORITY: dict[str, int] = {
    EVIDENCE_KNOWN: 0, EVIDENCE_POCKET: 1, EVIDENCE_DBD: 2,
}

#: Motivos de ``missing``. ``metabolites`` se registra en ``summary.json``
#: porque un operón sin metabolitos no produce filas teóricas.
MISSING_LIGAND = "ligand"
MISSING_METABOLITES = "metabolites"
MISSING_LIGAND_EVIDENCE = "ligand_evidence"

#: Metabolitos ubicuos: no son evidencia específica de regulación.
GENERIC_LIGANDS = frozenset({
    "atp", "adp", "amp", "gtp", "gdp", "h(+)", "h+", "h2o", "water",
    "phosphate", "diphosphate", "ppi", "nad", "nadh", "nadp", "nadph",
    "coa", "acetyl-coa", "fad", "fadh2", "o2", "co2", "ammonia", "nh4",
})

#: Puntaje heurístico de coincidencia de nombre. No es una probabilidad.
MATCH_SCORES: dict[str, float] = {
    "exact": 1.0,
    "normalized": 0.8,
    "alias": 0.6,
}

#: Puntaje heurístico de evidencia estructural/posicional. No es afinidad.
EVIDENCE_SCORES: dict[str, float] = {
    EVIDENCE_POCKET: 0.4,
    EVIDENCE_DBD: 0.2,
}

#: Estados de las fuentes de ligando que no declaran ligando.
NO_LIGAND_STATUSES = frozenset({"no_data", "not_checked"})

#: Estados de reacción de transporte en ``metabolic_edges``.
TRANSPORT_STATUS = "transport_reaction"

#: Roles metabólicos aceptados y dirección equivalente.
ROLES = ("consume", "product")
ROLE_DIRECTION = {"consume": "sustrato consumido", "product": "producto"}

#: Valores que no son nombres.
_NOISE = frozenset({
    "", "na", "n/a", "nan", "none", "null", "unknown", "not_available",
    "not available", "-", "--", "sin_dato", "no_data", "not_checked",
})

#: Familias DBD genéricas que no justifican un candidato por sí mismas.
GENERIC_DBD = frozenset({"", "other", "none", "na", "n/a", "unknown"})
#: Prefijos de HTH móvil (transposasa/integrase): no son TF de regulación.
MOBILE_DBD_PREFIXES = ("hth_tnp", "dde_tnp", "hth_psq")

#: Alias curados de ligandos. La clave canónica es un nombre normalizado del
#: grupo; cada variante se normaliza con :func:`norm_text` antes del índice.
#: Un alias es apoyo textual revisable, no una identidad química demostrada.
#: No se mezclan enantiómeros distintos con nombre propio (p. ej. D-serina no
#: se aliasa a L-serina); cuando la fuente usa el nombre base sin estereoquímica
#: se acepta como alias del grupo y se documenta la ambigüedad.
ALIAS_GROUPS: dict[str, tuple[str, ...]] = {
    "tryptophan": ("tryptophan", "l-tryptophan", "l tryptophan"),
    "camp": (
        "camp", "cyclic-amp", "cyclic amp", "3',5'-cyclic amp",
        "3 5 cyclic amp", "adenosine 3',5'-cyclic monophosphate",
        "cyclic adenosine monophosphate",
    ),
    "arabinose": (
        "arabinose", "l-arabinose", "alpha-l-arabinopyranose",
        "beta-l-arabinopyranose", "alpha-l-arabinopyanose",
    ),
    "glucose": ("glucose", "d-glucose"),
    "xylose": ("xylose", "d-xylose"),
    "trehalose": ("trehalose", "alpha,alpha-trehalose"),
    "citrate": ("citrate", "citric acid"),
    "h2o2": ("h2o2", "hydrogen peroxide"),
    "phosphate": (
        "phosphate", "inorganic phosphate", "phospate", "phosphat",
    ),
    "gtp": ("gtp", "guanosine triphosphate"),
    "atp": ("atp", "adenosine triphosphate"),
    "coa": ("coa", "coenzyme a"),
    "nadh": ("nadh", "reduced nad"),
    "arginine": ("arginine", "l-arginine"),
    "lysine": ("lysine", "l-lysine"),
    "leucine": ("leucine", "l-leucine"),
    "isoleucine": ("isoleucine", "l-isoleucine"),
    "valine": ("valine", "l-valine"),
    "glutamate": ("glutamate", "l-glutamate", "glutamic acid"),
    "glutamine": ("glutamine", "l-glutamine"),
    "glycine": ("glycine",),
    "alanine": ("alanine", "l-alanine"),
    "serine": ("serine", "l-serine"),
    "methionine": ("methionine", "l-methionine"),
    "cysteine": ("cysteine", "l-cysteine"),
    "threonine": ("threonine", "l-threonine"),
    "proline": ("proline", "l-proline"),
    "histidine": ("histidine", "l-histidine"),
    "phenylalanine": ("phenylalanine", "l-phenylalanine"),
    "tyrosine": ("tyrosine", "l-tyrosine"),
    "aspartate": ("aspartate", "l-aspartate", "aspartic acid"),
    "asparagine": ("asparagine", "l-asparagine"),
}

#: Entradas bajo ``data/``.
REGULATION_DIR = Path("regulation")
OPERON_GENES = "operon_genes.tsv"
GENES = "genes.tsv"
TF_CANDIDATES_DIR = Path("tf_candidates")
TF_CANDIDATES = "tf_candidates.tsv"

#: Entradas bajo ``out/`` (o bajo ``input_root`` si se indica).
METABOLIC_DIR = Path("metabolic_edges")
METABOLIC_TABLE = "reaction_metabolite.tsv"
EFFECTOR_DIR = Path("effector_consensus")
EFFECTOR_TABLE = "tf_effector_edges.tsv"
LIGAND_DIR = Path("tf_ligand_evidence")
LIGAND_TABLE = "tf_ligand_edges.tsv"
POCKET_DIR = Path("pocket_catalog")
POCKET_TABLE = "pockets.tsv"

DEFAULTS: dict[str, Any] = {
    "input_root": "",
    "include_transport": True,
}

RULES: tuple[str, ...] = (
    "el espacio de ligandos candidatos de un operón son todos los "
    "sustratos/productos de las reacciones de sus genes; no se inventan "
    "reacciones ni metabolitos",
    "solo son candidatos TF los que tienen DBD concreto (hmm_dbd de familia "
    "no genérica, sin HTH móvil) o tf_candidate=yes; un TF sin DBD ni "
    "rescate externo no se propone",
    "ligando conocido que coincide con un metabolito del operón (exacto, "
    "normalizado o alias curado) → evidence_type=known_ligand_match y "
    "status=candidate",
    "un ligando ubicuo (GENERIC_LIGANDS: ATP, fosfato, CoA, …) no eleva a "
    "known_ligand_match: permanece en el espacio de metabolitos, pero no es "
    "evidencia específica de regulación",
    "TF con bolsillo/estructura y sin ligando conocido → "
    "evidence_type=structural_pocket y status=theoretical_candidate, "
    "missing=ligand",
    "TF con DBD y sin ligando conocido → evidence_type=theoretical_dbd y "
    "status=theoretical_candidate, missing=ligand",
    "un operón sin reacciones/metabolitos no produce filas teóricas; "
    "missing=metabolites se registra en summary.json",
    "todo lo publicado es claim_level=theoretical_candidate: no se afirma "
    "unión, afinidad, activación/represión ni cierre de ciclos",
)

LIMITATIONS: tuple[str, ...] = (
    "Una coincidencia de nombre ligando–metabolito no demuestra unión, "
    "identidad química, afinidad ni Kd.",
    "Los candidatos estructurales/DBD se asocian al operón donde está "
    "codificado el TF (context_operon); esa cercanía genómica no demuestra "
    "que el TF regule ese operón.",
    "Un operón sin reacciones en metabolic_edges no significa ausencia de "
    "metabolismo: es cobertura incompleta de la tabla de entrada.",
    "Un TF sin ligando declarado no es un TF sin ligando: puede faltar "
    "cobertura de effector_consensus/tf_ligand_evidence.",
    "El filtro de ligandos ubicuos es una heurística editorial: un TF cuyo "
    "único ligando declarado sea ATP/fosfato/CoA no se propone como "
    "known_ligand_match aunque el nombre coincida; el número de descartes "
    "se publica en input_stats.ligand_matching.generic_ligand_skipped.",
    "Los alias curados aceptan el nombre base sin estereoquímica (p. ej. "
    "Tryptophan ≈ L-tryptophan); no distinguen enantiómeros con nombre "
    "propio.",
    "No existe gold universal de reguladores teóricos por operón: el "
    "benchmark es partial/no_gold y no se reporta F1.",
    "El módulo reutiliza tablas ya calculadas; no ejecuta Rhea, RegulonDB, "
    "PRODORIC, P2Rank, docking ni AlphaFold.",
)

BENCHMARK = {
    "status": "partial",
    "gold": False,
    "no_gold": True,
    "metric": ("cobertura de operones con espacio de metabolitos y "
               "candidatos teóricos por tipo de evidencia; sin F1"),
    "note": ("No hay gold universal de reguladores por operón construido "
             "desde el espacio de metabolitos; candidate/theoretical_candidate "
             "son estados de cobertura y procedencia, no positivos de "
             "benchmark."),
}

_GENOME_RE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9_.-]{0,127}$")
_SPLIT_RE = re.compile(r"[;|]")
#: Se conserva ``+`` porque distingue estados de oxidación (``Cu+`` no es
#: ``Cu``). El resto de separadores se colapsa a espacio.
_NON_ALNUM_RE = re.compile(r"[^0-9a-z+]+")
_ALIAS_INDEX: dict[str, str] = {
    _norm: canonical
    for canonical, forms in ALIAS_GROUPS.items()
    for _norm in (
        " ".join(_NON_ALNUM_RE.sub(" ", unicodedata.normalize(
            "NFKC", form).casefold()).split())
        for form in forms
    )
}


# ---------------------------------------------------------------------------
# Texto, números y TSV
# ---------------------------------------------------------------------------
def text(value: Any) -> str:
    """Texto de una celda sin tabs, saltos ni espacios repetidos."""
    return " ".join(
        str(value or "").replace("\t", " ").replace("\n", " ")
        .replace("\r", " ").split())


def clean(value: Any) -> str:
    """Como ``text`` pero convierte centinelas en cadena vacía."""
    value = text(value)
    return "" if value.casefold() in _NOISE else value


def _as_bool(value: Any, default: bool = True) -> bool:
    """Interpreta booleanos de GUI/CLI sin convertir ``"false"`` en True."""
    if isinstance(value, bool):
        return value
    raw = str(value if value is not None else "").strip().casefold()
    if raw in {"1", "true", "yes", "y", "t", "si", "sí", "on"}:
        return True
    if raw in {"0", "false", "no", "n", "f", "off"}:
        return False
    return default


def norm_text(value: Any) -> str:
    """Normaliza para comparar: NFKC, minúsculas y separadores a espacio."""
    value = unicodedata.normalize("NFKC", text(value)).casefold()
    return " ".join(_NON_ALNUM_RE.sub(" ", value).split())


def norm_key(value: Any) -> str:
    """Clave laxa para nombres de TF y genes (sin distinguir mayúsculas)."""
    return text(value).casefold()


def alias_key(value: Any) -> str:
    """Clave canónica de alias, o ``""`` si el nombre no está en la tabla."""
    return _ALIAS_INDEX.get(norm_text(value), "")


def clip(value: Any, limit: int = 1400) -> str:
    """Recorta un texto de evidencia sin partir el final de forma silenciosa."""
    raw = text(value)
    return raw if len(raw) <= limit else raw[:limit].rstrip() + "…"


def unique(values: Iterable[Any]) -> list[str]:
    """Valores no vacíos, sin repetir, conservando el orden."""
    out: list[str] = []
    seen: set[str] = set()
    for value in values:
        raw = text(value)
        key = raw.casefold()
        if not raw or key in seen:
            continue
        seen.add(key)
        out.append(raw)
    return out


def split_values(value: Any) -> list[str]:
    """Separa ligandos/efectores por ``;`` o ``|``; no parte comas internas."""
    raw = clean(value)
    if not raw:
        return []
    return unique(
        part.strip() for part in _SPLIT_RE.split(raw) if part.strip())


def first(row: Mapping[str, Any], *keys: str) -> str:
    """Primer valor no vacío de una fila para las claves indicadas."""
    for key in keys:
        value = clean(row.get(key))
        if value:
            return value
    return ""


def read_tsv(path: Path) -> list[dict[str, str]]:
    """Lee un TSV tolerante a BOM y a filas vacías; ``[]`` si no existe."""
    path = Path(path)
    if not path.is_file():
        return []
    try:
        with path.open(encoding="utf-8-sig", errors="replace",
                       newline="") as handle:
            rows: list[dict[str, str]] = []
            for row in csv.DictReader(handle, delimiter="\t"):
                if row and any(text(value) for value in row.values()):
                    rows.append({str(key or ""): value
                                 for key, value in row.items()})
            return rows
    except OSError:
        return []


def write_tsv(path: Path, rows: Iterable[Mapping[str, Any]],
              columns: tuple[str, ...] = REGULATOR_COLUMNS) -> Path:
    """Escribe un TSV con el contrato exacto; crea el directorio padre."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(columns),
                                delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow({column: text(row.get(column))
                             for column in columns})
    return path


def _resolve_data_root(root: Path | str) -> Path:
    """Acepta ``data`` o la raíz del proyecto que contiene ``data/``."""
    root = Path(root)
    if (root / REGULATION_DIR).is_dir():
        return root
    if (root / "data" / REGULATION_DIR).is_dir():
        return root / "data"
    return root


def _display(path: Path, project_root: Path) -> str:
    """Ruta relativa al proyecto cuando es posible."""
    try:
        return str(Path(path).resolve().relative_to(project_root.resolve()))
    except (ValueError, OSError):
        return str(path)


def _as_int(value: Any) -> int | None:
    """Entero de una celda de posición; ``None`` si no es numérica."""
    raw = clean(value)
    try:
        return int(float(raw))
    except (TypeError, ValueError):
        return None


# ---------------------------------------------------------------------------
# Estructuras de entrada
# ---------------------------------------------------------------------------
@dataclass
class InputPaths:
    """Rutas de entrada de un genoma."""

    genome: str
    data_root: Path
    input_root: Path
    project_root: Path
    operon_genes: Path
    genes: Path
    tf_candidates: Path
    metabolic_edges: Path
    effector_consensus: Path
    tf_ligand_evidence: Path
    pocket_catalog: Path


def resolve_inputs(data_root: Path, input_root: Path,
                   genome: str) -> InputPaths:
    """Construye las rutas sin comprobar su existencia."""
    data_root = _resolve_data_root(data_root)
    input_root = Path(input_root)
    project_root = data_root.parent if data_root.name == "data" else data_root
    return InputPaths(
        genome=genome,
        data_root=data_root,
        input_root=input_root,
        project_root=project_root,
        operon_genes=data_root / REGULATION_DIR / genome / OPERON_GENES,
        genes=data_root / REGULATION_DIR / genome / GENES,
        tf_candidates=(data_root / TF_CANDIDATES_DIR / genome
                       / TF_CANDIDATES),
        metabolic_edges=(input_root / METABOLIC_DIR / genome
                         / METABOLIC_TABLE),
        effector_consensus=(input_root / EFFECTOR_DIR / genome
                            / EFFECTOR_TABLE),
        tf_ligand_evidence=(input_root / LIGAND_DIR / genome
                            / LIGAND_TABLE),
        pocket_catalog=(input_root / POCKET_DIR / genome / POCKET_TABLE),
    )


@dataclass(frozen=True)
class GeneInfo:
    """Identificadores de un gen anotado."""

    gene_id: str
    gene_name: str = ""
    locus_tag: str = ""
    acc: str = ""
    product: str = ""


@dataclass(frozen=True)
class OperonGene:
    """Gen dentro de un operón, con sus alias para resolver metabolismos."""

    gene_id: str
    display: str
    aliases: frozenset[str]


@dataclass
class OperonInfo:
    """Operón con sus genes ordenados por posición y su etiqueta legible."""

    operon_id: str
    genes: list[OperonGene] = field(default_factory=list)
    label: str = ""


@dataclass
class OperonLookup:
    """Índices gen → operón por tipo de identificador."""

    by_gene_id: dict[str, set[str]] = field(
        default_factory=lambda: defaultdict(set))
    by_locus_tag: dict[str, set[str]] = field(
        default_factory=lambda: defaultdict(set))
    by_gene_name: dict[str, set[str]] = field(
        default_factory=lambda: defaultdict(set))
    by_acc: dict[str, set[str]] = field(
        default_factory=lambda: defaultdict(set))


@dataclass(frozen=True)
class MetEdge:
    """Una fila reutilizable de ``reaction_metabolite.tsv``."""

    gene: str
    protein_id: str
    reaction: str
    metabolite: str
    role: str
    status: str


@dataclass(frozen=True)
class OperonMetabolite:
    """Una fila deduplicada de ``operon_metabolites.tsv``."""

    operon_id: str
    gene: str
    reaction: str
    metabolite: str
    role: str
    metabolite_key: str


@dataclass(frozen=True)
class TFCandidate:
    """Fila de ``tf_candidates.tsv`` con lo necesario para clasificar.

    ``key`` es ``protein_id`` (o el gen si falta) en minúsculas: identifica al
    candidato sin confundir dos proteínas homónimas.
    """

    protein_id: str
    gene: str
    tf_candidate: str
    dbd_family: str
    architecture: str
    family_action: str
    tf_family: str
    context_operon: str
    status: str
    confidence: str
    evidence: str

    @property
    def key(self) -> str:
        return norm_key(self.protein_id or self.gene)

    @property
    def display(self) -> str:
        return self.gene or self.protein_id


@dataclass(frozen=True)
class LigandRef:
    """Ligando conocido declarado por una fuente para un TF."""

    tf: str
    protein_id: str
    ligand: str
    source: str
    status: str
    ligand_type: str


@dataclass
class LigandEvidence:
    """Ligandos conocidos indexados por nombre de TF y por proteína."""

    refs: list[LigandRef] = field(default_factory=list)
    by_name: dict[str, list[LigandRef]] = field(
        default_factory=lambda: defaultdict(list))
    by_protein: dict[str, list[LigandRef]] = field(
        default_factory=lambda: defaultdict(list))
    stats: dict[str, Any] = field(default_factory=dict)


@dataclass
class KnownMatch:
    """Coincidencia conocida ligando → metabolito para un operón y TF."""

    operon_id: str
    candidate: TFCandidate
    ligand: str
    ligand_group: str
    metabolite: str
    level: str
    score: float
    sources: set[str] = field(default_factory=set)


# ---------------------------------------------------------------------------
# Carga de genes y operones
# ---------------------------------------------------------------------------
def load_genes(path: Path) -> dict[str, GeneInfo]:
    """Índice ``gene_id`` (minúsculas) → :class:`GeneInfo`.

    ``genes.tsv`` es opcional: sin él, los alias de gen se limitan a
    ``operon_genes.tsv``.
    """
    genes: dict[str, GeneInfo] = {}
    for row in read_tsv(path):
        gene_id = first(row, "gene_id", "protein_id", "locus_tag")
        if not gene_id:
            continue
        genes[norm_key(gene_id)] = GeneInfo(
            gene_id=gene_id,
            gene_name=clean(row.get("gene_name")),
            locus_tag=clean(row.get("locus_tag")),
            acc=clean(row.get("acc")),
            product=clean(row.get("product")),
        )
    return genes


def _operon_label(genes: Iterable[OperonGene]) -> str:
    """Etiqueta legible: ``gen`` o ``primer_gen..último_gen``."""
    names = [gene.display for gene in genes if gene.display]
    if not names:
        return ""
    if len(names) == 1 or names[0] == names[-1]:
        return names[0]
    return f"{names[0]}..{names[-1]}"


def load_operons(path: Path,
                 genes: Mapping[str, GeneInfo] | None = None,
                 ) -> tuple[dict[str, OperonInfo], OperonLookup]:
    """Carga operón → genes y construye los índices de resolución.

    Los genes se ordenan por ``position`` cuando es numérica y, si no, por
    orden de aparición. Los alias incluyen ``gene_id``, ``gene_name``,
    ``locus_tag``, ``protein_id`` del propio operón y los de ``genes.tsv``.
    """
    genes = genes or {}
    raw: dict[str, list[tuple[int, int, dict[str, str]]]] = defaultdict(list)
    for order, row in enumerate(read_tsv(path)):
        operon_id = first(row, "operon_id", "operon", "id")
        if not operon_id:
            continue
        position = _as_int(row.get("position"))
        key = position if position is not None else order
        raw[operon_id].append((key, order, row))

    operons: dict[str, OperonInfo] = {}
    lookup = OperonLookup()
    for operon_id in sorted(raw):
        rows = sorted(raw[operon_id],
                      key=lambda item: (item[0], item[1]))
        operon_genes: list[OperonGene] = []
        for _key, _order, row in rows:
            gene_id = first(row, "gene_id", "protein_id")
            info = genes.get(norm_key(gene_id), GeneInfo(gene_id=gene_id))
            display = (first(row, "gene_name", "locus_tag")
                       or info.gene_name or info.locus_tag or gene_id)
            aliases = {
                norm_key(value) for value in (
                    gene_id,
                    row.get("gene_name"),
                    row.get("locus_tag"),
                    row.get("protein_id"),
                    info.gene_id, info.gene_name, info.locus_tag, info.acc,
                )
                if clean(value)
            }
            operon_gene = OperonGene(
                gene_id=gene_id, display=display,
                aliases=frozenset(aliases))
            operon_genes.append(operon_gene)
            # Cada índice guarda solo su tipo de identificador: el nombre de
            # gen puede repetirse ("Purine", "T-box") y no debe usarse como
            # gene_id para resolver pertenencia.
            gene_key = norm_key(gene_id)
            if gene_key:
                lookup.by_gene_id[gene_key].add(operon_id)
            locus_tag = clean(row.get("locus_tag")) or info.locus_tag
            if locus_tag:
                lookup.by_locus_tag[norm_key(locus_tag)].add(operon_id)
            gene_name = clean(row.get("gene_name")) or info.gene_name
            if gene_name:
                lookup.by_gene_name[norm_key(gene_name)].add(operon_id)
            if info.acc:
                lookup.by_acc[norm_key(info.acc)].add(operon_id)
        operon = OperonInfo(
            operon_id=operon_id, genes=operon_genes,
            label=_operon_label(operon_genes) or operon_id)
        operons[operon_id] = operon
    return operons, lookup


# ---------------------------------------------------------------------------
# Carga de metabolismo
# ---------------------------------------------------------------------------
def load_metabolic_edges(path: Path, *,
                         include_transport: bool = True,
                         ) -> tuple[list[MetEdge], dict[str, Any]]:
    """Carga gen → reacción → metabolito desde ``reaction_metabolite.tsv``.

    Se exige metabolito y reacción no vacíos y un ``role`` conocido. Las filas
    con ``status=transport_reaction`` se incluyen por defecto (opción
    ``include_transport``); el transporte no se convierte en biosíntesis.
    """
    edges: list[MetEdge] = []
    stats: Counter[str] = Counter()
    for row in read_tsv(path):
        stats["rows"] += 1
        metabolite = clean(row.get("metabolite"))
        reaction = first(row, "reaction_id", "rhea_id", "reaction")
        role = clean(row.get("role")).casefold()
        status = clean(row.get("status"))
        if not metabolite or not reaction:
            stats["skipped_without_metabolite_or_reaction"] += 1
            continue
        if role not in ROLES:
            stats["skipped_unknown_role"] += 1
            continue
        if status == TRANSPORT_STATUS:
            stats["transport_rows"] += 1
            if not include_transport:
                stats["skipped_transport"] += 1
                continue
        gene = first(row, "gene", "gene_name", "locus_tag")
        edge = MetEdge(
            gene=gene,
            protein_id=first(row, "protein_id", "gene_id"),
            reaction=reaction,
            metabolite=metabolite,
            role=role,
            status=status,
        )
        edges.append(edge)
        stats[f"role:{role}"] += 1
    stats["kept"] = len(edges)
    return edges, dict(stats)


def _operons_for_edge(edge: MetEdge,
                      lookup: OperonLookup) -> tuple[set[str], bool]:
    """Operones de una arista metabólica y si hubo ambigüedad por nombre.

    Prioridad: proteína/``gene_id`` → accesión → locus_tag → nombre de gen.
    El nombre de gen solo se usa si resuelve a un único operón (en genomas
    con nombres de característica repetidos no se inventa la pertenencia).
    """
    protein_key = norm_key(edge.protein_id)
    gene_key = norm_key(edge.gene)
    for index in (lookup.by_gene_id, lookup.by_acc):
        operons = index.get(protein_key, set())
        if operons:
            return set(operons), False
    operons = lookup.by_locus_tag.get(gene_key, set())
    if operons:
        return set(operons), False
    operons = lookup.by_gene_name.get(gene_key, set())
    if len(operons) == 1:
        return set(operons), False
    if len(operons) > 1:
        return set(), True
    return set(), False


def build_operon_metabolites(
        genome: str,
        operons: Mapping[str, OperonInfo],
        edges: Iterable[MetEdge],
        lookup: OperonLookup,
        source: str,
) -> tuple[list[dict[str, str]], dict[str, list[OperonMetabolite]],
           dict[str, Any]]:
    """Construye las filas deduplicadas por operón × metabolito × rol.

    Devuelve ``(rows, space, stats)``. ``space`` es el índice de metabolitos
    únicos (normalizados) por operón y se usa para comparar con ligandos.
    """
    stats: Counter[str] = Counter()
    by_operon: dict[str, list[OperonMetabolite]] = defaultdict(list)
    seen: dict[str, set[tuple[str, str]]] = defaultdict(set)
    for edge in edges:
        stats["edges"] += 1
        operon_ids, ambiguous = _operons_for_edge(edge, lookup)
        if ambiguous:
            stats["edges_ambiguous_gene_name"] += 1
            continue
        if not operon_ids:
            stats["edges_without_operon"] += 1
            continue
        for operon_id in sorted(operon_ids):
            if operon_id not in operons:
                stats["edges_without_operon"] += 1
                continue
            metabolite_key = norm_text(edge.metabolite)
            key = (metabolite_key, edge.role)
            if key in seen[operon_id]:
                stats["duplicates_removed"] += 1
                continue
            seen[operon_id].add(key)
            by_operon[operon_id].append(OperonMetabolite(
                operon_id=operon_id,
                gene=edge.gene,
                reaction=edge.reaction,
                metabolite=edge.metabolite,
                role=edge.role,
                metabolite_key=metabolite_key,
            ))
            stats[f"role:{edge.role}"] += 1

    rows: list[dict[str, str]] = []
    for operon_id in sorted(by_operon):
        operon = operons[operon_id]
        for item in sorted(
                by_operon[operon_id],
                key=lambda entry: (ROLES.index(entry.role),
                                   entry.metabolite_key, entry.metabolite,
                                   norm_key(entry.gene),
                                   entry.reaction)):
            rows.append({
                "genome": genome,
                "operon_id": operon_id,
                "operon_label": operon.label,
                "gene": item.gene,
                "reaction": item.reaction,
                "metabolite": item.metabolite,
                "role": item.role,
                "source": source,
            })
    stats["rows"] = len(rows)
    stats["operons_with_metabolites"] = len(by_operon)
    stats["metabolites_with_role"] = sum(
        len(values) for values in by_operon.values())
    return rows, dict(by_operon), dict(stats)


# ---------------------------------------------------------------------------
# Carga de candidatos TF
# ---------------------------------------------------------------------------
def has_dbd(candidate: TFCandidate) -> bool:
    """¿El candidato tiene DBD concreto o ``tf_candidate=yes``?

    Se acepta ``tf_candidate=yes`` (rescate externo/homología) y, en su
    defecto, un ``hmm_dbd`` de familia no genérica que no sea HTH móvil ni
    haya sido vetado por arquitectura.
    """
    if clean(candidate.tf_candidate).casefold() == "yes":
        return True
    family = clean(candidate.dbd_family).casefold()
    if not family or family in GENERIC_DBD:
        return False
    if family.startswith(MOBILE_DBD_PREFIXES) or "transpos" in family:
        return False
    if clean(candidate.architecture).casefold() == "non_tf_mobile":
        return False
    if clean(candidate.family_action).casefold() == "veto":
        return False
    return True


def dbd_label(candidate: TFCandidate) -> str:
    """Etiqueta de DBD para la salida: familia HMM o rescate externo."""
    family = clean(candidate.dbd_family)
    if family:
        return family
    if clean(candidate.tf_candidate).casefold() == "yes":
        return "external_tf_candidate"
    return ""


def load_tf_candidates(path: Path) -> tuple[list[TFCandidate], dict[str, Any]]:
    """Carga ``tf_candidates.tsv`` y lo necesario para clasificar candidatos."""
    candidates: list[TFCandidate] = []
    seen: set[str] = set()
    stats: Counter[str] = Counter()
    for row in read_tsv(path):
        stats["rows"] += 1
        protein_id = first(row, "protein_id", "gene_id")
        gene = first(row, "gene", "gene_name", "locus_tag")
        if not protein_id and not gene:
            stats["skipped_without_identity"] += 1
            continue
        candidate = TFCandidate(
            protein_id=protein_id,
            gene=gene,
            tf_candidate=clean(row.get("tf_candidate")),
            dbd_family=first(row, "hmm_dbd", "dbd", "dbd_family"),
            architecture=clean(row.get("architecture")),
            family_action=clean(row.get("family_action")),
            tf_family=clean(row.get("tf_family")),
            context_operon=first(row, "context_operon", "operon"),
            status=clean(row.get("status")),
            confidence=clean(row.get("confidence")),
            evidence=clean(row.get("evidence")),
        )
        if candidate.key in seen:
            stats["duplicates_removed"] += 1
            continue
        seen.add(candidate.key)
        candidates.append(candidate)
        if has_dbd(candidate):
            stats["pass_dbd_filter"] += 1
            if clean(candidate.tf_candidate).casefold() == "yes":
                stats["tf_candidate_yes"] += 1
            if clean(candidate.dbd_family):
                stats["with_hmm_dbd"] += 1
            if candidate.context_operon:
                stats["with_context_operon"] += 1
    stats["candidates"] = len(candidates)
    return candidates, dict(stats)


# ---------------------------------------------------------------------------
# Carga de evidencia de ligando y bolsillo
# ---------------------------------------------------------------------------
def load_ligand_evidence(ligand_path: Path,
                         effector_path: Path) -> LigandEvidence:
    """Une ligando conocido de ``tf_ligand_edges`` y ``tf_effector_edges``.

    Se aceptan filas con ligando/efector no vacío cuyo estado no sea
    ``no_data``/``not_checked``. Una misma pareja puede venir de ambas
    fuentes; la procedencia se conserva en ``evidence`` de la tabla y en el
    resumen agregado.
    """
    evidence = LigandEvidence()
    stats: Counter[str] = Counter()

    def add(ref: LigandRef) -> None:
        evidence.refs.append(ref)
        stats[f"source:{ref.source}"] += 1
        stats[f"status:{ref.status or 'sin_estado'}"] += 1
        if ref.protein_id:
            evidence.by_protein[norm_key(ref.protein_id)].append(ref)
        if ref.tf:
            evidence.by_name[norm_key(ref.tf)].append(ref)

    for source, path, fields in (
            ("tf_ligand_evidence", ligand_path,
             ("ligand", "ligand_type")),
            ("effector_consensus", effector_path,
             ("effector", "effector_type"))):
        for row in read_tsv(path):
            stats[f"rows:{source}"] += 1
            raw = clean(row.get(fields[0]))
            status = clean(row.get("status"))
            if not raw or status.casefold() in NO_LIGAND_STATUSES:
                stats[f"rows_without_ligand:{source}"] += 1
                continue
            tf = first(row, "tf", "gene", "gene_name")
            protein_id = first(row, "protein_id", "gene_id")
            ligand_type = first(row, fields[1])
            for ligand in split_values(raw):
                add(LigandRef(
                    tf=tf, protein_id=protein_id, ligand=ligand,
                    source=source, status=status,
                    ligand_type=ligand_type))
                stats["ligand_values"] += 1
    stats["tfs_with_ligand"] = len(
        {norm_key(ref.tf) for ref in evidence.refs if ref.tf}
        | {norm_key(ref.protein_id) for ref in evidence.refs
           if ref.protein_id})
    stats["unique_ligands"] = len(
        {norm_text(ref.ligand) for ref in evidence.refs})
    evidence.stats = dict(stats)
    return evidence


def load_pocket_proteins(ligand_path: Path,
                         pocket_path: Path) -> tuple[set[str], dict[str, Any]]:
    """Proteínas con bolsillo/estructura ya publicado (minúsculas).

    Fuentes: ``tf_ligand_edges.tsv`` (``pocket_id`` no vacío) y, si existe,
    ``pocket_catalog/<genoma>/pockets.tsv`` (una fila por bolsillo).
    """
    proteins: set[str] = set()
    stats: Counter[str] = Counter()
    for row in read_tsv(ligand_path):
        if clean(row.get("pocket_id")):
            protein_id = first(row, "protein_id", "gene_id")
            if protein_id:
                proteins.add(norm_key(protein_id))
                stats["from_tf_ligand_edges"] += 1
    catalog_proteins: set[str] = set()
    for row in read_tsv(pocket_path):
        protein_id = first(row, "protein_id", "protein")
        if protein_id:
            catalog_proteins.add(norm_key(protein_id))
    proteins |= catalog_proteins
    stats["from_pocket_catalog"] = len(catalog_proteins)
    stats["pocket_proteins"] = len(proteins)
    return proteins, dict(stats)


# ---------------------------------------------------------------------------
# Coincidencia ligando ↔ metabolito
# ---------------------------------------------------------------------------
def match_ligand(ligand: Any, metabolite: Any) -> tuple[str, float] | None:
    """Clasifica la coincidencia de nombre entre un ligando y un metabolito.

    Devuelve ``(match_level, score)`` o ``None``. Niveles:
    ``exact`` (misma cadena), ``normalized`` (NFKC/minúsculas/separadores) y
    ``alias`` (grupo curado). Es una heurística textual, no química.
    """
    ligand_text = text(ligand)
    metabolite_text = text(metabolite)
    if not ligand_text or not metabolite_text:
        return None
    if ligand_text == metabolite_text:
        return "exact", MATCH_SCORES["exact"]
    ligand_norm = norm_text(ligand_text)
    if ligand_norm and ligand_norm == norm_text(metabolite_text):
        return "normalized", MATCH_SCORES["normalized"]
    ligand_alias = alias_key(ligand_text)
    if ligand_alias and ligand_alias == alias_key(metabolite_text):
        return "alias", MATCH_SCORES["alias"]
    return None


def _metabolite_space(
        metabolites: Iterable[OperonMetabolite],
) -> tuple[dict[str, str], dict[str, str], list[str]]:
    """Índice normalizado y de alias del espacio de metabolitos de un operón.

    Devuelve ``(by_norm, by_alias, labels)``; las etiquetas se deduplican por
    nombre normalizado y se ordenan de forma determinista.
    """
    by_norm: dict[str, str] = {}
    by_alias: dict[str, str] = {}
    for item in metabolites:
        label = by_norm.setdefault(item.metabolite_key, item.metabolite)
        alias = alias_key(label)
        if alias:
            by_alias.setdefault(alias, label)
    labels = sorted(set(by_norm.values()),
                    key=lambda value: (norm_text(value), value))
    return by_norm, by_alias, labels


def _known_ligands_for(
        candidate: TFCandidate,
        evidence: LigandEvidence,
) -> list[LigandRef]:
    """Ligandos conocidos del candidato, sin repetir por nombre de ligando."""
    refs: list[LigandRef] = []
    refs.extend(evidence.by_protein.get(norm_key(candidate.protein_id), ()))
    refs.extend(evidence.by_name.get(norm_key(candidate.gene), ()))
    deduped: dict[str, LigandRef] = {}
    for ref in refs:
        key = norm_text(ref.ligand)
        if not key:
            continue
        current = deduped.get(key)
        if current is None or (
                current.source == "effector_consensus"
                and ref.source == "tf_ligand_evidence"):
            # La evidencia estructural explícita del TF gana la etiqueta.
            deduped[key] = ref
    return [deduped[key] for key in sorted(deduped)]


def build_known_matches(
        pool: Iterable[TFCandidate],
        metabolite_space: Mapping[str, tuple[
            dict[str, str], dict[str, str], list[str]]],
        evidence: LigandEvidence,
) -> tuple[dict[tuple[str, str, str], KnownMatch], dict[str, Any]]:
    """Busca ligandos conocidos dentro del espacio de metabolitos de cada operón.

    Deduplica por ``(operón, TF, grupo de ligando)`` conservando la mejor
    coincidencia (exacta > normalizada > alias). Un TF con dos ligandos de
    grupos distintos puede producir dos filas: son dos hipótesis distintas.
    """
    matches: dict[tuple[str, str, str], KnownMatch] = {}
    stats: Counter[str] = Counter()
    known_ligands: dict[str, list[LigandRef]] = {}
    for candidate in pool:
        refs = _known_ligands_for(candidate, evidence)
        if not refs:
            continue
        known_ligands[candidate.key] = refs
        stats["tfs_with_known_ligand"] += 1
        prepared = [(ref, norm_text(ref.ligand), alias_key(ref.ligand))
                    for ref in refs]
        for operon_id, (by_norm, by_alias, _labels) in metabolite_space.items():
            for ref, ligand_norm, ligand_alias in prepared:
                if not ligand_norm:
                    continue
                # Un ligando ubicuo (ATP, fosfato, CoA…) no es evidencia
                # específica de regulación. Se compara también por alias para
                # cubrir variantes como "Inorganic phosphate" o "Phospate".
                if (ligand_norm in GENERIC_LIGANDS
                        or (ligand_alias
                            and ligand_alias in GENERIC_LIGANDS)):
                    stats["generic_ligand_skipped"] += 1
                    continue
                metabolite = by_norm.get(ligand_norm)
                level = ""
                if metabolite is not None:
                    level = ("exact" if text(ref.ligand) == text(metabolite)
                             else "normalized")
                elif ligand_alias and ligand_alias in by_alias:
                    metabolite = by_alias[ligand_alias]
                    level = "alias"
                if not level:
                    continue
                score = MATCH_SCORES[level]
                group = ligand_alias or ligand_norm
                key = (operon_id, candidate.key, group)
                current = matches.get(key)
                if current is None or score > current.score:
                    matches[key] = KnownMatch(
                        operon_id=operon_id, candidate=candidate,
                        ligand=ref.ligand, ligand_group=group,
                        metabolite=metabolite, level=level, score=score,
                        sources={ref.source})
                else:
                    current.sources.add(ref.source)
                stats["matches"] += 1
    stats["unique_matches"] = len(matches)
    stats["tfs_with_match"] = len(
        {match.candidate.key for match in matches.values()})
    stats["operons_with_match"] = len(
        {match.operon_id for match in matches.values()})
    return matches, {
        **dict(stats),
        "known_ligands": known_ligands,
    }


# ---------------------------------------------------------------------------
# Construcción de salidas
# ---------------------------------------------------------------------------
def _score_text(score: float) -> str:
    """Formatea el score heurístico con un decimal estable."""
    return f"{score:.1f}"


def _regulator_row(
        genome: str,
        operon: OperonInfo,
        rows_space: tuple[dict[str, str], dict[str, str], list[str]],
        candidate: TFCandidate,
        *,
        known_ligand: str = "",
        matched_metabolite: str = "",
        evidence_type: str,
        score: float,
        missing: str,
) -> dict[str, str]:
    """Fila del contrato ``theoretical_regulators.tsv``."""
    _by_norm, _by_alias, labels = rows_space
    return {
        "genome": genome,
        "operon_id": operon.operon_id,
        "operon_label": operon.label,
        "operon_metabolites": "; ".join(labels),
        "n_metabolites": str(len(labels)),
        "candidate_tf": candidate.display,
        "protein_id": candidate.protein_id,
        "dbd": dbd_label(candidate),
        "known_ligand": known_ligand,
        "matched_metabolite": matched_metabolite,
        "evidence_type": evidence_type,
        "score": _score_text(score),
        "claim_level": CLAIM_LEVEL,
        "status": (STATUS_CANDIDATE if evidence_type == EVIDENCE_KNOWN
                   else STATUS_THEORETICAL),
        "missing": missing,
    }


def build(
        data_root: Path | str,
        genome: str,
        out_root: Path | str | None = None,
        *,
        input_root: Path | str | None = None,
        include_transport: bool = True,
) -> dict[str, Any]:
    """Construye filas y resumen sin escribir en disco.

    ``out_root`` es la raíz de escritura prevista; ``input_root`` permite leer
    los artefactos ``out/`` desde otra raíz ya calculada (p. ej.
    ``results/five_species``). El módulo nunca escribe fuera de ``out_root``.
    """
    genome = text(genome)
    if not genome:
        raise ValueError("Falta el genoma.")
    if not _GENOME_RE.match(genome):
        raise ValueError(f"Nombre de genoma no válido: {genome!r}")
    if out_root is None and input_root is None:
        raise ValueError("Se necesita out_root o input_root para leer artefactos.")
    data = _resolve_data_root(Path(data_root))
    read_root = Path(input_root) if input_root is not None else Path(out_root)
    write_root = Path(out_root) if out_root is not None else read_root
    paths = resolve_inputs(data, read_root, genome)

    warnings: list[str] = []
    inputs: dict[str, dict[str, Any]] = {}

    def register_input(name: str, path: Path) -> list[dict[str, str]]:
        rows = read_tsv(path)
        inputs[name] = {
            "path": _display(path, paths.project_root),
            "present": path.is_file(),
            "rows": len(rows),
        }
        return rows

    operon_rows = register_input("operon_genes", paths.operon_genes)
    gene_rows = register_input("genes", paths.genes)
    register_input("tf_candidates", paths.tf_candidates)
    register_input("metabolic_edges", paths.metabolic_edges)
    register_input("effector_consensus", paths.effector_consensus)
    register_input("tf_ligand_evidence", paths.tf_ligand_evidence)
    register_input("pocket_catalog", paths.pocket_catalog)

    # -- operones ---------------------------------------------------------
    genes = load_genes(paths.genes)
    operons, lookup = load_operons(paths.operon_genes, genes)
    if not operon_rows:
        warnings.append(
            f"Falta data/regulation/{genome}/operon_genes.tsv (o está "
            "vacío): no se pueden construir operones ni candidatos.")
    elif not gene_rows:
        warnings.append(
            f"Falta data/regulation/{genome}/genes.tsv: alias de gen "
            "limitados a operon_genes.tsv.")

    # -- metabolismo ------------------------------------------------------
    edges, edge_stats = load_metabolic_edges(
        paths.metabolic_edges, include_transport=include_transport)
    if not paths.metabolic_edges.is_file():
        warnings.append(
            f"Falta out/metabolic_edges/{genome}/reaction_metabolite.tsv: "
            "ningún operón tendrá espacio de metabolitos "
            "(missing=metabolites).")
    elif not edges:
        warnings.append(
            f"out/metabolic_edges/{genome}/reaction_metabolite.tsv no tiene "
            "filas utilizables: ningún operón tendrá espacio de metabolitos "
            "(missing=metabolites).")
    met_source = _display(paths.metabolic_edges, paths.project_root)
    metabolite_rows, metabolite_by_operon, metabolite_stats = (
        build_operon_metabolites(
            genome, operons, edges, lookup, met_source))
    if edges and not metabolite_by_operon:
        warnings.append(
            "Las aristas metabólicas no se pudieron asignar a ningún operón "
            "por gene_id/locus_tag/gene_name: revisa los identificadores.")
    if not include_transport and edge_stats.get("skipped_transport"):
        warnings.append(
            f"Excluidas {edge_stats['skipped_transport']} fila(s) "
            "status=transport_reaction por include_transport=false.")

    metabolite_space: dict[str, tuple[
        dict[str, str], dict[str, str], list[str]]] = {}
    for operon_id, items in metabolite_by_operon.items():
        metabolite_space[operon_id] = _metabolite_space(items)

    # -- TF candidatos y ligandos ----------------------------------------
    all_candidates, tf_stats = load_tf_candidates(paths.tf_candidates)
    pool = [candidate for candidate in all_candidates if has_dbd(candidate)]
    if not paths.tf_candidates.is_file():
        warnings.append(
            f"Falta data/tf_candidates/{genome}/tf_candidates.tsv: no se "
            "proponen candidatos de regulador TF.")
    elif not pool:
        warnings.append(
            "Ningún candidato TF pasa el filtro de DBD/tf_candidate=yes; "
            "no se proponen reguladores teóricos.")

    ligand_evidence = load_ligand_evidence(
        paths.tf_ligand_evidence, paths.effector_consensus)
    ligand_sources_present = (paths.tf_ligand_evidence.is_file()
                              or paths.effector_consensus.is_file())
    if not paths.tf_ligand_evidence.is_file():
        warnings.append(
            f"Falta out/tf_ligand_evidence/{genome}/tf_ligand_edges.tsv: "
            "known_ligand_match solo usa effector_consensus y no hay apoyo "
            "de bolsillo desde esa fuente.")
    if not paths.effector_consensus.is_file():
        warnings.append(
            f"Falta out/effector_consensus/{genome}/tf_effector_edges.tsv: "
            "known_ligand_match solo usa tf_ligand_evidence.")
    if not ligand_sources_present:
        warnings.append(
            "Faltan ambas fuentes de ligando conocido: no se puede clasificar "
            "known_ligand_match ni afirmar ausencia de ligando "
            "(missing=ligand_evidence en filas de contexto).")

    pocket_proteins, pocket_stats = load_pocket_proteins(
        paths.tf_ligand_evidence, paths.pocket_catalog)
    if not paths.pocket_catalog.is_file():
        warnings.append(
            f"out/pocket_catalog/{genome}/pockets.tsv es opcional y no está: "
            "structural_pocket solo puede venir de tf_ligand_edges.tsv.")
    if not pocket_proteins and ligand_sources_present:
        warnings.append(
            "No hay proteínas con bolsillo publicado: no se emitirán filas "
            "structural_pocket en este genoma.")

    # -- coincidencias conocidas -----------------------------------------
    known_matches, known_stats = build_known_matches(
        pool, metabolite_space, ligand_evidence)
    known_ligands = known_stats.pop("known_ligands", {})
    theoretical_rows: list[dict[str, str]] = []
    by_evidence: Counter[str] = Counter()
    by_status: Counter[str] = Counter()
    by_missing: Counter[str] = Counter()
    by_ligand_group: Counter[str] = Counter()
    by_candidate_tf: Counter[str] = Counter()
    by_dbd_family: Counter[str] = Counter()
    by_ligand_source: Counter[str] = Counter()
    seen_rows: set[tuple[str, str, str, str]] = set()

    for match in sorted(
            known_matches.values(),
            key=lambda item: (
                item.operon_id, item.candidate.key,
                -item.score, item.ligand_group)):
        operon = operons.get(match.operon_id)
        space = metabolite_space.get(match.operon_id)
        if operon is None or space is None:
            continue
        dedupe_key = (match.operon_id, match.candidate.key,
                      EVIDENCE_KNOWN, norm_text(match.metabolite))
        if dedupe_key in seen_rows:
            continue
        seen_rows.add(dedupe_key)
        row = _regulator_row(
            genome, operon, space, match.candidate,
            known_ligand=match.ligand,
            matched_metabolite=match.metabolite,
            evidence_type=EVIDENCE_KNOWN, score=match.score, missing="")
        theoretical_rows.append(row)
        by_evidence[EVIDENCE_KNOWN] += 1
        by_status[STATUS_CANDIDATE] += 1
        by_ligand_group[match.ligand_group] += 1
        by_candidate_tf[match.candidate.display] += 1
        by_dbd_family[dbd_label(match.candidate) or "sin_dbd"] += 1
        for source in match.sources:
            by_ligand_source[source] += 1

    # -- candidatos de contexto (TF codificado en el operón) --------------
    skipped_context: Counter[str] = Counter()
    for candidate in pool:
        operon_id = clean(candidate.context_operon)
        if not operon_id:
            skipped_context["sin_context_operon"] += 1
            continue
        operon = operons.get(operon_id)
        space = metabolite_space.get(operon_id)
        if operon is None:
            skipped_context["context_operon_desconocido"] += 1
            continue
        known_refs = known_ligands.get(candidate.key)
        if known_refs:
            # Tiene ligando declarado: si coincide ya está en known_matches;
            # si no coincide, no se etiqueta como "sin ligando".
            skipped_context["con_ligando_sin_coincidencia"] += 1
            continue
        if space is None:
            skipped_context["operon_sin_metabolitos"] += 1
            continue
        if candidate.protein_id and norm_key(candidate.protein_id) in (
                pocket_proteins):
            evidence_type = EVIDENCE_POCKET
            score = EVIDENCE_SCORES[EVIDENCE_POCKET]
            missing = MISSING_LIGAND
            by_evidence[EVIDENCE_POCKET] += 1
        else:
            evidence_type = EVIDENCE_DBD
            score = EVIDENCE_SCORES[EVIDENCE_DBD]
            missing = (MISSING_LIGAND if ligand_sources_present
                       else MISSING_LIGAND_EVIDENCE)
            by_evidence[EVIDENCE_DBD] += 1
        row = _regulator_row(
            genome, operon, space, candidate,
            evidence_type=evidence_type, score=score, missing=missing)
        theoretical_rows.append(row)
        by_status[STATUS_THEORETICAL] += 1
        by_missing[missing] += 1
        by_candidate_tf[candidate.display] += 1
        by_dbd_family[dbd_label(candidate) or "sin_dbd"] += 1

    # -- orden y deduplicación final -------------------------------------
    theoretical_rows.sort(key=lambda row: (
        row["operon_id"],
        EVIDENCE_PRIORITY.get(row["evidence_type"], 99),
        norm_key(row["candidate_tf"]),
        row["protein_id"],
        norm_text(row["matched_metabolite"]),
    ))
    metabolite_rows.sort(key=lambda row: (
        row["operon_id"], ROLES.index(row["role"])
        if row["role"] in ROLES else 99,
        norm_text(row["metabolite"]), norm_key(row["gene"]),
        row["reaction"],
    ))

    # -- resumen ----------------------------------------------------------
    n_operons = len(operons)
    n_with_metabolites = len(metabolite_by_operon)
    operons_without_metabolites = sorted(
        set(operons) - set(metabolite_by_operon))
    operons_with_candidates = len(
        {row["operon_id"] for row in theoretical_rows})
    n_known = by_status.get(STATUS_CANDIDATE, 0)
    n_theoretical = by_status.get(STATUS_THEORETICAL, 0)
    total_theoretical = len(theoretical_rows)
    summary_missing = {
        MISSING_METABOLITES: {
            "n_operons": len(operons_without_metabolites),
            "sample": operons_without_metabolites[:20],
            "note": ("Operones sin reacciones/metabolitos en la tabla de "
                     "entrada: no producen filas teóricas (no se inventan "
                     "candidatos)."),
        },
        MISSING_LIGAND: {
            "n_rows": by_missing.get(MISSING_LIGAND, 0),
            "note": "Filas con bolsillo/DBD y ligando desconocido.",
        },
        MISSING_LIGAND_EVIDENCE: {
            "n_rows": by_missing.get(MISSING_LIGAND_EVIDENCE, 0),
            "note": ("Filas de contexto sin fuentes de ligando: no se puede "
                     "afirmar ausencia de ligando."),
        },
    }
    coverage = {
        "operons_with_metabolites_over_total": (
            round(n_with_metabolites / n_operons, 4) if n_operons else 0.0),
        "operons_with_candidates_over_with_metabolites": (
            round(operons_with_candidates / n_with_metabolites, 4)
            if n_with_metabolites else 0.0),
    }
    summary = {
        "module": MODULE_ID,
        "version": VERSION,
        "genome": genome,
        "status": "ok",
        "claim_level": CLAIM_LEVEL,
        "evidence_types": list(EVIDENCE_TYPES),
        "statuses": list(STATUSES),
        "binding_claim": False,
        "regulatory_link_claim": False,
        "cycle_closure": False,
        "benchmark": dict(BENCHMARK),
        "columns": {
            "operon_metabolites": list(METABOLITE_COLUMNS),
            "theoretical_regulators": list(REGULATOR_COLUMNS),
        },
        "score_heuristic": {
            "exact": MATCH_SCORES["exact"],
            "normalized": MATCH_SCORES["normalized"],
            "alias": MATCH_SCORES["alias"],
            "structural_pocket": EVIDENCE_SCORES[EVIDENCE_POCKET],
            "theoretical_dbd": EVIDENCE_SCORES[EVIDENCE_DBD],
            "note": ("Heurística de coincidencia de nombre y de tipo de "
                     "evidencia; no es probabilidad, afinidad ni Kd."),
        },
        "inputs": inputs,
        "input_stats": {
            "operon_genes": {
                "rows": len(operon_rows),
                "operons": n_operons,
            },
            "genes": {
                "rows": len(gene_rows),
                "with_alias": len(genes),
            },
            "metabolic_edges": {
                **{f"rows_{key}": value for key, value in edge_stats.items()},
                **{f"operon_metabolites_{key}": value
                   for key, value in metabolite_stats.items()},
            },
            "tf_candidates": {
                **{f"tf_{key}": value for key, value in tf_stats.items()},
                "n_candidates": len(all_candidates),
                "n_pool_dbd": len(pool),
            },
            "ligands": dict(ligand_evidence.stats),
            "ligand_matching": {
                "generic_ligand_skipped": known_stats.get(
                    "generic_ligand_skipped", 0),
                "matches": known_stats.get("matches", 0),
                "unique_matches": known_stats.get("unique_matches", 0),
                "tfs_with_match": known_stats.get("tfs_with_match", 0),
                "operons_with_match": known_stats.get(
                    "operons_with_match", 0),
            },
            "pockets": dict(pocket_stats),
            "context_skipped": dict(sorted(skipped_context.items())),
        },
        "n_operons": n_operons,
        "n_operons_with_metabolites": n_with_metabolites,
        "n_operons_without_metabolites": len(operons_without_metabolites),
        "n_operon_metabolite_rows": len(metabolite_rows),
        "n_operons_with_candidates": operons_with_candidates,
        "n_theoretical_rows": total_theoretical,
        "n_candidate": n_known,
        "n_theoretical_candidate": n_theoretical,
        "n_tf_pool": len(pool),
        "n_tfs_with_known_ligand": known_stats.get(
            "tfs_with_known_ligand", 0),
        "n_tfs_with_known_match": known_stats.get("tfs_with_match", 0),
        "n_generic_ligand_skipped": known_stats.get(
            "generic_ligand_skipped", 0),
        "n_operons_with_known_match": known_stats.get(
            "operons_with_match", 0),
        "by_evidence_type": dict(sorted(by_evidence.items())),
        "by_status": dict(sorted(by_status.items())),
        "by_missing": dict(sorted(by_missing.items())),
        "by_ligand_group": dict(sorted(by_ligand_group.items())),
        "by_ligand_source": dict(sorted(by_ligand_source.items())),
        "by_candidate_tf": dict(sorted(by_candidate_tf.items())),
        "by_dbd_family": dict(sorted(by_dbd_family.items())),
        "coverage": coverage,
        "missing": summary_missing,
        "rules": list(RULES),
        "limitations": list(LIMITATIONS),
        "warnings": list(dict.fromkeys(warnings)),
    }
    return {
        "rows": {
            "operon_metabolites": metabolite_rows,
            "theoretical_regulators": theoretical_rows,
        },
        "summary": summary,
        "paths": paths,
        "write_root": write_root,
    }


# ---------------------------------------------------------------------------
# Contrato del módulo
# ---------------------------------------------------------------------------
def status_fn(data_root: Path) -> ModuleStatus:
    """Disponibilidad: operones por genoma y artefactos reutilizables."""
    root = _resolve_data_root(Path(data_root))
    project_root = root.parent if root.name == "data" else root
    genomes = sorted(
        path.parent.name
        for path in (root / REGULATION_DIR).glob(f"*/{OPERON_GENES}"))
    tf_genomes = sorted(
        path.parent.name
        for path in (root / TF_CANDIDATES_DIR).glob(f"*/{TF_CANDIDATES}"))
    found: list[str] = []
    for artifact_root in (project_root / "out",
                          project_root / "results" / "five_species"):
        for name, directory in (
                ("metabolic_edges", METABOLIC_DIR),
                ("effector_consensus", EFFECTOR_DIR),
                ("tf_ligand_evidence", LIGAND_DIR),
                ("pocket_catalog", POCKET_DIR)):
            path = artifact_root / directory
            if path.is_dir():
                found.append(f"{name}:{artifact_root}")
    reasons: list[str] = []
    if not genomes:
        reasons.append(
            "No hay data/regulation/<genoma>/operon_genes.tsv.")
    detail = {
        "n_genomes_with_operon_genes": len(genomes),
        "genomes": genomes[:20],
        "n_genomes_with_tf_candidates": len(tf_genomes),
        "tf_genomes": tf_genomes[:20],
        "artifact_roots": found[:20],
        "hint": ("Reutiliza operon_genes, genes, metabolic_edges, "
                 "tf_candidates, effector_consensus, tf_ligand_evidence y "
                 "pocket_catalog; no recalcula fuentes."),
    }
    return ModuleStatus(not reasons, tuple(reasons), detail)


# ---------------------------------------------------------------------------
# Adaptador público al GenomeIR
# ---------------------------------------------------------------------------
def export_ir_edges(data_root: Path | str, out_root: Path | str,
                    genome: str) -> dict[str, Any]:
    """Adaptador público del módulo al GenomeIR.

    Contrato del adaptador (ver ``modules/genome_ir/adapters.py``): lee
    ``out/operon_regulator_candidates/<genoma>/theoretical_regulators.tsv``
    (tabla ya publicada por ``run_fn``) y devuelve
    ``{module, present, source, rows, edges, nodes_after_edges, warnings,
    counts}``.

    - ``edges``: hipótesis TF→operón con ``edge_type="tf_operon"``,
      ``claim_level=theoretical_candidate`` y el ``status`` publicado. El
      signo queda vacío a propósito: este módulo no infiere activación ni
      represión.
    - ``nodes_after_edges``: actualización del nodo TF con su DBD y la
      procedencia ``tf_candidates.tsv`` (``functional_prior``), igual que en la
      consolidación histórica del IR.

    No recalcula candidatos ni cambia estados; este módulo no escribe nada.
    """
    g = str(genome or "").strip()
    base = Path(out_root) / "operon_regulator_candidates" / g
    path = base / "theoretical_regulators.tsv"
    rows = read_tsv(path)
    edges: list[dict[str, Any]] = []
    nodes_after: list[dict[str, Any]] = []
    for row in rows:
        operon_id = first(row, "operon_id")
        candidate_tf = first(row, "candidate_tf")
        if not operon_id or not candidate_tf:
            continue
        edges.append({
            "source": f"tf:{candidate_tf}",
            "target": f"operon:{operon_id}",
            "edge_type": "tf_operon",
            "sign": "",
            "artifact": MODULE_ID,
            "claim_level": first(row, "claim_level") or CLAIM_LEVEL,
            "status": first(row, "status"),
            "evidence": first(row, "evidence_type"),
        })
        nodes_after.append({
            "node_id": f"tf:{candidate_tf}",
            "label": candidate_tf,
            "source": "tf_candidates.tsv",
            "claim_level": "functional_prior",
            "status": STATUS_CANDIDATE,
            "metadata": f"dbd={first(row, 'dbd')}",
        })
    warnings: list[str] = []
    if not path.exists():
        warnings.append(
            f"operon_regulator_candidates: falta {path}; sin candidatos "
            "teóricos en el IR")
    return {
        "module": MODULE_ID,
        "present": path.exists(),
        "source": str(base),
        "rows": rows,
        "edges": edges,
        "nodes_after_edges": nodes_after,
        "warnings": warnings,
        "counts": {"edges": len(edges), "rows": len(rows)},
    }


def run_fn(ctx: RunContext, genome: Any = None) -> ModuleResult:
    """Ejecuta el módulo y escribe TSV + summary bajo ``out/``."""
    options = dict(DEFAULTS)
    options.update(ctx.config or {})
    data_root = _resolve_data_root(Path(ctx.data_root))
    genome = text(genome)
    if not genome:
        available = sorted(
            path.parent.name
            for path in (data_root / REGULATION_DIR).glob(f"*/{OPERON_GENES}"))
        if len(available) == 1:
            genome = available[0]
        else:
            return ModuleResult(
                MODULE_ID, False,
                error=(f"Selecciona un genoma (hay {len(available)} con "
                       "operon_genes.tsv)."))
    if not _GENOME_RE.match(genome):
        return ModuleResult(MODULE_ID, False, error="Genoma inválido.")

    raw_input_root = text(options.get("input_root"))
    input_root: Path | None = None
    if raw_input_root:
        candidate = Path(raw_input_root)
        if not candidate.is_absolute():
            candidate = Path(ctx.out_root).parent / candidate
        input_root = candidate

    try:
        result = build(
            data_root, genome, Path(ctx.out_root),
            input_root=input_root,
            include_transport=_as_bool(
                options.get("include_transport"), True),
        )
    except (FileNotFoundError, ValueError) as exc:
        return ModuleResult(MODULE_ID, False, error=str(exc))

    outdir = Path(ctx.out_root) / MODULE_ID / genome
    metabolite_tsv = outdir / "operon_metabolites.tsv"
    regulator_tsv = outdir / "theoretical_regulators.tsv"
    summary_path = outdir / "summary.json"
    write_tsv(metabolite_tsv, result["rows"]["operon_metabolites"],
              METABOLITE_COLUMNS)
    write_tsv(regulator_tsv, result["rows"]["theoretical_regulators"],
              REGULATOR_COLUMNS)
    summary_path.parent.mkdir(parents=True, exist_ok=True)
    summary_path.write_text(
        json.dumps(result["summary"], ensure_ascii=False, indent=2,
                   default=str) + "\n",
        encoding="utf-8")
    ctx.results[MODULE_ID] = [metabolite_tsv, regulator_tsv, summary_path]
    summary = result["summary"]
    return ModuleResult(
        MODULE_ID, True,
        outputs={
            "operon_metabolites": metabolite_tsv,
            "theoretical_regulators": regulator_tsv,
            "summary": summary_path,
            "tsv": regulator_tsv,
        },
        metrics={
            "n_operons": summary["n_operons"],
            "n_operons_with_metabolites": summary[
                "n_operons_with_metabolites"],
            "n_operon_metabolite_rows": summary[
                "n_operon_metabolite_rows"],
            "n_theoretical_rows": summary["n_theoretical_rows"],
            "n_candidate": summary["n_candidate"],
            "n_theoretical_candidate": summary[
                "n_theoretical_candidate"],
            "n_tf_pool": summary["n_tf_pool"],
        },
        warnings=list(summary["warnings"]),
    )


def selftest_fn() -> str:
    """Autoprueba sintética: 2 enzimas → 3 metabolitos y las 3 evidencias."""
    import tempfile

    with tempfile.TemporaryDirectory(prefix="operon_regulator_candidates_") as tmp:
        base = Path(tmp)
        data = base / "data"
        out = base / "out"
        reg = data / REGULATION_DIR / "g"
        reg.mkdir(parents=True)
        (reg / OPERON_GENES).write_text(
            "operon_id\tposition\tgene_id\tgene_name\tlocus_tag\n"
            "op_met\t1\tg1\tenzA\tb1\n"
            "op_met\t2\tg2\tenzB\tb2\n"
            "op_sin\t1\tg3\tenzC\tb3\n",
            encoding="utf-8")
        (reg / GENES).write_text(
            "genome\tgene_id\tlocus_tag\tgene_name\tproduct\tacc\n"
            "g\tg1\tb1\tenzA\tenzima A\tP00001\n"
            "g\tg2\tb2\tenzB\tenzima B\tP00002\n"
            "g\tg3\tb3\tenzC\tenzima C\tP00003\n",
            encoding="utf-8")
        (data / TF_CANDIDATES_DIR / "g").mkdir(parents=True)
        (data / TF_CANDIDATES_DIR / "g" / TF_CANDIDATES).write_text(
            "genome\tprotein_id\tgene\ttf_candidate\thmm_dbd\t"
            "architecture\tfamily_action\ttf_family\tcontext_operon\n"
            "g\tTF0\tregX\tyes\tLysR_substrate\t\t\tother\top_met\n"
            "g\tTF1\tregA\tyes\tLysR_substrate\t\t\tother\top_met\n"
            "g\tTF2\tregB\tyes\t\t\t\tother\top_met\n"
            "g\tTF3\tregC\tno\t\t\t\tother\top_met\n"
            "g\tTF4\tregD\tyes\t\t\t\tother\top_sin\n",
            encoding="utf-8")
        (out / METABOLIC_DIR / "g").mkdir(parents=True)
        (out / METABOLIC_DIR / "g" / METABOLIC_TABLE).write_text(
            "genome\tgene\tprotein_id\treaction_id\tmetabolite\trole\tstatus\n"
            "g\tenzA\tg1\tRHEA:1\tL-arabinose\tconsume\tedge\n"
            "g\tenzA\tg1\tRHEA:1\tL-ribulose\tproduct\tedge\n"
            "g\tenzB\tg2\tRHEA:2\tL-ribulose\tconsume\tedge\n"
            "g\tenzB\tg2\tRHEA:2\tD-xylulose 5-phosphate\tproduct\tedge\n",
            encoding="utf-8")
        (out / EFFECTOR_DIR / "g").mkdir(parents=True)
        (out / EFFECTOR_DIR / "g" / EFFECTOR_TABLE).write_text(
            "genome\ttf\teffector\teffector_type\tstatus\tclaim_level\n"
            "g\tregA\tArabinose\tmetabolite\tconsensus\tcurated_reference\n"
            "g\tregC\tCoA\tmetabolite\tconsensus\tcurated_reference\n",
            encoding="utf-8")
        (out / LIGAND_DIR / "g").mkdir(parents=True)
        (out / LIGAND_DIR / "g" / LIGAND_TABLE).write_text(
            "genome\ttf\tprotein_id\tpocket_id\tligand\tstatus\n"
            "g\tregB\tTF2\tTF2:p1\t\tpocket_only\n",
            encoding="utf-8")
        result = build(data, "g", out)
        metabolites = result["rows"]["operon_metabolites"]
        regulators = result["rows"]["theoretical_regulators"]
        assert len(metabolites) == 4, metabolites
        assert len({(row["operon_id"], row["metabolite"],
                     row["role"]) for row in metabolites}) == 4
        known = [row for row in regulators
                 if row["evidence_type"] == EVIDENCE_KNOWN]
        assert any(row["candidate_tf"] == "regA"
                   and row["status"] == STATUS_CANDIDATE
                   and row["claim_level"] == CLAIM_LEVEL
                   for row in known), regulators
        pocket = [row for row in regulators
                  if row["evidence_type"] == EVIDENCE_POCKET]
        assert pocket and pocket[0]["candidate_tf"] == "regB", regulators
        dbd = [row for row in regulators
               if row["evidence_type"] == EVIDENCE_DBD]
        assert dbd and dbd[0]["missing"] == MISSING_LIGAND, regulators
        assert not [row for row in regulators
                    if row["candidate_tf"] == "regC"], regulators
        assert result["summary"]["missing"][MISSING_METABOLITES][
            "n_operons"] == 1, result["summary"]["missing"]
    return ("OK operon_regulator_candidates: 2 enzimas→3 metabolitos "
            "(4 filas por rol), known_ligand_match/structural_pocket/"
            "theoretical_dbd y operón sin metabolismo con missing=metabolites")


MODULE = Module(
    id=MODULE_ID,
    name="Candidatos teóricos de reguladores por operón",
    summary="Guarda el espacio de metabolitos de cada operón y propone "
            "candidatos teóricos de regulador (ligando conocido, bolsillo "
            "o DBD) sin afirmar unión ni cierre regulatorio.",
    order=61,
    category="regulación",
    scope="catalog_species",
    modes=("species",),
    version=VERSION,
    consumes=("operon_genes", "genes", "metabolic_edges", "tf_candidates",
              "effector_consensus", "tf_ligand_evidence", "pocket_catalog"),
    produces=("operon_regulator_candidates", "theoretical_regulators"),
    deliverable="theoretical_regulators",
    options=(
        Option("input_root", "Raíz alternativa de artefactos out/", "text", "",
               advanced=True,
               help="Vacío: lee de out_root. Permite reutilizar una corrida "
                    "precalculada (p. ej. results/five_species) sin copiarla. "
                    "La escritura sigue siendo "
                    "out/operon_regulator_candidates/."),
        Option("include_transport", "Incluir reacciones de transporte", "bool",
               True,
               help="Incluye status=transport_reaction en el espacio de "
                    "metabolitos; no lo convierte en biosíntesis."),
    ),
    docs="modules/operon_regulator_candidates/README.md",
    input_kind="genome",
    run_label="Proponer reguladores teóricos",
    run_fn=run_fn,
    selftest_fn=selftest_fn,
    status_fn=status_fn,
    estimate_fn=lambda cfg: "~1–4 s por genoma (solo lee tablas)",
)

__all__ = [
    "ALIAS_GROUPS", "BENCHMARK", "CLAIM_LEVEL", "DEFAULTS",
    "EVIDENCE_DBD", "EVIDENCE_KNOWN", "EVIDENCE_POCKET", "EVIDENCE_SCORES",
    "EVIDENCE_TYPES", "GENERIC_DBD", "InputPaths", "LIMITATIONS",
    "MATCH_SCORES", "METABOLITE_COLUMNS", "MODULE", "MODULE_ID",
    "MISSING_LIGAND", "MISSING_LIGAND_EVIDENCE", "MISSING_METABOLITES",
    "ROLES", "RULES", "REGULATOR_COLUMNS", "STATUSES", "STATUS_CANDIDATE",
    "STATUS_THEORETICAL", "TFCandidate", "alias_key", "build",
    "build_known_matches", "build_operon_metabolites", "dbd_label",
    "export_ir_edges", "has_dbd", "load_genes", "load_ligand_evidence", "load_metabolic_edges",
    "load_operons", "load_pocket_proteins", "load_tf_candidates",
    "match_ligand", "norm_key", "norm_text", "read_tsv", "resolve_inputs",
    "run_fn", "selftest_fn", "status_fn", "write_tsv",
]
