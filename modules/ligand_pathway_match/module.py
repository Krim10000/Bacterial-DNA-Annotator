"""Calces suaves entre evidencia TF–ligando y metabolismo/regulón.

Este módulo cruza tres capas ya calculadas para proponer, **sin cerrar ciclos y
sin afirmar unión**, hipótesis del tipo «el TF une A y un operón que regula
produce o consume A».

Cadena de datos
---------------
``out/effector_consensus/.../tf_effector_edges.tsv``
        TF → efector (curado, ortólogo, contexto o estructura), con signo y
        ``claim_level``/``status``.
``out/tf_ligand_evidence/.../tf_ligand_edges.tsv``
        TF → ligando con bolsillo, procedencia y estado estructural.
``out/regulatory_network/.../edges.tsv`` (opcional)
        ``tf_operon`` y ``reaction_metabolite`` ya publicados.
``data/regulation/<genoma>/regulon.json`` (opcional)
        respaldo de ``TF → operón``.
``data/regulation/<genoma>/operon_genes.tsv``
        operón → gen.
``out/metabolic_edges/.../reaction_metabolite.tsv``
        gen → reacción → metabolito, con ``role=product``/``consume``.
``data/metabolism/tsv/chebiId_name.tsv`` (opcional)
        alias ChEBI → nombre.

Reglas deliberadas
------------------
* Solo se propone un calce si hay una pareja TF–ligando **declarada** por
  ``tf_ligand_evidence`` o ``effector_consensus`` y el metabolito aparece en
  una reacción de un gen de un operón enlazado al mismo TF por la red o el
  regulón. No se inventan parejas, operones, reacciones ni metabolitos.
* ``direction`` se deriva del rol metabólico: ``product`` → ``produces``;
  ``consume`` → ``consumes``. No se usa el signo del TF para la dirección.
* La comparación de nombres es textual: exacta, normalizada (mayúsculas,
  espacios y puntuación), alias curados (L-tryptophan/Tryptophan,
  cAMP/cyclic-AMP, …) o ChEBI compartido. El ``score`` es una heurística de
  coincidencia de nombre, **no** una probabilidad ni una afinidad.
* ``claim_level=soft_match``; ``status=candidate|insufficient|not_checked``.
* El módulo **no cierra ciclos**, no infiere activación/represión y no
  demuestra unión in vivo. Solo publica calces suaves y su procedencia.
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
from modules.credits import credit

MODULE_ID = "ligand_pathway_match"
VERSION = "0.1.0"

#: Contrato exacto de ``ligand_pathway_match.tsv``, en este orden.
CONTRACT_COLUMNS: tuple[str, ...] = (
    "genome", "tf", "ligand", "operon_id", "enzyme_gene", "reaction",
    "metabolite", "direction", "match_level", "score", "evidence",
    "claim_level", "status",
)

#: Nivel de afirmación de un calce. Nunca es ``ligand_candidate`` ni una unión.
CLAIM_LEVEL = "soft_match"

#: Estados de fila.
STATUS_CANDIDATE = "candidate"
STATUS_INSUFFICIENT = "insufficient"
STATUS_NOT_CHECKED = "not_checked"
STATUSES: tuple[str, ...] = (
    STATUS_CANDIDATE, STATUS_INSUFFICIENT, STATUS_NOT_CHECKED,
)

#: Heurística de coincidencia de nombre. No es una probabilidad.
SCORE_BY_MATCH: dict[str, float] = {
    "exact": 1.0,
    "normalized": 0.8,
    "alias": 0.6,
    "chebi": 0.6,
}
MATCH_LEVELS: tuple[str, ...] = tuple(SCORE_BY_MATCH)

#: Dirección metabólica por rol.
DIRECTION_BY_ROLE = {
    "product": "produces",
    "consume": "consumes",
}

#: Roles metabólicos aceptados.
ROLES = frozenset(DIRECTION_BY_ROLE)

#: Estados de ``tf_ligand_evidence`` que no declaran un ligando.
NO_LIGAND_STATUSES = frozenset({"", "no_data", "not_checked"})

#: Estados de ``effector_consensus`` que no declaran un efector.
NO_EFFECTOR_STATUSES = frozenset({"", "no_data", "not_checked"})

#: Valores que no son nombres.
_NOISE = frozenset({
    "", "na", "n/a", "nan", "none", "null", "unknown", "not_available",
    "not available", "-", "--", "sin_dato", "no_data", "not_checked",
})

#: Alias curados. La clave canónica es el nombre normalizado del grupo; cada
#: variante se normaliza con ``_norm_text`` antes de entrar al índice.
#: No se incluyen enantiómeros distintos (p. ej. D-tryptophan no es
#: L-tryptophan): un alias no es una identidad química demostrada.
ALIAS_GROUPS: dict[str, tuple[str, ...]] = {
    "tryptophan": (
        "tryptophan", "l-tryptophan", "l tryptophan",
    ),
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
}

#: ChEBI de respaldo para alias que el catálogo puede no repetir. Se suman a
#: los ChEBI del catálogo; no sustituyen la tabla.
ALIAS_CHEBI: dict[str, tuple[str, ...]] = {
    "tryptophan": ("CHEBI:57912",),
    "camp": ("CHEBI:58165",),
    "arabinose": ("CHEBI:17535",),
    "glucose": ("CHEBI:4167",),
    "xylose": ("CHEBI:53455",),
    "trehalose": ("CHEBI:16551",),
    "citrate": ("CHEBI:16947",),
}

#: Entradas bajo ``out/`` (o bajo ``input_root`` si se indica).
EFFECTOR_DIR = Path("effector_consensus")
EFFECTOR_TABLE = "tf_effector_edges.tsv"
LIGAND_DIR = Path("tf_ligand_evidence")
LIGAND_TABLE = "tf_ligand_edges.tsv"
METABOLIC_DIR = Path("metabolic_edges")
METABOLIC_TABLE = "reaction_metabolite.tsv"
NETWORK_DIR = Path("regulatory_network")
NETWORK_TABLE = "edges.tsv"

#: Entradas bajo ``data/``.
REGULATION_DIR = Path("regulation")
OPERON_GENES = "operon_genes.tsv"
REGULON = "regulon.json"
CHEBI_NAMES = Path("metabolism") / "tsv" / "chebiId_name.tsv"

DEFAULTS: dict[str, Any] = {
    "input_root": "",
    "include_transport": True,
    "include_insufficient": True,
    "include_not_checked": True,
    "max_rows": 0,
}

RULES: tuple[str, ...] = (
    "un calce exige pareja TF–ligando declarada y metabolito del mismo "
    "ligando en un gen de un operón enlazado al TF",
    "direction=produces con role=product y consumes con role=consume; el "
    "signo del TF no se usa como dirección",
    "la coincidencia es exacta, normalizada, alias curado o ChEBI compartido; "
    "no se usan nombres parecidos por similitud difusa",
    "score=1.0 exacto, 0.8 normalizado, 0.6 alias/ChEBI; es una heurística "
    "de nombre, no una probabilidad",
    "claim_level=soft_match y status=candidate|insufficient|not_checked",
    "no se cierran ciclos, no se infiere activación/represión y no se afirma "
    "unión in vivo",
)

LIMITATIONS: tuple[str, ...] = (
    "Un calce suave no demuestra que el TF una el ligando ni que el operón "
    "esté activo en la misma condición.",
    "La dirección refleja el rol Rhea (product/consume), no el flujo "
    "fisiológico ni el signo de regulación.",
    "Las reacciones de transporte se incluyen por defecto con role=product/"
    "consume y status=transport_reaction; no son biosíntesis.",
    "La coincidencia de nombres no demuestra identidad química; los alias y "
    "ChEBI son apoyos textuales revisables.",
    "Un gen puede pertenecer a más de un operón; cada pertenencia se evalúa "
    "por separado.",
    "No existe gold universal TF–ligando↔metabolismo: el benchmark es "
    "partial/no_gold y no se reporta F1.",
    "El módulo reutiliza tablas ya calculadas; no ejecuta Rhea, RegulonDB, "
    "PRODORIC ni docking.",
)

BENCHMARK = {
    "status": "partial",
    "gold": False,
    "no_gold": True,
    "metric": "cobertura de parejas TF–ligando con calce y estados; sin F1",
    "note": ("No hay gold universal de calces TF–ligando↔metabolismo; "
             "candidate/insufficient/not_checked son estados de cobertura, "
             "no positivos de benchmark."),
}

_GENOME_RE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9_.-]{0,127}$")
_CHEBI_RE = re.compile(r"CHEBI:(\d+)", re.IGNORECASE)
_SPLIT_RE = re.compile(r"[;|]")
#: Se conserva ``+`` porque distingue estados de oxidación (``Cu(+)`` no es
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
    """Interpreta booleanos de GUI/CLI sin convertir ``"false"`` en verdadero."""
    if isinstance(value, bool):
        return value
    text = str(value if value is not None else "").strip().casefold()
    if text in {"1", "true", "yes", "y", "t", "si", "sí", "on"}:
        return True
    if text in {"0", "false", "no", "n", "f", "off"}:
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
    value = text(value)
    return value if len(value) <= limit else value[:limit].rstrip() + "…"


def unique(values: Iterable[Any]) -> list[str]:
    """Valores no vacíos, sin repetir, conservando el orden."""
    out: list[str] = []
    seen: set[str] = set()
    for value in values:
        value = text(value)
        key = value.casefold()
        if not value or key in seen:
            continue
        seen.add(key)
        out.append(value)
    return out


def split_values(value: Any) -> list[str]:
    """Separa ligandos/efectores por ``;`` o ``|``; no parte comas internas."""
    raw = clean(value)
    if not raw:
        return []
    return unique(
        part.strip() for part in _SPLIT_RE.split(raw) if part.strip())


def first(row: Mapping[str, Any], *keys: str) -> str:
    for key in keys:
        value = clean(row.get(key))
        if value:
            return value
    return ""


def read_tsv(path: Path) -> list[dict[str, str]]:
    """Lee un TSV tolerante a BOM; devuelve ``[]`` si no existe."""
    path = Path(path)
    if not path.is_file():
        return []
    try:
        with path.open(encoding="utf-8-sig", errors="replace",
                       newline="") as handle:
            rows = []
            for row in csv.DictReader(handle, delimiter="\t"):
                if row and any(text(value) for value in row.values()):
                    rows.append({str(key or ""): value
                                 for key, value in row.items()})
            return rows
    except OSError:
        return []


def write_tsv(path: Path, rows: Iterable[Mapping[str, Any]],
              columns: tuple[str, ...] = CONTRACT_COLUMNS) -> Path:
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
    if (root / "regulation").is_dir() or (root / "metabolism").is_dir():
        return root
    if (root / "data" / "regulation").is_dir():
        return root / "data"
    return root


def _display(path: Path, project_root: Path) -> str:
    """Ruta relativa al proyecto cuando es posible."""
    try:
        return str(Path(path).resolve().relative_to(project_root.resolve()))
    except (ValueError, OSError):
        return str(path)


# ---------------------------------------------------------------------------
# ChEBI y alias
# ---------------------------------------------------------------------------
def _chebi_ids(value: Any) -> set[str]:
    """Extrae identificadores ``CHEBI:<n>`` de un texto."""
    return {f"CHEBI:{match}" for match in _CHEBI_RE.findall(text(value))}


def load_chebi_names(path: Path) -> tuple[dict[str, set[str]], dict[str, str]]:
    """Carga ``chebiId_name.tsv`` como nombre normalizado → ChEBI(s).

    Devuelve ``(by_name, name_by_id)``. Si el archivo falta, ambos quedan
    vacíos y el módulo sigue funcionando con alias manuales.
    """
    by_name: dict[str, set[str]] = defaultdict(set)
    name_by_id: dict[str, str] = {}
    path = Path(path)
    if not path.is_file():
        return {}, {}
    try:
        with path.open(encoding="utf-8-sig", errors="replace") as handle:
            for line in handle:
                line = line.rstrip("\n")
                if not line or "\t" not in line:
                    continue
                raw_chebi, raw_name = line.split("\t", 1)
                chebi = text(raw_chebi).upper()
                name = text(raw_name)
                if not _CHEBI_RE.fullmatch(chebi) or not name:
                    continue
                key = norm_text(name)
                if not key:
                    continue
                by_name[key].add(chebi)
                name_by_id.setdefault(chebi, name)
    except OSError:
        return {}, {}
    return dict(by_name), name_by_id


def _alias_chebi_index(by_name: Mapping[str, set[str]]) -> dict[str, set[str]]:
    """ChEBI por alias canónico: manual + los que aparezcan en el catálogo."""
    index: dict[str, set[str]] = {
        canonical: set(values) for canonical, values in ALIAS_CHEBI.items()}
    for normalized, chebis in by_name.items():
        canonical = _ALIAS_INDEX.get(normalized, "")
        if canonical:
            index.setdefault(canonical, set()).update(chebis)
    return index


def chebi_for_name(name: Any, by_name: Mapping[str, set[str]],
                   alias_chebi: Mapping[str, set[str]]) -> set[str]:
    """ChEBI(s) asociados a un nombre por catálogo y alias curado."""
    found = set(by_name.get(norm_text(name), set()))
    canonical = alias_key(name)
    if canonical:
        found.update(alias_chebi.get(canonical, set()))
    return found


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
    effector_consensus: Path
    tf_ligand_evidence: Path
    metabolic_edges: Path
    regulatory_network: Path
    operon_genes: Path
    regulon: Path
    chebi_names: Path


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
        effector_consensus=(input_root / EFFECTOR_DIR / genome
                            / EFFECTOR_TABLE),
        tf_ligand_evidence=(input_root / LIGAND_DIR / genome
                            / LIGAND_TABLE),
        metabolic_edges=(input_root / METABOLIC_DIR / genome
                         / METABOLIC_TABLE),
        regulatory_network=(input_root / NETWORK_DIR / genome
                            / NETWORK_TABLE),
        operon_genes=data_root / REGULATION_DIR / genome / OPERON_GENES,
        regulon=data_root / REGULATION_DIR / genome / REGULON,
        chebi_names=data_root / CHEBI_NAMES,
    )


@dataclass
class TFPair:
    """Pareja TF–ligando con su procedencia."""

    key: tuple[str, str]
    tf_key: str
    tf: str
    ligand: str
    ligand_key: str
    sources: list[str] = field(default_factory=list)
    details: list[str] = field(default_factory=list)
    chebis: set[str] = field(default_factory=set)
    statuses: set[str] = field(default_factory=set)

    def add(self, source: str, detail: str, chebis: Iterable[str] = (),
            status: str = "") -> None:
        if source not in self.sources:
            self.sources.append(source)
        detail = clip(detail)
        if detail and detail not in self.details:
            self.details.append(detail)
        self.chebis.update(chebis)
        if status:
            self.statuses.add(status)


@dataclass
class OperonLink:
    """Enlace TF → operón con la procedencia de la red o del regulón."""

    tf_key: str
    tf: str
    operon_id: str
    sources: list[str] = field(default_factory=list)
    details: list[str] = field(default_factory=list)
    signs: set[str] = field(default_factory=set)
    claims: set[str] = field(default_factory=set)
    statuses: set[str] = field(default_factory=set)

    def add(self, source: str, detail: str, sign: str = "",
            claim: str = "", status: str = "") -> None:
        if source not in self.sources:
            self.sources.append(source)
        detail = clip(detail)
        if detail and detail not in self.details:
            self.details.append(detail)
        if sign:
            self.signs.add(sign)
        if claim:
            self.claims.add(claim)
        if status:
            self.statuses.add(status)


@dataclass(frozen=True)
class MetEdge:
    """Una fila reutilizable de ``reaction_metabolite.tsv``."""

    gene: str
    reaction: str
    metabolite: str
    role: str
    status: str
    direction: str
    chebis: frozenset[str]
    evidence: str


@dataclass
class GeneRef:
    """Gen de un operón y sus identificadores alternativos."""

    operon_id: str
    display: str
    aliases: frozenset[str]


# ---------------------------------------------------------------------------
# Carga de TF–ligando
# ---------------------------------------------------------------------------
def load_tf_pairs(
        effector_path: Path,
        ligand_path: Path,
        by_name: Mapping[str, set[str]],
        alias_chebi: Mapping[str, set[str]],
) -> tuple[dict[tuple[str, str], TFPair], dict[str, int]]:
    """Une ``tf_ligand_evidence`` y ``effector_consensus`` por TF × ligando.

    Solo se aceptan filas con ligando/efector no vacío y estado distinto de
    ``no_data``/``not_checked``. No se cruzan fuentes por similitud: cada
    fuente aporta sus propios nombres y la comparación con metabolitos se hace
    después.
    """
    pairs: dict[tuple[str, str], TFPair] = {}
    stats = Counter()

    def add_pair(tf: str, ligand: str, source: str, detail: str,
                 status: str, extra_chebis: Iterable[str] = ()) -> None:
        tf = clean(tf)
        ligand = clean(ligand)
        if not tf or not ligand:
            stats["skipped_empty"] += 1
            return
        tf_key = norm_key(tf)
        ligand_key = norm_text(ligand)
        if not ligand_key:
            stats["skipped_empty"] += 1
            return
        key = (tf_key, ligand_key)
        pair = pairs.get(key)
        if pair is None:
            pair = TFPair(
                key=key, tf_key=tf_key, tf=tf, ligand=ligand,
                ligand_key=ligand_key)
            pairs[key] = pair
            stats["pairs"] += 1
        pair.add(source, detail,
                 chebis=(chebi_for_name(ligand, by_name, alias_chebi)
                         | set(extra_chebis)),
                 status=status)
        stats[f"source:{source}"] += 1

    for row in read_tsv(ligand_path):
        status = clean(row.get("status"))
        if status.casefold() in NO_LIGAND_STATUSES:
            stats["ligand_rows_without_ligand"] += 1
            continue
        tf = first(row, "tf", "gene", "gene_name")
        raw_ligand = clean(row.get("ligand"))
        if not raw_ligand:
            stats["ligand_rows_without_ligand"] += 1
            continue
        for ligand in split_values(raw_ligand):
            detail = (
                f"tf_ligand_evidence:status={status or 'sin_estado'}"
                f";claim={clean(row.get('claim_level')) or 'sin_claim'}"
                f";pocket={clean(row.get('pocket_id')) or 'sin_bolsillo'}"
                f";tipo={clean(row.get('ligand_type')) or 'desconocido'}"
                f";fuente={clean(row.get('source')) or 'sin_fuente'}")
            add_pair(tf, ligand, "tf_ligand_evidence", detail, status,
                     extra_chebis=_chebi_ids(row.get("chebi"))
                     | _chebi_ids(row.get("chebi_id")))
        stats["ligand_rows"] += 1

    for row in read_tsv(effector_path):
        status = clean(row.get("status"))
        if status.casefold() in NO_EFFECTOR_STATUSES:
            stats["effector_rows_without_effector"] += 1
            continue
        tf = first(row, "tf", "gene", "gene_name")
        raw_effector = clean(row.get("effector"))
        if not raw_effector:
            stats["effector_rows_without_effector"] += 1
            continue
        for ligand in split_values(raw_effector):
            detail = (
                f"effector_consensus:status={status or 'sin_estado'}"
                f";claim={clean(row.get('claim_level')) or 'sin_claim'}"
                f";sign={clean(row.get('sign')) or 'sin_signo'}"
                f";tipo={clean(row.get('effector_type')) or 'desconocido'}"
                f";fuente={clean(row.get('source')) or 'sin_fuente'}")
            add_pair(tf, ligand, "effector_consensus", detail, status,
                     extra_chebis=_chebi_ids(row.get("chebi"))
                     | _chebi_ids(row.get("chebi_id")))
        stats["effector_rows"] += 1

    return pairs, dict(stats)


# ---------------------------------------------------------------------------
# Carga de operones y red regulatoria
# ---------------------------------------------------------------------------
def load_operon_genes(
        path: Path,
) -> tuple[dict[str, list[GeneRef]], dict[str, set[str]]]:
    """Índice operón → genes y alias de gen → operones."""
    operon_genes: dict[str, list[GeneRef]] = defaultdict(list)
    gene_to_operons: dict[str, set[str]] = defaultdict(set)
    for row in read_tsv(path):
        operon_id = first(row, "operon_id", "operon", "id")
        if not operon_id:
            continue
        display = first(row, "gene_name", "locus_tag", "gene_id")
        if not display:
            continue
        aliases = frozenset(
            norm_key(value) for value in (
                row.get("gene_name"), row.get("locus_tag"),
                row.get("gene_id"), row.get("protein_id"))
            if clean(value))
        if not aliases:
            continue
        operon_genes[operon_id].append(
            GeneRef(operon_id=operon_id, display=display, aliases=aliases))
        for alias in aliases:
            gene_to_operons[alias].add(operon_id)
    return dict(operon_genes), dict(gene_to_operons)


def load_tf_links(
        network_path: Path,
        regulon_path: Path,
) -> tuple[dict[str, dict[str, OperonLink]], dict[str, Any]]:
    """Carga TF→operón desde la red regulatoria y, como respaldo, el regulón."""
    links: dict[str, dict[str, OperonLink]] = defaultdict(dict)
    stats: dict[str, Any] = {
        "network_tf_operon": 0,
        "regulon_tf_operon": 0,
        "duplicates_merged": 0,
        "regulon_error": "",
        "regulon_present": Path(regulon_path).is_file(),
        "network_present": Path(network_path).is_file(),
    }

    def add(tf: str, operon_id: str, source: str, detail: str,
            sign: str = "", claim: str = "", status: str = "") -> None:
        tf = clean(tf)
        operon_id = clean(operon_id)
        if not tf or not operon_id:
            return
        tf_key = norm_key(tf)
        existing = links[tf_key].get(operon_id)
        if existing is None:
            existing = OperonLink(tf_key=tf_key, tf=tf, operon_id=operon_id)
            links[tf_key][operon_id] = existing
        else:
            stats["duplicates_merged"] += 1
        existing.add(source, detail, sign=sign, claim=claim, status=status)

    for row in read_tsv(network_path):
        if clean(row.get("edge_type")) != "tf_operon":
            continue
        source = clean(row.get("source"))
        target = clean(row.get("target"))
        tf = source[3:] if source.lower().startswith("tf:") else source
        operon_id = (target[7:] if target.lower().startswith("operon:")
                     else target)
        if not tf or not operon_id:
            continue
        detail = (
            f"regulatory_network:claim={clean(row.get('claim_level')) or 'sin_claim'}"
            f";status={clean(row.get('status')) or 'sin_estado'}"
            f";evidencia={clean(row.get('evidence')) or 'sin_evidencia'}")
        add(tf, operon_id, "regulatory_network", detail,
            sign=clean(row.get("sign")),
            claim=clean(row.get("claim_level")),
            status=clean(row.get("status")))
        stats["network_tf_operon"] += 1

    try:
        payload = json.loads(Path(regulon_path).read_text(encoding="utf-8"))
    except (OSError, ValueError, TypeError) as exc:
        if Path(regulon_path).is_file():
            stats["regulon_error"] = str(exc)
        payload = {}
    edges = payload.get("edges", []) if isinstance(payload, dict) else payload
    if not isinstance(edges, list):
        edges = []
    for edge in edges:
        if not isinstance(edge, Mapping):
            continue
        tf = first(edge, "tf", "gene", "regulator")
        operon_id = first(edge, "target_operon", "operon_id", "operon")
        if not tf or not operon_id:
            continue
        detail = (
            f"regulon:source={clean(edge.get('source')) or 'sin_fuente'}"
            f";status={clean(edge.get('status')) or 'sin_estado'}"
            f";evidencia={clean(edge.get('evidence')) or 'sin_evidencia'}")
        add(tf, operon_id, "regulon", detail,
            sign=clean(edge.get("sign")),
            claim=clean(edge.get("confidence")),
            status=clean(edge.get("status")))
        stats["regulon_tf_operon"] += 1

    return {key: dict(value) for key, value in links.items()}, stats


# ---------------------------------------------------------------------------
# Carga de metabolismo
# ---------------------------------------------------------------------------
def load_metabolic_edges(
        path: Path,
        by_name: Mapping[str, set[str]],
        alias_chebi: Mapping[str, set[str]],
        *,
        include_transport: bool = True,
) -> tuple[list[MetEdge], dict[str, Any]]:
    """Carga reacciones gen→metabolito con rol y dirección normalizados."""
    edges: list[MetEdge] = []
    stats: Counter[str] = Counter()
    for row in read_tsv(path):
        role = clean(row.get("role")).casefold()
        if role not in ROLES:
            stats["skipped_role"] += 1
            continue
        status = clean(row.get("status")) or "sin_estado"
        if not include_transport and status.casefold() == "transport_reaction":
            stats["skipped_transport"] += 1
            continue
        gene = first(row, "gene", "gene_name", "gene_id")
        metabolite = clean(row.get("metabolite"))
        reaction = first(row, "reaction_id", "rhea_id", "reaction", "ec")
        if not gene or not metabolite:
            stats["skipped_empty"] += 1
            continue
        evidence = clean(row.get("evidence"))
        chebis = _chebi_ids(evidence)
        chebis.update(_chebi_ids(metabolite))
        chebis.update(_chebi_ids(row.get("chebi")))
        chebis.update(_chebi_ids(row.get("chebi_id")))
        chebis.update(chebi_for_name(metabolite, by_name, alias_chebi))
        edges.append(MetEdge(
            gene=gene,
            reaction=reaction,
            metabolite=metabolite,
            role=role,
            status=status,
            direction=DIRECTION_BY_ROLE[role],
            chebis=frozenset(chebis),
            evidence=evidence,
        ))
        stats[f"role:{role}"] += 1
        stats[f"status:{status}"] += 1
    return edges, dict(stats)


# ---------------------------------------------------------------------------
# Comparación de nombres
# ---------------------------------------------------------------------------
def match_names(
        ligand: str,
        ligand_chebis: Iterable[str],
        metabolite: str,
        metabolite_chebis: Iterable[str],
) -> tuple[str, float, str] | None:
    """Devuelve ``(match_level, score, detalle)`` o ``None``.

    Orden: exacto → normalizado → alias → ChEBI compartido. El score no se
    suma ni se pondera por el número de fuentes.
    """
    if text(ligand) == text(metabolite):
        return ("exact", SCORE_BY_MATCH["exact"],
                f"exacto: {text(ligand)!r} == {text(metabolite)!r}")
    if norm_text(ligand) == norm_text(metabolite):
        return ("normalized", SCORE_BY_MATCH["normalized"],
                f"normalizado: {norm_text(ligand)!r} == "
                f"{norm_text(metabolite)!r}")
    canonical = alias_key(ligand)
    if canonical and canonical == alias_key(metabolite):
        return ("alias", SCORE_BY_MATCH["alias"],
                f"alias: {text(ligand)!r} ~ {text(metabolite)!r} "
                f"(canónico={canonical})")
    shared = set(ligand_chebis) & set(metabolite_chebis)
    if shared:
        return ("chebi", SCORE_BY_MATCH["chebi"],
                f"ChEBI compartido: {','.join(sorted(shared))}")
    return None


# ---------------------------------------------------------------------------
# Construcción de filas
# ---------------------------------------------------------------------------
def _not_checked_row(genome: str, tf: str, ligand: str, reason: str) -> dict[str, str]:
    return {
        "genome": genome, "tf": tf, "ligand": ligand, "operon_id": "",
        "enzyme_gene": "", "reaction": "", "metabolite": "", "direction": "",
        "match_level": "", "score": "",
        "evidence": clip(f"no comprobado: {reason}; no se propone calce"),
        "claim_level": CLAIM_LEVEL, "status": STATUS_NOT_CHECKED,
    }


def _insufficient_row(genome: str, pair: TFPair, reason: str) -> dict[str, str]:
    detail = " || ".join(pair.details[:3]) if pair.details else "sin detalle"
    return {
        "genome": genome, "tf": pair.tf, "ligand": pair.ligand,
        "operon_id": "", "enzyme_gene": "", "reaction": "", "metabolite": "",
        "direction": "", "match_level": "", "score": "",
        "evidence": clip(
            f"TF-ligando: {detail}; sin calce metabólico: {reason}; "
            "no se propone calce"),
        "claim_level": CLAIM_LEVEL, "status": STATUS_INSUFFICIENT,
    }


def _candidate_row(
        genome: str,
        pair: TFPair,
        link: OperonLink,
        edge: MetEdge,
        match: tuple[str, float, str],
) -> dict[str, str]:
    level, score, match_detail = match
    pair_detail = " || ".join(pair.details[:3]) if pair.details else "sin detalle"
    if len(pair.details) > 3:
        pair_detail += f" || (+{len(pair.details) - 3} detalles)"
    link_detail = (
        f"fuente={'/'.join(link.sources) or 'desconocida'}"
        f";claim={'/'.join(sorted(link.claims)) or 'sin_claim'}"
        f";status={'/'.join(sorted(link.statuses)) or 'sin_estado'}"
        f";sign={'/'.join(sorted(link.signs)) or 'sin_signo'}")
    met_detail = (
        f"gen={edge.gene};reaccion={edge.reaction or 'sin_reaccion'}"
        f";rol={edge.role};status={edge.status};direccion={edge.direction}"
        f";chebi={','.join(sorted(edge.chebis)) or 'sin_chebi'}")
    evidence = (
        f"match={match_detail} || "
        f"TF-operon: {link.operon_id}; {link_detail} || "
        f"metabolismo: {met_detail} || "
        f"TF-ligando: {pair_detail} || "
        "calce suave: no demuestra union in vivo; no cierra ciclos")
    return {
        "genome": genome,
        "tf": pair.tf,
        "ligand": pair.ligand,
        "operon_id": link.operon_id,
        "enzyme_gene": edge.gene,
        "reaction": edge.reaction,
        "metabolite": edge.metabolite,
        "direction": edge.direction,
        "match_level": level,
        "score": f"{score:.1f}",
        "evidence": clip(evidence),
        "claim_level": CLAIM_LEVEL,
        "status": STATUS_CANDIDATE,
    }


def _build_metabolic_by_operon(
        edges: Iterable[MetEdge],
        gene_to_operons: Mapping[str, set[str]],
) -> tuple[dict[str, list[MetEdge]], int]:
    """Índice operón → aristas metabólicas de sus genes."""
    by_operon: dict[str, list[MetEdge]] = defaultdict(list)
    seen: dict[str, set[tuple[str, str, str, str, str]]] = defaultdict(set)
    without_operon = 0
    for edge in edges:
        operons = gene_to_operons.get(norm_key(edge.gene), set())
        if not operons:
            without_operon += 1
            continue
        for operon_id in operons:
            key = (edge.gene, edge.reaction, edge.metabolite,
                   edge.direction, edge.status)
            if key in seen[operon_id]:
                continue
            seen[operon_id].add(key)
            by_operon[operon_id].append(edge)
    return dict(by_operon), without_operon


def build(
        data_root: Path | str,
        genome: str,
        out_root: Path | str | None = None,
        *,
        input_root: Path | str | None = None,
        include_transport: bool = True,
        include_insufficient: bool = True,
        include_not_checked: bool = True,
        max_rows: int = 0,
) -> dict[str, Any]:
    """Construye filas y resumen sin escribir en disco.

    ``out_root`` es la raíz de escritura prevista. ``input_root`` permite leer
    artefactos ya calculados en otra raíz (p. ej. ``results/five_species``);
    si se omite, se leen de ``out_root``. El módulo nunca escribe fuera de
    ``out_root``.
    """
    genome = text(genome)
    if not genome:
        raise ValueError("Falta el genoma.")
    if not _GENOME_RE.match(genome):
        raise ValueError(f"Nombre de genoma no válido: {genome!r}")
    if out_root is None and input_root is None:
        raise ValueError("Se necesita out_root o input_root para leer artefactos.")
    data = _resolve_data_root(data_root)
    read_root = Path(input_root) if input_root is not None else Path(out_root)
    write_root = Path(out_root) if out_root is not None else read_root
    paths = resolve_inputs(data, read_root, genome)

    by_name, name_by_id = load_chebi_names(paths.chebi_names)
    alias_chebi = _alias_chebi_index(by_name)

    pairs, pair_stats = load_tf_pairs(
        paths.effector_consensus, paths.tf_ligand_evidence,
        by_name, alias_chebi)
    operon_genes, gene_to_operons = load_operon_genes(paths.operon_genes)
    links, link_stats = load_tf_links(
        paths.regulatory_network, paths.regulon)
    met_edges, met_stats = load_metabolic_edges(
        paths.metabolic_edges, by_name, alias_chebi,
        include_transport=include_transport)
    metabolic_by_operon, edges_without_operon = _build_metabolic_by_operon(
        met_edges, gene_to_operons)

    warnings: list[str] = []
    inputs: dict[str, dict[str, Any]] = {
        "effector_consensus": {
            "path": _display(paths.effector_consensus, paths.project_root),
            "present": paths.effector_consensus.is_file(),
            "rows": len(read_tsv(paths.effector_consensus)),
        },
        "tf_ligand_evidence": {
            "path": _display(paths.tf_ligand_evidence, paths.project_root),
            "present": paths.tf_ligand_evidence.is_file(),
            "rows": len(read_tsv(paths.tf_ligand_evidence)),
        },
        "metabolic_edges": {
            "path": _display(paths.metabolic_edges, paths.project_root),
            "present": paths.metabolic_edges.is_file(),
            "rows": len(read_tsv(paths.metabolic_edges)),
        },
        "regulatory_network": {
            "path": _display(paths.regulatory_network, paths.project_root),
            "present": paths.regulatory_network.is_file(),
            "tf_operon": link_stats["network_tf_operon"],
        },
        "operon_genes": {
            "path": _display(paths.operon_genes, paths.project_root),
            "present": paths.operon_genes.is_file(),
            "operons": len(operon_genes),
        },
        "regulon": {
            "path": _display(paths.regulon, paths.project_root),
            "present": paths.regulon.is_file(),
            "tf_operon": link_stats["regulon_tf_operon"],
        },
        "chebi_names": {
            "path": _display(paths.chebi_names, paths.project_root),
            "present": paths.chebi_names.is_file(),
            "names": len(name_by_id),
        },
    }

    if not inputs["effector_consensus"]["present"]:
        warnings.append(
            "Falta tf_effector_edges.tsv: el módulo solo puede usar "
            "tf_ligand_evidence.")
    if not inputs["tf_ligand_evidence"]["present"]:
        warnings.append(
            "Falta tf_ligand_edges.tsv: el módulo solo puede usar "
            "effector_consensus; no hay apoyo de bolsillo.")
    if not inputs["metabolic_edges"]["present"]:
        warnings.append("Falta reaction_metabolite.tsv: no se comprueba "
                        "metabolismo.")
    if not inputs["operon_genes"]["present"]:
        warnings.append("Falta operon_genes.tsv: no se comprueba pertenencia "
                        "a operón.")
    if not link_stats["regulon_present"] and not link_stats["network_present"]:
        warnings.append("Faltan regulatory_network/edges.tsv y regulon.json: "
                        "no hay TF→operón.")
    if link_stats["regulon_error"]:
        warnings.append("regulon.json no se pudo leer: "
                        + link_stats["regulon_error"])
    if not inputs["chebi_names"]["present"]:
        warnings.append("Falta chebiId_name.tsv: solo se usan alias manuales "
                        "para ChEBI.")

    # Un TF puede aparecer como ``trpR`` en una fuente y ``TrpR`` en el
    # regulón. Se conserva la etiqueta del enlace regulatorio para la salida.
    tf_display: dict[str, str] = {}
    for tf_key, operons in links.items():
        for link in operons.values():
            tf_display.setdefault(tf_key, link.tf)
    for pair in pairs.values():
        pair.tf = tf_display.get(pair.tf_key, pair.tf)

    has_link_sources = (link_stats["network_present"]
                        or link_stats["regulon_present"])
    operons_present = bool(operon_genes)
    metabolic_present = paths.metabolic_edges.is_file()

    rows: list[dict[str, str]] = []
    candidate_pairs: set[tuple[str, str]] = set()
    pair_status: dict[tuple[str, str], str] = {}
    n_links_without_operon = sum(
        1 for operons in links.values() for operon_id in operons
        if operon_id not in operon_genes)
    n_links_checked = 0

    for pair_key, pair in pairs.items():
        if not operons_present:
            pair_status[pair_key] = STATUS_NOT_CHECKED
            if include_not_checked:
                rows.append(_not_checked_row(
                    genome, pair.tf, pair.ligand,
                    f"falta data/regulation/{genome}/operon_genes.tsv"))
            continue
        if not has_link_sources:
            pair_status[pair_key] = STATUS_NOT_CHECKED
            if include_not_checked:
                rows.append(_not_checked_row(
                    genome, pair.tf, pair.ligand,
                    "faltan regulatory_network y regulon para enlazar "
                    "TF→operón"))
            continue
        if not metabolic_present:
            pair_status[pair_key] = STATUS_NOT_CHECKED
            if include_not_checked:
                rows.append(_not_checked_row(
                    genome, pair.tf, pair.ligand,
                    f"falta out/metabolic_edges/{genome}/"
                    "reaction_metabolite.tsv"))
            continue

        tf_links = links.get(pair.tf_key, {})
        if not tf_links:
            pair_status[pair_key] = STATUS_INSUFFICIENT
            if include_insufficient:
                rows.append(_insufficient_row(
                    genome, pair,
                    f"el TF no tiene operones enlazados "
                    f"({link_stats['network_tf_operon']} aristas de red, "
                    f"{link_stats['regulon_tf_operon']} del regulón)"))
            continue

        pair_candidates = 0
        n_operons_for_tf = 0
        n_edges_for_tf = 0
        for operon_id, link in sorted(tf_links.items()):
            n_links_checked += 1
            if operon_id not in operon_genes:
                continue
            n_operons_for_tf += 1
            for edge in metabolic_by_operon.get(operon_id, ()):
                n_edges_for_tf += 1
                match = match_names(
                    pair.ligand, pair.chebis, edge.metabolite, edge.chebis)
                if match is None:
                    continue
                rows.append(_candidate_row(genome, pair, link, edge, match))
                candidate_pairs.add(pair_key)
                pair_candidates += 1

        if pair_candidates:
            pair_status[pair_key] = STATUS_CANDIDATE
        else:
            pair_status[pair_key] = STATUS_INSUFFICIENT
            if include_insufficient:
                reason = (
                    f"se comprobaron {n_operons_for_tf} operón(es) y "
                    f"{n_edges_for_tf} arista(s) metabólica(s) sin "
                    f"metabolito coincidente para {pair.ligand!r}")
                if n_operons_for_tf == 0:
                    reason = (
                        f"los {len(tf_links)} operón(es) del TF no están en "
                        "operon_genes.tsv; no se puede comprobar el gen")
                rows.append(_insufficient_row(genome, pair, reason))

    if not pairs:
        reason = ("sin TF–ligando declarado en effector_consensus ni "
                  "tf_ligand_evidence")
        if include_not_checked:
            rows.append(_not_checked_row(genome, "", "", reason))
        warnings.append(reason + "; no hay filas de calce.")

    rows.sort(key=lambda row: (
        STATUSES.index(row.get("status", STATUS_NOT_CHECKED))
        if row.get("status") in STATUSES else len(STATUSES),
        norm_key(row.get("tf")),
        norm_text(row.get("ligand")),
        row.get("operon_id", ""),
        row.get("enzyme_gene", ""),
        row.get("reaction", ""),
        row.get("metabolite", ""),
        row.get("direction", ""),
    ))

    n_rows_before_limit = len(rows)
    truncated = False
    if max_rows and n_rows_before_limit > max_rows:
        rows = rows[:max_rows]
        truncated = True
        warnings.append(
            f"Salida truncada a {max_rows} filas de {n_rows_before_limit}.")

    by_status = Counter(row["status"] for row in rows)
    by_match = Counter(row["match_level"] for row in rows
                       if row["match_level"])
    by_direction = Counter(row["direction"] for row in rows
                           if row["direction"])
    by_tf = Counter(row["tf"] for row in rows if row["tf"])
    by_ligand = Counter(row["ligand"] for row in rows if row["ligand"])
    by_met_status = Counter(edge.status for edge in met_edges)

    summary = {
        "module": MODULE_ID,
        "version": VERSION,
        "genome": genome,
        "status": "ok",
        "columns": list(CONTRACT_COLUMNS),
        "claim_level": CLAIM_LEVEL,
        "statuses": list(STATUSES),
        "benchmark": dict(BENCHMARK),
        "score_heuristic": {
            "exact": SCORE_BY_MATCH["exact"],
            "normalized": SCORE_BY_MATCH["normalized"],
            "alias": SCORE_BY_MATCH["alias"],
            "chebi": SCORE_BY_MATCH["chebi"],
            "note": ("Heurística de coincidencia de nombre; no es una "
                     "probabilidad, afinidad ni Kd. No se suma entre fuentes."),
        },
        "inputs": inputs,
        "input_stats": {
            **pair_stats,
            **{f"links_{key}": value for key, value in link_stats.items()
               if isinstance(value, int)},
            **{f"met_{key}": value for key, value in met_stats.items()},
        },
        "n_rows": len(rows),
        "n_rows_before_limit": n_rows_before_limit,
        "truncated": truncated,
        "n_candidate": by_status.get(STATUS_CANDIDATE, 0),
        "n_insufficient": by_status.get(STATUS_INSUFFICIENT, 0),
        "n_not_checked": by_status.get(STATUS_NOT_CHECKED, 0),
        "n_tfs_with_ligand": len({pair.tf_key for pair in pairs.values()}),
        "n_ligand_pairs": len(pairs),
        "n_pairs_with_candidate": len(candidate_pairs),
        "n_pairs_without_candidate": len(pairs) - len(candidate_pairs),
        "n_tf_operon_links": sum(len(value) for value in links.values()),
        "n_links_without_operon": n_links_without_operon,
        "n_links_checked": n_links_checked,
        "n_operons_with_genes": len(operon_genes),
        "n_metabolic_edges": len(met_edges),
        "n_metabolic_edges_without_operon": edges_without_operon,
        "n_metabolic_edges_by_status": dict(sorted(by_met_status.items())),
        "by_status": dict(sorted(by_status.items())),
        "by_match_level": dict(sorted(by_match.items())),
        "by_direction": dict(sorted(by_direction.items())),
        "by_tf": dict(sorted(by_tf.items())),
        "by_ligand": dict(sorted(by_ligand.items())),
        "coverage": {
            "pairs_with_candidate": (
                round(len(candidate_pairs) / len(pairs), 4)
                if pairs else 0.0),
            "pairs_without_candidate": (
                round((len(pairs) - len(candidate_pairs)) / len(pairs), 4)
                if pairs else 0.0),
        },
        "pair_status": dict(sorted(
            (f"{pairs[key].tf}::{pairs[key].ligand}", status)
            for key, status in pair_status.items())),
        "cycle_closure": False,
        "binding_claim": False,
        "regulon_present": link_stats["regulon_present"],
        "network_present": link_stats["network_present"],
        "rules": list(RULES),
        "limitations": list(LIMITATIONS),
        "warnings": list(dict.fromkeys(warnings)),
    }
    return {
        "rows": rows,
        "summary": summary,
        "paths": paths,
        "write_root": write_root,
    }


# ---------------------------------------------------------------------------
# Contrato del módulo
# ---------------------------------------------------------------------------
def status_fn(data_root: Path) -> ModuleStatus:
    """Disponibilidad: datos de regulón/operón y artefactos reutilizables."""
    root = _resolve_data_root(Path(data_root))
    project_root = root.parent if root.name == "data" else root
    genomes = sorted(
        path.parent.name
        for path in (root / REGULATION_DIR).glob(f"*/{OPERON_GENES}"))
    artifact_roots = [project_root / "out",
                      project_root / "results" / "five_species"]
    found: list[str] = []
    for artifact_root in artifact_roots:
        for name, directory in (
                ("effector_consensus", EFFECTOR_DIR),
                ("tf_ligand_evidence", LIGAND_DIR),
                ("metabolic_edges", METABOLIC_DIR)):
            if (artifact_root / directory).is_dir():
                found.append(f"{name}:{artifact_root}")
    reasons: list[str] = []
    if not genomes:
        reasons.append(
            "No hay data/regulation/<genoma>/operon_genes.tsv.")
    detail = {
        "n_genomes_with_operon_genes": len(genomes),
        "genomes": genomes[:20],
        "artifact_roots": found[:20],
        "chebi_names": (root / CHEBI_NAMES).is_file(),
        "hint": ("Reutiliza effector_consensus, tf_ligand_evidence, "
                 "metabolic_edges, regulatory_network, operon_genes y "
                 "regulon; no recalcula fuentes."),
    }
    # ChEBI es opcional: no invalida el módulo.
    return ModuleStatus(not reasons, tuple(reasons), detail)


@credit("SRC:rhea", "SRC:chebi", role="reacciones y metabolitos")
@credit("SRC:regulondb", "SRC:prodoric", role="curaduría regulatoria")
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
            include_insufficient=_as_bool(
                options.get("include_insufficient"), True),
            include_not_checked=_as_bool(
                options.get("include_not_checked"), True),
            max_rows=int(options.get("max_rows", 0) or 0),
        )
    except (FileNotFoundError, ValueError) as exc:
        return ModuleResult(MODULE_ID, False, error=str(exc))

    outdir = Path(ctx.out_root) / MODULE_ID / genome
    tsv = outdir / "ligand_pathway_match.tsv"
    summary_path = outdir / "summary.json"
    write_tsv(tsv, result["rows"])
    summary_path.parent.mkdir(parents=True, exist_ok=True)
    summary_path.write_text(
        json.dumps(result["summary"], ensure_ascii=False, indent=2,
                   default=str) + "\n",
        encoding="utf-8")
    ctx.results[MODULE_ID] = [tsv, summary_path]
    summary = result["summary"]
    return ModuleResult(
        MODULE_ID, True,
        outputs={"tsv": tsv, "table": tsv, "summary": summary_path},
        metrics={
            "n_rows": summary["n_rows"],
            "n_candidate": summary["n_candidate"],
            "n_insufficient": summary["n_insufficient"],
            "n_not_checked": summary["n_not_checked"],
            "n_ligand_pairs": summary["n_ligand_pairs"],
            "n_pairs_with_candidate": summary["n_pairs_with_candidate"],
        },
        warnings=list(summary["warnings"]),
    )


def selftest_fn() -> str:
    """Autoprueba sintética: TrpR/trp produce L-tryptophan."""
    import tempfile

    with tempfile.TemporaryDirectory(prefix="ligand_pathway_match_") as tmp:
        base = Path(tmp)
        data = base / "data"
        out = base / "out"
        reg = data / REGULATION_DIR / "g"
        reg.mkdir(parents=True)
        (reg / OPERON_GENES).write_text(
            "operon_id\tposition\tgene_id\tgene_name\tlocus_tag\n"
            "op_trp\t1\tg1\ttrpE\tb1\n"
            "op_trp\t2\tg2\ttrpA\tb2\n",
            encoding="utf-8")
        (reg / REGULON).write_text(json.dumps({
            "edges": [{
                "tf": "TrpR", "target_operon": "op_trp", "sign": "-",
                "source": "synthetic", "status": "validated",
                "evidence": "synthetic documented",
            }],
        }), encoding="utf-8")
        (data / "metabolism" / "tsv").mkdir(parents=True)
        (data / "metabolism" / "tsv" / "chebiId_name.tsv").write_text(
            "CHEBI:57912\tL-tryptophan\n", encoding="utf-8")
        (out / EFFECTOR_DIR / "g").mkdir(parents=True)
        (out / EFFECTOR_DIR / "g" / EFFECTOR_TABLE).write_text(
            "genome\ttf\teffector\teffector_type\tsign\tclaim_level\tstatus\n"
            "g\tTrpR\tTryptophan\tmetabolite\t-\tcurated_reference\tconsensus\n",
            encoding="utf-8")
        (out / LIGAND_DIR / "g").mkdir(parents=True)
        (out / LIGAND_DIR / "g" / LIGAND_TABLE).write_text(
            "genome\ttf\tligand\tligand_type\tpocket_id\tclaim_level\tstatus\n"
            "g\tTrpR\tL-tryptophan\tmetabolite\tp1\tligand_candidate\t"
            "ligand_candidate\n", encoding="utf-8")
        (out / METABOLIC_DIR / "g").mkdir(parents=True)
        (out / METABOLIC_DIR / "g" / METABOLIC_TABLE).write_text(
            "genome\tgene\treaction_id\tmetabolite\trole\tstatus\tevidence\n"
            "g\ttrpA\tRHEA:10532\tL-tryptophan\tproduct\tedge\t"
            "chebi=CHEBI:57912\n", encoding="utf-8")
        result = build(data, "g", out)
        candidates = [row for row in result["rows"]
                      if row["status"] == STATUS_CANDIDATE]
        assert candidates, result["rows"]
        assert any(row["tf"] == "TrpR"
                   and row["direction"] == "produces"
                   and row["claim_level"] == CLAIM_LEVEL
                   and row["score"] == "1.0"
                   for row in candidates), candidates
    return ("OK ligand_pathway_match: calce sintético TrpR/trp "
            "(TF-ligando + operón + metabolismo; sin unión ni ciclo)")


MODULE = Module(
    id=MODULE_ID,
    name="Calces ligando–vía",
    summary="Cruza TF–ligando con reacciones de genes de operones regulados "
            "para proponer calces suaves TF+ligando+producción/consumo. No "
            "cierra ciclos ni afirma unión.",
    order=57,
    category="regulación",
    scope="catalog_species",
    modes=("species",),
    version=VERSION,
    consumes=("effector_consensus", "tf_ligand_evidence", "metabolic_edges",
              "regulatory_network", "operon_genes", "regulon"),
    produces=("ligand_pathway_match",),
    options=(
        Option("input_root", "Raíz alternativa de artefactos out/", "text", "",
               advanced=True,
               help="Vacío: lee de out_root. Permite reutilizar una corrida "
                    "precalculada (p. ej. results/five_species) sin copiarla. "
                    "La escritura sigue siendo out/ligand_pathway_match/."),
        Option("include_transport", "Incluir reacciones de transporte", "bool",
               True,
               help="Incluye status=transport_reaction con la dirección del "
                    "rol; no lo convierte en biosíntesis."),
        Option("include_insufficient", "Emitir insufficient", "bool", True,
               help="Publica una fila por pareja TF–ligando sin calce "
                    "metabólico, con el motivo."),
        Option("include_not_checked", "Emitir not_checked", "bool", True,
               help="Publica una fila cuando falta una entrada y no se pudo "
                    "comprobar; no es ausencia."),
        Option("max_rows", "Máximo de filas (0 = todas)", "int", 0,
               min=0, max=1000000, advanced=True,
               help="Cota de filas para pruebas; el resumen declara el "
                    "truncamiento."),
    ),
    docs="modules/ligand_pathway_match/README.md",
    input_kind="genome",
    run_label="Buscar calces ligando–vía",
    deliverable="ligand_pathway_match",
    run_fn=run_fn,
    selftest_fn=selftest_fn,
    status_fn=status_fn,
    estimate_fn=lambda cfg: "~1–5 s por genoma (solo lee tablas)",
)

__all__ = [
    "ALIAS_CHEBI", "ALIAS_GROUPS", "BENCHMARK", "CLAIM_LEVEL",
    "CONTRACT_COLUMNS", "DEFAULTS", "DIRECTION_BY_ROLE", "InputPaths",
    "LIMITATIONS", "MATCH_LEVELS", "MODULE", "MODULE_ID", "MetEdge",
    "OperonLink", "ROLES", "RULES", "SCORE_BY_MATCH", "STATUSES",
    "STATUS_CANDIDATE", "STATUS_INSUFFICIENT", "STATUS_NOT_CHECKED",
    "TFPair", "build", "chebi_for_name", "load_chebi_names",
    "load_metabolic_edges", "load_operon_genes", "load_tf_links",
    "load_tf_pairs", "match_names", "read_tsv", "resolve_inputs", "run_fn",
    "selftest_fn", "status_fn", "write_tsv",
]
