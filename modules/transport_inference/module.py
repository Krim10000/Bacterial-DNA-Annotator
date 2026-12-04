"""Inferencia suave de importe/exporte de metabolitos.

El módulo **no** demuestra transporte. Propone candidatos con evidencia débil
y explícita, para que un revisor humano decida después:

``data/regulation/<genoma>/genes.tsv`` + ``operon_genes.tsv``
``data/annotations_ab_initio/<genoma>/functional.tsv`` (opcional)
``out/metabolic_edges/<genoma>/reaction_metabolite.tsv``
``out/effector_consensus/<genoma>/tf_effector_edges.tsv``
``out/regulatory_network/<genoma>/edges.tsv`` (opcional)
``data/metabolism/tsv/chebiId_name.tsv``
        │
        ▼
``out/transport_inference/<genoma>/transport_inference.tsv``
``out/transport_inference/<genoma>/summary.json``

Reglas deliberadas
------------------
* Sin transportador detectado no se inventa uno: el candidato queda
  ``not_checked`` y su fila no declara gen/proteína transportadora.
* Sin metabolito candidato no se inventa uno: no se emite una fila con
  ``metabolite`` vacío.
* Todo resultado es ``claim_level=soft_inference``. Nunca se publica
  ``transport_reviewed`` ni se afirma importe demostrado.
* La dirección solo se publica si hay señal de consumo catabólico/ausencia de
  biosíntesis (importe) o de bomba de exporte/metabolito tóxico (exporte). Si
  ambas señales aparecen, la dirección queda ``unknown``.
* No se usa red, ni curado externo, ni ``transport_curated.tsv``.
"""
from __future__ import annotations

import csv
import json
import re
import unicodedata
from collections import Counter, defaultdict
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Iterable, Iterator, Mapping, Sequence

from modules.base import Module, ModuleResult, ModuleStatus, Option, RunContext
from modules.credits import credit

MODULE_ID = "transport_inference"
VERSION = "0.1.0"

#: Contrato exacto de ``transport_inference.tsv``.
OUTPUT_COLUMNS: tuple[str, ...] = (
    "genome", "gene", "protein_id", "metabolite", "direction",
    "transporter_family", "score", "reasons", "source", "evidence",
    "claim_level", "status",
)

CLAIM_LEVEL = "soft_inference"

DIRECTION_IMPORT = "import_candidate"
DIRECTION_EXPORT = "export_candidate"
DIRECTION_UNKNOWN = "unknown"
DIRECTIONS = (DIRECTION_IMPORT, DIRECTION_EXPORT, DIRECTION_UNKNOWN)

STATUS_TRANSPORT = "transport_candidate"
STATUS_IMPORT = "import_candidate"
STATUS_EXPORT = "export_candidate"
STATUS_NOT_CHECKED = "not_checked"

#: Pesos del score suave. Suman exactamente 1.0.
SCORE_WEIGHTS: dict[str, float] = {
    "transportador": 0.30,
    "metabolito_en_producto_operon": 0.25,
    "enzima_catabolica_consume": 0.25,
    "sin_ruta_biosintetica": 0.10,
    "contexto_operon": 0.10,
}

DEFAULTS: dict[str, Any] = {
    "include_not_checked": True,
    "max_not_checked": 200,
    "max_rows": 0,
}

RULES: tuple[str, ...] = (
    "sin transportador detectado no se inventa un transportador",
    "sin metabolito candidato no se inventa un metabolito",
    "claim_level=soft_inference; nunca transport_reviewed",
    "import_candidate solo con consumo catabólico o ausencia de "
    "biosíntesis + sustrato",
    "export_candidate solo con bomba de exporte o metabolito tóxico",
    "señales de importe y exporte a la vez dejan direction=unknown",
    "el score es una suma de cinco evidencias suaves, no una probabilidad",
    "no se usa red ni transport_curated.tsv",
)

LIMITATIONS: tuple[str, ...] = (
    "La detección de transportadores es por palabras clave del producto/EC/"
    "familia; no es una predicción estructural ni una confirmación funcional.",
    "La asignación de metabolito por nombre puede confundir compuestos "
    "homónimos o estereoisómeros; se conserva el nombre de la fuente.",
    "Una tabla reaction_metabolite.tsv incompleta puede hacer que la "
    "ausencia de ruta biosintética sea un falso negativo.",
    "El contexto de operón es co-localización, no co-expresión ni "
    "regulación demostrada.",
    "El consumo observado se usa como proxy de catabolismo; no se "
    "distingue catabolismo de anabolismo.",
    "El consenso de efectores puede venir de homología o de un TF que no "
    "regula el operón del transportador.",
    "El score no es una probabilidad calibrada: es una suma de evidencias "
    "suaves y puede saturarse en 1.0.",
    "No se usa flux, expresión, proteómica ni localización: no hay importe "
    "medido.",
    "No existe gold universal transporte→gen por genoma: el benchmark es "
    "partial/no_gold y no se reporta F1.",
)

# ---------------------------------------------------------------------------
# Lectura y normalización
# ---------------------------------------------------------------------------
_NON_WORD_RE = re.compile(r"[^a-z0-9]+")
_SPLIT_RE = re.compile(r"[;,|\s]+")
_ACC_SPLIT_RE = re.compile(r"[;,\s]+")
_STEREO = {"d", "l", "dl", "alpha", "beta", "gamma", "cis", "trans", "r", "s"}

#: Metabolitos ubicuos/de moneda que no se proponen como candidatos por
#: coincidencia de texto o de consumo: su transporte es ambiguo.
_CURRENCY = {
    "atp", "adp", "amp", "gtp", "gdp", "gmp", "ctp", "cdp", "cmp",
    "utp", "udp", "ump", "h", "h2o", "water", "phosphate", "diphosphate",
    "pyrophosphate", "ppi", "nad", "nadp", "nadh", "nadph", "coa",
    "coenzyme a", "acetyl coa", "o2", "oxygen", "co2", "carbon dioxide",
    "ammonia", "nh3", "nh4", "hydrogen peroxide", "h2o2",
}
_GENERIC_TOKENS = {
    "acid", "ion", "metal", "compound", "molecule", "substrate", "product",
    "enzyme", "protein",
}

#: Detección de transportadores por producto/EC/familia.
_TRANSPORT_RE = re.compile(
    r"\b(?:transport(?:er|ers|ing)?|permease|symporter|antiporter|"
    r"uniporter|translocase|channel|porin|pump|efflux|exporter|importer|"
    r"uptake|abc|mfs|major facilitator)\b",
    re.I,
)
_ABC_RE = re.compile(r"\babc\b|atp[- ]?binding cassette", re.I)
_MFS_RE = re.compile(r"\bmfs\b|major facilitator", re.I)
_SYMPORTER_RE = re.compile(r"\bsymporter\b", re.I)
_ANTIPORTER_RE = re.compile(r"\bantiporter\b", re.I)
_CHANNEL_RE = re.compile(r"\bchannel\b|\bporin\b", re.I)
_EFFLUX_RE = re.compile(r"\befflux\b|\bpump\b|\bexporter\b", re.I)
_PERMEASE_RE = re.compile(r"\bpermease\b", re.I)

#: Señal de exporte en el transportador: bomba o detoxificación explícita.
_EXPORT_PUMP_RE = re.compile(
    r"\b(?:efflux|export(?:er|ed|ing)?|secretion|detox\w*|resistance|"
    r"multidrug|drug|toxin|antibiotic|antimicrobial|bacteriocin|colicin|"
    r"microcin|pump|heavy[ -]?metal|arsenite|arsenate|tellurite|"
    r"mercur(?:y|ic)|cadmium|chromate|xenobiotic|"
    r"tetracycline|penicillin|ampicillin|carbapenem|cephalosporin|"
    r"aminoglycoside|macrolide|quinolone|rifamycin|vancomycin|"
    r"chloramphenicol|kanamycin|streptomycin|gentamicin|erythromycin|"
    r"bacitracin|colistin|polymyxin|sulfonamide|trimethoprim)\b",
    re.I,
)
#: Señal de metabolito tóxico/exportable. No incluye metales esenciales
#: (zinc, cobre, cobalto, níquel) para no convertir una importación en
#: exportación por el solo nombre del metal.
_TOXIC_RE = _EXPORT_PUMP_RE


def text(value: Any) -> str:
    return str(value or "").strip()


def iter_tsv(path: Path) -> Iterator[dict[str, str]]:
    path = Path(path)
    if not path.exists():
        return
    try:
        with path.open(encoding="utf-8-sig", errors="replace",
                       newline="") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                if row and any(text(value) for value in row.values()):
                    yield dict(row)
    except OSError:
        return


def read_tsv(path: Path) -> list[dict[str, str]]:
    return list(iter_tsv(path))


def first(row: Mapping[str, Any], *keys: str) -> str:
    for key in keys:
        value = text(row.get(key))
        if value:
            return value
    return ""


def split_tokens(value: Any) -> list[str]:
    raw = text(value)
    if not raw:
        return []
    return [part for part in _SPLIT_RE.split(raw) if part]


def split_accs(value: Any) -> list[str]:
    raw = text(value)
    if not raw:
        return []
    return [part for part in _ACC_SPLIT_RE.split(raw) if part]


def clean_acc(value: Any) -> str:
    raw = text(value)
    if "|" in raw:
        parts = [part for part in raw.split("|") if part]
        raw = parts[1] if len(parts) >= 2 else raw
    raw = raw.split()[0] if raw else ""
    return raw.split(".", 1)[0].upper()


def _ascii(value: Any) -> str:
    raw = unicodedata.normalize("NFKD", text(value))
    return raw.encode("ascii", "ignore").decode("ascii").casefold()


def tokens(value: Any) -> tuple[str, ...]:
    return tuple(re.findall(r"[a-z0-9]+", _ascii(value)))


def metabolite_key(value: Any) -> str:
    return " ".join(tokens(value))


def normalize_name(value: Any) -> str:
    return _NON_WORD_RE.sub("", _ascii(value))


def _join_unique(values: Iterable[Any], sep: str = ";") -> str:
    seen: set[str] = set()
    out: list[str] = []
    for value in values:
        item = text(value)
        if item and item not in seen:
            seen.add(item)
            out.append(item)
    return sep.join(out)


def _safe_genome(genome: str) -> bool:
    return bool(genome) and "/" not in genome and "\\" not in genome \
        and ".." not in genome


def resolve_data_root(root: Path) -> Path:
    root = Path(root)
    if (root / "metabolism").is_dir() or (root / "regulation").is_dir():
        return root
    if (root / "data" / "metabolism").is_dir() or \
            (root / "data" / "regulation").is_dir():
        return root / "data"
    return root


def resolve_out_root(root: Path) -> Path:
    root = Path(root)
    if root.name == "out":
        return root
    if (root / "out").is_dir() or (root / "data").is_dir():
        return root / "out"
    return root


def _display(path: Path, data: Path, out: Path) -> str:
    path = Path(path)
    for base, prefix in ((out, "out/"), (data, "data/")):
        try:
            return prefix + path.resolve().relative_to(base.resolve()).as_posix()
        except (OSError, ValueError):
            continue
    return path.as_posix()


# ---------------------------------------------------------------------------
# Entradas
# ---------------------------------------------------------------------------
@dataclass(frozen=True)
class InputPaths:
    data_root: Path
    out_root: Path
    genome: str
    genes: Path
    functional: Path
    reaction_metabolite: Path
    effector_edges: Path
    regulatory_edges: Path
    operon_genes: Path
    chebi_names: Path

    def availability(self) -> dict[str, Any]:
        return {
            "genes": {"path": str(self.genes), "present": self.genes.exists()},
            "functional": {
                "path": str(self.functional),
                "present": self.functional.exists(),
            },
            "reaction_metabolite": {
                "path": str(self.reaction_metabolite),
                "present": self.reaction_metabolite.exists(),
            },
            "effector_edges": {
                "path": str(self.effector_edges),
                "present": self.effector_edges.exists(),
            },
            "regulatory_edges": {
                "path": str(self.regulatory_edges),
                "present": self.regulatory_edges.exists(),
            },
            "operon_genes": {
                "path": str(self.operon_genes),
                "present": self.operon_genes.exists(),
            },
            "chebi_names": {
                "path": str(self.chebi_names),
                "present": self.chebi_names.exists(),
            },
        }


def resolve_inputs(data_root: Path, out_root: Path,
                   genome: str) -> InputPaths:
    data = resolve_data_root(Path(data_root))
    out = resolve_out_root(Path(out_root))
    genome = text(genome)
    return InputPaths(
        data_root=data,
        out_root=out,
        genome=genome,
        genes=data / "regulation" / genome / "genes.tsv",
        functional=data / "annotations_ab_initio" / genome / "functional.tsv",
        reaction_metabolite=(out / "metabolic_edges" / genome /
                             "reaction_metabolite.tsv"),
        effector_edges=(out / "effector_consensus" / genome /
                        "tf_effector_edges.tsv"),
        regulatory_edges=(out / "regulatory_network" / genome / "edges.tsv"),
        operon_genes=data / "regulation" / genome / "operon_genes.tsv",
        chebi_names=data / "metabolism" / "tsv" / "chebiId_name.tsv",
    )


# ---------------------------------------------------------------------------
# Genes, anotaciones y operones
# ---------------------------------------------------------------------------
@dataclass(frozen=True)
class Gene:
    gene_id: str
    gene_name: str
    locus_tag: str
    product: str
    ec: str
    acc: str
    family: str

    @property
    def label(self) -> str:
        return self.gene_name or self.locus_tag or self.gene_id

    @property
    def protein_id(self) -> str:
        return self.gene_id

    @property
    def ecs(self) -> tuple[str, ...]:
        return tuple(split_tokens(self.ec))


class GeneIndex:
    def __init__(self, genes: Iterable[Gene]) -> None:
        self.genes = list(genes)
        self.by_id: dict[str, Gene] = {}
        self.by_key: dict[str, Gene] = {}
        for gene in self.genes:
            self.by_id.setdefault(gene.gene_id, gene)
            aliases = [gene.gene_id, gene.gene_name, gene.locus_tag,
                       gene.acc, clean_acc(gene.acc)]
            for alias in aliases:
                if not alias:
                    continue
                self.by_key.setdefault(normalize_name(alias), gene)
                self.by_key.setdefault(text(alias).casefold(), gene)

    def find(self, value: Any) -> Gene | None:
        raw = text(value)
        if not raw:
            return None
        gene = self.by_id.get(raw)
        if gene is not None:
            return gene
        return self.by_key.get(normalize_name(raw)) or \
            self.by_key.get(raw.casefold())


def load_genes(path: Path) -> list[Gene]:
    genes: list[Gene] = []
    seen: set[str] = set()
    for row in iter_tsv(path):
        gene_id = first(row, "gene_id", "protein_id", "id", "locus_tag")
        if not gene_id or gene_id in seen:
            continue
        seen.add(gene_id)
        genes.append(Gene(
            gene_id=gene_id,
            gene_name=first(row, "gene_name", "name"),
            locus_tag=first(row, "locus_tag", "bnumber"),
            product=first(row, "product", "description", "annotation"),
            ec=first(row, "ec", "EC", "ec_number"),
            acc=clean_acc(first(row, "acc", "uniprot", "uniprot_acc")),
            family=first(row, "fam", "family", "pfam"),
        ))
    return genes


@dataclass(frozen=True)
class Annotation:
    description: str
    target: str
    identity: str
    evalue: str


class AnnotationIndex:
    def __init__(self, rows: Mapping[str, Annotation] | None = None) -> None:
        self.rows: dict[str, Annotation] = dict(rows or {})
        self.by_key: dict[str, Annotation] = {}
        for key, value in self.rows.items():
            self.by_key.setdefault(normalize_name(key), value)
            self.by_key.setdefault(text(key).casefold(), value)

    def get(self, gene: Gene) -> Annotation | None:
        for alias in (gene.gene_id, gene.gene_name, gene.locus_tag,
                      gene.acc):
            if not alias:
                continue
            value = self.rows.get(alias) or self.by_key.get(
                normalize_name(alias)) or self.by_key.get(alias.casefold())
            if value is not None:
                return value
        return None

    def text(self, gene: Gene) -> str:
        annotation = self.get(gene)
        if annotation is None:
            return ""
        return " ".join((annotation.description, annotation.target))


def load_annotations(path: Path) -> tuple[AnnotationIndex, dict[str, Any]]:
    """Carga ``functional.tsv`` (DIAMOND, con o sin cabecera)."""
    stats = {"available": Path(path).exists(), "rows": 0, "queries": 0}
    if not Path(path).exists():
        return AnnotationIndex(), stats
    best: dict[str, Annotation] = {}
    best_score: dict[str, float] = {}
    try:
        with Path(path).open(encoding="utf-8-sig", errors="replace",
                             newline="") as fh:
            reader = csv.reader(fh, delimiter="\t")
            rows = list(reader)
    except OSError:
        return AnnotationIndex(), stats
    if not rows:
        return AnnotationIndex(), stats
    header = [text(cell).casefold() for cell in rows[0]]
    has_header = any(cell in {"query", "qseqid", "query_id", "gene_id",
                              "gene"} for cell in header)
    if has_header:
        dict_rows = csv.DictReader(
            (line for line in _lines(path)), delimiter="\t")
        for row in dict_rows:
            query = first(row, "query", "qseqid", "query_id", "gene_id",
                          "gene")
            description = first(row, "description", "desc", "stitle")
            target = first(row, "target", "sseqid", "subject")
            identity = first(row, "pident", "identity")
            evalue = first(row, "evalue", "evalue")
            bits = first(row, "bitscore", "score")
            _keep_annotation(best, best_score, query, description, target,
                             identity, evalue, bits)
            stats["rows"] += 1
    else:
        for parts in rows:
            if len(parts) < 3:
                continue
            query = text(parts[0])
            target = text(parts[1])
            identity = text(parts[2]) if len(parts) > 2 else ""
            bits = text(parts[11]) if len(parts) > 11 else ""
            evalue = text(parts[10]) if len(parts) > 10 else ""
            description = text("\t".join(parts[12:])) if len(parts) > 12 \
                else ""
            _keep_annotation(best, best_score, query, description, target,
                             identity, evalue, bits)
            stats["rows"] += 1
    stats["queries"] = len(best)
    return AnnotationIndex(best), stats


def _lines(path: Path) -> Iterator[str]:
    with Path(path).open(encoding="utf-8-sig", errors="replace") as fh:
        for line in fh:
            if line.strip():
                yield line.rstrip("\n")


def _keep_annotation(best: dict[str, Annotation],
                     best_score: dict[str, float], query: str,
                     description: str, target: str, identity: str,
                     evalue: str, bits: str) -> None:
    if not query or not (description or target):
        return
    try:
        score = float(bits) if bits else 0.0
    except ValueError:
        score = 0.0
    if query in best and score <= best_score.get(query, float("-inf")):
        return
    best[query] = Annotation(
        description=description, target=target, identity=identity,
        evalue=evalue)
    best_score[query] = score


@dataclass(frozen=True)
class Operon:
    operon_id: str
    members: tuple[str, ...]


class OperonIndex:
    def __init__(self, operons: Iterable[Operon] | None = None) -> None:
        self.operons = list(operons or [])
        self.by_id: dict[str, Operon] = {}
        self.by_gene: dict[str, str] = {}
        for operon in self.operons:
            self.by_id.setdefault(operon.operon_id, operon)
            for gene_id in operon.members:
                self.by_gene.setdefault(gene_id, operon.operon_id)

    @property
    def available(self) -> bool:
        return bool(self.operons)

    def for_gene(self, gene: Gene) -> Operon | None:
        operon_id = self.by_gene.get(gene.gene_id)
        return self.by_id.get(operon_id) if operon_id else None

    def members(self, gene: Gene) -> tuple[str, ...]:
        operon = self.for_gene(gene)
        return operon.members if operon else (gene.gene_id,)

    def gene_ids(self) -> set[str]:
        return set(self.by_gene)


def load_operons(path: Path, genes: GeneIndex) -> tuple[OperonIndex,
                                                        dict[str, Any]]:
    stats = {"available": Path(path).exists(), "rows": 0, "operons": 0,
             "genes": 0, "unmapped": 0}
    if not Path(path).exists():
        return OperonIndex(), stats
    grouped: dict[str, list[tuple[int, str]]] = defaultdict(list)
    seen: set[tuple[str, str]] = set()
    for row in iter_tsv(path):
        stats["rows"] += 1
        operon_id = first(row, "operon_id", "operon", "id")
        if not operon_id:
            continue
        gene = genes.find(first(row, "gene_id", "protein_id", "gene_name"))
        if gene is None:
            stats["unmapped"] += 1
            continue
        key = (operon_id, gene.gene_id)
        if key in seen:
            continue
        seen.add(key)
        try:
            position = int(float(first(row, "position", "pos", "order")))
        except ValueError:
            position = len(grouped[operon_id])
        grouped[operon_id].append((position, gene.gene_id))
    operons: list[Operon] = []
    for operon_id, items in grouped.items():
        members = tuple(gene_id for _, gene_id in sorted(items))
        operons.append(Operon(operon_id=operon_id, members=members))
    stats["operons"] = len(operons)
    stats["genes"] = sum(len(operon.members) for operon in operons)
    return OperonIndex(operons), stats


# ---------------------------------------------------------------------------
# Reacciones, metabolitos y efectores
# ---------------------------------------------------------------------------
@dataclass(frozen=True)
class ReactionRow:
    gene_label: str
    protein_id: str
    ec: str
    rhea_id: str
    metabolite: str
    role: str


class ReactionIndex:
    def __init__(self, rows: Iterable[ReactionRow] | None = None,
                 available: bool = False) -> None:
        self.rows = list(rows or [])
        self.available = available
        self.by_gene: dict[str, list[ReactionRow]] = defaultdict(list)
        self.consumed_keys: set[str] = set()
        self.produced_keys: set[str] = set()
        self.consumers: dict[str, set[str]] = defaultdict(set)
        for row in self.rows:
            key = metabolite_key(row.metabolite)
            if not key:
                continue
            for alias in (row.gene_label, row.protein_id):
                if alias:
                    self.by_gene[text(alias).casefold()].append(row)
            if row.role == "consume":
                self.consumed_keys.add(key)
                self.consumers[key].add(row.gene_label or row.protein_id)
            elif row.role == "product":
                self.produced_keys.add(key)

    def for_gene(self, gene: Gene) -> list[ReactionRow]:
        found: list[ReactionRow] = []
        seen: set[int] = set()
        for alias in (gene.gene_id, gene.gene_name, gene.locus_tag,
                      gene.acc, gene.label):
            if not alias:
                continue
            for row in self.by_gene.get(text(alias).casefold(), ()):
                if id(row) in seen:
                    continue
                seen.add(id(row))
                found.append(row)
        return found

    def consumer_labels(self, key: str) -> tuple[str, ...]:
        return tuple(sorted(self.consumers.get(key, ())))


def _role(value: Any) -> str:
    raw = text(value).casefold()
    if raw in {"consume", "consumes", "consumed", "substrate",
               "substrates", "sustrato", "sustratos"}:
        return "consume"
    if raw in {"product", "products", "produce", "produces", "producto",
               "productos"}:
        return "product"
    return ""


def load_reactions(path: Path) -> tuple[ReactionIndex, dict[str, Any]]:
    available = Path(path).exists()
    stats = {"available": available, "rows": 0, "consume": 0, "product": 0,
             "genes": 0, "metabolites": 0, "skipped_role": 0}
    if not available:
        return ReactionIndex(available=False), stats
    rows: list[ReactionRow] = []
    for row in iter_tsv(path):
        stats["rows"] += 1
        role = _role(first(row, "role", "type"))
        if not role:
            stats["skipped_role"] += 1
            continue
        metabolite = first(row, "metabolite", "name", "compound")
        if not metabolite:
            continue
        rows.append(ReactionRow(
            gene_label=first(row, "gene", "gene_name", "label"),
            protein_id=first(row, "protein_id", "gene_id"),
            ec=first(row, "ec", "EC"),
            rhea_id=first(row, "rhea_id", "reaction_id", "rhea"),
            metabolite=metabolite,
            role=role,
        ))
        stats[role] += 1
    index = ReactionIndex(rows, available=True)
    stats["genes"] = len(index.by_gene)
    stats["metabolites"] = len(index.consumed_keys |
                               index.produced_keys)
    return index, stats


class MetaboliteLexicon:
    """Diccionario nombre→clave y frases para buscar en texto libre."""

    def __init__(self) -> None:
        self.names: dict[str, str] = {}
        self.by_phrase: dict[tuple[str, ...], str] = {}

    def add(self, name: Any) -> bool:
        raw = text(name)
        parts = tokens(raw)
        if not parts:
            return False
        key = " ".join(parts)
        joined = "".join(parts)
        if key in _CURRENCY or joined in _CURRENCY:
            return False
        if len(joined) < 3:
            return False
        if len(parts) == 1 and parts[0] in _GENERIC_TOKENS:
            return False
        if key not in self.names:
            self.names[key] = raw
        self.by_phrase.setdefault(parts, key)
        if len(parts) > 1 and parts[0] in _STEREO:
            self.by_phrase.setdefault(parts[1:], key)
        return True

    def extract(self, value: Any) -> set[str]:
        parts = tokens(value)
        if not parts:
            return set()
        out: set[str] = set()
        for size in range(1, min(8, len(parts)) + 1):
            for start in range(0, len(parts) - size + 1):
                key = self.by_phrase.get(parts[start:start + size])
                if key:
                    out.add(key)
        return out

    def display(self, key: str) -> str:
        return self.names.get(key, key)

    def __len__(self) -> int:
        return len(self.names)


def load_chebi_names(path: Path, lexicon: MetaboliteLexicon
                     ) -> dict[str, Any]:
    stats = {"available": Path(path).exists(), "rows": 0, "added": 0}
    if not Path(path).exists():
        return stats
    try:
        with Path(path).open(encoding="utf-8-sig", errors="replace") as fh:
            for line in fh:
                parts = line.rstrip("\n").split("\t")
                if len(parts) < 2:
                    continue
                stats["rows"] += 1
                if lexicon.add(parts[1]):
                    stats["added"] += 1
    except OSError:
        return stats
    return stats


@dataclass(frozen=True)
class Effector:
    tf: str
    name: str
    effector_type: str
    condition: str
    sign: str
    status: str
    claim_level: str


class EffectorIndex:
    def __init__(self, items: Iterable[Effector] | None = None) -> None:
        self.items = list(items or [])
        self.by_tf: dict[str, list[Effector]] = defaultdict(list)
        self._tfs: set[str] = set()
        for item in self.items:
            key = normalize_name(item.tf)
            if not key:
                continue
            self.by_tf[key].append(item)
            self._tfs.add(key)

    def has_tf(self, tf: Any) -> bool:
        return normalize_name(tf) in self._tfs

    def for_tf(self, tf: Any) -> tuple[Effector, ...]:
        return tuple(self.by_tf.get(normalize_name(tf), ()))

    def all_items(self) -> tuple[Effector, ...]:
        return tuple(self.items)


def load_effectors(path: Path, lexicon: MetaboliteLexicon,
                   genome: str) -> tuple[EffectorIndex, dict[str, Any]]:
    stats = {"available": Path(path).exists(), "rows": 0, "with_effector": 0,
             "tfs": 0}
    if not Path(path).exists():
        return EffectorIndex(), stats
    items: list[Effector] = []
    for row in iter_tsv(path):
        stats["rows"] += 1
        row_genome = first(row, "genome")
        if row_genome and row_genome.casefold() != genome.casefold():
            continue
        name = first(row, "effector", "metabolite")
        if not name:
            continue
        tf = first(row, "tf", "regulator", "gene")
        if not tf:
            continue
        effector_type = first(row, "effector_type", "type")
        kind = effector_type.casefold()
        if kind == "protein":
            # Un TF, una proteína de señalización o una toxina proteica no es
            # un metabolito transportable.
            continue
        key = metabolite_key(name)
        if kind == "condition" and key not in lexicon.names:
            # Condiciones como "phosphate starvation" no son metabolitos; una
            # condición química solo se usa si ya existe en ChEBI/reacciones.
            continue
        if not lexicon.add(name) and key not in lexicon.names:
            continue
        stats["with_effector"] += 1
        items.append(Effector(
            tf=tf,
            name=name,
            effector_type=effector_type,
            condition=first(row, "condition"),
            sign=first(row, "sign"),
            status=first(row, "status"),
            claim_level=first(row, "claim_level"),
        ))
    stats["tfs"] = len({normalize_name(item.tf) for item in items})
    return EffectorIndex(items), stats


@dataclass(frozen=True)
class RegulatoryIndex:
    tf_to_operons: Mapping[str, tuple[str, ...]] = field(
        default_factory=dict)
    operon_to_tfs: Mapping[str, tuple[str, ...]] = field(
        default_factory=dict)
    source: str = ""

    def tfs_for_operon(self, operon_id: str) -> tuple[str, ...]:
        return tuple(self.operon_to_tfs.get(operon_id, ()))


def _strip_prefix(value: str, prefix: str) -> str:
    raw = text(value)
    return raw[len(prefix):] if raw.startswith(prefix) else raw


def load_regulatory(path: Path, genome: str) -> tuple[RegulatoryIndex,
                                                      dict[str, Any]]:
    stats = {"available": Path(path).exists(), "rows": 0, "tf_operon": 0}
    if not Path(path).exists():
        return RegulatoryIndex(), stats
    tf_to_operons: dict[str, set[str]] = defaultdict(set)
    operon_to_tfs: dict[str, set[str]] = defaultdict(set)
    for row in iter_tsv(path):
        stats["rows"] += 1
        row_genome = first(row, "genome")
        if row_genome and row_genome.casefold() != genome.casefold():
            continue
        source = text(first(row, "source"))
        target = text(first(row, "target"))
        source_type = text(first(row, "source_type")).casefold()
        target_type = text(first(row, "target_type")).casefold()
        tf = operon = ""
        if source_type == "tf" and target_type == "operon":
            tf, operon = _strip_prefix(source, "tf:"), _strip_prefix(
                target, "operon:")
        elif source_type == "operon" and target_type == "tf":
            operon, tf = _strip_prefix(source, "operon:"), _strip_prefix(
                target, "tf:")
        elif source.startswith("tf:") and target.startswith("operon:"):
            tf = _strip_prefix(source, "tf:")
            operon = _strip_prefix(target, "operon:")
        elif source.startswith("operon:") and target.startswith("tf:"):
            operon = _strip_prefix(source, "operon:")
            tf = _strip_prefix(target, "tf:")
        if not tf or not operon:
            continue
        tf_to_operons[tf].add(operon)
        operon_to_tfs[operon].add(tf)
        stats["tf_operon"] += 1
    return RegulatoryIndex(
        tf_to_operons={key: tuple(sorted(value))
                       for key, value in tf_to_operons.items()},
        operon_to_tfs={key: tuple(sorted(value))
                       for key, value in operon_to_tfs.items()},
        source=str(path),
    ), stats


# ---------------------------------------------------------------------------
# Detección de transportadores y candidatos
# ---------------------------------------------------------------------------
@dataclass(frozen=True)
class TransportHit:
    family: str
    is_export: bool
    matched: str


def _gene_text(gene: Gene, annotations: AnnotationIndex) -> str:
    return " ".join((gene.product, gene.gene_name, gene.family,
                     annotations.text(gene)))


def _is_ec7(gene: Gene) -> bool:
    return any(ec.startswith("7.") for ec in gene.ecs)


def classify_family(value: Any, ec7: bool = False) -> str:
    raw = text(value)
    if _ABC_RE.search(raw):
        return "abc"
    if _MFS_RE.search(raw):
        return "mfs"
    if _SYMPORTER_RE.search(raw):
        return "symporter"
    if _ANTIPORTER_RE.search(raw):
        return "antiporter"
    if _CHANNEL_RE.search(raw):
        return "channel"
    if ec7:
        return "ec7"
    if _EFFLUX_RE.search(raw):
        return "efflux"
    if _PERMEASE_RE.search(raw):
        return "permease"
    return "transporter"


def detect_transporter(gene: Gene, annotations: AnnotationIndex
                       ) -> TransportHit | None:
    raw = _gene_text(gene, annotations)
    ec7 = _is_ec7(gene)
    match = _TRANSPORT_RE.search(raw)
    if match is None and not ec7:
        return None
    family = classify_family(raw, ec7=ec7)
    export = bool(_EXPORT_PUMP_RE.search(raw))
    return TransportHit(
        family=family,
        is_export=export,
        matched=match.group(0) if match else "ec7",
    )


@dataclass
class Candidate:
    key: str
    name: str
    in_product: bool = False
    in_operon: bool = False
    consumed: bool = False
    consumed_by: set[str] = field(default_factory=set)
    product_in_operon: bool = False
    effector: bool = False
    effector_tfs: set[str] = field(default_factory=set)
    operon_context: bool = False
    text_hits: set[str] = field(default_factory=set)
    reaction_ids: set[str] = field(default_factory=set)
    ecs: set[str] = field(default_factory=set)

    @property
    def displayed(self) -> str:
        return self.name or self.key


def _candidate(candidates: dict[str, Candidate], key: str,
               name: str) -> Candidate:
    item = candidates.get(key)
    if item is None:
        item = Candidate(key=key, name=text(name) or key)
        candidates[key] = item
    elif not item.name:
        item.name = text(name)
    return item


def _add_text(candidates: dict[str, Candidate],
              lexicon: MetaboliteLexicon, value: str, *,
              in_product: bool = False, in_operon: bool = False,
              operon_context: bool = False) -> None:
    for key in lexicon.extract(value):
        item = _candidate(candidates, key, lexicon.display(key))
        if in_product:
            item.in_product = True
        if in_operon:
            item.in_operon = True
        if operon_context:
            item.operon_context = True
        item.text_hits.add(text(value))


def _add_reaction(candidates: dict[str, Candidate], row: ReactionRow,
                  lexicon: MetaboliteLexicon, *, member: str = "",
                  allow_product: bool = False,
                  operon_context: bool = True) -> None:
    key = metabolite_key(row.metabolite)
    if not key or key in _CURRENCY:
        return
    item = _candidate(candidates, key, row.metabolite)
    if row.role == "consume":
        item.consumed = True
        if member:
            item.consumed_by.add(member)
        if row.gene_label:
            item.consumed_by.add(row.gene_label)
        if operon_context:
            item.operon_context = True
        if row.rhea_id:
            item.reaction_ids.add(row.rhea_id)
        if row.ec:
            item.ecs.add(row.ec)
    elif row.role == "product" and allow_product:
        item.product_in_operon = True
        if operon_context:
            item.operon_context = True
        if row.rhea_id:
            item.reaction_ids.add(row.rhea_id)
        if row.ec:
            item.ecs.add(row.ec)


def _tfs_for_operon(gene: Gene, operon: Operon | None,
                    members: Sequence[Gene], effectors: EffectorIndex,
                    regulatory: RegulatoryIndex) -> set[str]:
    found: set[str] = set()
    if operon is not None:
        found.update(regulatory.tfs_for_operon(operon.operon_id))
        for member in members:
            if member.gene_name and effectors.has_tf(member.gene_name):
                found.add(member.gene_name)
    elif gene.gene_name and effectors.has_tf(gene.gene_name):
        found.add(gene.gene_name)
    return found


def collect_candidates(hit: TransportHit, gene: Gene, genes: GeneIndex,
                       annotations: AnnotationIndex, operons: OperonIndex,
                       reactions: ReactionIndex, effectors: EffectorIndex,
                       regulatory: RegulatoryIndex,
                       lexicon: MetaboliteLexicon) -> dict[str, Candidate]:
    candidates: dict[str, Candidate] = {}
    operon = operons.for_gene(gene)
    member_ids = operons.members(gene)
    members = [member for member_id in member_ids
               if (member := genes.by_id.get(member_id)) is not None]
    if not members:
        members = [gene]

    own_text = _gene_text(gene, annotations)
    _add_text(candidates, lexicon, own_text, in_product=True)

    for member in members:
        if member.gene_id == gene.gene_id:
            continue
        _add_text(candidates, lexicon, _gene_text(member, annotations),
                  in_operon=True, operon_context=True)
        for row in reactions.for_gene(member):
            _add_reaction(candidates, row, lexicon, member=member.label,
                          allow_product=(hit.is_export or
                                         bool(_TOXIC_RE.search(row.metabolite))))
    for row in reactions.for_gene(gene):
        _add_reaction(candidates, row, lexicon, member=gene.label,
                      allow_product=hit.is_export,
                      operon_context=operon is not None)

    for tf in _tfs_for_operon(gene, operon, members, effectors, regulatory):
        for effector in effectors.for_tf(tf):
            key = metabolite_key(effector.name)
            if not key or key in _CURRENCY:
                continue
            item = _candidate(candidates, key, effector.name)
            item.effector = True
            item.effector_tfs.add(effector.tf)
            if operon is not None:
                item.operon_context = True
    return candidates


def score_candidate(candidate: Candidate, has_transport: bool,
                    reactions: ReactionIndex
                    ) -> tuple[float, dict[str, float], bool]:
    """Devuelve ``(score, componentes, sin_biosintesis)``."""
    components: dict[str, float] = {}
    if has_transport:
        components["transportador"] = SCORE_WEIGHTS["transportador"]
    if candidate.in_product or candidate.in_operon or \
            candidate.product_in_operon:
        components["metabolito_en_producto_operon"] = \
            SCORE_WEIGHTS["metabolito_en_producto_operon"]
    if candidate.consumed:
        components["enzima_catabolica_consume"] = \
            SCORE_WEIGHTS["enzima_catabolica_consume"]
    no_biosynthesis = (reactions.available and
                       candidate.key not in reactions.produced_keys)
    if no_biosynthesis:
        components["sin_ruta_biosintetica"] = \
            SCORE_WEIGHTS["sin_ruta_biosintetica"]
    if candidate.operon_context:
        components["contexto_operon"] = SCORE_WEIGHTS["contexto_operon"]
    return round(min(1.0, sum(components.values())), 3), components, \
        no_biosynthesis


def _direction(candidate: Candidate, hit: TransportHit | None,
               reactions: ReactionIndex, no_biosynthesis: bool,
               has_transport: bool) -> tuple[str, list[str]]:
    if not has_transport or hit is None:
        return DIRECTION_UNKNOWN, ["sin_transportador"]
    export_signal = bool(hit.is_export or
                         _TOXIC_RE.search(candidate.displayed))
    import_signal = bool(candidate.consumed or
                         (no_biosynthesis and
                          candidate.key in reactions.consumed_keys))
    reasons: list[str] = []
    if export_signal and import_signal:
        return DIRECTION_UNKNOWN, ["direccion_ambigua"]
    if export_signal:
        if hit.is_export:
            reasons.append("bomba_exporte")
        if _TOXIC_RE.search(candidate.displayed):
            reasons.append("metabolito_toxico")
        return DIRECTION_EXPORT, reasons
    if import_signal:
        if candidate.consumed:
            reasons.append("enzima_catabolica_consume")
        else:
            reasons.append("sin_biosintesis_y_sustrato")
        return DIRECTION_IMPORT, reasons
    return DIRECTION_UNKNOWN, ["direccion_no_determinada"]


def _row_status(direction: str, has_transport: bool) -> str:
    if not has_transport:
        return STATUS_NOT_CHECKED
    if direction == DIRECTION_IMPORT:
        return STATUS_IMPORT
    if direction == DIRECTION_EXPORT:
        return STATUS_EXPORT
    return STATUS_TRANSPORT


def _row_reasons(candidate: Candidate, hit: TransportHit | None,
                 has_transport: bool, no_biosynthesis: bool,
                 direction_reasons: Sequence[str],
                 reactions: ReactionIndex) -> list[str]:
    reasons: list[str] = []
    if has_transport and hit is not None:
        reasons.append("transportador_detectado")
        reasons.append(f"familia_{hit.family}")
    else:
        reasons.append("sin_transportador")
    if candidate.in_product:
        reasons.append("metabolito_en_producto")
    if candidate.in_operon:
        reasons.append("metabolito_en_operon")
    if candidate.product_in_operon:
        reasons.append("producto_en_operon")
    if candidate.consumed:
        reasons.append("enzima_catabolica_consume")
    if no_biosynthesis:
        reasons.append("sin_ruta_biosintetica_observada")
    if candidate.operon_context:
        reasons.append("contexto_operon")
    if candidate.effector:
        reasons.append("efector_consenso")
    if not reactions.available:
        reasons.append("sin_tabla_reacciones")
    reasons.extend(direction_reasons)
    return list(dict.fromkeys(reasons))


def _evidence(candidate: Candidate, hit: TransportHit | None,
              has_transport: bool, no_biosynthesis: bool,
              score: float, components: Mapping[str, float],
              direction: str, status: str, operon_id: str) -> str:
    parts = [
        f"transporter={hit.matched if hit else 'none'}",
        f"family={hit.family if hit else ''}",
        f"score={score:.3f}",
        "components=" + ",".join(
            f"{key}:{value:.2f}" for key, value in components.items()),
        f"no_biosynthesis={str(no_biosynthesis).lower()}",
        f"direction={direction}",
        f"status={status}",
        f"claim={CLAIM_LEVEL}",
    ]
    if operon_id:
        parts.append(f"operon={operon_id}")
    if candidate.consumed_by:
        parts.append("consumed_by=" + ";".join(
            sorted(candidate.consumed_by)))
    if candidate.reaction_ids:
        parts.append("rhea=" + ";".join(sorted(candidate.reaction_ids)))
    if candidate.ecs:
        parts.append("ec=" + ";".join(sorted(candidate.ecs)))
    if candidate.effector_tfs:
        parts.append("effector_tf=" + ";".join(
            sorted(candidate.effector_tfs)))
    if candidate.product_in_operon:
        parts.append("product_in_operon=true")
    if has_transport:
        parts.append("transportador_detectado=true")
    else:
        parts.append("sin_transportador=true")
    return ";".join(parts)


def _row_sources(paths: InputPaths, *, operon: bool = False,
                 reaction: bool = False, effector: bool = False,
                 regulatory: bool = False) -> str:
    sources = [paths.genes]
    if operon:
        sources.append(paths.operon_genes)
    if reaction:
        sources.append(paths.reaction_metabolite)
    if effector:
        sources.append(paths.effector_edges)
    if regulatory:
        sources.append(paths.regulatory_edges)
    if paths.chebi_names.exists():
        sources.append(paths.chebi_names)
    return _join_unique(
        _display(path, paths.data_root, paths.out_root)
        for path in sources if path.exists())


def _collect_orphans(transporter_hits: Sequence[tuple[Gene, TransportHit]],
                     genes: GeneIndex, operons: OperonIndex,
                     reactions: ReactionIndex, effectors: EffectorIndex,
                     lexicon: MetaboliteLexicon,
                     covered: set[str]) -> dict[str, Candidate]:
    """Candidatos con evidencia pero sin transportador asociado."""
    candidates: dict[str, Candidate] = {}
    transporter_genes = {gene.gene_id for gene, _ in transporter_hits}
    if operons.available:
        for operon in operons.operons:
            if any(member in transporter_genes for member in operon.members):
                continue
            for member_id in operon.members:
                member = genes.by_id.get(member_id)
                if member is None:
                    continue
                for row in reactions.for_gene(member):
                    if row.role != "consume":
                        continue
                    key = metabolite_key(row.metabolite)
                    if not key or key in covered or key in _CURRENCY:
                        continue
                    _add_reaction(candidates, row, lexicon,
                                  member=member.label)
    elif not transporter_hits:
        for row in reactions.rows:
            if row.role != "consume":
                continue
            key = metabolite_key(row.metabolite)
            if not key or key in covered or key in _CURRENCY:
                continue
            _add_reaction(candidates, row, lexicon, member=row.gene_label,
                          operon_context=False)
    if not transporter_hits and not candidates:
        # Si el operón no cubrió los consumos, se usa la tabla global como
        # cobertura not_checked: no se inventa transportador.
        for row in reactions.rows:
            if row.role != "consume":
                continue
            key = metabolite_key(row.metabolite)
            if not key or key in covered or key in _CURRENCY:
                continue
            _add_reaction(candidates, row, lexicon, member=row.gene_label,
                          operon_context=False)

    if not transporter_hits:
        for effector in effectors.all_items():
            key = metabolite_key(effector.name)
            if not key or key in covered or key in _CURRENCY:
                continue
            item = _candidate(candidates, key, effector.name)
            item.effector = True
            item.effector_tfs.add(effector.tf)
    return candidates


def build_rows(paths: InputPaths, genes: GeneIndex,
               annotations: AnnotationIndex, operons: OperonIndex,
               reactions: ReactionIndex, effectors: EffectorIndex,
               regulatory: RegulatoryIndex, lexicon: MetaboliteLexicon,
               options: Mapping[str, Any]) -> tuple[list[dict[str, Any]],
                                                    dict[str, Any]]:
    include_not_checked = bool(options.get("include_not_checked", True))
    try:
        max_not_checked = int(options.get("max_not_checked", 200))
    except (TypeError, ValueError):
        max_not_checked = 200
    max_not_checked = max(0, max_not_checked)
    try:
        max_rows = int(options.get("max_rows", 0))
    except (TypeError, ValueError):
        max_rows = 0

    hits: list[tuple[Gene, TransportHit]] = []
    for gene in genes.genes:
        hit = detect_transporter(gene, annotations)
        if hit is not None:
            hits.append((gene, hit))

    rows: list[dict[str, Any]] = []
    covered: set[str] = set()
    without_metabolite = 0
    candidates_total = 0
    effector_candidates = 0

    for gene, hit in hits:
        candidates = collect_candidates(
            hit, gene, genes, annotations, operons, reactions, effectors,
            regulatory, lexicon)
        candidates_total += len(candidates)
        for candidate in candidates.values():
            if candidate.effector:
                effector_candidates += 1
        if not candidates:
            without_metabolite += 1
            continue
        operon = operons.for_gene(gene)
        for key in sorted(candidates):
            candidate = candidates[key]
            covered.add(key)
            score, components, no_biosynthesis = score_candidate(
                candidate, True, reactions)
            direction, direction_reasons = _direction(
                candidate, hit, reactions, no_biosynthesis, True)
            status = _row_status(direction, True)
            reasons = _row_reasons(
                candidate, hit, True, no_biosynthesis, direction_reasons,
                reactions)
            rows.append({
                "genome": paths.genome,
                "gene": gene.label,
                "protein_id": gene.protein_id,
                "metabolite": candidate.displayed,
                "direction": direction,
                "transporter_family": hit.family,
                "score": f"{score:.3f}",
                "reasons": ";".join(reasons),
                "source": _row_sources(
                    paths,
                    operon=operon is not None,
                    reaction=bool(candidate.consumed or
                                  candidate.product_in_operon or
                                  reactions.available),
                    effector=candidate.effector,
                    regulatory=(candidate.effector and
                                regulatory.source != "")),
                "evidence": _evidence(
                    candidate, hit, True, no_biosynthesis, score,
                    components, direction, status,
                    operon.operon_id if operon else ""),
                "claim_level": CLAIM_LEVEL,
                "status": status,
            })

    n_orphans = 0
    n_orphans_pool = 0
    if include_not_checked:
        orphans = _collect_orphans(
            hits, genes, operons, reactions, effectors, lexicon, covered)
        ordered = sorted(
            (item for item in orphans.values() if item.key not in covered),
            key=lambda item: (not item.consumed, item.key))
        n_orphans_pool = len(ordered)
        ordered = ordered[:max_not_checked]
        for candidate in ordered:
            n_orphans += 1
            score, components, no_biosynthesis = score_candidate(
                candidate, False, reactions)
            direction, direction_reasons = _direction(
                candidate, None, reactions, no_biosynthesis, False)
            status = _row_status(direction, False)
            reasons = _row_reasons(
                candidate, None, False, no_biosynthesis, direction_reasons,
                reactions)
            rows.append({
                "genome": paths.genome,
                "gene": "",
                "protein_id": "",
                "metabolite": candidate.displayed,
                "direction": direction,
                "transporter_family": "",
                "score": f"{score:.3f}",
                "reasons": ";".join(reasons),
                "source": _row_sources(
                    paths,
                    operon=candidate.operon_context,
                    reaction=bool(candidate.consumed or
                                  reactions.available),
                    effector=candidate.effector),
                "evidence": _evidence(
                    candidate, None, False, no_biosynthesis, score,
                    components, direction, status, ""),
                "claim_level": CLAIM_LEVEL,
                "status": status,
            })

    rows.sort(key=lambda row: (
        row["gene"], row["metabolite"], row["direction"], row["status"]))
    truncated = 0
    if max_rows > 0 and len(rows) > max_rows:
        truncated = len(rows) - max_rows
        rows = rows[:max_rows]

    counts = Counter(row["status"] for row in rows)
    stats = {
        "n_genes": len(genes.genes),
        "n_transporters": len(hits),
        "n_transporters_without_metabolite": without_metabolite,
        "n_candidates": candidates_total,
        "n_effector_candidates": effector_candidates,
        "n_orphans": n_orphans,
        "n_orphans_pool": n_orphans_pool,
        "n_rows": len(rows),
        "n_import": counts.get(STATUS_IMPORT, 0),
        "n_export": counts.get(STATUS_EXPORT, 0),
        "n_transport_candidate": counts.get(STATUS_TRANSPORT, 0),
        "n_not_checked": counts.get(STATUS_NOT_CHECKED, 0),
        "truncated": truncated,
        "by_family": dict(sorted(Counter(
            row["transporter_family"] for row in rows
            if row["transporter_family"]).items())),
        "by_direction": dict(sorted(Counter(
            row["direction"] for row in rows).items())),
        "n_soft_inference": sum(
            1 for row in rows if row["claim_level"] == CLAIM_LEVEL),
        "n_transport_reviewed": sum(
            1 for row in rows if "transport_reviewed" in
            (row["status"], row["claim_level"])),
    }
    return rows, stats


# ---------------------------------------------------------------------------
# Escritura y resumen
# ---------------------------------------------------------------------------
def write_tsv(path: Path, rows: Iterable[Mapping[str, Any]],
              columns: Sequence[str] = OUTPUT_COLUMNS) -> None:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(
            fh, fieldnames=list(columns), delimiter="\t",
            lineterminator="\n", extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow({column: row.get(column, "") for column in columns})


def build_summary(paths: InputPaths, stats: Mapping[str, Any],
                  annotation_stats: Mapping[str, Any],
                  operon_stats: Mapping[str, Any],
                  reaction_stats: Mapping[str, Any],
                  effector_stats: Mapping[str, Any],
                  regulatory_stats: Mapping[str, Any],
                  chebi_stats: Mapping[str, Any],
                  lexicon: MetaboliteLexicon,
                  options: Mapping[str, Any],
                  warnings: Sequence[str]) -> dict[str, Any]:
    return {
        "module": MODULE_ID,
        "version": VERSION,
        "genome": paths.genome,
        "status": "ok",
        "claim_level": CLAIM_LEVEL,
        "inputs": paths.availability(),
        "annotations_ab_initio": dict(annotation_stats),
        "operon_genes": dict(operon_stats),
        "reaction_metabolite": dict(reaction_stats),
        "effector_consensus": dict(effector_stats),
        "regulatory_network": dict(regulatory_stats),
        "chebi_names": dict(chebi_stats),
        "metabolite_lexicon": {"names": len(lexicon)},
        "score_components": dict(SCORE_WEIGHTS),
        "options": dict(options),
        "counts": dict(stats),
        "rules": list(RULES),
        "limitations": list(LIMITATIONS),
        "warnings": list(warnings),
        "benchmark": {
            "status": "partial",
            "gold": "no_gold",
            "metric": ("candidatos con evidencia suave / "
                       "candidatos revisables"),
            "note": ("No hay gold universal transporte→gen por genoma; el "
                     "score no es una probabilidad y no se reporta F1."),
        },
    }


def _warnings(paths: InputPaths, stats: Mapping[str, Any],
              annotation_stats: Mapping[str, Any],
              reaction_stats: Mapping[str, Any],
              operon_stats: Mapping[str, Any],
              effector_stats: Mapping[str, Any]) -> list[str]:
    warnings: list[str] = []
    if not annotation_stats.get("available", False):
        warnings.append(
            "Sin annotations_ab_initio/<genoma>/functional.tsv: la "
            "detección usa solo genes.tsv.")
    if not reaction_stats.get("available", False):
        warnings.append(
            "Sin out/metabolic_edges/<genoma>/reaction_metabolite.tsv: no "
            "se puede asignar consumo ni ausencia de biosíntesis; la "
            "dirección quedará unknown salvo señal de exporte.")
    if not operon_stats.get("available", False):
        warnings.append(
            "Sin data/regulation/<genoma>/operon_genes.tsv: no hay contexto "
            "de operón.")
    if not effector_stats.get("available", False):
        warnings.append(
            "Sin out/effector_consensus/<genoma>/tf_effector_edges.tsv: no "
            "se usan efectores como candidatos.")
    if stats.get("n_transporters", 0) == 0:
        warnings.append(
            "No se detectaron transportadores: no se infiere importe ni "
            "exporte; solo se publican candidatos not_checked.")
    if stats.get("n_rows", 0) == 0:
        warnings.append(
            "No hay filas: no se inventa ningún transportador ni "
            "metabolito.")
    if stats.get("n_transporters_without_metabolite", 0):
        warnings.append(
            f"{stats['n_transporters_without_metabolite']} transportadores "
            "no tienen metabolito candidato; no se emiten filas vacías.")
    if stats.get("truncated", 0):
        warnings.append(
            f"Salida truncada por max_rows: {stats['truncated']} filas no "
            "escritas.")
    if stats.get("n_orphans_pool", 0) > stats.get("n_orphans", 0):
        warnings.append(
            "Candidatos sin transportador truncados por max_not_checked: "
            f"{stats['n_orphans_pool']} en la cola, "
            f"{stats['n_orphans']} publicados.")
    if stats.get("n_not_checked", 0):
        warnings.append(
            f"{stats['n_not_checked']} filas son not_checked: falta "
            "transportador o dirección; no son importe/exporte demostrado.")
    warnings.append(
        "Todas las filas son evidencia suave (soft_inference); no son "
        "transporte revisado ni importe medido.")
    return warnings


# ---------------------------------------------------------------------------
# Ejecución
# ---------------------------------------------------------------------------
@credit("SRC:chebi", "SRC:rhea", role="metabolitos y reacciones")
@credit("SRC:uniprot", "SRC:ncbi", "SRC:diamond", "SRC:pyrodigal", role="anotación y homología")
def run_fn(ctx: RunContext, genome: Any = None) -> ModuleResult:
    options = dict(DEFAULTS)
    options.update(ctx.config or {})
    data = resolve_data_root(ctx.data_root)
    genome = text(genome)
    if not genome:
        available = sorted(
            path.parent.name
            for path in (data / "regulation").glob("*/genes.tsv"))
        if len(available) == 1:
            genome = available[0]
        else:
            return ModuleResult(
                MODULE_ID, False,
                error="Selecciona un genoma (hay "
                      f"{len(available)} con genes.tsv).")
    if not _safe_genome(genome):
        return ModuleResult(MODULE_ID, False, error="Genoma inválido.")

    paths = resolve_inputs(data, ctx.out_root, genome)
    if not paths.genes.exists():
        return ModuleResult(
            MODULE_ID, False,
            error=f"Falta data/regulation/{genome}/genes.tsv.")
    genes = load_genes(paths.genes)
    if not genes:
        return ModuleResult(
            MODULE_ID, False,
            error=f"genes.tsv de {genome} no aportó genes utilizables.")
    gene_index = GeneIndex(genes)

    annotations, annotation_stats = load_annotations(paths.functional)
    operons, operon_stats = load_operons(paths.operon_genes, gene_index)
    lexicon = MetaboliteLexicon()
    chebi_stats = load_chebi_names(paths.chebi_names, lexicon)
    reactions, reaction_stats = load_reactions(paths.reaction_metabolite)
    for row in reactions.rows:
        lexicon.add(row.metabolite)
    effectors, effector_stats = load_effectors(
        paths.effector_edges, lexicon, genome)
    regulatory, regulatory_stats = load_regulatory(
        paths.regulatory_edges, genome)

    rows, stats = build_rows(
        paths, gene_index, annotations, operons, reactions, effectors,
        regulatory, lexicon, options)
    warnings = _warnings(
        paths, stats, annotation_stats, reaction_stats, operon_stats,
        effector_stats)

    outdir = paths.out_root / MODULE_ID / genome
    tsv = outdir / "transport_inference.tsv"
    summary_path = outdir / "summary.json"
    write_tsv(tsv, rows)
    summary = build_summary(
        paths, stats, annotation_stats, operon_stats, reaction_stats,
        effector_stats, regulatory_stats, chebi_stats, lexicon, options,
        warnings)
    summary_path.parent.mkdir(parents=True, exist_ok=True)
    summary_path.write_text(
        json.dumps(summary, ensure_ascii=False, indent=2, default=str),
        encoding="utf-8")
    return ModuleResult(
        MODULE_ID, True,
        outputs={"tsv": tsv, "transport_inference": tsv,
                 "summary": summary_path},
        metrics={
            "rows": len(rows),
            "transporters": stats["n_transporters"],
            "import": stats["n_import"],
            "export": stats["n_export"],
            "transport_candidate": stats["n_transport_candidate"],
            "not_checked": stats["n_not_checked"],
            "truncated": stats["truncated"],
        },
        warnings=warnings,
    )


# ---------------------------------------------------------------------------
# Estado y autoprueba
# ---------------------------------------------------------------------------
def _status(data_root: Path) -> ModuleStatus:
    data = resolve_data_root(Path(data_root))
    genomes = sorted(
        path.parent.name
        for path in (data / "regulation").glob("*/genes.tsv"))
    reasons: list[str] = []
    if not genomes:
        reasons.append("No hay data/regulation/<genoma>/genes.tsv.")
    project = data.parent if data.name == "data" else Path(data_root)
    out = project / "out"
    out_candidates = {
        "metabolic_edges": len(list(
            (out / "metabolic_edges").glob("*/reaction_metabolite.tsv"))),
        "effector_consensus": len(list(
            (out / "effector_consensus").glob("*/tf_effector_edges.tsv"))),
    }
    detail = {
        "n_genomes_with_genes": len(genomes),
        "genomes": genomes[:20],
        "n_genomes_with_operons": len(list(
            (data / "regulation").glob("*/operon_genes.tsv"))),
        "chebi_names": (data / "metabolism" / "tsv" /
                        "chebiId_name.tsv").exists(),
        "out_artifacts": out_candidates,
        "note": ("functional.tsv, reaction_metabolite.tsv, "
                 "tf_effector_edges.tsv y edges.tsv son opcionales; sin "
                 "ellos el alcance baja y se declara en warnings."),
    }
    return ModuleStatus(not reasons, tuple(reasons), detail)


def _status_mode(data_root: Path, mode: str) -> ModuleStatus:
    if mode == "species":
        return _status(data_root)
    return ModuleStatus(False, (f"Modo no soportado: {mode}",))


def _selftest() -> str:
    import tempfile

    with tempfile.TemporaryDirectory(
            prefix="transport_inference_selftest_") as tmp:
        root = Path(tmp) / "data"
        out = Path(tmp) / "out"
        (root / "regulation" / "g1").mkdir(parents=True)
        (root / "metabolism" / "tsv").mkdir(parents=True)
        (root / "regulation" / "g1" / "genes.tsv").write_text(
            "genome\tgene_id\tlocus_tag\tgene_name\tproduct\tec\tacc\n"
            "g1\tp1\tb1\taraE\tL-arabinose MFS transporter\t\tP1\n"
            "g1\tp2\tb2\taraA\tL-arabinose isomerase\t5.3.1.4\tP2\n"
            "g1\tp3\tb3\ttetA\ttetracycline efflux pump\t\tP3\n",
            encoding="utf-8")
        (root / "regulation" / "g1" / "operon_genes.tsv").write_text(
            "operon_id\tposition\tgene_id\tgene_name\n"
            "g1:op1\t1\tp1\taraE\n"
            "g1:op1\t2\tp2\taraA\n"
            "g1:op2\t1\tp3\ttetA\n",
            encoding="utf-8")
        (root / "metabolism" / "tsv" / "chebiId_name.tsv").write_text(
            "CHEBI:1\tL-arabinose\nCHEBI:2\ttetracycline\n",
            encoding="utf-8")
        (out / "metabolic_edges" / "g1").mkdir(parents=True)
        (out / "metabolic_edges" / "g1" /
         "reaction_metabolite.tsv").write_text(
            "genome\tgene\tprotein_id\tec\trhea_id\tmetabolite\trole\n"
            "g1\taraA\tp2\t5.3.1.4\tRHEA:1\tL-arabinose\tconsume\n",
            encoding="utf-8")
        ctx = RunContext(
            data_root=root, out_root=out, config=dict(DEFAULTS),
            log=lambda _message: None)
        result = run_fn(ctx, "g1")
        assert result.ok, result.error
        rows = read_tsv(result.outputs["tsv"])
        import_rows = [row for row in rows
                       if row["status"] == STATUS_IMPORT]
        export_rows = [row for row in rows
                       if row["status"] == STATUS_EXPORT]
        assert import_rows, rows
        assert any(row["metabolite"].casefold() == "l-arabinose"
                   for row in import_rows), import_rows
        assert export_rows, rows
        assert any(row["metabolite"].casefold() == "tetracycline"
                   for row in export_rows), export_rows
        assert all(row["claim_level"] == CLAIM_LEVEL for row in rows)
        assert not any(row["status"] == "transport_reviewed" for row in rows)
    return ("OK transport_inference: autoprueba sintética sin red "
            "(MFS+consumo=import_candidate, bomba=export_candidate, "
            "claim soft_inference)")


MODULE = Module(
    id=MODULE_ID,
    name="Inferencia de transporte",
    summary="Propone importe/exporte de metabolitos con evidencia suave "
            "(transportador, consumo, ausencia de biosíntesis, operón y "
            "efectores); nunca afirma transporte demostrado. Sin "
            "transportador o sin metabolito no inventa y lo declara "
            "not_checked.",
    order=82,
    category="metabolismo",
    scope="catalog_species",
    modes=("species",),
    version=VERSION,
    consumes=("genes", "functional_annotation", "operons", "metabolic_edges",
             "effector_consensus", "regulatory_network",
             "chebi_names",),
    produces=("transport_inference",),
    options=(
        Option("include_not_checked", "Incluir not_checked", "bool", True,
               help="Publica candidatos sin transportador como not_checked; "
                    "no inventa el transportador."),
        Option("max_not_checked", "Máximo de not_checked", "int", 200,
               min=0, max=100000, advanced=True,
               help="Cota de candidatos huérfanos publicados; 0 = ninguno. "
                    "El resumen declara el corte."),
        Option("max_rows", "Máximo de filas (0 = todas)", "int", 0,
               min=0, max=1000000, advanced=True,
               help="Cota de filas para pruebas; el resumen declara el "
                    "truncamiento."),
    ),
    docs="modules/transport_inference/README.md",
    input_kind="genome",
    run_label="Inferir transporte de metabolitos",
    deliverable="transport_inference",
    run_fn=run_fn,
    selftest_fn=_selftest,
    status_fn=_status,
    mode_status_fn=_status_mode,
    estimate_fn=lambda _cfg: "~1–10 s por genoma (solo lee tablas)",
)

__all__ = [
    "CLAIM_LEVEL", "Candidate", "DEFAULTS", "DIRECTIONS", "DIRECTION_EXPORT",
    "DIRECTION_IMPORT", "DIRECTION_UNKNOWN", "Effector", "EffectorIndex",
    "Gene", "GeneIndex", "InputPaths", "LIMITATIONS", "MODULE", "MODULE_ID",
    "OUTPUT_COLUMNS", "Operon", "OperonIndex", "RULES", "ReactionIndex",
    "ReactionRow", "SCORE_WEIGHTS", "STATUS_EXPORT", "STATUS_IMPORT",
    "STATUS_NOT_CHECKED", "STATUS_TRANSPORT", "TransportHit",
    "build_rows", "build_summary", "classify_family", "collect_candidates",
    "detect_transporter", "load_annotations", "load_chebi_names",
    "load_effectors", "load_genes", "load_operons", "load_reactions",
    "load_regulatory", "metabolite_key", "read_tsv", "resolve_inputs",
    "run_fn", "score_candidate", "write_tsv",
]
