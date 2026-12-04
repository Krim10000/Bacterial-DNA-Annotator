"""Aristas de transporte/importe reutilizables, solo con evidencia.

El módulo cruza las tablas de transporte ya producidas por el proyecto con el
consenso de efectores y el genoma consultado:

``transport*.tsv`` + ``chebi_transport_rhea.tsv`` + ``rhea2acc_transport.tsv``
``+ out/effector_consensus/<genoma>/tf_effector_edges.tsv``
``+ data/regulation/<genoma>/genes.tsv``

Reglas deliberadas
------------------
* Un importe solo se publica cuando la evidencia es T1
  (``t1_bacterial``/``imported``). ``t1_review`` es cola de revisión y
  ``transport_reaction_only`` (T2) es existencia de reacción, no transporte
  demostrado en el genoma.
* Sin tabla, metabolito o reacción aplicable, el estado es ``not_checked``: no
  se inventa un importe.
* ``no_transport`` se conserva como evidencia negativa.
* La dirección no se deduce de una tabla que no la declara. Solo T1 con
  ``effector_type=import`` se publica como ``import``; en el resto la dirección
  es ``transport`` o ``unknown``.
* El transportador se mapea a gen/proteína local solo por accesión exacta; si
  no coincide, se conserva la accesión y el gen queda vacío.
"""
from __future__ import annotations

import csv
import json
import re
from collections import Counter, defaultdict
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Iterable, Iterator, Mapping, Sequence

from modules.base import Module, ModuleResult, ModuleStatus, Option, RunContext
from modules.credits import credit

MODULE_ID = "transport_edges"
VERSION = "0.1.0"

#: Contrato exacto de ``transport_edges.tsv``.
OUTPUT_COLUMNS: tuple[str, ...] = (
    "genome", "gene", "protein_id", "metabolite", "direction", "transporter",
    "rhea_id", "source", "evidence", "status",
)

STATUS_REVIEWED = "transport_reviewed"     # T1: importe admitido
STATUS_REVIEW = "transport_review"         # T1 en revisión (p. ej. eucariota)
STATUS_REACTION_ONLY = "transport_reaction_only"  # T2: reacción existe
STATUS_NO_TRANSPORT = "no_transport"       # evidencia negativa
STATUS_NOT_CHECKED = "not_checked"         # sin cobertura

DEFAULT_STATUSES = (
    STATUS_REVIEWED, STATUS_REVIEW, STATUS_REACTION_ONLY,
    STATUS_NO_TRANSPORT, STATUS_NOT_CHECKED,
)

DEFAULTS: dict[str, Any] = {
    "mode": "species",
    "include_negative": True,
    "include_not_checked": True,
    "include_condition": True,
    "max_rows": 0,
}

RULES: tuple[str, ...] = (
    "solo T1 (t1_bacterial/imported) permite publicar direction=import",
    "t1_review es revisión, no importe demostrado",
    "transport_reaction_only (T2) no demuestra transporte en el genoma",
    "no_transport se conserva como evidencia negativa",
    "sin evidencia aplicable el estado es not_checked; no se inventa",
    "el gen local solo se asigna por accesión exacta",
)

LIMITATIONS: tuple[str, ...] = (
    "Las tablas de transporte no declaran dirección: solo T1 con "
    "effector_type=import se publica como import.",
    "transport_reaction_only demuestra una reacción Rhea de transporte, no "
    "que el genoma tenga ese transportador.",
    "t1_review puede venir de un homólogo eucariota o de baja identidad; no "
    "es un importe demostrado.",
    "Una tabla que no cubre el genoma produce not_checked, no ausencia de "
    "transporte.",
    "El mapeo Rhea→accesión es global; una accesión de otra especie no se "
    "convierte en gen local.",
    "No se usa expresión, localización ni flux: una arista de transporte es "
    "evidencia de secuencia, no de actividad.",
    "El consenso de efectores no demuestra unión TF–metabolito.",
    "No existe gold universal transporte→gen por genoma: el benchmark es "
    "partial/no_gold y no se reporta F1.",
)

_NON_WORD_RE = re.compile(r"[^a-z0-9]+")
_SPLIT_RE = re.compile(r"[;,|\s]+")
_ACC_SPLIT_RE = re.compile(r"[;,\s]+")
_NEGATIVE_STATUSES = {
    "no_transport", "not_found", "absent", "none", "false", "no",
    "not_checked",
}
_REVIEWED_STATUSES = {
    "t1_bacterial", "imported", "transporter_homolog", "transport_reviewed",
}
_REVIEW_STATUSES = {
    "t1_review", "review", "curated", "transport_review",
}
_REACTION_STATUSES = {
    "transport_reaction_only", "transport_local", "t2_review",
    "transport_reaction",
}
_METABOLITE_ALIASES = {
    "camp": "cyclic-amp",
    "cyclicamp": "cyclic-amp",
    "cyclic-amp": "cyclic-amp",
    "3-5-cyclic-amp": "cyclic-amp",
    "35-cyclic-amp": "cyclic-amp",
    "cyclic-adenosine-monophosphate": "cyclic-amp",
    "adenosine-3-5-cyclic-monophosphate": "cyclic-amp",
    "arabinopyranose": "arabinose",
    "arabinofuranose": "arabinose",
}
_STEREO_RE = re.compile(r"^(?:[dl]|alpha|beta|gamma|cis|trans)-")


# ---------------------------------------------------------------------------
# Lectura y normalización
# ---------------------------------------------------------------------------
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
    """Separa accesiones sin romper ``sp|P12345|NAME`` por las barras."""
    raw = text(value)
    if not raw:
        return []
    return [part for part in _ACC_SPLIT_RE.split(raw) if part]


def normalize_name(value: Any) -> str:
    return _NON_WORD_RE.sub("", text(value).casefold())


def normalize_metabolite(value: Any) -> str:
    raw = text(value).casefold().replace("_", "-").replace("'", "")
    raw = re.sub(r"[^a-z0-9+\-]+", "-", raw).strip("-")
    raw = _METABOLITE_ALIASES.get(raw, raw)
    for _ in range(3):
        stripped = _STEREO_RE.sub("", raw)
        if stripped == raw:
            break
        raw = stripped
    return _METABOLITE_ALIASES.get(raw, raw)


def strip_rhea(value: Any) -> str:
    raw = text(value).upper()
    return raw[5:] if raw.startswith("RHEA:") else raw


def clean_acc(value: Any) -> str:
    raw = text(value)
    if "|" in raw:
        parts = [part for part in raw.split("|") if part]
        raw = parts[1] if len(parts) >= 2 else raw
    raw = raw.split()[0] if raw else ""
    return raw.split(".", 1)[0].upper()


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
    effector_edges: Path
    transport_tables: tuple[Path, ...]
    chebi_transport: Path
    rhea2acc: Path
    chebi_names: Path

    def availability(self) -> dict[str, Any]:
        return {
            "genes": {"path": str(self.genes), "present": self.genes.exists()},
            "effector_edges": {
                "path": str(self.effector_edges),
                "present": self.effector_edges.exists(),
            },
            "transport_tables": [
                {"path": str(path), "present": path.exists()}
                for path in self.transport_tables
            ],
            "chebi_transport_rhea": {
                "path": str(self.chebi_transport),
                "present": self.chebi_transport.exists(),
            },
            "rhea2acc_transport": {
                "path": str(self.rhea2acc),
                "present": self.rhea2acc.exists(),
            },
            "chebi_names": {
                "path": str(self.chebi_names),
                "present": self.chebi_names.exists(),
            },
        }


def _resolve_transport_tables(data: Path) -> tuple[Path, ...]:
    metabolism = data / "metabolism"
    candidates: list[Path] = [
        metabolism / "transport_rhea.tsv",
        metabolism / "transport.tsv",
    ]
    if metabolism.is_dir():
        candidates.extend(sorted(metabolism.glob("transport*.tsv")))
    out: list[Path] = []
    seen: set[Path] = set()
    for path in candidates:
        path = Path(path)
        if path in seen or not path.exists() or not path.is_file():
            continue
        seen.add(path)
        out.append(path)
    return tuple(out)


def resolve_inputs(data_root: Path, out_root: Path,
                   genome: str) -> InputPaths:
    data = resolve_data_root(Path(data_root))
    out = resolve_out_root(Path(out_root))
    ref = data / "metabolism" / "transport_t1" / "ref"
    return InputPaths(
        data_root=data,
        out_root=out,
        genome=text(genome),
        genes=data / "regulation" / text(genome) / "genes.tsv",
        effector_edges=(out / "effector_consensus" / text(genome) /
                        "tf_effector_edges.tsv"),
        transport_tables=_resolve_transport_tables(data),
        chebi_transport=ref / "chebi_transport_rhea.tsv",
        rhea2acc=ref / "rhea2acc_transport.tsv",
        chebi_names=data / "metabolism" / "tsv" / "chebiId_name.tsv",
    )


@dataclass(frozen=True)
class Gene:
    gene_id: str
    gene_name: str
    locus_tag: str
    accs: tuple[str, ...]

    @property
    def label(self) -> str:
        return self.gene_name or self.locus_tag or self.gene_id


class GeneIndex:
    def __init__(self, genes: Iterable[Gene]) -> None:
        self.genes = list(genes)
        self.by_acc: dict[str, Gene] = {}
        self.by_id: dict[str, Gene] = {}
        self.by_name: dict[str, Gene] = {}
        for gene in self.genes:
            self.by_id.setdefault(gene.gene_id, gene)
            for alias in (gene.gene_name, gene.locus_tag):
                if alias:
                    self.by_name.setdefault(normalize_name(alias), gene)
            for acc in gene.accs:
                self.by_acc.setdefault(acc, gene)

    def find(self, value: Any) -> Gene | None:
        raw = text(value)
        if not raw:
            return None
        acc = clean_acc(raw)
        if acc in self.by_acc:
            return self.by_acc[acc]
        if raw in self.by_id:
            return self.by_id[raw]
        return self.by_name.get(normalize_name(raw))


def load_genes(path: Path) -> list[Gene]:
    genes: list[Gene] = []
    seen: set[str] = set()
    for row in iter_tsv(path):
        gene_id = first(row, "gene_id", "protein_id", "id", "locus_tag")
        if not gene_id or gene_id in seen:
            continue
        seen.add(gene_id)
        accs = tuple(sorted({
            acc for acc in (clean_acc(token) for token in split_accs(
                first(row, "acc", "uniprot", "uniprot_acc")))
            if acc
        }))
        genes.append(Gene(
            gene_id=gene_id,
            gene_name=first(row, "gene_name", "name"),
            locus_tag=first(row, "locus_tag", "bnumber"),
            accs=accs,
        ))
    return genes


def load_chebi_names(path: Path) -> tuple[dict[str, str], dict[str, set[str]]]:
    names: dict[str, str] = {}
    name_to_chebi: dict[str, set[str]] = defaultdict(set)
    path = Path(path)
    if not path.exists():
        return names, dict(name_to_chebi)
    try:
        with path.open(encoding="utf-8-sig", errors="replace") as fh:
            for line in fh:
                parts = line.rstrip("\n").split("\t")
                if len(parts) < 2:
                    continue
                chebi = text(parts[0]).upper()
                name = text(parts[1])
                if not chebi.startswith("CHEBI:") or not name:
                    continue
                names.setdefault(chebi, name)
                key = normalize_metabolite(name)
                if key:
                    name_to_chebi[key].add(chebi)
    except OSError:
        return names, dict(name_to_chebi)
    return names, dict(name_to_chebi)


# ---------------------------------------------------------------------------
# Evidencia de transporte
# ---------------------------------------------------------------------------
@dataclass(frozen=True)
class Evidence:
    name: str
    chebi: str
    rheas: tuple[str, ...]
    transporter: str
    status: str
    raw_status: str
    source: str
    detail: str
    positive: bool
    negative: bool
    organism: str = ""


def _classify_status(raw: str, positive: bool) -> str:
    value = text(raw).casefold()
    if value in _REVIEWED_STATUSES:
        return STATUS_REVIEWED
    if value in _REVIEW_STATUSES:
        return STATUS_REVIEW
    if value in _REACTION_STATUSES:
        return STATUS_REACTION_ONLY
    if value in _NEGATIVE_STATUSES:
        return STATUS_NO_TRANSPORT
    return STATUS_REACTION_ONLY if positive else STATUS_NO_TRANSPORT


@dataclass
class EvidenceIndex:
    by_key: dict[str, list[Evidence]] = field(
        default_factory=lambda: defaultdict(list))
    by_chebi: dict[str, list[Evidence]] = field(
        default_factory=lambda: defaultdict(list))
    tables: tuple[Path, ...] = ()
    stats: dict[str, Any] = field(default_factory=dict)

    def lookup(self, key: str,
               chebis: Iterable[str]) -> list[Evidence]:
        found: list[Evidence] = list(self.by_key.get(key, ()))
        for chebi in chebis:
            found.extend(self.by_chebi.get(text(chebi).upper(), ()))
        unique: list[Evidence] = []
        seen: set[int] = set()
        for item in found:
            if id(item) in seen:
                continue
            seen.add(id(item))
            unique.append(item)
        return unique


def load_evidence(paths: InputPaths, names: Mapping[str, str]
                  ) -> EvidenceIndex:
    index = EvidenceIndex(tables=paths.transport_tables)
    stats: dict[str, Any] = {
        "tables": len(paths.transport_tables),
        "rows": 0,
        "rows_used": 0,
        "positive": 0,
        "negative": 0,
        "by_source": defaultdict(int),
        "by_table": [],
    }
    genome_key = paths.genome.casefold()
    for table in paths.transport_tables:
        table_rows = 0
        table_used = 0
        for row in iter_tsv(table):
            stats["rows"] += 1
            table_rows += 1
            row_genome = first(row, "genome")
            if row_genome and row_genome.casefold() != genome_key:
                continue
            name = first(row, "metabolite", "effector", "gap", "name",
                         "target", "substrate")
            chebi = text(first(row, "chebi", "chebi_id", "CHEBI_ID",
                               "chebiId")).upper()
            if not name and chebi:
                name = names.get(chebi, "")
            if not name:
                continue
            raw_status = first(row, "transport_status", "status", "tier")
            tier = first(row, "tier")
            rheas = tuple(sorted({
                strip_rhea(token) for token in split_tokens(
                    first(row, "transport_rhea", "rhea", "rhea_id",
                          "RHEA_ID"))
                if strip_rhea(token)
            }))
            transporter = first(row, "transporter_acc", "acc", "gene",
                                "transporter")
            count_raw = first(row, "n_rhea", "n_hits", "n_sources")
            try:
                has_count = int(float(count_raw)) > 0 if count_raw else False
            except ValueError:
                has_count = False
            positive = bool(rheas or transporter or has_count)
            negative = (raw_status.casefold() in _NEGATIVE_STATUSES
                        and not positive)
            if not positive and not negative:
                continue
            detail_parts = [
                f"table={_display(table, paths.data_root, paths.out_root)}",
                f"status={raw_status or 'unknown'}",
            ]
            if tier:
                detail_parts.append(f"tier={tier}")
            if chebi:
                detail_parts.append(f"chebi={chebi}")
            if rheas:
                detail_parts.append("rhea=" + ";".join(
                    f"RHEA:{rhea}" for rhea in rheas))
            if transporter:
                detail_parts.append(f"transporter={transporter}")
            for column in ("pident", "qcov", "evalue", "organism",
                           "description"):
                value = first(row, column)
                if value:
                    detail_parts.append(f"{column}={value}")
            evidence = Evidence(
                name=name,
                chebi=chebi,
                rheas=rheas,
                transporter=transporter,
                status=_classify_status(raw_status, positive),
                raw_status=raw_status,
                source=_display(table, paths.data_root, paths.out_root),
                detail=";".join(detail_parts),
                positive=positive,
                negative=negative,
                organism=first(row, "organism"),
            )
            key = normalize_metabolite(name)
            if key:
                index.by_key[key].append(evidence)
            if chebi:
                index.by_chebi[chebi].append(evidence)
            stats["rows_used"] += 1
            stats["positive" if positive else "negative"] += 1
            stats["by_source"][evidence.source] += 1
            table_used += 1
        stats["by_table"].append({
            "path": str(table), "rows": table_rows, "used": table_used,
        })
    index.stats = {
        "tables": stats["tables"],
        "rows": stats["rows"],
        "rows_used": stats["rows_used"],
        "positive": stats["positive"],
        "negative": stats["negative"],
        "by_source": dict(stats["by_source"]),
        "by_table": stats["by_table"],
    }
    return index


def load_chebi_transport(paths: InputPaths, names: Mapping[str, str],
                         index: EvidenceIndex) -> dict[str, Any]:
    """Carga ChEBI→Rhea como evidencia global de reacción de transporte."""
    stats = {"rows": 0, "indexed": 0, "available": paths.chebi_transport.exists()}
    if not paths.chebi_transport.exists():
        return stats
    for row in iter_tsv(paths.chebi_transport):
        stats["rows"] += 1
        chebi = text(first(row, "chebi", "CHEBI_ID")).upper()
        rhea = strip_rhea(first(row, "rhea", "transport_rhea", "RHEA_ID"))
        if not chebi or not rhea:
            continue
        name = names.get(chebi, "")
        evidence = Evidence(
            name=name,
            chebi=chebi,
            rheas=(rhea,),
            transporter="",
            status=STATUS_REACTION_ONLY,
            raw_status="transport_reaction_only",
            source=_display(paths.chebi_transport, paths.data_root,
                            paths.out_root),
            detail=(f"table={_display(paths.chebi_transport, paths.data_root, paths.out_root)};"
                    f"chebi={chebi};rhea=RHEA:{rhea};status="
                    "transport_reaction_only"),
            positive=True,
            negative=False,
        )
        index.by_chebi[chebi].append(evidence)
        stats["indexed"] += 1
    return stats


def load_rhea_to_acc(paths: InputPaths) -> tuple[dict[str, list[tuple[str, str]]],
                                                 dict[str, Any]]:
    mapping: dict[str, list[tuple[str, str]]] = defaultdict(list)
    stats = {"rows": 0, "rheas": 0, "available": paths.rhea2acc.exists()}
    if not paths.rhea2acc.exists():
        return dict(mapping), stats
    for row in iter_tsv(paths.rhea2acc):
        stats["rows"] += 1
        rhea = strip_rhea(first(row, "rhea", "RHEA_ID", "transport_rhea"))
        acc = clean_acc(first(row, "acc", "ID", "uniprot", "UNIPROT_ACC"))
        if not rhea or not acc:
            continue
        organism = first(row, "organism")
        mapping[rhea].append((acc, organism))
    stats["rheas"] = len(mapping)
    return dict(mapping), stats


# ---------------------------------------------------------------------------
# Efectores y filas
# ---------------------------------------------------------------------------
@dataclass
class Candidate:
    name: str
    key: str
    chebis: set[str] = field(default_factory=set)
    kinds: set[str] = field(default_factory=set)
    tfs: set[str] = field(default_factory=set)
    statuses: set[str] = field(default_factory=set)
    sources: set[str] = field(default_factory=set)
    evidence: list[str] = field(default_factory=list)

    @property
    def kind_label(self) -> str:
        if "import" in self.kinds:
            return "import"
        if "condition" in self.kinds:
            return "condition"
        return "table"


def load_effectors(path: Path, names: Mapping[str, str],
                   name_to_chebi: Mapping[str, set[str]],
                   data_root: Path | None = None,
                   out_root: Path | None = None
                   ) -> tuple[dict[str, Candidate], dict[str, Any]]:
    candidates: dict[str, Candidate] = {}
    stats = {
        "available": path.exists(),
        "rows": 0,
        "condition": 0,
        "import": 0,
        "skipped_type": 0,
    }
    if not path.exists():
        return candidates, stats
    for row in iter_tsv(path):
        stats["rows"] += 1
        effector = first(row, "effector", "metabolite")
        if not effector:
            continue
        effector_type = first(row, "effector_type", "type").casefold()
        if "condition" in effector_type or "environment" in effector_type:
            kind = "condition"
            stats["condition"] += 1
        elif "import" in effector_type:
            kind = "import"
            stats["import"] += 1
        else:
            stats["skipped_type"] += 1
            continue
        key = normalize_metabolite(effector)
        if not key:
            continue
        candidate = candidates.setdefault(key, Candidate(
            name=effector, key=key))
        candidate.kinds.add(kind)
        candidate.tfs.add(first(row, "tf", "regulator"))
        candidate.statuses.add(first(row, "status"))
        if data_root is not None and out_root is not None:
            candidate.sources.add(_display(path, data_root, out_root))
        else:
            candidate.sources.add(path.as_posix())
        candidate.chebis.update(name_to_chebi.get(key, set()))
        evidence = first(row, "evidence", "source")
        if evidence:
            candidate.evidence.append(evidence)
    return candidates, stats


def _seed_table_candidates(index: EvidenceIndex,
                           candidates: dict[str, Candidate]) -> int:
    added = 0
    for key, values in index.by_key.items():
        for evidence in values:
            if not evidence.name:
                continue
            candidate = candidates.setdefault(key, Candidate(
                name=evidence.name, key=key))
            candidate.kinds.add("table")
            candidate.sources.add(evidence.source)
            if evidence.chebi:
                candidate.chebis.add(evidence.chebi)
            added += 1
    return added


def _aggregate_status(positive: Sequence[Evidence],
                      negative: Sequence[Evidence]) -> str:
    statuses = {item.status for item in positive}
    if STATUS_REVIEWED in statuses:
        return STATUS_REVIEWED
    if STATUS_REVIEW in statuses:
        return STATUS_REVIEW
    if positive:
        return STATUS_REACTION_ONLY
    if negative:
        return STATUS_NO_TRANSPORT
    return STATUS_NOT_CHECKED


def _direction(candidate: Candidate, status: str) -> str:
    if "condition" in candidate.kinds and "import" not in candidate.kinds:
        return "condition"
    if status == STATUS_REVIEWED:
        # T1 revisado = importe admitido; no depende de que el efector
        # de consenso declare literalmente kind=import.
        return "import"
    if status in {STATUS_REVIEWED, STATUS_REVIEW, STATUS_REACTION_ONLY}:
        return "transport"
    return "unknown"


def _pairs(positive: Sequence[Evidence], genes: GeneIndex,
           rhea_to_acc: Mapping[str, Sequence[tuple[str, str]]]
           ) -> list[tuple[str, str]]:
    pairs: set[tuple[str, str]] = set()
    for evidence in positive:
        transporters = [evidence.transporter] if evidence.transporter else [""]
        rheas = list(evidence.rheas) or [""]
        for transporter in transporters:
            for rhea in rheas:
                pairs.add((transporter, rhea))
        for rhea in evidence.rheas:
            for acc, _organism in rhea_to_acc.get(rhea, ()):
                if acc in genes.by_acc:
                    pairs.add((acc, rhea))
    if not pairs:
        pairs.add(("", ""))
    # No se publica una fila vacía si ya hay una fila con reacción o
    # transportador para el mismo metabolito; y si una reacción ya tiene
    # transportador, no se duplica sin él.
    if any(transporter or rhea for transporter, rhea in pairs):
        pairs = {(transporter, rhea) for transporter, rhea in pairs
                 if transporter or rhea}
    with_transporter = {rhea for transporter, rhea in pairs if transporter}
    pairs = {(transporter, rhea) for transporter, rhea in pairs
             if transporter or rhea not in with_transporter}
    return sorted(pairs)


def build_rows(paths: InputPaths, candidates: Mapping[str, Candidate],
               index: EvidenceIndex,
               rhea_to_acc: Mapping[str, Sequence[tuple[str, str]]],
               genes: GeneIndex,
               options: Mapping[str, Any]) -> tuple[list[dict[str, str]],
                                                    dict[str, Any]]:
    include_negative = bool(options.get("include_negative", True))
    include_not_checked = bool(options.get("include_not_checked", True))
    include_condition = bool(options.get("include_condition", True))
    max_rows = int(options.get("max_rows", 0) or 0)

    rows: list[dict[str, str]] = []
    seen: set[tuple[str, str, str, str]] = set()
    for key in sorted(candidates):
        candidate = candidates[key]
        if not include_condition and candidate.kind_label == "condition":
            continue
        chebis = set(candidate.chebis)
        evidence = index.lookup(key, chebis)
        positive = [item for item in evidence if item.positive]
        negative = [item for item in evidence if item.negative]
        status = _aggregate_status(positive, negative)
        if status == STATUS_NO_TRANSPORT and not include_negative:
            continue
        if status == STATUS_NOT_CHECKED and not include_not_checked:
            continue
        direction = _direction(candidate, status)
        pairs = _pairs(positive, genes, rhea_to_acc)
        for transporter, rhea in pairs:
            gene = genes.find(transporter) if transporter else None
            rhea_id = f"RHEA:{rhea}" if rhea else ""
            signature = (key, direction, transporter, rhea_id)
            if signature in seen:
                continue
            seen.add(signature)
            sources: list[str] = sorted({
                item.source for item in evidence if item.source})
            if candidate.sources:
                sources.extend(sorted(candidate.sources))
            if gene is not None:
                sources.append(_display(paths.genes, paths.data_root,
                                       paths.out_root))
            parts = [
                f"effector_type={candidate.kind_label}",
                f"effector_status={_join_unique(candidate.statuses) or 'unknown'}",
                f"transport_status={status}",
            ]
            for item in evidence[:6]:
                parts.append(item.detail)
            if gene is not None:
                parts.append(
                    f"local_gene={gene.label};acc={_join_unique(gene.accs)}")
            if not evidence:
                parts.append("evidence=none;transport=not_checked")
            rows.append({
                "genome": paths.genome,
                "gene": gene.label if gene is not None else "",
                "protein_id": gene.gene_id if gene is not None else "",
                "metabolite": candidate.name,
                "direction": direction,
                "transporter": transporter,
                "rhea_id": rhea_id,
                "source": _join_unique(sources),
                "evidence": ";".join(parts),
                "status": status,
            })

    rows.sort(key=lambda row: (
        row["genome"], normalize_metabolite(row["metabolite"]),
        row["direction"], row["transporter"], row["rhea_id"]))
    truncated = 0
    if max_rows > 0 and len(rows) > max_rows:
        truncated = len(rows) - max_rows
        rows = rows[:max_rows]

    stats = {
        "n_rows": len(rows),
        "n_evidence": sum(1 for row in rows if row["status"] in {
            STATUS_REVIEWED, STATUS_REVIEW, STATUS_REACTION_ONLY}),
        "n_reviewed": sum(1 for row in rows
                          if row["status"] == STATUS_REVIEWED),
        "n_review": sum(1 for row in rows
                        if row["status"] == STATUS_REVIEW),
        "n_reaction_only": sum(1 for row in rows
                               if row["status"] == STATUS_REACTION_ONLY),
        "n_no_transport": sum(1 for row in rows
                              if row["status"] == STATUS_NO_TRANSPORT),
        "n_not_checked": sum(1 for row in rows
                             if row["status"] == STATUS_NOT_CHECKED),
        "n_metabolites": len({normalize_metabolite(row["metabolite"])
                              for row in rows}),
        "n_genome_mapped": sum(1 for row in rows if row["gene"]),
        "n_transporters": len({row["transporter"] for row in rows
                               if row["transporter"]}),
        "truncated": truncated,
        "by_status": dict(sorted(Counter(
            row["status"] for row in rows).items())),
        "by_direction": dict(sorted(Counter(
            row["direction"] for row in rows).items())),
        "by_source": dict(sorted(Counter(
            source for row in rows
            for source in row["source"].split(";") if source).items())),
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
                  evidence_stats: Mapping[str, Any],
                  chebi_stats: Mapping[str, Any],
                  rhea_stats: Mapping[str, Any],
                  effector_stats: Mapping[str, Any],
                  options: Mapping[str, Any],
                  warnings: Sequence[str]) -> dict[str, Any]:
    return {
        "module": MODULE_ID,
        "version": VERSION,
        "genome": paths.genome,
        "status": "ok",
        "mode": text(options.get("mode")) or "species",
        "inputs": paths.availability(),
        "transport_tables": dict(evidence_stats),
        "chebi_transport_rhea": dict(chebi_stats),
        "rhea2acc_transport": dict(rhea_stats),
        "effector_consensus": dict(effector_stats),
        "options": dict(options),
        "counts": dict(stats),
        "reuse": {
            "scope": "catalog_species",
            "modes": ["catalog", "species"],
            "consumer": "regulatory_cycles",
            "note": ("Solo status=transport_reviewed con "
                     "direction=import permite un importe; el resto es "
                     "revisión o not_checked."),
        },
        "warnings": list(warnings),
        "rules": list(RULES),
        "limitations": list(LIMITATIONS),
        "benchmark": {
            "status": "partial",
            "gold": "no_gold",
            "metric": "metabolitos con evidencia de transporte / "
                      "metabolitos candidatos",
            "note": "No hay gold universal transporte→gen por genoma.",
        },
    }


def _warnings(paths: InputPaths, stats: Mapping[str, Any],
              effector_stats: Mapping[str, Any]) -> list[str]:
    warnings: list[str] = []
    if not paths.transport_tables:
        warnings.append("Sin tablas transport*.tsv: todo quedaría not_checked.")
    if not paths.effector_edges.exists():
        warnings.append(
            "Sin out/effector_consensus/<genoma>/tf_effector_edges.tsv: "
            "solo se publican filas de tablas de transporte.")
    if not paths.chebi_transport.exists():
        warnings.append(
            "Sin chebi_transport_rhea.tsv: no se puede consultar la reacción "
            "de transporte global por ChEBI.")
    if not paths.rhea2acc.exists():
        warnings.append(
            "Sin rhea2acc_transport.tsv: no se puede mapear una Rhea de "
            "transporte a accesión local.")
    if stats.get("n_reviewed", 0) == 0:
        warnings.append(
            "Sin evidencia T1: no se publica ningún direction=import; las "
            "filas T2/review quedan para revisión.")
    if stats.get("n_rows", 0) == 0:
        warnings.append(
            "No hay filas de transporte para este genoma; no se inventa "
            "ninguna arista.")
    if not effector_stats.get("available", False):
        warnings.append("Sin consenso de efectores para este genoma.")
    if stats.get("truncated", 0):
        warnings.append(
            f"Salida truncada por max_rows: {stats['truncated']} filas no "
            "escritas.")
    return warnings


# ---------------------------------------------------------------------------
# Ejecución
# ---------------------------------------------------------------------------
def _run_catalog(ctx: RunContext, genome: str) -> ModuleResult:
    outdir = resolve_out_root(ctx.out_root) / MODULE_ID / genome
    tsv = outdir / "transport_edges.tsv"
    summary_path = outdir / "summary.json"
    if not tsv.exists():
        return ModuleResult(
            MODULE_ID, False,
            error=(f"No hay salida previa en {tsv}. Ejecuta mode=species "
                   "para construirla."))
    rows = read_tsv(tsv)
    if summary_path.exists():
        try:
            summary = json.loads(summary_path.read_text(encoding="utf-8"))
        except (OSError, ValueError):
            summary = {}
    else:
        summary = {}
        summary_path.parent.mkdir(parents=True, exist_ok=True)
        summary_path.write_text(json.dumps({
            "module": MODULE_ID,
            "version": VERSION,
            "genome": genome,
            "status": "ok",
            "mode": "catalog",
            "counts": {"n_rows": len(rows)},
            "warnings": ["Resumen reconstruido en modo catálogo."],
            "limitations": list(LIMITATIONS),
        }, ensure_ascii=False, indent=2), encoding="utf-8")
    summary = dict(summary)
    summary["mode"] = "catalog"
    summary["reused"] = True
    return ModuleResult(
        MODULE_ID, True,
        outputs={"tsv": tsv, "transport_edges": tsv,
                 "summary": summary_path},
        metrics={"rows": len(rows), "mode": "catalog",
                 "n_evidence": sum(
                     1 for row in rows if row.get("status") in {
                         STATUS_REVIEWED, STATUS_REVIEW,
                         STATUS_REACTION_ONLY})},
        warnings=["Modo catálogo: se reutiliza la salida previa; no se "
                  "recalculan las tablas de transporte."],
    )


@credit("SRC:rhea", "SRC:chebi", role="reacciones y metabolitos")
@credit("SRC:uniprot", "SRC:ncbi", role="anotación y genomas")
def run_fn(ctx: RunContext, genome: Any = None) -> ModuleResult:
    options = dict(DEFAULTS)
    options.update(ctx.config or {})
    mode = text(options.get("mode")) or "species"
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
    if mode == "catalog":
        return _run_catalog(ctx, genome)
    if mode != "species":
        return ModuleResult(MODULE_ID, False,
                            error=f"Modo no soportado: {mode}")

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
    names, name_to_chebi = load_chebi_names(paths.chebi_names)
    index = load_evidence(paths, names)
    chebi_stats = load_chebi_transport(paths, names, index)
    rhea_to_acc, rhea_stats = load_rhea_to_acc(paths)
    candidates, effector_stats = load_effectors(
        paths.effector_edges, names, name_to_chebi,
        paths.data_root, paths.out_root)
    if not candidates and not index.by_key:
        return ModuleResult(
            MODULE_ID, False,
            error=("Sin out/effector_consensus y sin filas de transporte "
                   "para este genoma: no hay candidato que comprobar."))
    _seed_table_candidates(index, candidates)
    rows, stats = build_rows(paths, candidates, index, rhea_to_acc,
                             GeneIndex(genes), options)
    warnings = _warnings(paths, stats, effector_stats)

    outdir = paths.out_root / MODULE_ID / genome
    tsv = outdir / "transport_edges.tsv"
    summary_path = outdir / "summary.json"
    write_tsv(tsv, rows)
    summary = build_summary(paths, stats, index.stats, chebi_stats,
                            rhea_stats, effector_stats, options, warnings)
    summary_path.parent.mkdir(parents=True, exist_ok=True)
    summary_path.write_text(
        json.dumps(summary, ensure_ascii=False, indent=2, default=str),
        encoding="utf-8")
    return ModuleResult(
        MODULE_ID, True,
        outputs={"tsv": tsv, "transport_edges": tsv,
                 "summary": summary_path},
        metrics={"rows": len(rows),
                 "evidence": stats["n_evidence"],
                 "imported": stats["n_reviewed"],
                 "not_checked": stats["n_not_checked"],
                 "truncated": stats["truncated"]},
        warnings=warnings,
    )


# ---------------------------------------------------------------------------
# Estado y autoprueba
# ---------------------------------------------------------------------------
def _status(data_root: Path) -> ModuleStatus:
    data = resolve_data_root(Path(data_root))
    tables = _resolve_transport_tables(data)
    genomes = sorted(
        path.parent.name
        for path in (data / "regulation").glob("*/genes.tsv"))
    reasons: list[str] = []
    if not tables:
        reasons.append("No hay tablas data/metabolism/transport*.tsv.")
    if not genomes:
        reasons.append("No hay data/regulation/<genoma>/genes.tsv.")
    detail = {
        "n_transport_tables": len(tables),
        "transport_tables": [str(path) for path in tables],
        "chebi_transport_rhea": (
            data / "metabolism" / "transport_t1" / "ref" /
            "chebi_transport_rhea.tsv").exists(),
        "rhea2acc_transport": (
            data / "metabolism" / "transport_t1" / "ref" /
            "rhea2acc_transport.tsv").exists(),
        "n_genomes_with_genes": len(genomes),
        "genomes": genomes[:20],
    }
    return ModuleStatus(not reasons, tuple(reasons), detail)


def _status_mode(data_root: Path, mode: str) -> ModuleStatus:
    if mode == "catalog":
        return ModuleStatus(
            True,
            detail={"mode": "catalog",
                    "note": "requiere una salida previa en out/"},
        )
    if mode == "species":
        return _status(data_root)
    return ModuleStatus(False, (f"Modo no soportado: {mode}",))


def _selftest() -> str:
    import tempfile

    with tempfile.TemporaryDirectory(prefix="transport_edges_selftest_") as tmp:
        root = Path(tmp) / "data"
        out = Path(tmp) / "out"
        (root / "regulation" / "g1").mkdir(parents=True)
        (root / "metabolism" / "tsv").mkdir(parents=True)
        ref = root / "metabolism" / "transport_t1" / "ref"
        ref.mkdir(parents=True)
        (root / "regulation" / "g1" / "genes.tsv").write_text(
            "genome\tgene_id\tgene_name\tacc\n"
            "g1\tp1\tgA\tT1\n", encoding="utf-8")
        (root / "metabolism" / "transport_evidence.tsv").write_text(
            "genome\tgap\tchebi\ttransport_rhea\ttransporter_acc\ttier\n"
            "g1\tmetX\tCHEBI:1\tRHEA:5\tT1\tt1_bacterial\n",
            encoding="utf-8")
        (ref / "chebi_transport_rhea.tsv").write_text(
            "chebi\trhea\nCHEBI:1\t5\n", encoding="utf-8")
        (ref / "rhea2acc_transport.tsv").write_text(
            "rhea\tacc\tsuperkingdom\torganism\n"
            "5\tT1\tBacteria\tEscherichia coli\n", encoding="utf-8")
        (root / "metabolism" / "tsv" / "chebiId_name.tsv").write_text(
            "CHEBI:1\tmetX\n", encoding="utf-8")
        (out / "effector_consensus" / "g1").mkdir(parents=True)
        (out / "effector_consensus" / "g1" /
         "tf_effector_edges.tsv").write_text(
            "genome\ttf\teffector\teffector_type\tstatus\tevidence\n"
            "g1\tTFA\tmetX\timport\tconsensus\tedge-TFA\n",
            encoding="utf-8")
        paths = resolve_inputs(root, out, "g1")
        names, name_to_chebi = load_chebi_names(paths.chebi_names)
        index = load_evidence(paths, names)
        load_chebi_transport(paths, names, index)
        rhea_to_acc, _ = load_rhea_to_acc(paths)
        candidates, _ = load_effectors(
            paths.effector_edges, names, name_to_chebi,
            paths.data_root, paths.out_root)
        _seed_table_candidates(index, candidates)
        rows, stats = build_rows(paths, candidates, index, rhea_to_acc,
                                 GeneIndex(load_genes(paths.genes)), DEFAULTS)
        assert stats["n_reviewed"] >= 1, stats
        row = next(row for row in rows
                   if row["status"] == STATUS_REVIEWED)
        assert row["direction"] == "import"
        assert row["gene"] == "gA" and row["transporter"] == "T1"
        assert row["rhea_id"] == "RHEA:5"
    return ("OK transport_edges: autoprueba sintética sin red "
            "(T1=import, gen local por accesión)")


MODULE = Module(
    id=MODULE_ID,
    name="Aristas de transporte",
    summary="Publica importe/transporte de metabolitos con evidencia y "
            "estado explícito; T1 permite import, T2 solo revisión y sin "
            "tabla queda not_checked. Reutilizable sin recalcular.",
    order=81,
    category="metabolismo",
    scope="catalog_species",
    modes=("catalog", "species"),
    version=VERSION,
    consumes=("genes", "effector_consensus", "transport"),
    produces=("transport_edges",),
    options=(
        Option("mode", "Fuente", "select", "species",
               choices=("species", "catalog"),
               help="species: cruza tablas y consenso. catalog: reutiliza la "
                    "salida ya escrita sin recalcular."),
        Option("include_negative", "Incluir no_transport", "bool", True,
               help="Conserva la evidencia negativa; no la convierte en "
                    "ausencia."),
        Option("include_not_checked", "Incluir not_checked", "bool", True,
               help="Publica candidatos sin cobertura como not_checked."),
        Option("include_condition", "Incluir condition", "bool", True,
               help="Publica efectores de tipo condition; su transporte no se "
                    "inventa."),
        Option("max_rows", "Máximo de filas (0 = todas)", "int", 0,
               min=0, max=1000000, advanced=True,
               help="Cota de filas para pruebas; el resumen declara el "
                    "truncamiento."),
    ),
    docs="modules/transport_edges/README.md",
    input_kind="genome",
    run_label="Construir aristas de transporte",
    deliverable="transport_edges",
    run_fn=run_fn,
    selftest_fn=_selftest,
    status_fn=_status,
    mode_status_fn=_status_mode,
    estimate_fn=lambda cfg: ("~1 s (catálogo)" if cfg.get("mode") == "catalog"
                             else "~1–5 s por genoma (solo lee tablas)"),
)

__all__ = [
    "DEFAULTS", "Evidence", "Gene", "GeneIndex", "InputPaths", "LIMITATIONS",
    "MODULE", "MODULE_ID", "OUTPUT_COLUMNS", "RULES", "STATUS_NO_TRANSPORT",
    "STATUS_NOT_CHECKED", "STATUS_REACTION_ONLY", "STATUS_REVIEW",
    "STATUS_REVIEWED", "build_rows", "build_summary", "load_effectors",
    "load_evidence", "load_genes", "normalize_metabolite", "read_tsv",
    "resolve_inputs", "run_fn", "write_tsv",
]
