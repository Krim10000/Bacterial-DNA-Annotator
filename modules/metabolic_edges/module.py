"""Aristas ``reacción → metabolito`` reutilizables, derivadas de Rhea.

El módulo publica, para un genoma, las aristas que un consumidor (por ejemplo
``regulatory_cycles``) puede reutilizar **sin volver a leer ni recalcular**
Rhea:

``genes.tsv`` (EC / accesión) → EC o UniProt → Rhea master → participantes

Reglas deliberadas
------------------
* Solo los **productos** de una reacción generan ``reaction → metabolite``.
  Los sustratos se publican con ``role=consume`` y ``status=consume``: sirven
  para demostrar consumo, no producción.
* Una reacción con ``TRANSPORT=true`` no se publica como biosíntesis; sus
  productos quedan ``status=transport_reaction`` y el importe lo cubre
  ``transport_edges``.
* No se inventa una reacción: si una EC o una accesión no tiene Rhea, no se
  emite fila. El resumen declara cuántas quedaron sin mapa.
* Se indexan **todos** los genes de ``genes.tsv``, no solo los de un operón.
* Se elige una sola dirección por reacción maestra (``UN > LR > RL > BI``).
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

MODULE_ID = "metabolic_edges"
VERSION = "0.1.0"

#: Contrato exacto de ``reaction_metabolite.tsv``.
OUTPUT_COLUMNS: tuple[str, ...] = (
    "genome", "gene", "protein_id", "ec", "rhea_id", "reaction_id",
    "direction", "metabolite", "role", "source", "evidence", "status",
)

#: Roles. ``consume`` nunca es una arista ``reaction → metabolite``.
ROLE_PRODUCT = "product"
ROLE_CONSUME = "consume"

#: Estados de fila.
STATUS_EDGE = "edge"                       # producto, reacción no-transporte
STATUS_CONSUME = "consume"                 # sustrato consumido
STATUS_TRANSPORT_REACTION = "transport_reaction"  # producto de transporte

#: Direcciones Rhea en orden de preferencia.
DIRECTION_ORDER: tuple[str, ...] = ("UN", "LR", "RL", "BI")

DEFAULTS: dict[str, Any] = {
    "mode": "species",
    "include_substrates": True,
    "include_transport_reactions": True,
    "use_equations": True,
    "max_rows": 0,
}

RULES: tuple[str, ...] = (
    "solo productos generan reaction->metabolite; los sustratos son consume",
    "cada reacción maestra elige una sola dirección: UN > LR > RL > BI",
    "una reacción TRANSPORT=true no se publica como biosíntesis",
    "sin participantes Rhea no se emite fila: no se inventa una reacción",
    "se indexan todos los genes con EC o accesión, no solo el operón diana",
)

LIMITATIONS: tuple[str, ...] = (
    "Un producto Rhea no demuestra flujo metabólico, dirección in vivo ni "
    "estequiometría.",
    "La dirección se elige por preferencia UN > LR > RL > BI; las ecuaciones "
    "Rhea no prueban la dirección fisiológica.",
    "reaction_id es el master Rhea; la EC es una anotación y puede mapear a "
    "varias reacciones.",
    "Una EC o accesión sin mapa Rhea no produce fila; no se convierte en una "
    "reacción inventada.",
    "Los nombres de metabolito conservan la etiqueta ChEBI; la normalización "
    "(estereoquímica, alias) es responsabilidad del consumidor.",
    "Las reacciones de transporte no se publican como producción; si falta "
    "transport_edges, el importe queda fuera de este módulo.",
    "No existe gold universal reacción→metabolito por genoma: el benchmark es "
    "partial/no_gold y no se reporta F1.",
    "El modo catálogo solo reutiliza una salida ya escrita; no valida contra "
    "Rhea de nuevo.",
)

_EC_RE = re.compile(r"^\d+(?:\.\d+){1,3}$")
_SPLIT_RE = re.compile(r"[;,|\s]+")
_ACC_SPLIT_RE = re.compile(r"[;,\s]+")


# ---------------------------------------------------------------------------
# Lectura y normalización
# ---------------------------------------------------------------------------
def text(value: Any) -> str:
    return str(value or "").strip()


def iter_tsv(path: Path) -> Iterator[dict[str, str]]:
    """Itera un TSV tolerante a BOM, líneas vacías y columnas faltantes."""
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


def strip_rhea(value: Any) -> str:
    raw = text(value).upper()
    return raw[5:] if raw.startswith("RHEA:") else raw


def clean_acc(value: Any) -> str:
    """Normaliza ``sp|P12345|NAME`` o ``P12345.2`` a ``P12345``."""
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


def _pick(candidates: Sequence[Path]) -> Path:
    for path in candidates:
        if Path(path).exists():
            return Path(path)
    return Path(candidates[0])


# ---------------------------------------------------------------------------
# Entradas
# ---------------------------------------------------------------------------
@dataclass(frozen=True)
class InputPaths:
    data_root: Path
    out_root: Path
    genome: str
    genes: Path
    rhea_participants: Path
    rhea_equations: Path
    rhea2ec: Path
    rhea2uniprot: Path
    chebi_names: Path


def resolve_inputs(data_root: Path, out_root: Path,
                   genome: str) -> InputPaths:
    data = resolve_data_root(Path(data_root))
    out = resolve_out_root(Path(out_root))
    rhea = data / "metabolism" / "tsv"
    return InputPaths(
        data_root=data,
        out_root=out,
        genome=text(genome),
        genes=data / "regulation" / text(genome) / "genes.tsv",
        rhea_participants=rhea / "rhea_participants.tsv",
        rhea_equations=rhea / "rhea_equations.tsv",
        rhea2ec=_pick((rhea / "rhea2ec.tsv",
                       data / "metabolism" / "rhea2ec.tsv")),
        rhea2uniprot=_pick((
            rhea / "rhea2uniprot_sprot.tsv",
            data / "metabolism" / "rhea2uniprot_sprot.tsv")),
        chebi_names=rhea / "chebiId_name.tsv",
    )


@dataclass(frozen=True)
class Gene:
    gene_id: str
    gene_name: str
    locus_tag: str
    ecs: tuple[str, ...]
    accs: tuple[str, ...]
    status: str
    confidence: str

    @property
    def label(self) -> str:
        return self.gene_name or self.locus_tag or self.gene_id


def load_genes(path: Path) -> list[Gene]:
    genes: list[Gene] = []
    seen: set[str] = set()
    for row in iter_tsv(path):
        gene_id = first(row, "gene_id", "protein_id", "id", "locus_tag")
        if not gene_id or gene_id in seen:
            continue
        seen.add(gene_id)
        ecs = tuple(sorted({
            ec for ec in split_tokens(first(row, "ec", "ec_number", "EC"))
            if _EC_RE.match(ec)
        }))
        accs = tuple(sorted({
            acc for acc in (clean_acc(token) for token in split_accs(
                first(row, "acc", "uniprot", "uniprot_acc")))
            if acc
        }))
        genes.append(Gene(
            gene_id=gene_id,
            gene_name=first(row, "gene_name", "name"),
            locus_tag=first(row, "locus_tag", "bnumber"),
            ecs=ecs,
            accs=accs,
            status=first(row, "status"),
            confidence=first(row, "confidence"),
        ))
    return genes


def load_chebi_names(path: Path) -> dict[str, str]:
    names: dict[str, str] = {}
    path = Path(path)
    if not path.exists():
        return names
    try:
        with path.open(encoding="utf-8-sig", errors="replace") as fh:
            for line in fh:
                parts = line.rstrip("\n").split("\t")
                if len(parts) < 2:
                    continue
                chebi = text(parts[0]).upper()
                name = text(parts[1])
                if chebi.startswith("CHEBI:") and name:
                    names[chebi] = name
    except OSError:
        return names
    return names


# ---------------------------------------------------------------------------
# Catálogo Rhea
# ---------------------------------------------------------------------------
@dataclass(frozen=True)
class Participant:
    rhea_id: str
    master: str
    role: str          # products | substrates
    chebi: str
    name: str
    transport: bool
    direction: str


@dataclass
class RheaCatalog:
    available: bool = False
    ec_to_master: dict[str, tuple[str, ...]] = field(default_factory=dict)
    master_to_ec: dict[str, tuple[str, ...]] = field(default_factory=dict)
    acc_to_master: dict[str, tuple[str, ...]] = field(default_factory=dict)
    participants: dict[str, tuple[Participant, ...]] = field(
        default_factory=dict)
    equations: dict[tuple[str, str], str] = field(default_factory=dict)
    names: dict[str, str] = field(default_factory=dict)
    stats: dict[str, Any] = field(default_factory=dict)


def load_rhea_catalog(paths: InputPaths, genes: Iterable[Gene]) -> RheaCatalog:
    """Carga solo las reacciones Rhea relevantes para las EC/acc del genoma."""
    catalog = RheaCatalog()
    genes = list(genes)
    ecs = {ec for gene in genes for ec in gene.ecs}
    accs = {acc for gene in genes for acc in gene.accs}
    if not paths.rhea_participants.exists():
        catalog.stats = {"available": 0, "reason": "sin rhea_participants.tsv"}
        return catalog
    if not (paths.rhea2ec.exists() or paths.rhea2uniprot.exists()):
        catalog.stats = {"available": 0, "reason": "sin rhea2ec/rhea2uniprot"}
        return catalog
    catalog.available = True
    catalog.names = load_chebi_names(paths.chebi_names)

    ec_to_master: dict[str, set[str]] = defaultdict(set)
    master_to_ec: dict[str, set[str]] = defaultdict(set)
    ec_rows = 0
    for row in iter_tsv(paths.rhea2ec):
        ec_rows += 1
        rid = strip_rhea(first(row, "RHEA_ID", "RHEA ID"))
        master = strip_rhea(first(row, "MASTER_ID", "MASTER ID")) or rid
        ec = first(row, "ID", "EC", "EC_NUMBER")
        if not master or not ec or not _EC_RE.match(ec):
            continue
        master_to_ec[master].add(ec)
        if ec in ecs:
            ec_to_master[ec].add(master)
    catalog.ec_to_master = {
        ec: tuple(sorted(values)) for ec, values in ec_to_master.items()
    }
    catalog.master_to_ec = {
        master: tuple(sorted(values))
        for master, values in master_to_ec.items()
    }

    acc_to_master: dict[str, set[str]] = defaultdict(set)
    acc_rows = 0
    if paths.rhea2uniprot.exists() and accs:
        for row in iter_tsv(paths.rhea2uniprot):
            acc_rows += 1
            acc = clean_acc(first(row, "ID", "ACC", "UNIPROT",
                                  "UNIPROT_ACC"))
            if acc not in accs:
                continue
            master = strip_rhea(first(row, "MASTER_ID", "MASTER ID",
                                      "RHEA_ID"))
            if master:
                acc_to_master[acc].add(master)
    catalog.acc_to_master = {
        acc: tuple(sorted(values)) for acc, values in acc_to_master.items()
    }

    relevant: set[str] = set()
    for masters in catalog.ec_to_master.values():
        relevant.update(masters)
    for masters in catalog.acc_to_master.values():
        relevant.update(masters)

    grouped: dict[str, list[Participant]] = defaultdict(list)
    variant_to_master: dict[str, str] = {}
    participant_rows = 0
    for row in iter_tsv(paths.rhea_participants):
        participant_rows += 1
        rid = strip_rhea(first(row, "# RHEA_ID", "RHEA_ID", "RHEA ID"))
        master = strip_rhea(first(row, "MASTER_ID", "MASTER ID")) or rid
        if not master:
            continue
        if rid:
            variant_to_master[rid] = master
        if master not in relevant:
            continue
        role = first(row, "ROLE").casefold()
        if role not in {"substrates", "products"}:
            continue
        chebi = text(first(row, "CHEBI_ID", "CHEBI", "CHEBI ID")).upper()
        if not chebi:
            continue
        direction = text(first(row, "DIRECTION_TYPE", "DIRECTION")).upper()
        transport = text(first(row, "TRANSPORT")).casefold() in {
            "true", "1", "yes", "t"}
        grouped[master].append(Participant(
            rhea_id=rid or master,
            master=master,
            role=role,
            chebi=chebi,
            name=catalog.names.get(chebi, chebi),
            transport=transport,
            direction=direction or "UN",
        ))

    for master, rows in grouped.items():
        directions = {row.direction for row in rows}
        chosen = next((direction for direction in DIRECTION_ORDER
                       if direction in directions), "UN")
        catalog.participants[master] = tuple(
            row for row in rows if row.direction == chosen)

    equation_rows = 0
    if paths.rhea_equations.exists():
        for row in iter_tsv(paths.rhea_equations):
            equation_rows += 1
            rid = strip_rhea(first(row, "# RHEA_ID", "RHEA_ID", "RHEA ID"))
            master = variant_to_master.get(rid, rid)
            if master not in relevant:
                continue
            direction = text(first(row, "DIRECTION_TYPE",
                                   "DIRECTION")).upper() or "UN"
            equation = text(first(row, "EQUATION"))
            if equation:
                key = (master, direction)
                if key in catalog.equations and equation not in \
                        catalog.equations[key]:
                    catalog.equations[key] = (
                        catalog.equations[key] + " | " + equation)
                else:
                    catalog.equations[key] = equation

    catalog.stats = {
        "available": 1,
        "rhea2ec_rows": ec_rows,
        "rhea2uniprot_rows": acc_rows,
        "rhea_equation_rows": equation_rows,
        "participant_rows": participant_rows,
        "relevant_masters": len(relevant),
        "participant_masters": len(catalog.participants),
        "ec_with_rhea": len(catalog.ec_to_master),
        "acc_with_rhea": len(catalog.acc_to_master),
        "genes_with_ec": sum(1 for gene in genes if gene.ecs),
        "genes_with_acc": sum(1 for gene in genes if gene.accs),
    }
    return catalog


# ---------------------------------------------------------------------------
# Construcción
# ---------------------------------------------------------------------------
def _gene_masters(gene: Gene, catalog: RheaCatalog) -> dict[str, dict[str, set[str]]]:
    masters: dict[str, dict[str, set[str]]] = {}
    for ec in gene.ecs:
        for master in catalog.ec_to_master.get(ec, ()):
            masters.setdefault(master, {"ecs": set(), "accs": set()})[
                "ecs"].add(ec)
    for acc in gene.accs:
        for master in catalog.acc_to_master.get(acc, ()):
            masters.setdefault(master, {"ecs": set(), "accs": set()})[
                "accs"].add(acc)
    return masters


def build_rows(paths: InputPaths, catalog: RheaCatalog, genes: Sequence[Gene],
               options: Mapping[str, Any]) -> tuple[list[dict[str, str]],
                                                    dict[str, Any]]:
    include_substrates = bool(options.get("include_substrates", True))
    include_transport = bool(options.get("include_transport_reactions", True))
    use_equations = bool(options.get("use_equations", True))
    max_rows = int(options.get("max_rows", 0) or 0)

    rows: list[dict[str, str]] = []
    seen: set[tuple[str, str, str, str]] = set()
    genes_with_reaction: set[str] = set()
    masters_seen: set[str] = set()
    masters_without_participants: set[str] = set()

    for gene in genes:
        masters = _gene_masters(gene, catalog)
        if not masters:
            continue
        for master in sorted(masters):
            masters_seen.add(master)
            participants = catalog.participants.get(master, ())
            if not participants:
                masters_without_participants.add(master)
                continue
            genes_with_reaction.add(gene.gene_id)
            direction = participants[0].direction
            transport_reaction = any(p.transport for p in participants)
            if transport_reaction and not include_transport:
                continue
            info = masters[master]
            ec_label = ";".join(sorted(
                info["ecs"] or catalog.master_to_ec.get(master, ())))
            acc_label = ";".join(sorted(info["accs"]))
            equation = ""
            if use_equations:
                equation = catalog.equations.get((master, direction), "")
            sources = [_display(paths.rhea_participants, paths.data_root,
                                paths.out_root)]
            if info["ecs"]:
                sources.append(_display(paths.rhea2ec, paths.data_root,
                                        paths.out_root))
            if info["accs"]:
                sources.append(_display(paths.rhea2uniprot, paths.data_root,
                                        paths.out_root))
            sources.append(_display(paths.genes, paths.data_root,
                                    paths.out_root))
            for participant in participants:
                role = (ROLE_PRODUCT if participant.role == "products"
                        else ROLE_CONSUME)
                if role == ROLE_CONSUME and not include_substrates:
                    continue
                if role == ROLE_PRODUCT:
                    status = (STATUS_TRANSPORT_REACTION
                              if transport_reaction else STATUS_EDGE)
                else:
                    status = STATUS_CONSUME
                key = (gene.gene_id, master, role, participant.chebi)
                if key in seen:
                    continue
                seen.add(key)
                evidence = [
                    f"rhea=RHEA:{master}",
                    f"role={participant.role}",
                    f"direction={direction}",
                    f"transport={str(transport_reaction).lower()}",
                    f"chebi={participant.chebi}",
                ]
                if equation:
                    evidence.append(f"equation={equation}")
                if ec_label:
                    evidence.append(f"ec={ec_label}")
                if acc_label:
                    evidence.append(f"acc={acc_label}")
                evidence.append(f"gene={gene.label}")
                rows.append({
                    "genome": paths.genome,
                    "gene": gene.label,
                    "protein_id": gene.gene_id,
                    "ec": ec_label,
                    "rhea_id": f"RHEA:{master}",
                    "reaction_id": f"RHEA:{master}",
                    "direction": direction,
                    "metabolite": participant.name,
                    "role": role,
                    "source": _join_unique(sources),
                    "evidence": ";".join(evidence),
                    "status": status,
                })

    rows.sort(key=lambda row: (
        row["genome"], row["gene"], row["reaction_id"], row["role"],
        row["metabolite"]))
    truncated = 0
    if max_rows > 0 and len(rows) > max_rows:
        truncated = len(rows) - max_rows
        rows = rows[:max_rows]

    all_ecs = {ec for gene in genes for ec in gene.ecs}
    all_accs = {acc for gene in genes for acc in gene.accs}
    stats = {
        "n_genes": len(genes),
        "n_genes_with_ec": sum(1 for gene in genes if gene.ecs),
        "n_genes_with_acc": sum(1 for gene in genes if gene.accs),
        "n_genes_with_reaction": len(genes_with_reaction),
        "n_genes_without_rhea": len(genes) - len(genes_with_reaction),
        "n_ec_unique": len(all_ecs),
        "n_acc_unique": len(all_accs),
        "n_ec_without_rhea": len(all_ecs - set(catalog.ec_to_master)),
        "n_acc_without_rhea": len(all_accs - set(catalog.acc_to_master)),
        "n_masters_relevant": len(catalog.participants),
        "n_masters_seen": len(masters_seen),
        "n_masters_without_participants": len(masters_without_participants),
        "n_rows": len(rows),
        "n_products": sum(1 for row in rows
                          if row["role"] == ROLE_PRODUCT),
        "n_consume": sum(1 for row in rows if row["role"] == ROLE_CONSUME),
        "n_edges": sum(1 for row in rows if row["status"] == STATUS_EDGE),
        "n_transport_reactions": sum(
            1 for row in rows if row["status"] == STATUS_TRANSPORT_REACTION),
        "n_metabolites": len({row["metabolite"] for row in rows}),
        "truncated": truncated,
        "by_status": dict(sorted(Counter(
            row["status"] for row in rows).items())),
        "by_role": dict(sorted(Counter(row["role"] for row in rows).items())),
        "by_direction": dict(sorted(Counter(
            row["direction"] for row in rows).items())),
    }
    return rows, stats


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


def build_summary(paths: InputPaths, catalog: RheaCatalog,
                  stats: Mapping[str, Any], options: Mapping[str, Any],
                  warnings: Sequence[str]) -> dict[str, Any]:
    return {
        "module": MODULE_ID,
        "version": VERSION,
        "genome": paths.genome,
        "status": "ok",
        "mode": text(options.get("mode")) or "species",
        "inputs": {
            "genes": {"path": str(paths.genes),
                      "present": paths.genes.exists()},
            "rhea_participants": {
                "path": str(paths.rhea_participants),
                "present": paths.rhea_participants.exists()},
            "rhea_equations": {
                "path": str(paths.rhea_equations),
                "present": paths.rhea_equations.exists()},
            "rhea2ec": {"path": str(paths.rhea2ec),
                        "present": paths.rhea2ec.exists()},
            "rhea2uniprot": {"path": str(paths.rhea2uniprot),
                             "present": paths.rhea2uniprot.exists()},
            "chebi_names": {"path": str(paths.chebi_names),
                            "present": paths.chebi_names.exists()},
        },
        "rhea": dict(catalog.stats),
        "options": dict(options),
        "counts": dict(stats),
        "reuse": {
            "scope": "catalog_species",
            "modes": ["catalog", "species"],
            "consumer": "regulatory_cycles",
            "note": ("reaction_id=RHEA:<master>; un consumidor filtra "
                     "role=product y status=edge para reutilizar "
                     "reaction->metabolite."),
        },
        "warnings": list(warnings),
        "rules": list(RULES),
        "limitations": list(LIMITATIONS),
        "benchmark": {
            "status": "partial",
            "gold": "no_gold",
            "metric": "reacciones con producto Rhea / genes con EC o accesión",
            "note": "No hay gold universal reacción→metabolito por genoma.",
        },
    }


def _warnings(paths: InputPaths, catalog: RheaCatalog,
              stats: Mapping[str, Any]) -> list[str]:
    warnings: list[str] = []
    if not paths.rhea_equations.exists():
        warnings.append(
            "Sin rhea_equations.tsv: la evidencia no incluye ecuación; la "
            "dirección sigue eligiéndose por participantes.")
    if not paths.chebi_names.exists():
        warnings.append(
            "Sin chebiId_name.tsv: los metabolitos se publican con su "
            "identificador ChEBI.")
    if not paths.rhea2uniprot.exists():
        warnings.append(
            "Sin rhea2uniprot_sprot.tsv: solo se mapea EC→Rhea; las "
            "accesiones no añaden reacciones.")
    if not catalog.participants:
        warnings.append(
            "Rhea no cubrió ninguna EC/acc del genoma: no hay aristas "
            "reacción→metabolito.")
    if stats.get("n_edges", 0) == 0:
        warnings.append(
            "Sin productos Rhea no hay aristas reacción→metabolito; no se "
            "inventa ninguna.")
    if stats.get("n_ec_without_rhea", 0):
        warnings.append(
            f"{stats['n_ec_without_rhea']} EC sin mapa Rhea: no generan fila.")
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
    tsv = outdir / "reaction_metabolite.tsv"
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
            "counts": {
                "n_rows": len(rows),
                "n_edges": sum(1 for row in rows
                               if row.get("status") == STATUS_EDGE),
            },
            "warnings": ["Resumen reconstruido en modo catálogo."],
            "limitations": list(LIMITATIONS),
        }, ensure_ascii=False, indent=2), encoding="utf-8")
    summary = dict(summary)
    summary["mode"] = "catalog"
    summary["reused"] = True
    return ModuleResult(
        MODULE_ID, True,
        outputs={"tsv": tsv, "reaction_metabolite": tsv,
                 "summary": summary_path},
        metrics={"rows": len(rows), "mode": "catalog",
                 "n_edges": sum(1 for row in rows
                                if row.get("status") == STATUS_EDGE)},
        warnings=["Modo catálogo: se reutiliza la salida previa; no se "
                  "recalculó Rhea."],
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
    if not paths.rhea_participants.exists():
        return ModuleResult(
            MODULE_ID, False,
            error="Falta data/metabolism/tsv/rhea_participants.tsv.")
    genes = load_genes(paths.genes)
    if not genes:
        return ModuleResult(
            MODULE_ID, False,
            error=f"genes.tsv de {genome} no aportó genes utilizables.")
    catalog = load_rhea_catalog(paths, genes)
    if not catalog.available:
        return ModuleResult(
            MODULE_ID, False,
            error=("Faltan rhea2ec.tsv y rhea2uniprot_sprot.tsv, o no hay "
                   "participantes: no se pueden derivar reacciones."))
    rows, stats = build_rows(paths, catalog, genes, options)
    warnings = _warnings(paths, catalog, stats)

    outdir = paths.out_root / MODULE_ID / genome
    tsv = outdir / "reaction_metabolite.tsv"
    summary_path = outdir / "summary.json"
    write_tsv(tsv, rows)
    summary = build_summary(paths, catalog, stats, options, warnings)
    summary_path.parent.mkdir(parents=True, exist_ok=True)
    summary_path.write_text(
        json.dumps(summary, ensure_ascii=False, indent=2, default=str),
        encoding="utf-8")
    return ModuleResult(
        MODULE_ID, True,
        outputs={"tsv": tsv, "reaction_metabolite": tsv,
                 "summary": summary_path},
        metrics={"rows": len(rows), "edges": stats["n_edges"],
                 "consume": stats["n_consume"],
                 "genes_with_reaction": stats["n_genes_with_reaction"],
                 "truncated": stats["truncated"]},
        warnings=warnings,
    )


# ---------------------------------------------------------------------------
# Estado y autoprueba
# ---------------------------------------------------------------------------
def _status(data_root: Path) -> ModuleStatus:
    data = resolve_data_root(Path(data_root))
    rhea = data / "metabolism" / "tsv"
    participants = rhea / "rhea_participants.tsv"
    rhea2ec = _pick((rhea / "rhea2ec.tsv",
                     data / "metabolism" / "rhea2ec.tsv"))
    rhea2uniprot = _pick((
        rhea / "rhea2uniprot_sprot.tsv",
        data / "metabolism" / "rhea2uniprot_sprot.tsv"))
    genomes = sorted(
        path.parent.name
        for path in (data / "regulation").glob("*/genes.tsv"))
    reasons: list[str] = []
    if not participants.exists():
        reasons.append("Falta data/metabolism/tsv/rhea_participants.tsv.")
    if not (rhea2ec.exists() or rhea2uniprot.exists()):
        reasons.append("Faltan rhea2ec.tsv y rhea2uniprot_sprot.tsv.")
    if not genomes:
        reasons.append("No hay data/regulation/<genoma>/genes.tsv.")
    detail = {
        "rhea_participants": participants.exists(),
        "rhea_equations": (rhea / "rhea_equations.tsv").exists(),
        "rhea2ec": rhea2ec.exists(),
        "rhea2uniprot": rhea2uniprot.exists(),
        "chebi_names": (rhea / "chebiId_name.tsv").exists(),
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

    with tempfile.TemporaryDirectory(prefix="metabolic_edges_selftest_") as tmp:
        root = Path(tmp) / "data"
        rhea = root / "metabolism" / "tsv"
        rhea.mkdir(parents=True)
        (root / "regulation" / "g1").mkdir(parents=True)
        (root / "regulation" / "g1" / "genes.tsv").write_text(
            "genome\tgene_id\tgene_name\tec\tacc\tstatus\tconfidence\n"
            "g1\tp1\tgA\t1.1.1.1\tP1\tvalidated\thigh\n",
            encoding="utf-8")
        (rhea / "rhea2ec.tsv").write_text(
            "RHEA_ID\tDIRECTION\tMASTER_ID\tID\n"
            "100\tUN\t100\t1.1.1.1\n", encoding="utf-8")
        (rhea / "rhea2uniprot_sprot.tsv").write_text(
            "RHEA_ID\tDIRECTION\tMASTER_ID\tID\n"
            "100\tUN\t100\tP1\n", encoding="utf-8")
        (rhea / "rhea_participants.tsv").write_text(
            "# RHEA_ID\tDIRECTION_TYPE\tROLE\tCHEBI_ID\tTRANSPORT\tMASTER_ID\n"
            "100\tUN\tproducts\tCHEBI:1\tfalse\t100\n"
            "100\tUN\tsubstrates\tCHEBI:2\tfalse\t100\n",
            encoding="utf-8")
        (rhea / "rhea_equations.tsv").write_text(
            "# RHEA_ID\tDIRECTION_TYPE\tEQUATION\n"
            "100\tUN\tA = B\n", encoding="utf-8")
        (rhea / "chebiId_name.tsv").write_text(
            "CHEBI:1\tproductA\nCHEBI:2\tsubstrateA\n",
            encoding="utf-8")
        paths = resolve_inputs(root, Path(tmp) / "out", "g1")
        genes = load_genes(paths.genes)
        catalog = load_rhea_catalog(paths, genes)
        rows, stats = build_rows(paths, catalog, genes, DEFAULTS)
        products = [row for row in rows if row["role"] == ROLE_PRODUCT]
        consume = [row for row in rows if row["role"] == ROLE_CONSUME]
        assert stats["n_edges"] == 1, stats
        assert len(products) == 1 and products[0]["status"] == STATUS_EDGE
        assert len(consume) == 1 and consume[0]["status"] == STATUS_CONSUME
        assert products[0]["reaction_id"] == "RHEA:100"
    return ("OK metabolic_edges: autoprueba sintética sin red "
            "(producto=edge, sustrato=consume)")


MODULE = Module(
    id=MODULE_ID,
    name="Aristas metabólicas",
    summary="Deriva reacción→metabolito desde Rhea para todos los genes del "
            "genoma; solo productos son aristas y los sustratos quedan como "
            "consume. Reutilizable por regulatory_cycles sin recalcular.",
    order=23,
    category="metabolismo",
    scope="catalog_species",
    modes=("catalog", "species"),
    version=VERSION,
    consumes=("genes", "rhea_panel"),
    produces=("metabolic_edges",),
    options=(
        Option("mode", "Fuente", "select", "species",
               choices=("species", "catalog"),
               help="species: deriva desde Rhea. catalog: reutiliza la salida "
                    "ya escrita y no recalcula."),
        Option("include_substrates", "Registrar sustratos", "bool", True,
               help="Publica los sustratos como role=consume; nunca como "
                    "producción."),
        Option("include_transport_reactions", "Incluir reacciones de "
               "transporte", "bool", True,
               help="Publica sus productos como transport_reaction, fuera de "
                    "la biosíntesis."),
        Option("use_equations", "Usar ecuaciones Rhea", "bool", True,
               help="Añade la ecuación a la evidencia; no cambia la "
                    "dirección."),
        Option("max_rows", "Máximo de filas (0 = todas)", "int", 0,
               min=0, max=1000000, advanced=True,
               help="Cota de filas para pruebas; el resumen declara el "
                    "truncamiento."),
    ),
    docs="modules/metabolic_edges/README.md",
    input_kind="genome",
    run_label="Construir aristas metabólicas",
    deliverable="metabolic_edges",
    run_fn=run_fn,
    selftest_fn=_selftest,
    status_fn=_status,
    mode_status_fn=_status_mode,
    estimate_fn=lambda cfg: ("~1 s (catálogo)" if cfg.get("mode") == "catalog"
                             else "~2–10 s por genoma (solo lee tablas Rhea)"),
)

__all__ = [
    "DIRECTION_ORDER", "DEFAULTS", "Gene", "InputPaths", "LIMITATIONS",
    "MODULE", "MODULE_ID", "OUTPUT_COLUMNS", "RULES", "RheaCatalog",
    "STATUS_CONSUME", "STATUS_EDGE", "STATUS_TRANSPORT_REACTION",
    "build_rows", "build_summary", "load_genes", "load_rhea_catalog",
    "read_tsv", "resolve_inputs", "run_fn", "write_tsv",
]
