"""Grafo tipado y detección de ciclos regulatorios genéricos.

El módulo **no** usa ``CASES`` ni RegulonDB GT como entrada. Construye un
grafo dirigido con los artefactos disponibles y enumera ciclos simples. Un
ciclo topológico es solo un candidato: el estado y ``claim_level`` declaran
qué evidencia lo sostiene y qué falta.

Desde la revisión de ciclos incompletos se añaden tres fuentes que ya existen
en el proyecto y que **no** son tablas de casos:

* ``data/metabolism/tsv/rhea_participants.tsv``: sustratos y productos Rhea con
  rol y dirección. Los sustratos sirven para demostrar que una reacción
  **consume** un efector; solo los productos generan
  ``reaction -> metabolite``.
* ``rhea2ec.tsv`` / ``rhea2uniprot_sprot.tsv``: permiten asignar Rhea a
  cualquier gen del genoma (EC anotada o accesión UniProt), no solo a los
  genes del operón diana.
* tablas ``transport*`` / ``transport_rhea`` y las aristas
  ``effector_type=condition/import``: permiten representar
  ``environment -> metabolite`` (importe) o ``metabolite -> tf`` (sensado).
  Si no hay tabla o no cubre el metabolito se declara ``not_checked``; nunca
  se inventa un transportador.

Modelo de nodos::

    tf, operon, gene, reaction (enzima/reacción), metabolite, condition,
    environment

Modelo de aristas::

    tf -> operon            (signo de regulón)
    operon -> gene          (pertenencia)
    gene -> reaction        (EC o Rhea anotada)
    reaction -> metabolite  (productos Rhea, rutas curadas y targets)
    metabolite -> tf        (efector curado/consenso)
    condition -> tf         (condición declarada)
    environment -> metabolite (transporte/importe, solo con evidencia)
    gene -> tf              (codificación de un TF; cierra autoregulación)

La arista ``gene -> tf`` **no** es una arista regulatoria: solo conecta un gen
con el TF que codifica para poder representar la autoregulación. Se documenta
así en la salida.
"""
from __future__ import annotations

import csv
import hashlib
import json
import re
from collections import Counter, defaultdict
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Iterable, Iterator, Mapping, Sequence

#: Tipos de nodo del contrato.
NODE_TYPES: tuple[str, ...] = (
    "tf", "operon", "gene", "reaction", "metabolite", "condition",
    "environment",
)

#: Tipos de arista del contrato.
EDGE_TYPES: tuple[str, ...] = (
    "tf_operon", "operon_gene", "gene_reaction", "reaction_metabolite",
    "metabolite_tf", "condition_tf", "transport_metabolite", "gene_tf",
)

#: Signos válidos; ``bend``/``dual`` se conservan como no firmados.
SIGNS: tuple[str, ...] = ("+", "-", "bend", "dual", "unknown")

#: Orden de tipos para la tabla de ciclos.
CYCLE_TYPE_ORDER: tuple[str, ...] = (
    "autoregulation", "feedback_metabolic", "feedback_regulatory",
    "sensing_transport", "sensing_environment", "redox_sensing",
    "feed_forward", "incomplete",
)

_EC_RE = re.compile(r"^\d+(?:\.\d+){1,3}$")
_SPLIT_RE = re.compile(r"[;,|\s]+")
_NON_WORD_RE = re.compile(r"[^a-z0-9]+")
_STEREO_RE = re.compile(r"^(?:[dl]|alpha|beta|gamma|cis|trans)-")
_POSITION_RE = re.compile(r"(?:^|[;|\s])position=(\d+)")
_REDOX_RE = re.compile(
    r"(?:^|[-_\s])(?:oxygen|o2|redox|oxidative|superoxide|peroxide|h2o2|"
    r"nitric|nitros|ros|nadh|nad\+|nadph|nadp\+|glutathione|disulfide|"
    r"thiol|iron|fe2|fe3|heme|quinone|menaquinone|ubiquinone)(?:$|[-_\s])"
)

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

_TRANSPORT_NEGATIVE = {
    "no_transport", "not_found", "absent", "none", "false", "no",
    "not_checked",
}


# ---------------------------------------------------------------------------
# Utilidades de lectura y normalización
# ---------------------------------------------------------------------------
def text(value: Any) -> str:
    """Texto limpio, sin ``None``."""
    return str(value or "").strip()


def iter_tsv(path: Path) -> Iterator[dict[str, str]]:
    """Genera filas TSV tolerantes a BOM, líneas vacías y columnas faltantes."""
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
    """Lee un TSV completo; para tablas grandes usar :func:`iter_tsv`."""
    return list(iter_tsv(path))


def first(row: Mapping[str, Any], *keys: str) -> str:
    """Primer valor no vacío de una fila."""
    for key in keys:
        value = text(row.get(key))
        if value:
            return value
    return ""


def split_tokens(value: Any) -> list[str]:
    """Lista de tokens separados por coma, punto y coma, barra o espacio."""
    raw = text(value)
    if not raw:
        return []
    return [part for part in _SPLIT_RE.split(raw) if part]


def normalize_name(value: Any) -> str:
    """Clave de TF/gen: solo alfanumérico en minúsculas."""
    return _NON_WORD_RE.sub("", text(value).casefold())


def _normalize_metabolite_one(value: Any) -> str:
    """Normaliza una sola etiqueta de metabolito/condición."""
    raw = text(value).casefold().replace("_", "-").replace("'", "")
    raw = re.sub(r"[^a-z0-9+\-]+", "-", raw).strip("-")
    raw = _METABOLITE_ALIASES.get(raw, raw)
    for _ in range(3):
        stripped = _STEREO_RE.sub("", raw)
        if stripped == raw:
            break
        raw = stripped
    return _METABOLITE_ALIASES.get(raw, raw)


def normalize_metabolite(value: Any) -> str:
    """Clave estable de metabolito/condición.

    Se descartan prefijos estereoquímicos (``L-``, ``D-``, ``alpha-``,
    ``beta-``) para que ``L-tryptophan`` y ``Tryptophan`` cierren el mismo
    lazo. La estereoquímica queda en la etiqueta y en la evidencia; es una
    limitación declarada, no una afirmación de identidad química.

    ``regulatory_network`` puede publicar una etiqueta con sinónimos unidos
    por ``;`` (p. ej. ``cAMP;cyclic-AMP``). Si todas las partes normalizan a
    la misma clave se usa esa clave; si discrepan se conserva la etiqueta
    completa para no fusionar metabolitos distintos.
    """
    raw = text(value)
    if ";" in raw:
        parts = [_normalize_metabolite_one(part)
                 for part in raw.split(";") if text(part)]
        parts = [part for part in parts if part]
        if parts and len(set(parts)) == 1:
            return parts[0]
    return _normalize_metabolite_one(value)


def normalize_sign(value: Any) -> str:
    """Normaliza el signo sin inventar dirección cuando no la hay."""
    raw = text(value).casefold()
    return {
        "+": "+", "activated": "+", "activation": "+", "activado": "+",
        "positive": "+", "up": "+",
        "-": "-", "repressed": "-", "repression": "-", "reprimido": "-",
        "negative": "-", "down": "-",
        "bend": "bend", "dual": "dual",
    }.get(raw, "unknown")


def normalize_claim(value: Any) -> str:
    """Nivel de claim en vocabulario del proyecto."""
    raw = text(value).casefold()
    return {
        "documented": "documented",
        "validated": "documented",
        "curated_reference": "curated_reference",
        "curated": "curated_reference",
        "ortholog_candidate": "ortholog_candidate",
        "motif": "motif",
        "context_candidate": "context_candidate",
        "context": "context_candidate",
        "candidate": "candidate",
        "external_candidate": "candidate",
        "structural": "structural",
        "structural_candidate": "structural",
        "ligand_candidate": "structural",
        "pocket_only": "structural",
        "conflict": "unknown",
        "unknown": "unknown",
    }.get(raw, "unknown")


def _join_unique(values: Iterable[Any], sep: str = ";") -> str:
    seen: set[str] = set()
    out: list[str] = []
    for value in values:
        value = text(value)
        if value and value not in seen:
            seen.add(value)
            out.append(value)
    return sep.join(out)


def _is_redox(*values: Any) -> bool:
    """Heurística léxica para sensado redox, sin crear aristas nuevas."""
    for value in values:
        raw = text(value).casefold()
        if raw and _REDOX_RE.search(raw.replace(" ", "-")):
            return True
    return False


def _strip_rhea(value: Any) -> str:
    raw = text(value).upper()
    if raw.startswith("RHEA:"):
        raw = raw[5:]
    return raw


_STATUS_RANK = {
    "documented": 6, "validated": 6, "curated": 5, "conflict": 5,
    "motif": 3, "consensus": 3, "external_candidate": 2,
    "annotation": 2, "structural": 1, "candidate": 1, "unknown": 0,
}
_CLAIM_RANK = {
    "documented": 7, "curated_reference": 7, "ortholog_candidate": 5,
    "motif": 4, "context_candidate": 3, "candidate": 2, "structural": 1,
    "unknown": 0,
}
_CONFIDENCE_RANK = {"high": 3, "medium": 2, "low": 1, "unknown": 0}


def _status_from_regulon(row: Mapping[str, Any]) -> str:
    source = text(row.get("source")).casefold()
    status = text(row.get("status")).casefold()
    if source == "documented" or status in {"validated", "documented"}:
        return "documented"
    if source == "motif":
        return "motif"
    if source in {"external", "gapseq", "abasy"}:
        return "external_candidate"
    return "candidate"


def _claim_from_status(status: str) -> str:
    return {
        "documented": "documented",
        "motif": "motif",
        "external_candidate": "candidate",
        "candidate": "candidate",
    }.get(status, "candidate")


# ---------------------------------------------------------------------------
# Rutas de entrada
# ---------------------------------------------------------------------------
@dataclass(frozen=True)
class InputPaths:
    """Rutas resueltas para un genoma; pueden no existir."""

    data_root: Path
    out_root: Path
    genome: str
    regulon: Path
    sigma: Path
    genes: Path
    operon_genes: Path
    operons: Path
    effector_edges: Path
    curated_pathways: Path
    target_tables: tuple[Path, ...]
    network_json: Path
    gt_tus: Path
    rhea_participants: Path
    rhea2ec: Path
    rhea2uniprot: Path
    chebi_names: Path
    transport_tables: tuple[Path, ...]
    #: Salidas ya calculadas por ``metabolic_edges``/``transport_edges``.
    #: Si existen se reutilizan; no se vuelve a leer Rhea crudo.
    metabolic_edges: Path
    transport_edges: Path
    #: Grafo canónico de ``regulatory_network``. Si ambas tablas existen se
    #: prefiere esta fuente y no se reconstruye ninguna arista.
    regulatory_network_edges: Path
    regulatory_network_nodes: Path

    def summary(self) -> dict[str, Any]:
        """Disponibilidad de cada entrada, sin leer su contenido."""
        return {
            "data_root": str(self.data_root),
            "out_root": str(self.out_root),
            "genome": self.genome,
            "regulon": {"path": str(self.regulon),
                        "present": self.regulon.exists()},
            "sigma_promoters": {"path": str(self.sigma),
                                "present": self.sigma.exists()},
            "genes": {"path": str(self.genes), "present": self.genes.exists()},
            "operon_genes": {"path": str(self.operon_genes),
                             "present": self.operon_genes.exists()},
            "operons": {"path": str(self.operons),
                        "present": self.operons.exists()},
            "effector_consensus": {
                "path": str(self.effector_edges),
                "present": self.effector_edges.exists(),
            },
            "curated_pathways": {
                "path": str(self.curated_pathways),
                "present": self.curated_pathways.exists(),
            },
            "target_tables": [str(path) for path in self.target_tables],
            "rhea_participants": {
                "path": str(self.rhea_participants),
                "present": self.rhea_participants.exists(),
            },
            "rhea2ec": {"path": str(self.rhea2ec),
                        "present": self.rhea2ec.exists()},
            "rhea2uniprot": {"path": str(self.rhea2uniprot),
                             "present": self.rhea2uniprot.exists()},
            "chebi_names": {"path": str(self.chebi_names),
                            "present": self.chebi_names.exists()},
            "transport_tables": [
                {"path": str(path), "present": path.exists()}
                for path in self.transport_tables
            ],
            "metabolic_edges": {
                "path": str(self.metabolic_edges),
                "present": self.metabolic_edges.exists(),
            },
            "transport_edges": {
                "path": str(self.transport_edges),
                "present": self.transport_edges.exists(),
            },
            "regulatory_network": {
                "edges": {
                    "path": str(self.regulatory_network_edges),
                    "present": self.regulatory_network_edges.exists(),
                },
                "nodes": {
                    "path": str(self.regulatory_network_nodes),
                    "present": self.regulatory_network_nodes.exists(),
                },
                "present": (self.regulatory_network_edges.exists()
                            and self.regulatory_network_nodes.exists()),
                "source": "computed",
            },
            "metabolic_network": {
                "path": str(self.network_json),
                "present": self.network_json.exists(),
                "used": False,
                "reason": "los JSON de red contienen protein/reaction; no "
                          "aportan aristas reaction->metabolite. La fuente "
                          "de reacción->metabolito es Rhea participants.",
            },
        }


def resolve_data_root(root: Path) -> Path:
    """Acepta ``data`` o la raíz del proyecto y devuelve la raíz de datos."""
    root = Path(root)
    if (root / "regulation").exists() or (root / "sigma").exists():
        return root
    nested = root / "data"
    if (nested / "regulation").exists() or (nested / "sigma").exists():
        return nested
    return root


def _resolve_data_root(root: Path) -> Path:
    return resolve_data_root(root)


def _resolve_out_root(root: Path) -> Path:
    root = Path(root)
    if (root / "effector_consensus").exists():
        return root
    nested = root / "out"
    if (nested / "effector_consensus").exists():
        return nested
    return root


def _first_existing(paths: Sequence[Path]) -> Path:
    for path in paths:
        if Path(path).exists():
            return Path(path)
    return Path(paths[0])


def _resolve_transport_tables(data: Path) -> tuple[Path, ...]:
    """Resuelve tablas de transporte ya existentes; no descarga nada."""
    metabolism = data / "metabolism"
    candidates: list[Path] = [
        metabolism / "transport_rhea.tsv",
        metabolism / "transport.tsv",
    ]
    if metabolism.exists():
        candidates.extend(sorted(metabolism.glob("transport*.tsv")))
    candidates.extend((
        metabolism / "transport_t1" / "ref" / "chebi_transport_rhea.tsv",
        metabolism / "transport_t1" / "ref" / "rhea2acc_transport.tsv",
    ))
    out: list[Path] = []
    seen: set[Path] = set()
    for path in candidates:
        path = Path(path)
        if path in seen or not path.exists():
            continue
        seen.add(path)
        out.append(path)
    return tuple(out)


def resolve_inputs(data_root: Path, out_root: Path,
                   genome: str) -> InputPaths:
    """Resuelve las rutas reales, incluyendo las dos ubicaciones de sigma."""
    data = _resolve_data_root(Path(data_root))
    out = _resolve_out_root(Path(out_root))
    genome = text(genome)
    reg = data / "regulation" / genome
    sigma = _first_existing((
        reg / "sigma_promoters.tsv",
        data / "sigma" / genome / "sigma_promoters.tsv",
    ))
    target_candidates = (
        data / "metabolism" / "targets" / genome / "targets.tsv",
        data / "metabolism" / "targets" / "targets.tsv",
        data / "metabolism" / "targets_p3" / "targets.tsv",
    )
    rhea_dir = data / "metabolism" / "tsv"
    return InputPaths(
        data_root=data,
        out_root=out,
        genome=genome,
        regulon=reg / "regulon.json",
        sigma=sigma,
        genes=reg / "genes.tsv",
        operon_genes=reg / "operon_genes.tsv",
        operons=reg / "operons.tsv",
        effector_edges=(out / "effector_consensus" / genome /
                        "tf_effector_edges.tsv"),
        curated_pathways=(data / "metabolism" / "curated_pathways" / genome /
                          "curated_pathways.tsv"),
        target_tables=tuple(path for path in target_candidates
                            if path.exists()),
        network_json=data / "metabolism" / f"{genome}_network.json",
        gt_tus=data / "regulondb" / "gt" / "gt_tus.tsv",
        rhea_participants=rhea_dir / "rhea_participants.tsv",
        rhea2ec=rhea_dir / "rhea2ec.tsv",
        rhea2uniprot=rhea_dir / "rhea2uniprot_sprot.tsv",
        chebi_names=rhea_dir / "chebiId_name.tsv",
        transport_tables=_resolve_transport_tables(data),
        metabolic_edges=(out / "metabolic_edges" / genome /
                         "reaction_metabolite.tsv"),
        transport_edges=(out / "transport_edges" / genome /
                         "transport_edges.tsv"),
        regulatory_network_edges=(out / "regulatory_network" / genome /
                                  "edges.tsv"),
        regulatory_network_nodes=(out / "regulatory_network" / genome /
                                  "nodes.tsv"),
    )


# ---------------------------------------------------------------------------
# Catálogo Rhea: EC/Rhea/UniProt -> participantes con rol y dirección
# ---------------------------------------------------------------------------
@dataclass(frozen=True)
class Participant:
    """Participante Rhea de una reacción maestra."""

    rhea_id: str
    role: str          # substrates | products
    chebi: str
    name: str
    transport: bool
    direction: str


@dataclass
class RheaCatalog:
    """Índices Rhea limitados a los genes del genoma consultado."""

    checked: bool = False
    ec_to_master: dict[str, tuple[str, ...]] = field(default_factory=dict)
    master_to_ec: dict[str, tuple[str, ...]] = field(default_factory=dict)
    acc_to_master: dict[str, tuple[str, ...]] = field(default_factory=dict)
    participants: dict[str, tuple[Participant, ...]] = field(
        default_factory=dict)
    names: dict[str, str] = field(default_factory=dict)
    stats: dict[str, int] = field(default_factory=dict)

    def products(self, master: str) -> tuple[Participant, ...]:
        return tuple(p for p in self.participants.get(master, ())
                     if p.role == "products")

    def substrates(self, master: str) -> tuple[Participant, ...]:
        return tuple(p for p in self.participants.get(master, ())
                     if p.role == "substrates")

    def is_transport(self, master: str) -> bool:
        return any(p.transport for p in self.participants.get(master, ()))


def _load_chebi_names(path: Path) -> dict[str, str]:
    """Carga ``chebiId_name.tsv`` (dos columnas, sin cabecera)."""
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
                chebi = text(parts[0])
                name = text(parts[1])
                if chebi.upper().startswith("CHEBI:") and name:
                    names[chebi.upper()] = name
    except OSError:
        return names
    return names


def load_rhea_catalog(paths: InputPaths, gene_ecs: Iterable[str],
                      gene_accs: Iterable[str]) -> RheaCatalog:
    """Carga solo los Rhea relevantes para las EC/acc del genoma.

    ``rhea_participants.tsv`` tiene variantes UN/LR/RL/BI por reacción maestra.
    Se elige una sola dirección por maestro (UN > LR > RL > BI) para no
    duplicar productos y sustratos.
    """
    catalog = RheaCatalog()
    ecs = {text(ec) for ec in gene_ecs if text(ec)}
    accs = {text(acc) for acc in gene_accs if text(acc)}
    if not paths.rhea_participants.exists() or not paths.rhea2ec.exists():
        catalog.stats["available"] = 0
        return catalog
    catalog.checked = True
    catalog.names = _load_chebi_names(paths.chebi_names)

    ec_to_master: dict[str, set[str]] = defaultdict(set)
    master_to_ec: dict[str, set[str]] = defaultdict(set)
    ec_rows = 0
    for row in iter_tsv(paths.rhea2ec):
        ec_rows += 1
        rid = _strip_rhea(first(row, "RHEA_ID", "RHEA ID"))
        master = _strip_rhea(first(row, "MASTER_ID", "MASTER ID")) or rid
        ec = first(row, "ID", "EC", "EC_NUMBER")
        if not master or not ec:
            continue
        if ec in ecs:
            ec_to_master[ec].add(master)
        master_to_ec[master].add(ec)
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
            acc = first(row, "ID", "ACC", "UNIPROT", "UNIPROT_ACC")
            if acc not in accs:
                continue
            master = _strip_rhea(
                first(row, "MASTER_ID", "MASTER ID", "RHEA_ID"))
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
    participant_rows = 0
    for row in iter_tsv(paths.rhea_participants):
        participant_rows += 1
        rid = _strip_rhea(first(row, "# RHEA_ID", "RHEA_ID", "RHEA ID"))
        master = _strip_rhea(
            first(row, "MASTER_ID", "MASTER ID")) or rid
        if not master or master not in relevant:
            continue
        role = first(row, "ROLE").casefold()
        if role not in {"substrates", "products"}:
            continue
        chebi = text(first(row, "CHEBI_ID", "CHEBI", "CHEBI ID")).upper()
        if not chebi:
            continue
        name = catalog.names.get(chebi, chebi)
        direction = text(first(row, "DIRECTION_TYPE", "DIRECTION")).upper()
        transport = text(first(row, "TRANSPORT")).casefold() in {
            "true", "1", "yes", "t"}
        grouped[master].append(Participant(
            rhea_id=rid or master, role=role, chebi=chebi, name=name,
            transport=transport, direction=direction or "UN"))

    for master, rows in grouped.items():
        directions = {row.direction for row in rows}
        chosen = next((direction for direction in ("UN", "LR", "RL", "BI")
                       if direction in directions), "UN")
        catalog.participants[master] = tuple(
            row for row in rows if row.direction == chosen)

    catalog.stats = {
        "available": 1,
        "rhea2ec_rows": ec_rows,
        "rhea2uniprot_rows": acc_rows,
        "participant_rows": participant_rows,
        "relevant_masters": len(relevant),
        "participant_masters": len(catalog.participants),
        "ec_with_rhea": len(catalog.ec_to_master),
        "acc_with_rhea": len(catalog.acc_to_master),
    }
    return catalog


# ---------------------------------------------------------------------------
# Tablas de transporte / importe
# ---------------------------------------------------------------------------
@dataclass
class TransportSupport:
    """Evidencia de transporte/importe por metabolito (nunca inventada)."""

    checked: bool = False
    tables: tuple[Path, ...] = ()
    metabolites: dict[str, dict[str, Any]] = field(default_factory=dict)
    stats: dict[str, Any] = field(default_factory=dict)

    def get(self, key: str) -> dict[str, Any] | None:
        return self.metabolites.get(key)

    def status(self, key: str) -> str:
        entry = self.metabolites.get(key)
        if entry is None:
            return "not_checked"
        return text(entry.get("status")) or "not_checked"


def _transport_name(row: Mapping[str, Any]) -> str:
    return first(row, "metabolite", "effector", "gap", "name", "target",
                 "substrate", "chebi_name")


def _transport_chebi(row: Mapping[str, Any]) -> str:
    return text(first(row, "chebi", "chebi_id", "CHEBI_ID", "chebiId")).upper()


def _transport_rhea(row: Mapping[str, Any]) -> list[str]:
    raw = first(row, "transport_rhea", "rhea", "rhea_id", "RHEA_ID")
    return [_strip_rhea(token) for token in split_tokens(raw)
            if _strip_rhea(token)]


def load_transport_support(paths: InputPaths, genome: str,
                           chebi_names: Mapping[str, str] | None = None
                           ) -> TransportSupport:
    """Lee tablas ``transport*`` existentes y devuelve el índice por metabolito.

    Reglas:

    * una tabla con columna ``genome`` solo se usa si el genoma coincide;
    * una tabla sin ``genome`` (p. ej. ``chebi_transport_rhea.tsv``) es global
      y se marca como ``transport_reaction_only``;
    * ``no_transport``/``not_found`` se conserva como estado negativo;
    * si no hay tabla, ``checked=False`` y todo queda ``not_checked``.
    """
    support = TransportSupport(tables=paths.transport_tables)
    support.checked = bool(paths.transport_tables)
    stats = {
        "tables": len(paths.transport_tables),
        "rows": 0,
        "rows_used": 0,
        "supported": 0,
        "negative": 0,
        "by_source": defaultdict(int),
        "by_table": [],
    }
    if not paths.transport_tables:
        support.stats = {
            "tables": 0, "rows": 0, "rows_used": 0, "supported": 0,
            "negative": 0, "by_source": {}, "by_table": [],
        }
        return support

    genome_key = text(genome).casefold()
    names = dict(chebi_names or {})
    entries: dict[str, dict[str, Any]] = {}
    for table in paths.transport_tables:
        table_rows = 0
        table_used = 0
        for row in iter_tsv(table):
            stats["rows"] += 1
            table_rows += 1
            row_genome = first(row, "genome")
            if row_genome and row_genome.casefold() != genome_key:
                continue
            name = _transport_name(row)
            chebi = _transport_chebi(row)
            if not name and chebi:
                name = names.get(chebi, "")
            if not name:
                continue
            key = normalize_metabolite(name)
            if not key:
                continue
            status = first(row, "transport_status", "status", "tier").casefold()
            rheas = _transport_rhea(row)
            n_rhea = first(row, "n_rhea", "n_hits")
            transporter = first(row, "transporter_acc", "acc", "gene",
                                "transporter")
            if status in _TRANSPORT_NEGATIVE and not rheas:
                entry = entries.setdefault(key, _new_transport_entry(name))
                entry["negative"] = True
                entry["status"] = "no_transport"
                entry["sources"].add(str(table))
                stats["negative"] += 1
                stats["rows_used"] += 1
                table_used += 1
                continue
            if not rheas and not text(n_rhea):
                continue
            try:
                has_count = int(float(n_rhea)) > 0 if text(n_rhea) else False
            except ValueError:
                has_count = False
            if not rheas and not has_count:
                continue
            entry = entries.setdefault(key, _new_transport_entry(name))
            entry["names"].add(name)
            if chebi:
                entry["chebi"].add(chebi)
            entry["rhea"].update(rheas)
            entry["sources"].add(str(table))
            if transporter:
                entry["transporters"].add(transporter)
            if status in {"t1_review", "review", "curated"}:
                entry["status"] = "transport_reviewed"
            else:
                entry["status"] = "transport_reaction_only"
            stats["supported"] += 1
            stats["rows_used"] += 1
            stats["by_source"][str(table)] += 1
            table_used += 1
        stats["by_table"].append({
            "path": str(table), "rows": table_rows, "used": table_used,
        })

    support.metabolites = {
        key: {
            "names": sorted(value["names"]),
            "chebi": sorted(value["chebi"]),
            "rhea": sorted(value["rhea"]),
            "sources": sorted(value["sources"]),
            "transporters": sorted(value["transporters"]),
            "status": value["status"],
            "negative": bool(value["negative"]),
        }
        for key, value in entries.items()
    }
    support.stats = {
        "tables": len(paths.transport_tables),
        "rows": stats["rows"],
        "rows_used": stats["rows_used"],
        "supported": sum(1 for entry in support.metabolites.values()
                         if not entry["negative"]),
        "negative": sum(1 for entry in support.metabolites.values()
                        if entry["negative"]),
        "by_source": dict(stats["by_source"]),
        "by_table": stats["by_table"],
    }
    return support


def _new_transport_entry(name: str) -> dict[str, Any]:
    return {
        "names": {name},
        "chebi": set(),
        "rhea": set(),
        "sources": set(),
        "transporters": set(),
        "status": "transport_reaction_only",
        "negative": False,
    }


# ---------------------------------------------------------------------------
# Reuso de salidas ya calculadas: metabolic_edges / transport_edges
# ---------------------------------------------------------------------------
def load_metabolic_edges(path: Path, genome: str) -> list[dict[str, str]]:
    """Lee ``reaction_metabolite.tsv`` y normaliza el contrato de columnas.

    No decide todavía qué filas son aristas: conserva ``role``/``status`` para
    que el consumidor aplique la regla ``role=product`` y ``status=edge``. Una
    fila de otro genoma se descarta (la ruta ya es por genoma, pero la columna
    ``genome`` manda si está presente).
    """
    rows: list[dict[str, str]] = []
    genome_key = text(genome).casefold()
    for row in iter_tsv(path):
        row_genome = first(row, "genome")
        if row_genome and row_genome.casefold() != genome_key:
            continue
        metabolite = first(row, "metabolite")
        if not metabolite:
            continue
        rows.append({
            "genome": row_genome or text(genome),
            "gene": first(row, "gene", "gene_name"),
            "protein_id": first(row, "protein_id", "gene_id"),
            "ec": first(row, "ec", "ec_number"),
            "rhea_id": first(row, "rhea_id", "RHEA_ID"),
            "reaction_id": first(row, "reaction_id", "rhea_id", "RHEA_ID"),
            "direction": text(first(row, "direction")).upper() or "UN",
            "metabolite": metabolite,
            "role": text(first(row, "role")).casefold(),
            "source": first(row, "source"),
            "evidence": first(row, "evidence"),
            "status": text(first(row, "status")).casefold(),
        })
    return rows


def load_transport_edges(path: Path, genome: str) -> list[dict[str, str]]:
    """Lee ``transport_edges.tsv`` del genoma; no inventa dirección ni gen."""
    rows: list[dict[str, str]] = []
    genome_key = text(genome).casefold()
    for row in iter_tsv(path):
        row_genome = first(row, "genome")
        if row_genome and row_genome.casefold() != genome_key:
            continue
        metabolite = first(row, "metabolite")
        if not metabolite:
            continue
        rows.append({
            "genome": row_genome or text(genome),
            "gene": first(row, "gene", "gene_name"),
            "protein_id": first(row, "protein_id", "gene_id"),
            "metabolite": metabolite,
            "direction": text(first(row, "direction")).casefold(),
            "transporter": first(row, "transporter", "transporter_acc"),
            "rhea_id": first(row, "rhea_id", "transport_rhea"),
            "source": first(row, "source"),
            "evidence": first(row, "evidence"),
            "status": text(first(row, "status")).casefold(),
        })
    return rows


def _reused_reaction_labels(row: Mapping[str, Any]) -> list[str]:
    """Etiquetas de reacción reutilizables: EC anotadas o ``RHEA:<master>``.

    El grafo existente usa la EC como etiqueta de reacción cuando está
    disponible; solo cae a ``RHEA:<master>`` si la fila no trae EC. Así los
    ciclos conservan las mismas etiquetas que el cálculo interno.
    """
    ecs = [ec for ec in split_tokens(row.get("ec", ""))
           if _EC_RE.match(ec)]
    if ecs:
        return list(dict.fromkeys(ecs))
    master = _strip_rhea(first(row, "reaction_id", "rhea_id"))
    return [f"RHEA:{master}"] if master else []


def _reused_master(row: Mapping[str, Any]) -> str:
    return _strip_rhea(first(row, "rhea_id", "reaction_id"))


def _register_reused_reaction(graph: Graph, label: str, ec: str,
                              masters: Iterable[str], direction: str,
                              products: Sequence[str],
                              substrates: Sequence[str], transport: bool,
                              sources: Sequence[str]) -> None:
    """Registra una reacción a partir de las filas reutilizadas."""
    merged_masters = tuple(sorted(
        set(graph.reaction_masters.get(label, ())) | set(masters)))
    graph.reaction_products[label] = _merge_products(
        graph.reaction_products.get(label, ()), products)
    graph.reaction_substrates[label] = _merge_products(
        graph.reaction_substrates.get(label, ()), substrates)
    graph.reaction_product_keys[label] = frozenset(
        normalize_metabolite(value)
        for value in graph.reaction_products[label])
    graph.reaction_substrate_keys[label] = frozenset(
        normalize_metabolite(value)
        for value in graph.reaction_substrates[label])
    graph.reaction_masters[label] = merged_masters
    graph.reaction_transport[label] = bool(
        graph.reaction_transport.get(label, False) or transport)
    graph.add_node(
        f"reaction:{label}", "reaction", label,
        _join_unique(sources) or "reaction_metabolite.tsv",
        ec=ec, rhea_ids=list(merged_masters), direction=direction,
        transport=graph.reaction_transport[label],
        products=list(graph.reaction_products[label]),
        substrates=list(graph.reaction_substrates[label]))


def _add_curated_links(graph: Graph, label: str,
                       reaction_links: Mapping[str, Sequence[Mapping[str, str]]],
                       stats: dict[str, Any]) -> None:
    """Añade rutas curadas/targets para una reacción ya registrada."""
    reaction_node = f"reaction:{label}"
    for link in reaction_links.get(label, []):
        metabolite_node = graph.add_metabolite(link["target"])
        graph.add_edge(
            reaction_node, metabolite_node, "reaction_metabolite",
            sign="+", status="structural", claim_level="structural",
            confidence="medium",
            source_ref=link.get("source_ref", ""),
            evidence=(f"ec={label};target={link['target']};"
                      f"pathway={link.get('pathway', '')}"),
            citation=link.get("evidence", ""),
            mechanism="production")
        stats["reaction_metabolite_edges"] += 1


def _metabolite_label_preference(label: str) -> tuple[int, int, str]:
    """Ordena etiquetas del mismo metabolito para fijar la canónica.

    Prefiere ``L-`` sobre una etiqueta sin estereoquímica y sobre ``D-``/
    ``alpha-``/``beta-``; a igualdad, conserva la etiqueta más específica
    (más larga). No cambia la clave normalizada ni crea nodos distintos.
    """
    key = text(label).casefold()
    if key.startswith("l-"):
        stereo = 0
    elif key.startswith(("d-", "alpha-", "beta-")):
        stereo = 2
    else:
        stereo = 1
    return (stereo, -len(text(label)), key)


def apply_metabolic_edges_reused(
        graph: Graph, rows: Sequence[Mapping[str, str]],
        gene_info: Mapping[str, Mapping[str, str]],
        reaction_links: Mapping[str, Sequence[Mapping[str, str]]],
        stats: dict[str, Any], max_products: int) -> None:
    """Construye gen→reacción→metabolito desde ``reaction_metabolite.tsv``.

    Reglas:

    * ``reaction → metabolite`` **solo** con ``role=product`` y
      ``status=edge``;
    * ``role=consume`` alimenta ``reaction_substrates`` (diagnóstico), no crea
      producción;
    * ``status=transport_reaction`` es un producto de transporte: se registra
      como transporte local y nunca como biosíntesis;
    * las EC anotadas sin fila en la tabla conservan su reacción estructural
      (no se recalcula Rhea).
    """
    gene_tokens: dict[str, str] = {}
    for gene_id, info in gene_info.items():
        gene_tokens[gene_id] = gene_id
        for key in ("gene_name", "locus_tag"):
            value = normalize_name(info.get(key))
            if value:
                gene_tokens.setdefault(value, gene_id)

    def resolve_gene(row: Mapping[str, str]) -> str:
        for token in (first(row, "protein_id"), first(row, "gene")):
            if not token:
                continue
            if token in gene_info:
                return token
            mapped = gene_tokens.get(normalize_name(token))
            if mapped:
                return mapped
        fallback = first(row, "protein_id", "gene")
        if not fallback:
            return ""
        graph.add_node(
            f"gene:{fallback}", "gene", first(row, "gene") or fallback,
            "reaction_metabolite.tsv",
            gene_name=first(row, "gene") or fallback)
        stats["metabolic_edges_unknown_genes"] += 1
        return fallback

    reactions: dict[str, dict[str, Any]] = {}
    gene_reactions: dict[tuple[str, str], dict[str, Any]] = {}
    covered: set[tuple[str, str]] = set()

    for row in rows:
        role = text(row.get("role")).casefold()
        status = text(row.get("status")).casefold()
        if role == "product" and status not in {"edge", "transport_reaction"}:
            stats["metabolic_edges_skipped"] += 1
            continue
        if role not in {"product", "consume"}:
            stats["metabolic_edges_skipped"] += 1
            continue
        gene_id = resolve_gene(row)
        labels = _reused_reaction_labels(row)
        if not labels:
            stats["metabolic_edges_skipped"] += 1
            continue
        stats["metabolic_edges_used"] += 1
        if role == "product":
            stats["metabolic_edges_products"] += 1
            if status == "transport_reaction":
                stats["metabolic_edges_transport_reactions"] += 1
        else:
            stats["metabolic_edges_consumes"] += 1
        master = _reused_master(row)
        transport = status == "transport_reaction" and role == "product"
        for label in labels:
            data = reactions.setdefault(label, {
                "ec": label if _EC_RE.match(label) else "",
                "masters": set(),
                "directions": set(),
                "products": [],
                "substrates": [],
                "product_evidence": defaultdict(list),
                "sources": set(),
                "transport": False,
            })
            if not data["ec"]:
                ecs = [ec for ec in split_tokens(row.get("ec", ""))
                       if _EC_RE.match(ec)]
                data["ec"] = ecs[0] if ecs else ""
            if master:
                data["masters"].add(master)
            data["directions"].add(text(row.get("direction")) or "UN")
            data["transport"] = bool(data["transport"] or transport)
            if row.get("source"):
                data["sources"].add(text(row.get("source")))
            if role == "product":
                data["products"].append(text(row.get("metabolite")))
                data["product_evidence"][
                    normalize_metabolite(row.get("metabolite"))].append(
                        text(row.get("evidence")))
            else:
                data["substrates"].append(text(row.get("metabolite")))
            if gene_id:
                key = (gene_id, label)
                covered.add(key)
                gene_data = gene_reactions.setdefault(key, {
                    "masters": set(), "sources": set(),
                })
                if master:
                    gene_data["masters"].add(master)
                if row.get("source"):
                    gene_data["sources"].add(text(row.get("source")))

    # Fija la etiqueta canónica por metabolito antes de crear aristas:
    # L-tryptophan no debe depender del orden alfabético de las reacciones.
    product_labels = sorted(
        {product for data in reactions.values() if not data["transport"]
         for product in data["products"]},
        key=_metabolite_label_preference)
    for product in product_labels:
        graph.add_metabolite(product)

    processed: set[str] = set()
    for label in sorted(reactions):
        data = reactions[label]
        products = list(_merge_products((), data["products"]))
        if max_products > 0 and len(products) > max_products:
            stats["metabolic_edges_products_truncated"] += (
                len(products) - max_products)
            products = products[:max_products]
        substrates = list(_merge_products((), data["substrates"]))
        directions = sorted(data["directions"])
        direction = directions[0] if directions else "UN"
        masters = sorted(data["masters"])
        transport = bool(data["transport"])
        sources = sorted(data["sources"])
        _register_reused_reaction(
            graph, label, data["ec"], masters, direction, products,
            substrates, transport, sources)
        reaction_node = f"reaction:{label}"
        if transport:
            stats["local_transport_reactions"] += 1
            for product in products:
                graph.local_transport[normalize_metabolite(product)].append({
                    "metabolite": product,
                    "gene": "",
                    "gene_id": "",
                    "reaction": label,
                    "rhea": masters,
                    "source": str("reaction_metabolite.tsv"),
                })
        else:
            for product in products:
                key = normalize_metabolite(product)
                metabolite_node = graph.add_metabolite(product)
                detail = _join_unique(
                    data["product_evidence"].get(key, ()), " | ")
                graph.add_edge(
                    reaction_node, metabolite_node, "reaction_metabolite",
                    sign="+", status="curated_reference",
                    claim_level="curated_reference", confidence="medium",
                    source_ref=_join_unique(sources)
                    or "reaction_metabolite.tsv",
                    evidence=(f"rhea={','.join(masters)};role=product;"
                              f"status=edge;direction={direction};"
                              f"product={product};{detail}"),
                    mechanism="production")
                stats["reaction_metabolite_edges"] += 1
                stats["rhea_reaction_metabolite_edges"] += 1
        _add_curated_links(graph, label, reaction_links, stats)
        processed.add(label)

    for (gene_id, label), data in sorted(gene_reactions.items()):
        gene_node = f"gene:{gene_id}"
        if gene_node not in graph.nodes or f"reaction:{label}" not in graph.nodes:
            continue
        graph.add_edge(
            gene_node, f"reaction:{label}", "gene_reaction", sign="+",
            status="curated_reference", claim_level="curated_reference",
            confidence="medium",
            source_ref=_join_unique(sorted(data["sources"]))
            or "reaction_metabolite.tsv",
            evidence=(f"rhea={','.join(sorted(data['masters']))};"
                      f"gene={graph.label(gene_node)};"
                      f"source=reaction_metabolite.tsv"),
            mechanism="catalysis")
        stats["gene_reaction_edges"] += 1
        stats["rhea_gene_reaction_edges"] += 1
        reaction = reactions.get(label, {})
        transport = bool(reaction.get("transport"))
        for product in graph.reaction_products.get(label, ()):
            key = normalize_metabolite(product)
            if not key:
                continue
            graph.metabolite_producers[key].append({
                "gene": graph.label(gene_node),
                "gene_id": gene_id,
                "reaction": label,
                "ec": reaction.get("ec", "") or (
                    label if _EC_RE.match(label) else ""),
                "rhea": sorted(reaction.get("masters", ())),
                "transport": transport,
                "source": "reaction_metabolite.tsv",
            })
            stats["global_producer_entries"] += 1

    # EC anotadas sin fila en la tabla: se conserva la reacción estructural
    # (sin productos Rhea) y sus enlaces curados. No se relee Rhea crudo.
    for gene_id, info in gene_info.items():
        gene_node = f"gene:{gene_id}"
        if gene_node not in graph.nodes:
            continue
        for ec in split_tokens(info.get("ec", "")):
            if not _EC_RE.match(ec):
                continue
            label = ec
            if (gene_id, label) in covered:
                continue
            new_reaction = f"reaction:{label}" not in graph.nodes
            if new_reaction:
                _register_reused_reaction(
                    graph, label, ec, (), "UN", (), (), False,
                    ("genes.tsv",))
                processed.add(label)
            graph.add_edge(
                gene_node, f"reaction:{label}", "gene_reaction", sign="+",
                status="structural", claim_level="structural",
                confidence="medium", source_ref="genes.tsv",
                evidence=f"ec={ec};gene={graph.label(gene_node)}",
                mechanism="catalysis")
            stats["gene_reaction_edges"] += 1
            covered.add((gene_id, label))
            if new_reaction:
                _add_curated_links(graph, label, reaction_links, stats)

    stats["metabolic_edges_reactions"] = len(processed)


def _transport_reuse_status(entries: Sequence[Mapping[str, str]]) -> str:
    """Estado conservador de una entrada reutilizada de transporte.

    La dirección se evalúa en la misma fila que el estado: no se combina un
    ``transport_reviewed`` sin dirección con un ``import`` de otra fila.
    """
    if any(text(entry.get("status")) == "transport_reviewed"
           and text(entry.get("direction")) == "import"
           for entry in entries):
        return "transport_reviewed"
    if any(text(entry.get("status")) == "transport_reviewed"
           for entry in entries):
        return "transport_reviewed_not_import"
    statuses = {text(entry.get("status")) for entry in entries}
    if "transport_reaction_only" in statuses:
        return "transport_reaction_only"
    if "no_transport" in statuses:
        return "no_transport"
    return "not_checked"


def add_transport_edges_reused(
        graph: Graph, rows: Sequence[Mapping[str, str]],
        stats: dict[str, Any], max_edges: int) -> None:
    """Añade ``environment → metabolito`` solo desde ``transport_edges.tsv``.

    La regla es estricta: la arista exige ``status=transport_reviewed`` **y**
    ``direction=import``. Los demás estados se conservan para diagnóstico,
    pero no crean un importe ni un nodo ``environment``.
    """
    effector_keys = sorted({
        graph.metabolite_key(edge.source)
        for edge in graph.edges if edge.type == "metabolite_tf"
    } - {""})
    stats["transport_checked"] = True
    stats["transport_supported_index"] = 0
    if not effector_keys:
        return
    by_key: dict[str, list[Mapping[str, str]]] = defaultdict(list)
    for row in rows:
        key = normalize_metabolite(row.get("metabolite"))
        if key:
            by_key[key].append(row)
    env_node = ""
    added = 0
    for key in effector_keys:
        entries = by_key.get(key, [])
        if not entries:
            continue
        node_id = graph.find_metabolite(key)
        if not node_id:
            continue
        status = _transport_reuse_status(entries)
        graph.transport_status[key] = status
        graph.transport_support[key] = {
            "names": sorted({text(entry.get("metabolite"))
                             for entry in entries}),
            "rhea": sorted({_strip_rhea(entry.get("rhea_id"))
                            for entry in entries
                            if _strip_rhea(entry.get("rhea_id"))}),
            "sources": sorted({text(entry.get("source"))
                               for entry in entries
                               if text(entry.get("source"))}),
            "transporters": sorted({text(entry.get("transporter"))
                                    for entry in entries
                                    if text(entry.get("transporter"))}),
            "status": status,
            "negative": status == "no_transport",
            "reused": True,
        }
        imported = [entry for entry in entries
                    if text(entry.get("status")) == "transport_reviewed"
                    and text(entry.get("direction")) == "import"]
        if not imported:
            graph.nodes[node_id].details["transport_status"] = status
            continue
        stats["transport_supported_index"] += 1
        if added >= max_edges:
            graph.nodes[node_id].details["transport_status"] = status
            continue
        if not env_node:
            env_node = graph.add_node(
                "environment", "environment", "environment",
                "transport_edges.tsv")
        rheas = sorted({_strip_rhea(entry.get("rhea_id"))
                        for entry in imported
                        if _strip_rhea(entry.get("rhea_id"))})
        genes = sorted({text(entry.get("gene")) for entry in imported
                        if text(entry.get("gene"))})
        transporters = sorted({text(entry.get("transporter"))
                               for entry in imported
                               if text(entry.get("transporter"))})
        sources = sorted({text(entry.get("source")) for entry in imported
                          if text(entry.get("source"))})
        graph.add_edge(
            env_node, node_id, "transport_metabolite", sign="+",
            status="transport_reviewed", claim_level="curated_reference",
            confidence="medium",
            source_ref=_join_unique(sources) or "transport_edges.tsv",
            evidence=(f"transport_status=transport_reviewed;"
                      f"direction=import;"
                      f"rhea={','.join(rheas)};"
                      f"genes={_join_unique(genes)};"
                      f"transporters={_join_unique(transporters)};"
                      f"source=transport_edges.tsv"),
            mechanism="transport")
        graph.nodes[node_id].details["transport_status"] = status
        graph.nodes[node_id].details["transport_rhea"] = rheas
        stats["transport_edges"] += 1
        stats["transport_supported_metabolites"] += 1
        added += 1
    for key, status in graph.transport_status.items():
        node_id = graph.find_metabolite(key)
        if node_id and "transport_status" not in graph.nodes[node_id].details:
            graph.nodes[node_id].details["transport_status"] = status


# ---------------------------------------------------------------------------
# Grafo
# ---------------------------------------------------------------------------
@dataclass
class Node:
    """Nodo del grafo regulatorio."""

    id: str
    type: str
    label: str = ""
    source: str = ""
    details: dict[str, Any] = field(default_factory=dict)


@dataclass
class Edge:
    """Arista dirigida con evidencia, signo y estado."""

    source: str
    target: str
    type: str
    sign: str = "unknown"
    status: str = "unknown"
    claim_level: str = "unknown"
    confidence: str = "low"
    condition: str = ""
    source_ref: str = ""
    evidence: str = ""
    citation: str = ""
    mechanism: str = ""
    conflict: bool = False


@dataclass(frozen=True)
class Cycle:
    """Ciclo o motivo detectado, listo para serializar."""

    cycle_id: str
    cycle_type: str
    nodes: tuple[str, ...]
    edges: tuple[Edge, ...]
    sign_product: str
    tf: str
    operon: str
    enzyme: str
    metabolite: str
    condition: str
    missing: tuple[str, ...]
    claim_level: str
    status: str
    nodes_text: str = ""
    edges_text: str = ""
    coherence: str = ""


class Graph:
    """Grafo dirigido con deduplicación y fusión conservadora de aristas."""

    def __init__(self) -> None:
        self.nodes: dict[str, Node] = {}
        self.edges: list[Edge] = []
        self.adj: dict[str, list[Edge]] = {}
        self._edge_index: dict[tuple[str, str, str], int] = {}
        self._tf_index: dict[str, str] = {}
        self._met_index: dict[str, str] = {}
        self._cond_index: dict[str, str] = {}
        #: Rhea/EC -> productos y sustratos para diagnóstico de faltantes.
        self.reaction_products: dict[str, tuple[str, ...]] = {}
        self.reaction_product_keys: dict[str, frozenset[str]] = {}
        self.reaction_substrates: dict[str, tuple[str, ...]] = {}
        self.reaction_substrate_keys: dict[str, frozenset[str]] = {}
        self.reaction_masters: dict[str, tuple[str, ...]] = {}
        self.reaction_transport: dict[str, bool] = {}
        #: Productor(es) globales por clave de metabolito, incluidos los
        #: genes que no pertenecen al operón diana.
        self.metabolite_producers: dict[str, list[dict[str, Any]]] = \
            defaultdict(list)
        #: Transporte local (reacciones Rhea con TRANSPORT=true).
        self.local_transport: dict[str, list[dict[str, Any]]] = \
            defaultdict(list)
        self.transport_support: dict[str, dict[str, Any]] = {}
        self.transport_status: dict[str, str] = {}
        self.transport_checked: bool = False

    # -- nodos ---------------------------------------------------------
    def add_node(self, node_id: str, node_type: str, label: str = "",
                 source: str = "", **details: Any) -> str:
        if node_type not in NODE_TYPES:
            raise ValueError(f"tipo de nodo no soportado: {node_type}")
        node = self.nodes.get(node_id)
        if node is None:
            node = Node(node_id, node_type, label or node_id, source,
                        dict(details))
            self.nodes[node_id] = node
            self.adj.setdefault(node_id, [])
            return node_id
        if not node.label:
            node.label = label or node.id
        if source and not node.source:
            node.source = source
        for key, value in details.items():
            node.details.setdefault(key, value)
        return node_id

    def add_tf(self, name: Any) -> str:
        label = text(name)
        key = normalize_name(label)
        if key in self._tf_index:
            return self._tf_index[key]
        node_id = f"tf:{label}"
        self.add_node(node_id, "tf", label, "", key=key)
        self._tf_index[key] = node_id
        return node_id

    def find_tf(self, name: Any) -> str:
        return self._tf_index.get(normalize_name(name), "")

    def add_metabolite(self, name: Any) -> str:
        label = text(name)
        key = normalize_metabolite(label)
        if key in self._met_index:
            return self._met_index[key]
        node_id = f"metabolite:{label}"
        self.add_node(node_id, "metabolite", label, "", key=key)
        self._met_index[key] = node_id
        return node_id

    def find_metabolite(self, name: Any) -> str:
        return self._met_index.get(normalize_metabolite(name), "")

    def metabolite_key(self, node_id: str) -> str:
        node = self.nodes.get(node_id)
        if node is None or node.type != "metabolite":
            return ""
        return normalize_metabolite(node.label)

    def add_condition(self, name: Any) -> str:
        label = text(name)
        key = normalize_metabolite(label)
        if key in self._cond_index:
            return self._cond_index[key]
        node_id = f"condition:{label}"
        self.add_node(node_id, "condition", label, "", key=key)
        self._cond_index[key] = node_id
        return node_id

    def label(self, node_id: str) -> str:
        node = self.nodes.get(node_id)
        return (node.label or node_id) if node else node_id

    def node_type(self, node_id: str) -> str:
        node = self.nodes.get(node_id)
        return node.type if node else "unknown"

    # -- aristas -------------------------------------------------------
    def add_edge(self, source: str, target: str, edge_type: str, *,
                 sign: str = "unknown", status: str = "unknown",
                 claim_level: str = "unknown", confidence: str = "low",
                 condition: str = "", source_ref: str = "",
                 evidence: str = "", citation: str = "",
                 mechanism: str = "") -> Edge:
        if edge_type not in EDGE_TYPES:
            raise ValueError(f"tipo de arista no soportado: {edge_type}")
        if source not in self.nodes or target not in self.nodes:
            raise KeyError(f"arista sin nodos: {source} -> {target}")
        new = Edge(
            source=source, target=target, type=edge_type,
            sign=normalize_sign(sign), status=status or "unknown",
            claim_level=normalize_claim(claim_level),
            confidence=confidence or "low", condition=text(condition),
            source_ref=text(source_ref), evidence=text(evidence),
            citation=text(citation), mechanism=text(mechanism),
        )
        key = (source, target, edge_type)
        index = self._edge_index.get(key)
        if index is None:
            self._edge_index[key] = len(self.edges)
            self.edges.append(new)
            self.adj.setdefault(source, []).append(new)
            return new
        old = self.edges[index]
        self._merge_edge(old, new)
        return old

    def _merge_edge(self, old: Edge, new: Edge) -> None:
        if old.status == "conflict" or new.status == "conflict":
            old.conflict = True
            old.status = "conflict"
            old.sign = "unknown"
            old.claim_level = "unknown"
        elif (old.sign in {"+", "-"} and new.sign in {"+", "-"}
              and old.sign != new.sign):
            old.conflict = True
            old.status = "conflict"
            old.sign = "unknown"
            old.claim_level = "unknown"
        elif old.sign == "unknown" and new.sign in {"+", "-"}:
            old.sign = new.sign
        if not old.conflict:
            if _STATUS_RANK.get(new.status, 0) > _STATUS_RANK.get(old.status, 0):
                old.status = new.status
            if (_CLAIM_RANK.get(new.claim_level, 0) >
                    _CLAIM_RANK.get(old.claim_level, 0)):
                old.claim_level = new.claim_level
        if (_CONFIDENCE_RANK.get(new.confidence, 0) >
                _CONFIDENCE_RANK.get(old.confidence, 0)):
            old.confidence = new.confidence
        old.condition = _join_unique((old.condition, new.condition), " ; ")
        old.source_ref = _join_unique((old.source_ref, new.source_ref), ";")
        old.evidence = _join_unique((old.evidence, new.evidence), " | ")
        old.citation = _join_unique((old.citation, new.citation), ";")
        if not old.mechanism:
            old.mechanism = new.mechanism

    def finalize(self) -> None:
        """Ordena vecinos y consolida metadatos de promotores."""
        for node in self.nodes.values():
            if node.type == "operon" and isinstance(node.details.get("sigma"),
                                                    list):
                node.details["sigma"] = sorted(set(node.details["sigma"]))
        for node_id, edges in self.adj.items():
            edges.sort(key=lambda edge: (edge.target, edge.type, edge.sign))
            self.adj[node_id] = edges


# ---------------------------------------------------------------------------
# Reuso del grafo canónico de ``regulatory_network``
# ---------------------------------------------------------------------------
#: Tipos de arista del conector que se pueden enumerar en este contrato.
#: ``environment_metabolite`` se publica aquí como ``transport_metabolite``
#: porque el modelo de ciclos usa un nodo ``environment`` genérico.
_NETWORK_EDGE_MAP: dict[str, str] = {
    "tf_operon": "tf_operon",
    "operon_gene": "operon_gene",
    "gene_reaction": "gene_reaction",
    "reaction_metabolite": "reaction_metabolite",
    "reaction_consumes": "reaction_metabolite",
    "gene_tf": "gene_tf",
    "metabolite_tf": "metabolite_tf",
    "condition_tf": "condition_tf",
    "environment_metabolite": "transport_metabolite",
    "transport_metabolite": "transport_metabolite",
}

_NETWORK_MECHANISM: dict[str, str] = {
    "tf_operon": "binding",
    "operon_gene": "membership",
    "gene_reaction": "catalysis",
    "reaction_metabolite": "production",
    "metabolite_tf": "effector_binding",
    "condition_tf": "environment_sensing",
    "transport_metabolite": "transport",
}


def load_regulatory_network_nodes(path: Path) -> list[dict[str, str]]:
    """Lee ``regulatory_network/<genoma>/nodes.tsv`` sin interpretar aristas."""
    rows: list[dict[str, str]] = []
    for row in iter_tsv(path):
        node_id = first(row, "node_id")
        node_type = first(row, "node_type").casefold()
        if not node_id or not node_type:
            continue
        rows.append({
            "node_id": node_id,
            "node_type": node_type,
            "label": first(row, "label") or node_id,
            "source": first(row, "source"),
            "evidence": first(row, "evidence"),
            "status": text(first(row, "status")).casefold(),
        })
    return rows


def load_regulatory_network_edges(path: Path) -> list[dict[str, str]]:
    """Lee ``regulatory_network/<genoma>/edges.tsv`` conservando procedencia."""
    rows: list[dict[str, str]] = []
    for row in iter_tsv(path):
        source = first(row, "source")
        target = first(row, "target")
        edge_type = first(row, "edge_type").casefold()
        if not source or not target or not edge_type:
            continue
        rows.append({
            "edge_id": first(row, "edge_id"),
            "source": source,
            "target": target,
            "source_type": first(row, "source_type").casefold(),
            "target_type": first(row, "target_type").casefold(),
            "edge_type": edge_type,
            "sign": first(row, "sign"),
            "evidence": first(row, "evidence"),
            "source_artifact": first(row, "source_artifact"),
            "source_ref": first(row, "source_ref"),
            "claim_level": first(row, "claim_level"),
            "status": text(first(row, "status")).casefold(),
            "conflict": text(first(row, "conflict")).casefold(),
        })
    return rows


def _network_node_sort_key(row: Mapping[str, str],
                           tf_operon_sources: set[str]) -> tuple[int, str, str]:
    """Ordena nodos para fijar etiquetas canónicas antes de crear aristas.

    Los TF que regulan un operón (fuente de ``tf_operon``) fijan la etiqueta
    canónica de su clave normalizada. Las etiquetas con ``;`` (sinónimos del
    conector) se procesan al final para no imponer una etiqueta compuesta.
    """
    node_id = text(row.get("node_id"))
    label = text(row.get("label"))
    if text(row.get("node_type")) == "tf" and node_id in tf_operon_sources:
        priority = 0
    elif ";" in label:
        priority = 2
    else:
        priority = 1
    return (priority, text(row.get("node_type")), node_id)


def _network_confidence(status: str, claim: str) -> str:
    if status in {"documented", "validated"}:
        return "high"
    if claim in {"documented", "curated_reference"}:
        return "medium"
    return "low"


def apply_regulatory_network(
        graph: Graph, paths: InputPaths, stats: dict[str, Any],
        warnings: list[str], options: Mapping[str, Any]) -> None:
    """Construye el grafo **solo** desde las tablas del conector.

    No lee regulon, sigma, genes, effector_consensus, Rhea ni tablas de
    transporte: ``regulatory_network`` ya aplicó esas reglas y deduplicó las
    aristas. El único trabajo local es canónizar identidades de nodo (TF por
    nombre, metabolito/condición por clave) y mapear
    ``environment_metabolite`` al tipo ``transport_metabolite`` del contrato
    de ciclos. ``sigma``/``sigma_operon`` no forman parte del modelo de ciclos
    y se omiten declarándolo en las estadísticas.
    """
    node_rows = load_regulatory_network_nodes(paths.regulatory_network_nodes)
    edge_rows = load_regulatory_network_edges(paths.regulatory_network_edges)
    include_transport = bool(options.get("include_transport", True))

    stats["regulatory_network_source"] = "reused"
    stats["regulatory_network_nodes_rows"] = len(node_rows)
    stats["regulatory_network_edges_rows"] = len(edge_rows)
    stats["regulatory_network_nodes_skipped"] = 0
    stats["regulatory_network_edges_skipped"] = 0
    stats["regulatory_network_sigma_edges_skipped"] = 0

    tf_operon_sources = {
        row["source"] for row in edge_rows
        if row["edge_type"] == "tf_operon"
    }
    preferred_tf_labels: dict[str, str] = {}
    for row in node_rows:
        if row["node_type"] != "tf":
            continue
        if row["node_id"] not in tf_operon_sources:
            continue
        key = normalize_name(row["label"])
        if key:
            preferred_tf_labels.setdefault(key, row["label"])

    mapping: dict[str, str] = {}

    def alias(node_id: str, label: str) -> None:
        node = graph.nodes.get(node_id)
        if node is None or not label or label == node.label:
            return
        aliases = node.details.setdefault("aliases", [])
        if label not in aliases:
            aliases.append(label)

    for row in sorted(node_rows,
                      key=lambda item: _network_node_sort_key(
                          item, tf_operon_sources)):
        node_id = row["node_id"]
        node_type = row["node_type"]
        label = row["label"]
        source = row["source"]
        if node_type == "tf":
            key = normalize_name(label)
            canonical_label = preferred_tf_labels.get(key, label)
            canonical = graph.add_tf(canonical_label)
            alias(canonical, label)
            graph.nodes[canonical].details.setdefault(
                "network_node_id", node_id)
            mapping[node_id] = canonical
        elif node_type in {"operon", "gene", "reaction"}:
            canonical = graph.add_node(node_id, node_type, label, source)
            details = graph.nodes[canonical].details
            details.setdefault("network_node_id", node_id)
            details.setdefault("network_status", row["status"])
            if row["evidence"]:
                details.setdefault("network_evidence", row["evidence"])
            if node_type == "gene":
                details.setdefault("gene_name", label)
            elif node_type == "operon":
                details.setdefault("operon_id", node_id.removeprefix(
                    "operon:"))
            elif node_type == "reaction" and _EC_RE.match(label):
                details.setdefault("ec", label)
            mapping[node_id] = canonical
        elif node_type == "metabolite":
            canonical = graph.add_metabolite(label)
            alias(canonical, label)
            graph.nodes[canonical].details.setdefault(
                "network_node_id", node_id)
            mapping[node_id] = canonical
        elif node_type == "condition":
            canonical = graph.add_condition(label)
            alias(canonical, label)
            graph.nodes[canonical].details.setdefault(
                "network_node_id", node_id)
            mapping[node_id] = canonical
        elif node_type == "environment":
            canonical = graph.add_node(node_id, "environment",
                                       label or node_id, source)
            mapping[node_id] = canonical
        else:
            stats["regulatory_network_nodes_skipped"] += 1

    applied = 0
    by_type: dict[str, int] = {}
    for row in edge_rows:
        network_type = row["edge_type"]
        edge_type = _NETWORK_EDGE_MAP.get(network_type)
        if edge_type is None:
            stats["regulatory_network_edges_skipped"] += 1
            if network_type == "sigma_operon":
                stats["regulatory_network_sigma_edges_skipped"] += 1
            continue
        if edge_type == "transport_metabolite" and not include_transport:
            stats["regulatory_network_edges_skipped"] += 1
            continue
        source = mapping.get(row["source"])
        target = mapping.get(row["target"])
        if not source or not target:
            stats["regulatory_network_edges_skipped"] += 1
            continue
        conflict = row["conflict"] in {"yes", "true", "1"}
        claim = (normalize_claim(row["claim_level"])
                 if not conflict else "unknown")
        status = "conflict" if conflict else (row["status"] or "unknown")
        graph.add_edge(
            source, target, edge_type,
            sign="unknown" if conflict else row["sign"],
            status=status,
            claim_level=claim,
            confidence=_network_confidence(status, claim),
            source_ref=(_join_unique((row["source_artifact"],
                                      row["source_ref"]), ";")
                        or "regulatory_network"),
            evidence=row["evidence"],
            mechanism=_NETWORK_MECHANISM.get(edge_type, ""))
        applied += 1
        by_type[network_type] = by_type.get(network_type, 0) + 1

    # Productos y productor global: el conector no publica sustratos; no se
    # reconstruyen desde Rhea. ``reaction->metabolite`` ya es solo producto.
    products: dict[str, list[str]] = defaultdict(list)
    gene_reactions: list[tuple[str, str]] = []
    for edge in graph.edges:
        if edge.type == "reaction_metabolite":
            products[graph.label(edge.source)].append(graph.label(edge.target))
        elif edge.type == "gene_reaction":
            gene_reactions.append((edge.source, edge.target))
    for label, values in products.items():
        graph.reaction_products[label] = _merge_products((), values)
        graph.reaction_product_keys[label] = frozenset(
            normalize_metabolite(value)
            for value in graph.reaction_products[label])
    for gene_node, reaction_node in sorted(gene_reactions):
        reaction_label = graph.label(reaction_node)
        gene_label = graph.label(gene_node)
        for product in graph.reaction_products.get(reaction_label, ()):
            key = normalize_metabolite(product)
            if not key:
                continue
            graph.metabolite_producers[key].append({
                "gene": gene_label,
                "gene_id": gene_node,
                "reaction": reaction_label,
                "ec": reaction_label if _EC_RE.match(reaction_label) else "",
                "rhea": [],
                "transport": False,
                "source": "regulatory_network/edges.tsv",
            })
    for key, entries in list(graph.metabolite_producers.items()):
        seen: set[tuple[str, str]] = set()
        unique: list[dict[str, Any]] = []
        for entry in entries:
            signature = (text(entry.get("gene_id")),
                         text(entry.get("reaction")))
            if signature in seen:
                continue
            seen.add(signature)
            unique.append(entry)
        graph.metabolite_producers[key] = unique

    transport_edges: list[Edge] = []
    transport_keys: set[str] = set()
    for edge in graph.edges:
        if edge.type != "transport_metabolite":
            continue
        transport_edges.append(edge)
        key = graph.metabolite_key(edge.target)
        if not key:
            continue
        transport_keys.add(key)
        graph.transport_status[key] = edge.status or "transport_reviewed"
        graph.transport_support[key] = {
            "names": [graph.label(edge.target)],
            "rhea": [],
            "sources": [edge.source_ref],
            "transporters": [],
            "status": edge.status,
            "negative": False,
            "reused": True,
        }
    graph.transport_checked = bool(transport_edges)

    effector_statuses: Counter[str] = Counter()
    for edge in graph.edges:
        if edge.type == "tf_operon":
            stats["regulon_edges"] += 1
            if edge.status in {"documented", "validated"}:
                stats["regulon_documented"] += 1
            elif edge.status == "motif":
                stats["regulon_motif"] += 1
        elif edge.type == "operon_gene":
            stats["operon_gene_rows"] += 1
        elif edge.type == "gene_reaction":
            stats["gene_reaction_edges"] += 1
        elif edge.type == "reaction_metabolite":
            stats["reaction_metabolite_edges"] += 1
        elif edge.type in {"metabolite_tf", "condition_tf"}:
            stats["effector_used"] += 1
            stats["effector_rows"] += 1
            if edge.type == "condition_tf":
                stats["effector_condition"] += 1
            effector_statuses[edge.status] += 1
    stats["effector_statuses"] = dict(sorted(effector_statuses.items()))
    stats["operon_genes_source"] = "regulatory_network/edges.tsv"
    stats["genes_annotated"] = sum(
        1 for node in graph.nodes.values() if node.type == "gene")
    stats["genes_with_ec"] = sum(
        1 for node in graph.nodes.values()
        if node.type == "gene"
        and "ec=" in text(node.details.get("network_evidence")))
    stats["genes_with_acc"] = sum(
        1 for node in graph.nodes.values()
        if node.type == "gene"
        and "acc=" in text(node.details.get("network_evidence")))
    stats["sigma_rows"] = 0
    stats["sigma_assigned"] = 0
    stats["gene_tf_edges"] = 0
    stats["rhea_products"] = sum(
        len(values) for values in graph.reaction_products.values())
    stats["rhea_substrates"] = 0
    stats["rhea_reaction_metabolite_edges"] = stats[
        "reaction_metabolite_edges"]
    stats["rhea_gene_reaction_edges"] = stats["gene_reaction_edges"]
    stats["global_producer_entries"] = sum(
        len(entries) for entries in graph.metabolite_producers.values())
    stats["global_producer_metabolites"] = len(graph.metabolite_producers)
    stats["local_transport_reactions"] = 0
    stats["transport_edges"] = len(transport_edges)
    stats["transport_supported_metabolites"] = len(transport_keys)
    stats["transport_tables"] = 0
    stats["transport_rows"] = 0
    stats["transport_by_table"] = []
    stats["metabolic_edges_source"] = "reused_via_regulatory_network"
    stats["transport_edges_source"] = (
        "reused_via_regulatory_network" if include_transport
        else "not_checked")
    stats["transport_checked"] = bool(transport_edges)
    stats["regulatory_network_nodes_used"] = len(set(mapping.values()))
    stats["regulatory_network_edges_used"] = applied
    stats["regulatory_network_edges_added"] = len(graph.edges)
    stats["regulatory_network_by_edge_type"] = dict(sorted(by_type.items()))

    if not node_rows or not edge_rows:
        warnings.append(
            "out/regulatory_network/<genoma>/ existe pero nodes.tsv o "
            "edges.tsv está vacío; no se reconstruyen aristas internas.")
    if not stats.get("regulon_edges"):
        warnings.append(
            "regulatory_network no aportó aristas TF→operón; no hay ciclos "
            "transcripcionales.")
    if not stats.get("effector_used"):
        warnings.append(
            "regulatory_network no aportó metabolito/condición→TF; no hay "
            "cierre metabólico ni sensado.")
    if not stats.get("gene_reaction_edges") or not stats.get(
            "reaction_metabolite_edges"):
        warnings.append(
            "regulatory_network no aportó gen→reacción→metabolito; los lazos "
            "metabólicos quedarán incompletos.")
    warnings.append(
        "regulatory_network no publica gene→tf: la autoregulación y el "
        "feed-forward no se pueden enumerar desde el conector; se declaran "
        "como límite del modo de reuso.")


def _finalize_graph_stats(graph: Graph, stats: dict[str, Any]) -> None:
    """Cierra el grafo y publica conteos coherentes en ``stats``."""
    graph.finalize()
    stats["nodes"] = len(graph.nodes)
    stats["edges"] = len(graph.edges)
    stats["by_node_type"] = dict(sorted(
        _count(node.type for node in graph.nodes.values()).items()))
    stats["by_edge_type"] = dict(sorted(
        _count(edge.type for edge in graph.edges).items()))
    stats["reaction_nodes"] = stats["by_node_type"].get("reaction", 0)
    stats["transport_supported_metabolites"] = stats.get(
        "transport_supported_metabolites", 0)
    stats["transport_statuses"] = dict(sorted(
        _count(graph.transport_status.values()).items()))


# ---------------------------------------------------------------------------
# Construcción del grafo
# ---------------------------------------------------------------------------
def _regulon_edges(path: Path) -> list[dict[str, Any]]:
    if not path.exists():
        return []
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError) as exc:
        raise ValueError(f"regulon.json inválido: {exc}") from exc
    edges = data.get("edges") if isinstance(data, dict) else data
    if not isinstance(edges, list):
        return []
    return [edge for edge in edges if isinstance(edge, dict)]


def _operon_labels(path: Path) -> dict[str, str]:
    labels: dict[str, str] = {}
    for row in read_tsv(path):
        operon_id = first(row, "operon_id", "id")
        if operon_id:
            labels[operon_id] = (first(row, "label", "operon_label",
                                       "name") or operon_id)
    return labels


def _reaction_links(paths: InputPaths,
                    max_targets: int) -> tuple[
        dict[str, list[dict[str, str]]], dict[str, int]]:
    """Mapea EC -> metabolitos diana desde rutas curadas y target tables."""
    links: dict[str, dict[str, dict[str, str]]] = defaultdict(dict)
    stats = {
        "curated_pathway_rows": 0,
        "target_table_rows": 0,
        "curated_links": 0,
        "target_links": 0,
        "reaction_links": 0,
        "reaction_links_truncated": 0,
    }

    def add_link(ec: str, target: str, source_ref: str, pathway: str,
                 priority: str, evidence: str, origin: str) -> None:
        key = normalize_metabolite(target)
        current = links[ec].get(key)
        if current is None:
            links[ec][key] = {
                "target": target,
                "source_ref": source_ref,
                "pathway": pathway,
                "priority": priority,
                "evidence": evidence,
                "origin": origin,
            }
            stats[f"{origin}_links"] += 1
            return
        current["source_ref"] = _join_unique(
            (current["source_ref"], source_ref), ";")
        current["pathway"] = _join_unique(
            (current["pathway"], pathway), ";")
        current["evidence"] = _join_unique(
            (current["evidence"], evidence), " | ")
        if not current["priority"]:
            current["priority"] = priority

    for row in read_tsv(paths.curated_pathways):
        stats["curated_pathway_rows"] += 1
        target = first(row, "target", "target_id", "metabolite")
        if not target:
            continue
        if "::" in target:
            target = target.rsplit("::", 1)[-1]
        target = text(target)
        for ec in split_tokens(first(row, "step_ec", "ec", "ec_number")):
            if not ec or not _EC_RE.match(ec):
                continue
            add_link(ec, target, str(paths.curated_pathways),
                     first(row, "pathway", "pathway_id"),
                     first(row, "priority"), first(row, "evidence"),
                     "curated")
    for path in paths.target_tables:
        for row in read_tsv(path):
            stats["target_table_rows"] += 1
            target = first(row, "target", "metabolite", "target_id")
            if not target:
                continue
            if "::" in target:
                target = target.rsplit("::", 1)[-1]
            target = text(target)
            for ec in split_tokens(first(row, "ec", "step_ec", "ec_number")):
                if not ec or not _EC_RE.match(ec):
                    continue
                add_link(ec, target, str(path),
                         first(row, "pathway", "map_id"),
                         first(row, "priority", "tier"),
                         first(row, "evidence"), "target")
    out: dict[str, list[dict[str, str]]] = {}
    for ec, targets in links.items():
        values = sorted(targets.values(), key=lambda item: item["target"])
        if len(values) > max_targets:
            stats["reaction_links_truncated"] += len(values) - max_targets
            values = values[:max_targets]
        out[ec] = values
        stats["reaction_links"] += len(values)
    return out, stats


def _reaction_candidates(info: Mapping[str, str],
                         catalog: RheaCatalog) -> list[dict[str, Any]]:
    """Reacciones de un gen: EC anotada + Rhea derivada de la accesión."""
    ecs = [ec for ec in split_tokens(info.get("ec", ""))
           if _EC_RE.match(ec)]
    accs = split_tokens(info.get("acc", ""))
    by_label: dict[str, dict[str, Any]] = {}

    def add(label: str, ec: str, masters: Iterable[str],
            origin: str) -> None:
        entry = by_label.setdefault(label, {
            "label": label, "ec": ec, "masters": set(), "origin": origin,
        })
        entry["masters"].update(masters)

    for ec in ecs:
        add(ec, ec, catalog.ec_to_master.get(ec, ()), "ec")
    for acc in accs:
        for master in catalog.acc_to_master.get(acc, ()):
            master_ecs = catalog.master_to_ec.get(master, ())
            label = (ecs[0] if ecs and ecs[0] in master_ecs
                     else (master_ecs[0] if master_ecs
                           else f"RHEA:{master}"))
            add(label, label if _EC_RE.match(label) else "",
                (master,), "rhea")
    return [{
        "label": label,
        "ec": entry["ec"],
        "masters": tuple(sorted(entry["masters"])),
        "origin": entry["origin"],
    } for label, entry in sorted(by_label.items())]


def _merge_products(existing: Iterable[str],
                    new: Iterable[str]) -> tuple[str, ...]:
    """Une productos conservando la primera etiqueta por clave canónica."""
    seen: set[str] = set()
    out: list[str] = []
    for value in list(existing) + list(new):
        key = normalize_metabolite(value)
        if key and key not in seen:
            seen.add(key)
            out.append(value)
    return tuple(out)


def _register_reaction(graph: Graph, label: str, ec: str,
                       masters: Sequence[str],
                       catalog: RheaCatalog,
                       max_products: int) -> dict[str, Any]:
    """Registra una reacción y devuelve sus productos/sustratos/transporte."""
    products: list[str] = []
    substrates: list[str] = []
    transport = False
    for master in masters:
        for participant in catalog.participants.get(master, ()):
            if participant.role == "products":
                products.append(participant.name)
            else:
                substrates.append(participant.name)
            transport = transport or participant.transport
    products = list(_merge_products((), products))
    substrates = list(_merge_products((), substrates))
    graph.reaction_products[label] = _merge_products(
        graph.reaction_products.get(label, ()), products)
    graph.reaction_substrates[label] = _merge_products(
        graph.reaction_substrates.get(label, ()), substrates)
    graph.reaction_product_keys[label] = frozenset(
        normalize_metabolite(value)
        for value in graph.reaction_products[label])
    graph.reaction_substrate_keys[label] = frozenset(
        normalize_metabolite(value)
        for value in graph.reaction_substrates[label])
    graph.reaction_masters[label] = tuple(sorted(
        set(graph.reaction_masters.get(label, ())) | set(masters)))
    graph.reaction_transport[label] = bool(
        graph.reaction_transport.get(label, False) or transport)
    graph.add_node(
        f"reaction:{label}", "reaction", label,
        "rhea_participants.tsv" if masters else "genes.tsv",
        ec=ec, rhea_ids=list(graph.reaction_masters[label]),
        transport=graph.reaction_transport[label],
        products=list(graph.reaction_products[label]),
        substrates=list(graph.reaction_substrates[label]))
    if max_products > 0:
        graph.reaction_products[label] = graph.reaction_products[label][
            :max_products]
        graph.reaction_product_keys[label] = frozenset(
            normalize_metabolite(value)
            for value in graph.reaction_products[label])
    return {
        "label": label,
        "ec": ec,
        "masters": tuple(masters),
        "products": graph.reaction_products[label],
        "substrates": graph.reaction_substrates[label],
        "transport": graph.reaction_transport[label],
    }


def _apply_computed_metabolic_edges(
        graph: Graph, paths: InputPaths,
        gene_info: Mapping[str, Mapping[str, str]], catalog: RheaCatalog,
        reaction_links: Mapping[str, Sequence[Mapping[str, str]]],
        stats: dict[str, Any], max_products: int) -> None:
    """Cálculo interno de gen→reacción→metabolito desde Rhea crudo.

    Es el camino de respaldo: solo se ejecuta cuando
    ``out/metabolic_edges/<genoma>/reaction_metabolite.tsv`` no existe.
    """
    for gene_id, info in gene_info.items():
        gene_node = f"gene:{gene_id}"
        if gene_node not in graph.nodes:
            continue
        candidates = _reaction_candidates(info, catalog)
        if not candidates:
            candidates = [{
                "label": ec, "ec": ec, "masters": (), "origin": "ec",
            } for ec in split_tokens(info["ec"]) if _EC_RE.match(ec)]
        for candidate in candidates:
            label = candidate["label"]
            reaction = _register_reaction(
                graph, label, candidate["ec"], candidate["masters"],
                catalog, max_products)
            reaction_node = f"reaction:{label}"
            rhea_evidence = (
                f"rhea={','.join(reaction['masters'])};"
                f"acc={info.get('acc', '')};"
                f"ec={candidate['ec'] or label}"
            )
            basis = (candidate["origin"] == "rhea"
                     and bool(reaction["masters"]))
            graph.add_edge(
                gene_node, reaction_node, "gene_reaction", sign="+",
                status="curated_reference" if basis else "structural",
                claim_level="curated_reference" if basis else "structural",
                confidence="medium",
                source_ref=("rhea2uniprot_sprot.tsv" if basis
                            else "genes.tsv"),
                evidence=rhea_evidence if basis
                else f"ec={candidate['ec']};gene={info['gene_name']}",
                mechanism="catalysis")
            stats["gene_reaction_edges"] += 1
            if basis:
                stats["rhea_gene_reaction_edges"] += 1

            if reaction["transport"]:
                stats["local_transport_reactions"] += 1
                for product in reaction["products"]:
                    key = normalize_metabolite(product)
                    graph.local_transport[key].append({
                        "metabolite": product,
                        "gene": info["gene_name"],
                        "gene_id": gene_id,
                        "reaction": label,
                        "rhea": list(reaction["masters"]),
                        "source": str(paths.rhea_participants),
                    })
            else:
                for product in reaction["products"]:
                    metabolite_node = graph.add_metabolite(product)
                    graph.add_edge(
                        reaction_node, metabolite_node,
                        "reaction_metabolite", sign="+",
                        status="curated_reference",
                        claim_level="curated_reference",
                        confidence="medium",
                        source_ref="rhea_participants.tsv",
                        evidence=(f"rhea={','.join(reaction['masters'])};"
                                  f"role=products;direction=UN;"
                                  f"product={product}"),
                        mechanism="production")
                    stats["reaction_metabolite_edges"] += 1
                    stats["rhea_reaction_metabolite_edges"] += 1
            for link in reaction_links.get(label, []):
                metabolite_node = graph.add_metabolite(link["target"])
                graph.add_edge(
                    reaction_node, metabolite_node, "reaction_metabolite",
                    sign="+", status="structural", claim_level="structural",
                    confidence="medium",
                    source_ref=link.get("source_ref", ""),
                    evidence=(f"ec={label};target={link['target']};"
                              f"pathway={link.get('pathway', '')}"),
                    citation=link.get("evidence", ""),
                    mechanism="production")
                stats["reaction_metabolite_edges"] += 1
            for product in reaction["products"]:
                key = normalize_metabolite(product)
                if not key:
                    continue
                graph.metabolite_producers[key].append({
                    "gene": info["gene_name"],
                    "gene_id": gene_id,
                    "reaction": label,
                    "ec": candidate["ec"] or "",
                    "rhea": list(reaction["masters"]),
                    "transport": bool(reaction["transport"]),
                    "source": ("rhea_participants.tsv"
                               if reaction["masters"] else "genes.tsv"),
                })
                stats["global_producer_entries"] += 1


def build_graph(paths: InputPaths, options: Mapping[str, Any]) -> tuple[
        Graph, dict[str, Any], list[str]]:
    """Construye el grafo y devuelve estadísticas y advertencias."""
    graph = Graph()
    warnings: list[str] = []
    max_products = int(options.get("max_metabolites_per_reaction", 25))
    use_rhea = bool(options.get("use_rhea_participants", True))
    include_transport = bool(options.get("include_transport", True))
    stats: dict[str, Any] = {
        "regulon_edges": 0,
        "regulon_documented": 0,
        "regulon_motif": 0,
        "sigma_rows": 0,
        "sigma_assigned": 0,
        "operon_gene_rows": 0,
        "operon_genes_source": "",
        "genes_annotated": 0,
        "genes_with_ec": 0,
        "genes_with_acc": 0,
        "effector_rows": 0,
        "effector_used": 0,
        "effector_protein_skipped": 0,
        "effector_condition": 0,
        "effector_import": 0,
        "effector_statuses": {},
        "gene_tf_edges": 0,
        "reaction_nodes": 0,
        "gene_reaction_edges": 0,
        "reaction_metabolite_edges": 0,
        "rhea_reaction_metabolite_edges": 0,
        "rhea_gene_reaction_edges": 0,
        "rhea_products": 0,
        "rhea_substrates": 0,
        "global_producer_entries": 0,
        "global_producer_metabolites": 0,
        "local_transport_reactions": 0,
        "transport_edges": 0,
        "transport_supported_metabolites": 0,
        "transport_supported_index": 0,
        "transport_tables": 0,
        "transport_rows": 0,
        "transport_by_table": [],
        "transport_checked": False,
        "transport_statuses": {},
        "metabolic_edges_source": "computed",
        "transport_edges_source": "not_checked",
        "metabolic_edges_rows": 0,
        "metabolic_edges_used": 0,
        "metabolic_edges_products": 0,
        "metabolic_edges_consumes": 0,
        "metabolic_edges_transport_reactions": 0,
        "metabolic_edges_skipped": 0,
        "metabolic_edges_products_truncated": 0,
        "metabolic_edges_unknown_genes": 0,
        "metabolic_edges_reactions": 0,
        "max_metabolites_per_reaction": max_products,
        "regulatory_network_source": "computed",
        "regulatory_network_nodes_rows": 0,
        "regulatory_network_edges_rows": 0,
        "regulatory_network_nodes_used": 0,
        "regulatory_network_edges_used": 0,
        "regulatory_network_edges_added": 0,
        "regulatory_network_nodes_skipped": 0,
        "regulatory_network_edges_skipped": 0,
        "regulatory_network_sigma_edges_skipped": 0,
        "regulatory_network_by_edge_type": {},
    }

    # Preferencia explícita: si el conector publicó ambas tablas, se enumera
    # sobre ellas y no se reconstruye ninguna arista desde regulon, Rhea,
    # metabolic_edges ni transporte. El respaldo interno solo se usa si no
    # existe el grafo canónico.
    network_edges_present = paths.regulatory_network_edges.exists()
    network_nodes_present = paths.regulatory_network_nodes.exists()
    if network_edges_present and network_nodes_present:
        apply_regulatory_network(graph, paths, stats, warnings, options)
        _finalize_graph_stats(graph, stats)
        return graph, stats, warnings
    if network_edges_present != network_nodes_present:
        warnings.append(
            "out/regulatory_network/<genoma>/ está incompleto (falta "
            "edges.tsv o nodes.tsv); se usa el grafo interno como respaldo.")

    operon_labels = _operon_labels(paths.operons)

    # 1. TF -> operón desde regulon.json.
    for row in _regulon_edges(paths.regulon):
        tf = first(row, "tf", "regulator", "tf_name")
        operon_id = first(row, "target_operon", "operon_id", "target")
        if not tf or not operon_id:
            continue
        tf_id = graph.add_tf(tf)
        label = (first(row, "target_label", "operon_label")
                 or operon_labels.get(operon_id, operon_id))
        operon_node = graph.add_node(f"operon:{operon_id}", "operon", label,
                                     "regulon.json")
        status = _status_from_regulon(row)
        stats["regulon_edges"] += 1
        if status == "documented":
            stats["regulon_documented"] += 1
        elif status == "motif":
            stats["regulon_motif"] += 1
        graph.add_edge(
            tf_id, operon_node, "tf_operon",
            sign=first(row, "sign"),
            status=status,
            claim_level=_claim_from_status(status),
            confidence=first(row, "confidence") or "low",
            condition=first(row, "condition"),
            source_ref="regulon.json",
            evidence=first(row, "evidence", "attempted"),
            citation=first(row, "citation"),
            mechanism="binding",
        )

    # 2. Sigma: apoyo de promotor, no nodo del ciclo.
    for row in read_tsv(paths.sigma):
        operon_id = first(row, "operon_id", "operon")
        if not operon_id:
            continue
        stats["sigma_rows"] += 1
        label = (first(row, "operon_label")
                 or operon_labels.get(operon_id, operon_id))
        operon_node = graph.add_node(f"operon:{operon_id}", "operon", label,
                                     "sigma_promoters.tsv")
        sigma = first(row, "sigma", "sigma_factor")
        if sigma:
            graph.nodes[operon_node].details.setdefault("sigma", []).append(
                sigma)
        sigma_status = first(row, "status", "sigma_status").casefold()
        if sigma_status in {"assigned", "documented", "validated"}:
            stats["sigma_assigned"] += 1

    # 3. Operón -> gen; fallback a operons.tsv si falta operon_genes.tsv.
    primary_rows = read_tsv(paths.operon_genes)
    if primary_rows:
        stats["operon_genes_source"] = "operon_genes.tsv"
        for row in primary_rows:
            operon_id = first(row, "operon_id")
            gene_id = first(row, "gene_id", "id")
            gene_name = first(row, "gene_name", "name")
            if not operon_id or not (gene_id or gene_name):
                continue
            gene_id = gene_id or gene_name
            gene_node = graph.add_node(
                f"gene:{gene_id}", "gene", gene_name or gene_id,
                "operon_genes.tsv", gene_name=gene_name or gene_id)
            operon_node = graph.add_node(
                f"operon:{operon_id}", "operon",
                operon_labels.get(operon_id, operon_id), "operon_genes.tsv")
            graph.add_edge(
                operon_node, gene_node, "operon_gene", sign="+",
                status="structural", claim_level="structural",
                confidence="high", source_ref="operon_genes.tsv",
                evidence=f"gene={gene_name or gene_id}", mechanism="membership")
            stats["operon_gene_rows"] += 1
    else:
        stats["operon_genes_source"] = "operons.tsv"
        for row in read_tsv(paths.operons):
            operon_id = first(row, "operon_id", "id")
            if not operon_id:
                continue
            gene_ids = split_tokens(first(row, "genes", "gene_ids"))
            gene_names = split_tokens(first(row, "gene_names", "names"))
            for index, gene_id in enumerate(gene_ids):
                gene_name = (gene_names[index]
                             if index < len(gene_names) else gene_id)
                gene_node = graph.add_node(
                    f"gene:{gene_id}", "gene", gene_name, "operons.tsv",
                    gene_name=gene_name)
                operon_node = graph.add_node(
                    f"operon:{operon_id}", "operon",
                    operon_labels.get(operon_id, operon_id), "operons.tsv")
                graph.add_edge(
                    operon_node, gene_node, "operon_gene", sign="+",
                    status="structural", claim_level="structural",
                    confidence="medium", source_ref="operons.tsv",
                    evidence=f"gene={gene_name}", mechanism="membership")
                stats["operon_gene_rows"] += 1
        if stats["operon_gene_rows"]:
            warnings.append(
                "Sin operon_genes.tsv; se usó operons.tsv para la pertenencia "
                "operón→gen.")

    # 4. Anotación de genes (EC, accesión, locus_tag); todos los genes del
    #    genoma, no solo los genes de operones, para la fuente global.
    gene_info: dict[str, dict[str, str]] = {}
    for row in read_tsv(paths.genes):
        gene_id = first(row, "gene_id", "id", "protein_id")
        if not gene_id:
            continue
        gene_info[gene_id] = {
            "gene_name": first(row, "gene_name", "name") or gene_id,
            "locus_tag": first(row, "locus_tag", "bnumber"),
            "ec": first(row, "ec", "ec_number"),
            "acc": first(row, "acc", "uniprot", "uniprot_acc"),
            "product": first(row, "product", "description"),
            "status": first(row, "status"),
            "confidence": first(row, "confidence"),
        }
        stats["genes_annotated"] += 1
        if gene_info[gene_id]["ec"]:
            stats["genes_with_ec"] += 1
        if gene_info[gene_id]["acc"]:
            stats["genes_with_acc"] += 1
        node = graph.add_node(
            f"gene:{gene_id}", "gene", gene_info[gene_id]["gene_name"],
            "genes.tsv", gene_name=gene_info[gene_id]["gene_name"])
        for key in ("gene_name", "locus_tag", "ec", "acc", "product"):
            if gene_info[gene_id].get(key):
                node_value = graph.nodes[node].details
                node_value.setdefault(key, gene_info[gene_id][key])
    if not gene_info:
        warnings.append(
            "Sin genes.tsv: no se pueden mapear EC ni nombres de gen; "
            "solo se detectarán ciclos transcripcionales/autoregulación.")

    # 5. Reuso de salidas ya calculadas; si faltan, Rhea crudo y tablas de
    #    transporte internas. El reuso evita recalcular lo ya hecho.
    reuse_metabolic = bool(use_rhea and paths.metabolic_edges.exists())
    reuse_transport = bool(include_transport and paths.transport_edges.exists())
    stats["metabolic_edges_source"] = (
        "reused" if reuse_metabolic else "computed")
    if not include_transport:
        stats["transport_edges_source"] = "not_checked"
    else:
        stats["transport_edges_source"] = (
            "reused" if reuse_transport else "computed")
    catalog = RheaCatalog()
    # El catálogo Rhea crudo solo se necesita para el metabolismo no
    # reutilizado o para el transporte de respaldo (reacciones TRANSPORT).
    need_rhea = use_rhea and (
        not reuse_metabolic
        or (include_transport and not reuse_transport))
    if need_rhea:
        catalog = load_rhea_catalog(
            paths,
            (info["ec"] for info in gene_info.values()),
            (info["acc"] for info in gene_info.values()))
        stats["rhea2ec_rows"] = catalog.stats.get("rhea2ec_rows", 0)
        stats["rhea_participant_rows"] = catalog.stats.get(
            "participant_rows", 0)
        stats["rhea_relevant_masters"] = catalog.stats.get(
            "relevant_masters", 0)
        stats["rhea_ec_mapped"] = catalog.stats.get("ec_with_rhea", 0)
        stats["rhea_acc_mapped"] = catalog.stats.get("acc_with_rhea", 0)
    transport = TransportSupport()
    if include_transport and not reuse_transport:
        transport = load_transport_support(paths, paths.genome,
                                           catalog.names)
        graph.transport_support = transport.metabolites
        graph.transport_checked = transport.checked
        stats["transport_checked"] = transport.checked
        stats["transport_tables"] = transport.stats.get("tables", 0)
        stats["transport_rows"] = transport.stats.get("rows", 0)
        stats["transport_supported_index"] = transport.stats.get(
            "supported", 0)
        stats["transport_by_table"] = transport.stats.get("by_table", [])
    elif reuse_transport:
        graph.transport_checked = True

    # 6. Gen -> reacción -> metabolito: reuso de metabolic_edges o respaldo
    #    con el catálogo Rhea interno.
    reaction_links, link_stats = _reaction_links(paths, max_products)
    stats.update(link_stats)
    if reuse_metabolic:
        metabolic_rows = load_metabolic_edges(
            paths.metabolic_edges, paths.genome)
        stats["metabolic_edges_rows"] = len(metabolic_rows)
        stats["metabolic_edges_path"] = str(paths.metabolic_edges)
        apply_metabolic_edges_reused(
            graph, metabolic_rows, gene_info, reaction_links, stats,
            max_products)
    else:
        _apply_computed_metabolic_edges(
            graph, paths, gene_info, catalog, reaction_links, stats,
            max_products)
    stats["rhea_products"] = sum(
        len(values) for values in graph.reaction_products.values())
    stats["rhea_substrates"] = sum(
        len(values) for values in graph.reaction_substrates.values())
    stats["global_producer_metabolites"] = len(graph.metabolite_producers)
    for key, entries in list(graph.metabolite_producers.items()):
        seen: set[tuple[str, str]] = set()
        unique: list[dict[str, Any]] = []
        for entry in entries:
            signature = (text(entry.get("gene_id")),
                         text(entry.get("reaction")))
            if signature in seen:
                continue
            seen.add(signature)
            unique.append(entry)
        graph.metabolite_producers[key] = unique

    # 7. Metabolito/condición/importe -> TF desde el consenso de efectores.
    status_counter: dict[str, int] = defaultdict(int)
    for row in read_tsv(paths.effector_edges):
        stats["effector_rows"] += 1
        tf = first(row, "tf", "regulator")
        effector = first(row, "effector", "metabolite")
        if not tf or not effector:
            continue
        status = first(row, "status").casefold() or "unknown"
        status_counter[status] += 1
        if status in {"no_data", "not_checked"}:
            continue
        effector_type = first(row, "effector_type", "type").casefold()
        if "protein" in effector_type:
            stats["effector_protein_skipped"] += 1
            continue
        is_condition = ("condition" in effector_type
                        or "environment" in effector_type)
        is_import = ("import" in effector_type
                     or "transport" in effector_type)
        if is_import:
            effector_node = graph.add_metabolite(effector)
            edge_type = "metabolite_tf"
            mechanism = "import_sensing"
            stats["effector_import"] += 1
        elif is_condition:
            effector_node = graph.add_condition(effector)
            edge_type = "condition_tf"
            mechanism = "environment_sensing"
            stats["effector_condition"] += 1
        else:
            effector_node = graph.add_metabolite(effector)
            edge_type = "metabolite_tf"
            mechanism = "effector_binding"
        tf_node = graph.add_tf(tf)
        sign = first(row, "sign")
        conflict = first(row, "conflict").casefold() in {"yes", "true", "1"}
        edge_status = "conflict" if conflict else (status or "unknown")
        claim = first(row, "claim_level") or _claim_from_status(status)
        graph.add_edge(
            effector_node, tf_node, edge_type, sign=sign,
            status=edge_status, claim_level=claim,
            confidence=first(row, "confidence") or "low",
            condition=first(row, "condition"),
            source_ref="tf_effector_edges.tsv",
            evidence=first(row, "evidence", "sources", "source"),
            citation=first(row, "pmid"),
            mechanism=mechanism)
        stats["effector_used"] += 1
    stats["effector_statuses"] = dict(sorted(status_counter.items()))

    # 8. Gen -> TF: solo para genes que codifican un TF ya presente.
    for node_id, node in list(graph.nodes.items()):
        if node.type != "gene":
            continue
        tf_node = graph.find_tf(node.label or node.details.get("gene_name"))
        if not tf_node:
            continue
        graph.add_edge(
            node_id, tf_node, "gene_tf", sign="+", status="annotation",
            claim_level="structural", confidence="medium",
            source_ref="genes.tsv",
            evidence=f"gene={node.label} codifica TF={graph.label(tf_node)}",
            mechanism="encoding")
        stats["gene_tf_edges"] += 1

    # 9. Transporte/importe: environment -> metabolito solo con evidencia.
    #    Si existe transport_edges.tsv se reutiliza y solo un importe
    #    reviewed+import crea la arista; los demás estados son diagnóstico.
    if include_transport:
        if reuse_transport:
            transport_rows = load_transport_edges(
                paths.transport_edges, paths.genome)
            stats["transport_rows"] = len(transport_rows)
            stats["transport_tables"] = 1
            stats["transport_edges_path"] = str(paths.transport_edges)
            stats["transport_by_table"] = [{
                "path": str(paths.transport_edges),
                "rows": len(transport_rows),
                "used": sum(
                    1 for row in transport_rows
                    if row.get("status") == "transport_reviewed"
                    and row.get("direction") == "import"),
            }]
            add_transport_edges_reused(
                graph, transport_rows, stats,
                int(options.get("max_transport_edges", 2000)))
        else:
            _add_transport_edges(
                graph, stats,
                int(options.get("max_transport_edges", 2000)))

    _finalize_graph_stats(graph, stats)

    if not paths.regulon.exists():
        warnings.append("Sin regulon.json: no hay aristas TF→operón.")
    elif not stats.get("regulon_edges"):
        warnings.append(
            "regulon.json existe pero no aportó aristas TF→operón válidas.")
    if not paths.sigma.exists():
        warnings.append(
            "Sin sigma_promoters.tsv: los operones no tendrán apoyo de "
            "promotor; no se inventa un sigma.")
    elif not stats.get("sigma_rows"):
        warnings.append(
            "sigma_promoters.tsv existe pero no aportó filas de operón.")
    if not paths.effector_edges.exists():
        warnings.append(
            "Sin out/effector_consensus/<genoma>/tf_effector_edges.tsv: no "
            "hay cierre metabolito→TF; solo se detectarán ciclos "
            "transcripcionales y autoregulación.")
    elif not stats.get("effector_used"):
        warnings.append(
            "tf_effector_edges.tsv existe pero no aportó aristas "
            "metabolito/condición→TF utilizables.")
    if stats["metabolic_edges_source"] == "computed":
        if not (paths.rhea_participants.exists() and paths.rhea2ec.exists()):
            warnings.append(
                "Sin rhea_participants.tsv/rhea2ec.tsv: reacción→metabolito "
                "solo puede venir de rutas/targets; no se puede demostrar qué "
                "productos genera una EC ni si consume el efector.")
        elif not stats.get("rhea_relevant_masters"):
            warnings.append(
                "rhea_participants.tsv no cubrió ninguna EC/acc del genoma; "
                "reacción→metabolito queda limitado a rutas/targets.")
    if include_transport and stats["transport_edges_source"] == "computed" \
            and not transport.checked:
        warnings.append(
            "Sin tablas de transporte/import (transport*.tsv, "
            "transport_rhea): el estado de transporte queda not_checked; no "
            "se inventa un importe.")
    if not (paths.curated_pathways.exists() or paths.target_tables) \
            and not stats.get("reaction_metabolite_edges"):
        warnings.append(
            "Sin rutas curadas, target tables ni productos Rhea: no hay "
            "aristas reacción→metabolito; los ciclos metabólicos quedarán "
            "incompletos.")
    return graph, stats, warnings


def _add_transport_edges(graph: Graph, stats: dict[str, Any],
                         max_edges: int) -> None:
    """Añade ``environment -> metabolite`` solo para efectores con evidencia."""
    effector_keys = sorted({
        graph.metabolite_key(edge.source)
        for edge in graph.edges if edge.type == "metabolite_tf"
    } - {""})
    if not effector_keys:
        return
    env_node = ""
    added = 0
    for key in effector_keys:
        node_id = graph.find_metabolite(key)
        if not node_id:
            continue
        support = graph.transport_support.get(key) or {}
        local = graph.local_transport.get(key, [])
        status = "not_checked"
        if local:
            status = "transport_local"
        elif support:
            status = "transport_reaction_only"
            if support.get("status") == "transport_reviewed":
                status = "transport_reviewed"
        elif not graph.transport_checked:
            status = "not_checked"
        if support.get("negative") and not local:
            status = "no_transport"
        graph.transport_status[key] = status
        if status in {"no_transport", "not_checked"}:
            graph.nodes[node_id].details["transport_status"] = status
            continue
        if added >= max_edges:
            continue
        if not env_node:
            env_node = graph.add_node(
                "environment", "environment", "environment",
                "transport")
        rheas = sorted(set(support.get("rhea", []))
                       | {rhea for entry in local
                          for rhea in entry.get("rhea", [])})
        genes = [entry.get("gene", "") for entry in local]
        sources = sorted(set(support.get("sources", []))
                         | {entry.get("source", "") for entry in local})
        graph.add_edge(
            env_node, node_id, "transport_metabolite", sign="+",
            status=("curated_reference" if local else "structural"),
            claim_level=("candidate" if local else "structural"),
            confidence=("medium" if local else "low"),
            source_ref=_join_unique(sources),
            evidence=(f"transport_rhea={','.join(rheas)};"
                      f"genes={_join_unique(genes)};"
                      f"status={status};"
                      f"chebi={','.join(support.get('chebi', []))}"),
            mechanism="transport")
        graph.nodes[node_id].details["transport_status"] = status
        graph.nodes[node_id].details["transport_rhea"] = rheas
        stats["transport_edges"] += 1
        stats["transport_supported_metabolites"] += 1
        added += 1
    for key, status in graph.transport_status.items():
        node_id = graph.find_metabolite(key)
        if node_id and "transport_status" not in graph.nodes[node_id].details:
            graph.nodes[node_id].details["transport_status"] = status


def _count(values: Iterable[Any]) -> dict[Any, int]:
    counts: dict[Any, int] = {}
    for value in values:
        counts[value] = counts.get(value, 0) + 1
    return counts


# ---------------------------------------------------------------------------
# Utilidades de ciclos
# ---------------------------------------------------------------------------
def _sign_product(edges: Sequence[Edge]) -> tuple[str, list[str]]:
    """Producto de signos; conserva cada arista no firmada como faltante."""
    missing: list[str] = []
    negatives = 0
    for edge in edges:
        if edge.conflict or edge.status == "conflict":
            missing.append(f"conflicto:{edge.type}:{edge.source}->{edge.target}")
        elif edge.sign not in {"+", "-"}:
            missing.append(f"signo:{edge.type}:{edge.source}->{edge.target}")
        elif edge.sign == "-":
            negatives += 1
    if missing:
        return "unknown", missing
    return ("-" if negatives % 2 else "+"), missing


def _aggregate_claim(edges: Sequence[Edge]) -> str:
    """Claim del ciclo a partir de sus aristas regulatorias."""
    regulatory = [edge for edge in edges
                  if edge.type in {"tf_operon", "metabolite_tf",
                                   "condition_tf"}]
    if not regulatory:
        return "structural"
    levels = [normalize_claim(edge.claim_level) for edge in regulatory]
    strong = {"documented", "curated_reference"}
    if all(level in strong for level in levels):
        return "documented"
    if any(level in strong for level in levels):
        return "mixed"
    if all(level == "motif" for level in levels):
        return "motif"
    if any(level == "motif" for level in levels):
        return "mixed"
    if any(level == "ortholog_candidate" for level in levels):
        return "ortholog_candidate"
    if any(level in {"context_candidate", "candidate"} for level in levels):
        return "candidate"
    if all(level == "unknown" for level in levels):
        return "unknown"
    return "structural"


def _cycle_id(prefix: str, tf_label: str, edges: Sequence[Edge]) -> str:
    keys = tuple(sorted((edge.source, edge.target, edge.type)
                        for edge in edges))
    digest = hashlib.sha1(repr(keys).encode("utf-8")).hexdigest()[:10]
    slug = re.sub(r"[^A-Za-z0-9_.-]+", "_", text(tf_label))[:40] or "cycle"
    return f"{prefix}:{slug}:{digest}"


def _labels(graph: Graph, node_ids: Iterable[str]) -> str:
    return _join_unique(graph.label(node_id) for node_id in node_ids)


def _conditions(graph: Graph, edges: Sequence[Edge],
                node_ids: Iterable[str]) -> str:
    values = [edge.condition for edge in edges]
    values.extend(graph.label(node_id) for node_id in node_ids
                  if graph.node_type(node_id) == "condition")
    return _join_unique((value for value in values if value), ";")


def _edge_text(edges: Sequence[Edge], gap_after: int | None = None) -> str:
    parts = [f"{edge.source}→{edge.target}({edge.type},{edge.sign})"
             for edge in edges]
    if gap_after is None:
        return " | ".join(parts)
    return " | ".join(parts[:gap_after] + ["?"] + parts[gap_after:])


def _nodes_text(graph: Graph, nodes: Sequence[str],
                gap_after: int | None = None) -> str:
    parts = [node_id for node_id in nodes]
    if gap_after is None:
        if parts:
            parts = parts + [parts[0]]
        return " → ".join(parts)
    return " → ".join(parts[:gap_after] + ["⇢ ? ⇢"] + parts[gap_after:])


def _closed_nodes_text(graph: Graph, nodes: Sequence[str]) -> str:
    return _nodes_text(graph, nodes)


# ---------------------------------------------------------------------------
# Enumeración de ciclos simples
# ---------------------------------------------------------------------------
def _canonical_cycle_key(edges: Sequence[Edge]) -> tuple[tuple[str, str, str],
                                                         ...]:
    keys = tuple((edge.source, edge.target, edge.type) for edge in edges)
    rotations = [keys[index:] + keys[:index] for index in range(len(keys))]
    return min(rotations)


def _can_reach_tf(graph: Graph) -> dict[str, bool]:
    """Nodos que pueden alcanzar algún TF (poda de caminos sin cierre)."""
    reverse: dict[str, list[str]] = defaultdict(list)
    for edge in graph.edges:
        reverse[edge.target].append(edge.source)
    reachable: set[str] = set()
    stack = [node_id for node_id, node in graph.nodes.items()
             if node.type == "tf"]
    reachable.update(stack)
    while stack:
        node_id = stack.pop()
        for source in reverse.get(node_id, []):
            if source not in reachable:
                reachable.add(source)
                stack.append(source)
    return {node_id: node_id in reachable for node_id in graph.nodes}


def find_simple_cycles(graph: Graph, *, max_depth: int = 8,
                       max_cycles: int = 500,
                       max_steps: int = 250_000) -> tuple[
                           list[tuple[tuple[str, ...], tuple[Edge, ...]]],
                           dict[str, Any]]:
    """Enumera ciclos simples que empiezan y terminan en un TF."""
    starts = sorted(node_id for node_id, node in graph.nodes.items()
                    if node.type == "tf")
    reachable = _can_reach_tf(graph)
    cycles: list[tuple[tuple[str, ...], tuple[Edge, ...]]] = []
    seen: set[tuple[tuple[str, str, str], ...]] = set()
    steps = 0
    truncated = False

    for start in starts:
        path: list[str] = [start]
        path_edges: list[Edge] = []
        visited: set[str] = {start}

        def dfs(node_id: str) -> None:
            nonlocal steps, truncated
            if truncated or len(cycles) >= max_cycles:
                return
            for edge in graph.adj.get(node_id, []):
                steps += 1
                if steps > max_steps:
                    truncated = True
                    return
                nxt = edge.target
                if nxt == start:
                    if len(path_edges) < 2:
                        continue
                    if len(path_edges) + 1 > max_depth:
                        continue
                    cycle_edges = tuple(path_edges + [edge])
                    key = _canonical_cycle_key(cycle_edges)
                    if key not in seen:
                        seen.add(key)
                        cycles.append((tuple(path), cycle_edges))
                    if len(cycles) >= max_cycles:
                        truncated = True
                        return
                elif (nxt not in visited and len(path_edges) < max_depth
                      and reachable.get(nxt, False)):
                    visited.add(nxt)
                    path.append(nxt)
                    path_edges.append(edge)
                    dfs(nxt)
                    path_edges.pop()
                    path.pop()
                    visited.remove(nxt)
                    if truncated:
                        return

        dfs(start)
        if truncated:
            break
    return cycles, {
        "n_starts": len(starts),
        "steps": steps,
        "truncated": truncated,
        "max_depth": max_depth,
        "max_cycles": max_cycles,
    }


def classify_cycle(graph: Graph, nodes: Sequence[str],
                   edges: Sequence[Edge]) -> Cycle:
    """Clasifica un ciclo cerrado y conserva signos/faltantes.

    El tipo distingue el mecanismo del sensado:

    * ``feedback_metabolic``: el efector se produce en el lazo.
    * ``sensing_transport``: el efector entra por transporte/importe.
    * ``sensing_environment``: el TF sense una condición declarada.
    * ``redox_sensing``: la condición/efector es redox.
    * ``feedback_regulatory``: ciclo cerrado solo regulatorio.
    * ``incomplete``: lazo sin mecanismo identificable.

    Un signo ``unknown`` no cambia el mecanismo: queda en ``sign_product`` y
    en ``missing``; ``status=incomplete`` conserva el faltante.
    """
    tf_nodes = [node_id for node_id in nodes
                if graph.node_type(node_id) == "tf"]
    tf_operon_edges = [edge for edge in edges if edge.type == "tf_operon"]
    gene_tf_edges = [edge for edge in edges if edge.type == "gene_tf"]
    has_metabolic_step = any(
        edge.type in {"metabolite_tf", "condition_tf", "reaction_metabolite"}
        for edge in edges)
    has_condition = any(edge.type == "condition_tf" for edge in edges)
    has_transport = any(edge.type == "transport_metabolite"
                        for edge in edges)
    has_reaction_metabolite = any(edge.type == "reaction_metabolite"
                                  for edge in edges)
    metabolite_nodes = [node_id for node_id in nodes
                        if graph.node_type(node_id) == "metabolite"]
    metabolite_transport = any(
        graph.transport_status.get(graph.metabolite_key(node_id), "")
        in {"transport_reaction_only", "transport_reviewed",
            "transport_local"}
        for node_id in metabolite_nodes)
    redox = _is_redox(
        *(graph.label(node_id) for node_id in nodes
          if graph.node_type(node_id) in {"condition", "metabolite"}),
        *(edge.condition for edge in edges))
    is_autoregulation = (
        len(set(tf_nodes)) == 1
        and bool(tf_operon_edges)
        and not has_metabolic_step
        and any(edge.target == tf_nodes[0]
                and any(other.type == "operon_gene"
                        and other.target == edge.source for other in edges)
                for edge in gene_tf_edges)
    )
    sign_product, missing = _sign_product(edges)
    if is_autoregulation:
        cycle_type = "autoregulation"
    elif has_condition:
        cycle_type = "redox_sensing" if redox else "sensing_environment"
    elif has_transport:
        cycle_type = "sensing_transport"
    elif has_reaction_metabolite:
        cycle_type = "feedback_metabolic"
    elif has_metabolite_tf(edges):
        cycle_type = ("sensing_transport" if metabolite_transport
                      else "feedback_metabolic")
    else:
        cycle_type = "feedback_regulatory"
    structural_missing = [m for m in missing
                          if not m.startswith(("conflicto:", "signo:"))]
    status = "incomplete" if structural_missing else "topological_candidate"
    tf_label = _labels(graph, tf_nodes)
    return Cycle(
        cycle_id=_cycle_id("rc", tf_label, edges),
        cycle_type=cycle_type,
        nodes=tuple(nodes),
        edges=tuple(edges),
        sign_product=sign_product,
        tf=tf_label,
        operon=_labels(graph, (node_id for node_id in nodes
                               if graph.node_type(node_id) == "operon")),
        enzyme=_labels(graph, (node_id for node_id in nodes
                               if graph.node_type(node_id) == "reaction")),
        metabolite=_labels(graph, metabolite_nodes),
        condition=_conditions(graph, edges, nodes),
        missing=tuple(missing),
        claim_level=_aggregate_claim(edges),
        status=status,
        nodes_text=_closed_nodes_text(graph, nodes),
        edges_text=_edge_text(edges),
    )


def has_metabolite_tf(edges: Sequence[Edge]) -> bool:
    """¿El ciclo contiene una arista metabolito→TF?"""
    return any(edge.type == "metabolite_tf" for edge in edges)


# ---------------------------------------------------------------------------
# Feed-forward: motivo de dos brazos, no ciclo simple
# ---------------------------------------------------------------------------
def find_feed_forward(graph: Graph, *, max_count: int = 100) -> tuple[
        list[Cycle], dict[str, Any]]:
    """Detecta motivos feed-forward TF→operón1→TF2 y TF→operón2/TF2→operón2."""
    if max_count <= 0:
        return [], {"truncated": False, "coherence": {}}
    targets_by_tf: dict[str, list[Edge]] = defaultdict(list)
    genes_by_operon: dict[str, list[Edge]] = defaultdict(list)
    tfs_by_gene: dict[str, list[Edge]] = defaultdict(list)
    for edge in graph.edges:
        if edge.type == "tf_operon":
            targets_by_tf[edge.source].append(edge)
        elif edge.type == "operon_gene":
            genes_by_operon[edge.source].append(edge)
        elif edge.type == "gene_tf":
            tfs_by_gene[edge.source].append(edge)

    cycles: list[Cycle] = []
    seen: set[tuple[tuple[str, str, str], ...]] = set()
    coherence_counts: dict[str, int] = defaultdict(int)
    truncated = False
    for tf_a in sorted(targets_by_tf):
        targets_a = targets_by_tf[tf_a]
        target_operons_a = {edge.target: edge for edge in targets_a}
        for direct_a1 in targets_a:
            operon1 = direct_a1.target
            for operon_gene in genes_by_operon.get(operon1, []):
                gene = operon_gene.target
                for gene_tf in tfs_by_gene.get(gene, []):
                    tf_b = gene_tf.target
                    if tf_b == tf_a:
                        continue
                    for direct_b2 in targets_by_tf.get(tf_b, []):
                        operon2 = direct_b2.target
                        if operon2 == operon1:
                            continue
                        direct_a2 = target_operons_a.get(operon2)
                        if direct_a2 is None:
                            continue
                        edges = (direct_a1, operon_gene, gene_tf, direct_b2,
                                 direct_a2)
                        key = tuple(sorted((edge.source, edge.target,
                                            edge.type) for edge in edges))
                        if key in seen:
                            continue
                        seen.add(key)
                        sign_product, missing = _sign_product(edges)
                        direct_sign = direct_a2.sign
                        indirect_sign, _ = _sign_product(
                            (direct_a1, operon_gene, gene_tf, direct_b2))
                        if (direct_sign in {"+", "-"}
                                and indirect_sign in {"+", "-"}):
                            coherence = ("coherent" if direct_sign == indirect_sign
                                         else "incoherent")
                        else:
                            coherence = "unknown"
                        coherence_counts[coherence] += 1
                        nodes = (tf_a, operon1, gene, tf_b, operon2)
                        tf_label = _join_unique(
                            (graph.label(tf_a), graph.label(tf_b)), ";")
                        cycles.append(Cycle(
                            cycle_id=_cycle_id("ff", tf_label, edges),
                            cycle_type="feed_forward",
                            nodes=nodes,
                            edges=edges,
                            sign_product=sign_product,
                            tf=tf_label,
                            operon=_join_unique(
                                (graph.label(operon1),
                                 graph.label(operon2)), ";"),
                            enzyme="",
                            metabolite="",
                            condition=_conditions(graph, edges, nodes),
                            missing=tuple(missing),
                            claim_level=_aggregate_claim(edges),
                            status=("incomplete" if any(
                                not m.startswith(("conflicto:", "signo:"))
                                for m in missing) else "topological_candidate"),
                            nodes_text=(" → ".join(nodes)),
                            edges_text=_edge_text(edges),
                            coherence=coherence,
                        ))
                        if len(cycles) >= max_count:
                            truncated = True
                            break
                    if truncated:
                        break
                if truncated:
                    break
            if truncated:
                break
        if truncated:
            break
    return cycles, {
        "truncated": truncated,
        "coherence": dict(sorted(coherence_counts.items())),
        "max_feed_forward": max_count,
    }


# ---------------------------------------------------------------------------
# Ciclos incompletos: enlaces que faltan
# ---------------------------------------------------------------------------
def _incomplete_cycle(
        graph: Graph, *, tf_id: str, operon_id: str, metabolite_id: str,
        partial_edges: Sequence[Edge], nodes: Sequence[str], gap_node: int,
        gap_edge: int, missing: Sequence[str], enzyme: str,
        claim_edges: Sequence[Edge], cycle_type: str = "incomplete") -> Cycle:
    tf_label = graph.label(tf_id)
    return Cycle(
        cycle_id=_cycle_id("inc", tf_label, partial_edges),
        cycle_type=cycle_type,
        nodes=tuple(nodes),
        edges=tuple(partial_edges),
        sign_product="unknown",
        tf=tf_label,
        operon=graph.label(operon_id) if operon_id else "",
        enzyme=enzyme,
        metabolite=(graph.label(metabolite_id) if metabolite_id else ""),
        condition=_conditions(graph, partial_edges, nodes),
        missing=tuple(missing),
        claim_level=_aggregate_claim(claim_edges),
        status="incomplete",
        nodes_text=_nodes_text(graph, nodes, gap_node),
        edges_text=_edge_text(partial_edges, gap_edge),
    )


def _producer_text(entries: Sequence[Mapping[str, Any]]) -> str:
    parts: list[str] = []
    seen: set[str] = set()
    for entry in entries:
        gene = text(entry.get("gene"))
        reaction = text(entry.get("reaction"))
        kind = "transport" if entry.get("transport") else "metabolic"
        piece = f"{gene} ({reaction or 'sin EC'}, {kind})"
        if piece not in seen:
            seen.add(piece)
            parts.append(piece)
    return "; ".join(parts)


def _role_text(values: Iterable[str], limit: int = 6) -> str:
    values = list(dict.fromkeys(value for value in values if text(value)))
    if not values:
        return "sin datos Rhea"
    shown = values[:limit]
    extra = "" if len(values) <= limit else f" (+{len(values) - limit})"
    return ", ".join(shown) + extra


def _reaction_missing_detail(graph: Graph, reaction_label: str,
                             gene_label: str, metabolite_label: str,
                             metabolite_key: str,
                             transport_status: str) -> tuple[str, str]:
    """Devuelve (detalle, tipo de ciclo) para una reacción que no produce."""
    products = graph.reaction_products.get(reaction_label, ())
    substrates = graph.reaction_substrates.get(reaction_label, ())
    consumes = metabolite_key in graph.reaction_substrate_keys.get(
        reaction_label, frozenset())
    producers = graph.metabolite_producers.get(metabolite_key, [])
    local_transport = [entry for entry in producers
                       if entry.get("transport")]
    metabolic = [entry for entry in producers if not entry.get("transport")]
    why: list[str] = []
    if consumes:
        why.append(f"consume {metabolite_label} como sustrato (no lo produce)")
    why.append(f"productos={_role_text(products)}")
    why.append(f"sustratos={_role_text(substrates)}")
    if local_transport:
        why.append(f"transportado por {_producer_text(local_transport)}")
        if metabolic:
            why.append("otros_productores_metabolicos="
                       f"{_producer_text(metabolic)}")
    elif metabolic:
        why.append(f"productor global={_producer_text(metabolic)}")
    why.append(f"transporte={transport_status}")
    detail = (f"reaction->metabolite:{reaction_label} ({gene_label}) no "
              f"produce {metabolite_label}: " + "; ".join(why))
    if local_transport:
        cycle_type = "sensing_transport"
    elif metabolic:
        cycle_type = "incomplete"
    elif transport_status in {"transport_reaction_only",
                              "transport_reviewed", "transport_local"}:
        cycle_type = "sensing_transport"
    else:
        cycle_type = "incomplete"
    return detail, cycle_type


def _ordered_gene_edges(edges: Sequence[Edge]) -> list[Edge]:
    """Ordena ``operon→gene`` por ``position=`` cuando el artefacto la trae.

    ``regulatory_network`` publica la posición del gen en la evidencia y sus
    filas pueden venir ordenadas por id de gen. Para conservar el gen líder
    del operón (p. ej. ``araB`` en ``araBAD``) se usa esa posición solo si
    está presente; el grafo interno conserva el orden de su TSV.
    """
    positions: list[int | None] = []
    for edge in edges:
        match = _POSITION_RE.search(edge.evidence or "")
        positions.append(int(match.group(1)) if match else None)
    if not any(position is not None for position in positions):
        return list(edges)
    return [
        edge for edge, _ in sorted(
            zip(edges, positions),
            key=lambda pair: (
                pair[1] if pair[1] is not None else 10 ** 9,
                pair[0].target))
    ]


def find_incomplete(graph: Graph, *, max_count: int = 200,
                    include_condition_sensing: bool = True) -> tuple[
                        list[Cycle], dict[str, Any]]:
    """Detecta lazos que no cierran por falta de gen/reacción/metabolito.

    Solo se emiten cuando existe un efector conocido (metabolito→TF o
    condición→TF) y un operón regulado por ese TF. No se inventa un efector
    para llenar el lazo.

    La decisión "¿algún gen produce el efector?" ya no se limita al operón
    diana: se consulta la fuente global (cualquier gen del genoma con
    EC/Rhea). Si el productor está fuera del operón, se conserva el lazo como
    incompleto y se explica exactamente por qué la reacción local no produce
    el metabolito.
    """
    if max_count <= 0:
        return [], {"truncated": False}
    effector_edges = [edge for edge in graph.edges
                      if edge.type == "metabolite_tf"]
    condition_edges = [edge for edge in graph.edges
                       if edge.type == "condition_tf"]
    tf_operon: dict[str, list[Edge]] = defaultdict(list)
    operon_genes: dict[str, list[Edge]] = defaultdict(list)
    gene_reactions: dict[str, list[Edge]] = defaultdict(list)
    reaction_mets: dict[str, list[Edge]] = defaultdict(list)
    for edge in graph.edges:
        if edge.type == "tf_operon":
            tf_operon[edge.source].append(edge)
        elif edge.type == "operon_gene":
            operon_genes[edge.source].append(edge)
        elif edge.type == "gene_reaction":
            gene_reactions[edge.source].append(edge)
        elif edge.type == "reaction_metabolite":
            reaction_mets[edge.source].append(edge)

    # Metabolito -> TF conocidos que ya pueden cerrarse vía algún operón del
    # TF. Si el efector se produce en algún operón regulado, no se emiten
    # incompletos por los demás operones: el lazo existe en otro sitio.
    produced_by_tf: dict[str, set[str]] = defaultdict(set)
    for tf_id, tf_edges in tf_operon.items():
        for tf_edge in tf_edges:
            for gene_edge in operon_genes.get(tf_edge.target, []):
                for gene_reaction in gene_reactions.get(gene_edge.target, []):
                    reaction = gene_reaction.target
                    for reaction_met in reaction_mets.get(reaction, []):
                        produced_by_tf[tf_id].add(
                            graph.metabolite_key(reaction_met.target))

    out: list[Cycle] = []
    seen: set[tuple[str, str]] = set()
    truncated = False

    for effector in sorted(effector_edges,
                           key=lambda edge: (edge.target, edge.source)):
        metabolite_id = effector.source
        tf_id = effector.target
        metabolite_key = graph.metabolite_key(metabolite_id)
        if not metabolite_key:
            continue
        if metabolite_key in produced_by_tf.get(tf_id, set()):
            continue
        key = (tf_id, metabolite_key)
        if key in seen:
            continue
        seen.add(key)

        # Un representante por TF/efector: el operón con el enlace más
        # informativo (reacción conocida > gen > operón sin genes).
        candidates: list[dict[str, Any]] = []
        for tf_edge in sorted(tf_operon.get(tf_id, []),
                              key=lambda edge: edge.target):
            operon_id = tf_edge.target
            gene_edges = _ordered_gene_edges(
                operon_genes.get(operon_id, []))
            if not gene_edges:
                candidates.append({
                    "priority": 2,
                    "tf_edge": tf_edge,
                    "operon_id": operon_id,
                    "partial": (tf_edge, effector),
                    "nodes": (tf_id, operon_id, metabolite_id, tf_id),
                    "gap_node": 2,
                    "gap_edge": 1,
                    "missing": ("operon->gene:el operón no tiene genes "
                                "anotados"),
                    "enzyme": "",
                    "cycle_type": "incomplete",
                })
                continue
            with_reaction = [edge for edge in gene_edges
                             if gene_reactions.get(edge.target)]
            if not with_reaction:
                gene_edge = gene_edges[0]
                gene_label = graph.label(gene_edge.target)
                candidates.append({
                    "priority": 1,
                    "tf_edge": tf_edge,
                    "operon_id": operon_id,
                    "partial": (tf_edge, gene_edge, effector),
                    "nodes": (tf_id, operon_id, gene_edge.target,
                              metabolite_id, tf_id),
                    "gap_node": 3,
                    "gap_edge": 2,
                    "missing": (f"gene->reaction:{gene_label} no tiene EC "
                                f"o reacción mapeada"),
                    "enzyme": gene_label,
                    "cycle_type": "incomplete",
                })
                continue
            gene_edge = with_reaction[0]
            gene_reaction = gene_reactions[gene_edge.target][0]
            reaction_label = graph.label(gene_reaction.target)
            gene_label = graph.label(gene_edge.target)
            transport_status = graph.transport_status.get(
                metabolite_key, "not_checked")
            detail, cycle_type = _reaction_missing_detail(
                graph, reaction_label, gene_label,
                graph.label(metabolite_id), metabolite_key,
                transport_status)
            missing_items = [detail]
            producers = graph.metabolite_producers.get(metabolite_key, [])
            metabolic = [entry for entry in producers
                         if not entry.get("transport")]
            if cycle_type == "incomplete" and metabolic:
                missing_items.append(
                    f"global_source:{_producer_text(metabolic)} produce "
                    f"{graph.label(metabolite_id)} fuera del operón "
                    f"{graph.label(operon_id)}; el lazo no se cierra en este "
                    f"operón")
            if cycle_type == "sensing_transport":
                missing_items.append(
                    f"transporte:{graph.label(metabolite_id)} "
                    f"{transport_status}; el efector entra desde environment, "
                    f"no se biosintetiza en el operón")
            elif transport_status == "not_checked":
                missing_items.append(
                    f"transporte:not_checked:no hay tabla de transporte/"
                    f"import para {graph.label(metabolite_id)}")
            # Genes alternativos del mismo operón: explican por qué se eligió
            # esta reacción y si otro gen consume el efector.
            other_notes: list[str] = []
            for other_gene in gene_edges:
                if other_gene.target == gene_edge.target:
                    continue
                other_reactions = gene_reactions.get(other_gene.target, [])
                if not other_reactions:
                    continue
                other_label = graph.label(other_reactions[0].target)
                other_products = graph.reaction_products.get(other_label, ())
                other_substrates = graph.reaction_substrates.get(
                    other_label, ())
                role = "productor" if metabolite_key in {
                    normalize_metabolite(value)
                    for value in other_products} else (
                    "consume" if metabolite_key in {
                        normalize_metabolite(value)
                        for value in other_substrates} else "otro")
                other_notes.append(
                    f"{graph.label(other_gene.target)} ({other_label}) "
                    f"{role}")
            if other_notes:
                missing_items.append(
                    "otros_genes_operon:" + "; ".join(
                        dict.fromkeys(other_notes)))
            candidates.append({
                "priority": 0,
                "tf_edge": tf_edge,
                "operon_id": operon_id,
                "partial": (tf_edge, gene_edge, gene_reaction, effector),
                "nodes": (tf_id, operon_id, gene_edge.target,
                          gene_reaction.target, metabolite_id, tf_id),
                "gap_node": 4,
                "gap_edge": 3,
                "missing": tuple(missing_items),
                "enzyme": reaction_label,
                "cycle_type": cycle_type,
            })
        if not candidates:
            continue
        best = sorted(candidates, key=lambda item: item["priority"])[0]
        out.append(_incomplete_cycle(
            graph, tf_id=tf_id, operon_id=best["operon_id"],
            metabolite_id=metabolite_id,
            partial_edges=best["partial"], nodes=best["nodes"],
            gap_node=best["gap_node"], gap_edge=best["gap_edge"],
            missing=best["missing"], enzyme=best["enzyme"],
            claim_edges=(best["tf_edge"], effector),
            cycle_type=best["cycle_type"]))
        if len(out) >= max_count:
            truncated = True
            break

    # Sensado de condiciones ambientales: no se inventa una arista
    # gen->condición; se declara la condición sensed y el hueco de cierre.
    condition_meta: dict[str, Any] = {
        "emitted": 0,
        "sensing_environment": 0,
        "redox_sensing": 0,
    }
    if include_condition_sensing and not truncated:
        seen_conditions: set[tuple[str, str]] = set()
        for condition_edge in sorted(
                condition_edges,
                key=lambda edge: (edge.target, edge.source)):
            tf_id = condition_edge.target
            condition_id = condition_edge.source
            condition_key = normalize_metabolite(
                graph.label(condition_id))
            key = (tf_id, condition_key)
            if key in seen_conditions:
                continue
            seen_conditions.add(key)
            tf_edges = sorted(tf_operon.get(tf_id, []),
                              key=lambda edge: edge.target)
            if not tf_edges:
                continue
            tf_edge = tf_edges[0]
            operon_id = tf_edge.target
            gene_edges = _ordered_gene_edges(
                operon_genes.get(operon_id, []))
            cycle_type = ("redox_sensing"
                          if _is_redox(graph.label(condition_id))
                          else "sensing_environment")
            missing = (f"environment->condition:{graph.label(condition_id)} "
                       f"sensed por {graph.label(tf_id)}; no se modela una "
                       f"arista gen→condición/transporte que cierre el lazo",
                       f"transporte:not_checked:la condición se declara "
                       f"sensed, no se supone un transportador")
            if gene_edges:
                gene_edge = gene_edges[0]
                nodes = (condition_id, tf_id, operon_id, gene_edge.target)
                partial = (condition_edge, tf_edge, gene_edge)
                gap_node = 4
                gap_edge = 3
                enzyme = ""
            else:
                nodes = (condition_id, tf_id, operon_id)
                partial = (condition_edge, tf_edge)
                gap_node = 3
                gap_edge = 2
                enzyme = ""
                missing = missing + (
                    "operon->gene:el operón no tiene genes anotados",)
            out.append(_incomplete_cycle(
                graph, tf_id=tf_id, operon_id=operon_id,
                metabolite_id="", partial_edges=partial, nodes=nodes,
                gap_node=gap_node, gap_edge=gap_edge, missing=missing,
                enzyme=enzyme, claim_edges=(condition_edge, tf_edge),
                cycle_type=cycle_type))
            condition_meta["emitted"] += 1
            condition_meta[cycle_type] = condition_meta.get(cycle_type, 0) + 1
            if len(out) >= max_count:
                truncated = True
                break

    return out, {
        "truncated": truncated,
        "max_incomplete": max_count,
        "condition_sensing": condition_meta,
        "selection": "un representante por TF/efector; se consulta la fuente "
                     "global y el transporte/import antes de decidir el tipo",
    }


# ---------------------------------------------------------------------------
# Análisis conjunto
# ---------------------------------------------------------------------------
def _ec_sort_key(value: Any) -> tuple[Any, ...]:
    """Ordena EC numéricamente (4.2.1.20 antes que 4.2.1.122)."""
    label = text(value).split(";")[0]
    parts = label.split(".")
    if parts and all(part.isdigit() for part in parts):
        return (0, tuple(int(part) for part in parts), "")
    return (1, (), label)


def _sort_key(cycle: Cycle) -> tuple[int, str, str]:
    return (CYCLE_TYPE_ORDER.index(cycle.cycle_type)
            if cycle.cycle_type in CYCLE_TYPE_ORDER else 99,
            cycle.tf, cycle.cycle_id)


def analyze(graph: Graph, options: Mapping[str, Any]) -> dict[str, Any]:
    """Ejecuta ciclos, feed-forward e incompletos y los ordena."""
    max_depth = int(options.get("max_depth", 8))
    max_cycles = int(options.get("max_cycles", 500))
    raw_cycles, cycle_meta = find_simple_cycles(
        graph, max_depth=max_depth, max_cycles=max_cycles)
    cycles = [classify_cycle(graph, nodes, edges)
              for nodes, edges in raw_cycles]
    # Un representante por mecanismo/TF/operón/efector. La misma reacción
    # puede alcanzarse por varios genes del operón (p. ej. subunidades de la
    # triptófano sintasa); no se publican ciclos duplicados.
    deduped: list[Cycle] = []
    seen_mechanisms: set[tuple[Any, ...]] = set()
    for cycle in sorted(cycles, key=lambda item: (
            item.tf, item.operon, item.cycle_type, item.metabolite,
            _ec_sort_key(item.enzyme), item.cycle_id)):
        if cycle.cycle_type in {"feedback_metabolic", "sensing_transport",
                                "sensing_environment", "redox_sensing"}:
            signature: tuple[Any, ...] = (
                cycle.cycle_type, cycle.tf, cycle.operon, cycle.metabolite,
                cycle.sign_product)
        elif cycle.cycle_type == "feedback_regulatory":
            signature = (cycle.cycle_type, cycle.tf, cycle.operon,
                         cycle.sign_product)
        elif cycle.cycle_type == "autoregulation":
            signature = (cycle.cycle_type, cycle.tf, cycle.operon)
        else:
            signature = (cycle.cycle_type, cycle.cycle_id)
        if signature in seen_mechanisms:
            continue
        seen_mechanisms.add(signature)
        deduped.append(cycle)
    cycles = deduped
    ffl: list[Cycle] = []
    ffl_meta: dict[str, Any] = {"truncated": False, "coherence": {}}
    if bool(options.get("include_feed_forward", True)):
        ffl, ffl_meta = find_feed_forward(
            graph, max_count=int(options.get("max_feed_forward", 100)))
    incomplete: list[Cycle] = []
    incomplete_meta: dict[str, Any] = {"truncated": False}
    if bool(options.get("include_incomplete", True)):
        incomplete, incomplete_meta = find_incomplete(
            graph, max_count=int(options.get("max_incomplete", 200)),
            include_condition_sensing=bool(
                options.get("include_condition_sensing", True)))
    combined = cycles + ffl + incomplete
    unique: dict[str, Cycle] = {}
    for cycle in combined:
        unique.setdefault(cycle.cycle_id, cycle)
    ordered = sorted(unique.values(), key=_sort_key)
    return {
        "cycles": ordered,
        "cycle_meta": cycle_meta,
        "ffl_meta": ffl_meta,
        "incomplete_meta": incomplete_meta,
    }


# ---------------------------------------------------------------------------
# Benchmark opcional contra RegulonDB GT (nunca es entrada)
# ---------------------------------------------------------------------------
def benchmark_gt(graph: Graph, gt_tus: Path, genome: str) -> dict[str, Any]:
    """Compara TF→operón con RegulonDB GT; no se usa para detectar ciclos."""
    result: dict[str, Any] = {
        "enabled": True,
        "used_as_input": False,
        "available": False,
        "genome": genome,
        "n_tf_operon_edges": 0,
        "n_supported": 0,
        "n_unsupported": 0,
        "examples_unsupported": [],
        "note": "RegulonDB GT solo se usa como benchmark opcional; las "
                "aristas GT no entran al grafo ni a los ciclos.",
    }
    if genome != "ecoli_k12":
        result["reason"] = "GT disponible solo para ecoli_k12."
        return result
    rows = read_tsv(gt_tus)
    if not rows:
        result["reason"] = f"sin {gt_tus} o tabla vacía."
        return result
    result["available"] = True
    operon_genes: dict[str, set[str]] = defaultdict(set)
    for edge in graph.edges:
        if edge.type == "operon_gene":
            node = graph.nodes.get(edge.target)
            if node:
                for key in ("locus_tag", "gene_name"):
                    value = text(node.details.get(key))
                    if value:
                        operon_genes[edge.source].add(value)
                operon_genes[edge.source].add(node.label)
    supported = 0
    unsupported: list[dict[str, str]] = []
    tf_operon = [edge for edge in graph.edges if edge.type == "tf_operon"]
    for edge in tf_operon:
        tf = graph.label(edge.source)
        genes = operon_genes.get(edge.target, set())
        found = False
        for row in rows:
            gt_tfs = {normalize_name(token)
                      for token in split_tokens(row.get("tfs"))}
            gt_genes = set(split_tokens(row.get("genes")))
            if normalize_name(tf) in gt_tfs and genes & gt_genes:
                found = True
                break
        if found:
            supported += 1
        elif len(unsupported) < 10:
            unsupported.append({"tf": tf,
                                "operon": graph.label(edge.target)})
    result["n_tf_operon_edges"] = len(tf_operon)
    result["n_supported"] = supported
    result["n_unsupported"] = len(tf_operon) - supported
    result["examples_unsupported"] = unsupported
    return result


__all__ = [
    "CYCLE_TYPE_ORDER", "Cycle", "EDGE_TYPES", "Edge", "Graph",
    "InputPaths", "NODE_TYPES", "Participant", "RheaCatalog", "SIGNS",
    "TransportSupport", "add_transport_edges_reused", "analyze",
    "apply_metabolic_edges_reused", "apply_regulatory_network", "benchmark_gt",
    "build_graph", "classify_cycle", "find_feed_forward", "find_incomplete",
    "find_simple_cycles", "first", "iter_tsv", "load_metabolic_edges",
    "load_regulatory_network_edges", "load_regulatory_network_nodes",
    "load_rhea_catalog", "load_transport_edges", "load_transport_support",
    "normalize_claim", "normalize_metabolite",
    "normalize_name", "normalize_sign", "read_tsv", "resolve_data_root",
    "resolve_inputs", "split_tokens", "text",
]
