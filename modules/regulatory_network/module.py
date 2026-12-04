"""Red regulatoria canónica: nodos, aristas y procedencia para ciclos.

Este módulo **externaliza** el grafo que antes construía ``regulatory_cycles``.
No enumera ciclos, no lee ``CASES`` y no usa RegulonDB GT como entrada: solo
convierte artefactos ya producidos en dos tablas estables y auditables.

Cadena de datos
---------------
``regulon.json``                  TF → operón
``sigma_promoters.tsv``          sigma → operón (apoyo de promotor)
``operon_genes.tsv``             operón → gen
``genes.tsv``                    anotación de genes
``out/metabolic_edges/...``      gen → reacción → metabolito (preferido)
``out/transport_edges/...``      ambiente → metabolito (solo import revisado)
``out/effector_consensus/...``   metabolito/condición → TF
``out/tf_ligand_evidence/...``   apoyo estructural ligando → TF

Reglas deliberadas
------------------
* Se reutilizan las tablas de ``out/`` si existen. Solo si falta
  ``reaction_metabolite.tsv`` se cae a Rhea crudo; no se inventa una reacción.
* ``reaction → metabolite`` **solo** con ``role=product`` y ``status=edge``.
  ``role=consume`` y ``status=transport_reaction`` no son biosíntesis.
* ``environment → metabolite`` **solo** con ``status=transport_reviewed`` y
  ``direction=import``. Otros estados son diagnóstico, no un importe.
* Las aristas se deduplican por ``(source, target, edge_type)`` conservando
  ``source_artifact``, ``source_ref`` y ``evidence`` de todas las fuentes.
  Un signo contradictorio no se elige en silencio: ``conflict=yes``,
  ``sign=unknown`` y ``claim_level=unknown``.
* Una arista estructural (pertenencia, catálisis, apoyo de promotor) no es una
  validación experimental del ciclo. El ``status``/``claim_level`` lo declara.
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

from modules.base import Module, ModuleResult, ModuleStatus, Option, RunContext
from modules.credits import credit

MODULE_ID = "regulatory_network"
VERSION = "0.1.0"

#: Tipos de nodo del contrato canónico.
NODE_TYPES: tuple[str, ...] = (
    "tf", "sigma", "operon", "gene", "reaction", "metabolite", "condition",
    "environment",
)

#: Tipos de arista del contrato canónico.
EDGE_TYPES: tuple[str, ...] = (
    "tf_operon", "sigma_operon", "operon_gene", "gene_reaction",
    "reaction_metabolite", "reaction_consumes", "metabolite_tf",
    "condition_tf", "environment_metabolite", "gene_tf",
)

#: Contrato exacto de ``nodes.tsv``.
NODE_COLUMNS: tuple[str, ...] = (
    "node_id", "node_type", "label", "source", "evidence", "status",
)

#: Contrato exacto de ``edges.tsv``.
EDGE_COLUMNS: tuple[str, ...] = (
    "edge_id", "source", "target", "source_type", "target_type", "edge_type",
    "sign", "evidence", "source_artifact", "source_ref", "claim_level",
    "status", "conflict",
)

#: Contrato de ``unresolved.tsv``. No es un ciclo: es una fila de entrada que
#: no pudo convertirse en arista, con el motivo explícito.
UNRESOLVED_COLUMNS: tuple[str, ...] = (
    "edge_type", "source", "target", "source_type", "target_type", "reason",
    "detail", "source_artifact", "source_ref", "evidence", "status",
)

DEFAULTS: dict[str, Any] = {
    "include_sigma": True,
    "include_ligand_evidence": True,
    "include_transport": True,
    "rhea_fallback": True,
    "max_unresolved": 20000,
    "max_metabolites_per_reaction": 25,
}

RULES: tuple[str, ...] = (
    "reaction->metabolite solo con role=product y status=edge",
    "environment->metabolite solo con status=transport_reviewed y "
    "direction=import",
    "se reutilizan out/metabolic_edges y out/transport_edges; Rhea solo es "
    "respaldo cuando falta reaction_metabolite.tsv",
    "las aristas se deduplican por (source,target,edge_type) conservando "
    "source_artifact/source_ref/evidence",
    "un signo contradictorio produce conflict=yes, sign=unknown y "
    "claim_level=unknown; no se elige en silencio",
    "sigma->operon es apoyo de promotor, no una validación de regulación",
    "tf_ligand_evidence solo aporta apoyo estructural; no demuestra unión "
    "in vivo",
    "no se enumeran ciclos y no se usan CASES ni RegulonDB GT como entrada",
)

LIMITATIONS: tuple[str, ...] = (
    "Una arista topológica no es una validación experimental: el status y el "
    "claim_level declaran la evidencia de la fuente.",
    "sigma->operon se apoya en PWM/contexto; un promotor no demuestra que el "
    "sigma regule el operón in vivo.",
    "La deduplicación usa (source,target,edge_type). Un conflicto de signo se "
    "marca, no se resuelve.",
    "Las etiquetas de metabolito se normalizan (estereoquímica y alias); la "
    "identidad química no se demuestra con esa normalización.",
    "La reacción se etiqueta con la primera EC válida de la fila; si no hay "
    "EC, con RHEA:<master>. Varias EC pueden compartir una reacción.",
    "role=consume y status=transport_reaction son diagnóstico: no producen "
    "reaction->metabolite ni environment->metabolite.",
    "El respaldo Rhea no inventa reacciones: una EC/accesión sin mapa Rhea no "
    "genera arista.",
    "No existe un gold universal de la red regulatoria por genoma: el "
    "benchmark es partial/no_gold y no se reporta F1.",
    "Los nodos de gen se publican para todo genes.tsv; los nodos aislados no "
    "implican función ni regulación.",
)

_EC_RE = re.compile(r"^\d+(?:\.\d+){1,3}$")
_SPLIT_RE = re.compile(r"[;,|\s]+")
_NON_WORD_RE = re.compile(r"[^a-z0-9]+")
_STEREO_RE = re.compile(r"^(?:[dl]|alpha|beta|gamma|cis|trans)-")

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

_SIGN_MAP = {
    "+": "+", "activated": "+", "activation": "+", "activado": "+",
    "positive": "+", "up": "+",
    "-": "-", "repressed": "-", "repression": "-", "reprimido": "-",
    "negative": "-", "down": "-",
    "bend": "bend", "dual": "dual", "unknown": "unknown", "?": "unknown",
}

_CLAIM_RANK = {
    "documented": 8,
    "curated_reference": 7,
    "ortholog_candidate": 5,
    "motif": 4,
    "context_candidate": 3,
    "candidate": 2,
    "structural_candidate": 1,
    "unknown": 0,
}

_STATUS_RANK = {
    "documented": 9,
    "validated": 9,
    "curated_reference": 8,
    "rhea_fallback": 8,
    "transport_reviewed": 8,
    "consensus": 7,
    "motif": 6,
    "novel": 5,
    "anomalous": 4,
    "ligand_candidate": 4,
    "structural": 4,
    "pocket_only": 3,
    "annotation": 3,
    "candidate": 2,
    "unresolved": 1,
    "conflict": 1,
    "not_checked": 0,
    "no_data": 0,
    "observed": 0,
}


# ---------------------------------------------------------------------------
# Utilidades de lectura y normalización
# ---------------------------------------------------------------------------
def text(value: Any) -> str:
    """Texto limpio, sin ``None``."""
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
    """Tokens separados por coma, punto y coma, barra o espacio."""
    raw = text(value)
    if not raw:
        return []
    return [part for part in _SPLIT_RE.split(raw) if part]


def normalize_name(value: Any) -> str:
    """Clave de TF/gen: solo alfanumérico en minúsculas."""
    return _NON_WORD_RE.sub("", text(value).casefold())


def normalize_metabolite(value: Any) -> str:
    """Clave estable de metabolito/condición.

    Descarta prefijos estereoquímicos (``L-``, ``D-``, ``alpha-``, ``beta-``)
    para que ``L-tryptophan`` y ``Tryptophan`` sean el mismo nodo. La
    estereoquímica queda en la etiqueta y en la evidencia; es una limitación
    declarada, no una afirmación de identidad química.
    """
    raw = text(value).casefold().replace("_", "-").replace("'", "")
    raw = re.sub(r"[^a-z0-9+\-]+", "-", raw).strip("-")
    raw = _METABOLITE_ALIASES.get(raw, raw)
    for _ in range(3):
        stripped = _STEREO_RE.sub("", raw)
        if stripped == raw:
            break
        raw = stripped
    return _METABOLITE_ALIASES.get(raw, raw)


def normalize_sign(value: Any) -> str:
    """Normaliza el signo sin inventar dirección cuando no la hay."""
    raw = text(value).casefold()
    return _SIGN_MAP.get(raw, "unknown")


def normalize_claim(value: Any) -> str:
    """Nivel de claim en el vocabulario del proyecto."""
    raw = text(value).casefold()
    aliases = {
        "curated": "curated_reference",
        "reference": "curated_reference",
        "ortholog": "ortholog_candidate",
        "structural": "structural_candidate",
        "pocket_only": "structural_candidate",
        "ligand_candidate": "structural_candidate",
        "external_candidate": "candidate",
        "context": "context_candidate",
    }
    return aliases.get(raw, raw if raw in _CLAIM_RANK else "unknown")


def _join_unique(values: Iterable[Any], sep: str = ";") -> str:
    seen: set[str] = set()
    out: list[str] = []
    for value in values:
        value = text(value)
        if value and value not in seen:
            seen.add(value)
            out.append(value)
    return sep.join(out)


def _safe_genome(genome: str) -> bool:
    return bool(genome) and "/" not in genome and "\\" not in genome \
        and ".." not in genome


def _strip_rhea(value: Any) -> str:
    raw = text(value).upper()
    if raw.startswith("RHEA:"):
        raw = raw[5:]
    return raw


def _metabolite_label_preference(label: str) -> tuple[int, int, str]:
    """Ordena etiquetas del mismo metabolito para fijar la canónica.

    Prefiere ``L-`` sobre una etiqueta sin estereoquímica y sobre ``D-``/
    ``alpha-``/``beta-``; a igualdad, conserva la etiqueta más específica.
    No cambia la clave normalizada ni crea nodos distintos.
    """
    key = text(label).casefold()
    if key.startswith("l-"):
        stereo = 0
    elif key.startswith(("d-", "alpha-", "beta-")):
        stereo = 2
    else:
        stereo = 1
    return (stereo, -len(text(label)), key)


def _row_matches_genome(row: Mapping[str, Any], genome: str) -> bool:
    row_genome = first(row, "genome")
    return not row_genome or row_genome.casefold() == genome.casefold()


def _display(path: Path, data_root: Path, out_root: Path) -> str:
    """Ruta de procedencia relativa a la raíz de datos/salida."""
    path = Path(path)
    for prefix, name in ((Path(data_root), "data"), (Path(out_root), "out")):
        try:
            rel = path.resolve().relative_to(prefix.resolve())
        except (OSError, ValueError):
            continue
        return f"{name}/{rel.as_posix()}"
    return path.as_posix()


# ---------------------------------------------------------------------------
# Rutas de entrada
# ---------------------------------------------------------------------------
def resolve_data_root(root: Path) -> Path:
    """Acepta ``data`` o la raíz del proyecto y devuelve la raíz de datos."""
    root = Path(root)
    if (root / "regulation").exists() or (root / "sigma").exists():
        return root
    nested = root / "data"
    if (nested / "regulation").exists() or (nested / "sigma").exists():
        return nested
    return root


def resolve_out_root(root: Path) -> Path:
    """Acepta ``out`` o la raíz del proyecto y devuelve la raíz de salida."""
    root = Path(root)
    if any((root / name).exists() for name in (
            "metabolic_edges", "transport_edges", "effector_consensus",
            "tf_ligand_evidence")):
        return root
    nested = root / "out"
    if any((nested / name).exists() for name in (
            "metabolic_edges", "transport_edges", "effector_consensus",
            "tf_ligand_evidence")):
        return nested
    return root


@dataclass(frozen=True)
class InputPaths:
    """Rutas resueltas para un genoma; pueden no existir."""

    data_root: Path
    out_root: Path
    genome: str
    regulon: Path
    operons: Path
    operon_genes: Path
    genes: Path
    sigma: Path
    metabolic_edges: Path
    transport_edges: Path
    transport_inference: Path
    effector_edges: Path
    ligand_edges: Path
    rhea_participants: Path
    rhea2ec: Path
    rhea2uniprot: Path
    chebi_names: Path

    def summary(self, sources: Mapping[str, Any] | None = None) -> dict[str, Any]:
        """Disponibilidad de cada entrada y ubicación elegida."""
        sources = dict(sources or {})

        def entry(path: Path) -> dict[str, Any]:
            return {"path": _display(path, self.data_root, self.out_root),
                    "present": path.exists()}

        return {
            "genome": self.genome,
            "regulon": entry(self.regulon),
            "operons": entry(self.operons),
            "operon_genes": entry(self.operon_genes),
            "genes": entry(self.genes),
            "sigma_promoters": entry(self.sigma),
            "metabolic_edges": entry(self.metabolic_edges),
            "transport_edges": entry(self.transport_edges),
            "transport_inference": entry(self.transport_inference),
            "effector_consensus": entry(self.effector_edges),
            "tf_ligand_evidence": entry(self.ligand_edges),
            "rhea_participants": entry(self.rhea_participants),
            "rhea2ec": entry(self.rhea2ec),
            "rhea2uniprot": entry(self.rhea2uniprot),
            "chebi_names": entry(self.chebi_names),
            "sources": sources,
        }


def resolve_inputs(data_root: Path, out_root: Path,
                   genome: str) -> InputPaths:
    """Resuelve las rutas reales, incluyendo la ubicación alternativa de sigma."""
    data = resolve_data_root(Path(data_root))
    out = resolve_out_root(Path(out_root))
    genome = text(genome)
    reg = data / "regulation" / genome
    sigma = reg / "sigma_promoters.tsv"
    if not sigma.exists():
        alt = data / "sigma" / genome / "sigma_promoters.tsv"
        if alt.exists():
            sigma = alt
    rhea = data / "metabolism" / "tsv"
    return InputPaths(
        data_root=data,
        out_root=out,
        genome=genome,
        regulon=reg / "regulon.json",
        operons=reg / "operons.tsv",
        operon_genes=reg / "operon_genes.tsv",
        genes=reg / "genes.tsv",
        sigma=sigma,
        metabolic_edges=(out / "metabolic_edges" / genome /
                         "reaction_metabolite.tsv"),
        transport_edges=(out / "transport_edges" / genome /
                         "transport_edges.tsv"),
        transport_inference=(out / "transport_inference" / genome /
                             "transport_inference.tsv"),
        effector_edges=(out / "effector_consensus" / genome /
                        "tf_effector_edges.tsv"),
        ligand_edges=(out / "tf_ligand_evidence" / genome /
                      "tf_ligand_edges.tsv"),
        rhea_participants=rhea / "rhea_participants.tsv",
        rhea2ec=rhea / "rhea2ec.tsv",
        rhea2uniprot=rhea / "rhea2uniprot_sprot.tsv",
        chebi_names=rhea / "chebiId_name.tsv",
    )


def _options(config: Mapping[str, Any] | None) -> dict[str, Any]:
    raw = dict(config or {})
    out = dict(DEFAULTS)
    for key, default in DEFAULTS.items():
        if key not in raw:
            continue
        value = raw[key]
        if isinstance(default, bool):
            out[key] = bool(value)
        elif isinstance(default, int):
            try:
                out[key] = int(value)
            except (TypeError, ValueError):
                out[key] = default
        else:
            out[key] = value
    out["max_unresolved"] = max(0, min(int(out["max_unresolved"]), 100000))
    out["max_metabolites_per_reaction"] = max(
        1, min(int(out["max_metabolites_per_reaction"]), 500))
    return out


# ---------------------------------------------------------------------------
# Nodos, aristas y deduplicación
# ---------------------------------------------------------------------------
def _edge_id(source: str, target: str, edge_type: str) -> str:
    raw = f"{edge_type}\t{source}\t{target}".encode("utf-8")
    return f"edge:{hashlib.sha1(raw).hexdigest()[:16]}"


@dataclass
class _Node:
    node_id: str
    node_type: str
    label: str
    sources: list[str] = field(default_factory=list)
    evidence: list[str] = field(default_factory=list)
    status: str = "observed"
    degree: int = 0


class Network:
    """Grafo canónico con deduplicación conservadora de aristas."""

    def __init__(self, *, max_unresolved: int = 20000) -> None:
        self.nodes: dict[str, _Node] = {}
        self.edges: dict[tuple[str, str, str], dict[str, Any]] = {}
        self.unresolved: list[dict[str, str]] = []
        self._unresolved_seen: set[tuple[str, ...]] = set()
        self.max_unresolved = max_unresolved
        self.merged_edges = 0
        self.truncated_unresolved = 0
        self._metabolite_label: dict[str, str] = {}
        self._metabolite_pref: dict[str, tuple[int, int, str]] = {}

    # -- nodos ---------------------------------------------------------
    def add_node(self, node_id: str, node_type: str, label: str = "",
                 source: str = "", evidence: str = "",
                 status: str = "observed") -> str:
        if node_type not in NODE_TYPES:
            raise ValueError(f"tipo de nodo no soportado: {node_type}")
        node = self.nodes.get(node_id)
        if node is None:
            node = _Node(node_id, node_type, text(label) or node_id,
                         status=status)
            self.nodes[node_id] = node
        if not node.label or node.label == node.node_id:
            node.label = text(label) or node.label
        if source:
            node.sources.append(source)
        if evidence:
            node.evidence.append(evidence)
        return node_id

    def add_tf(self, name: Any, source: str, evidence: str = "") -> str:
        label = text(name)
        node_id = f"tf:{label}"
        return self.add_node(node_id, "tf", label, source, evidence)

    def add_sigma(self, name: Any, source: str, evidence: str = "") -> str:
        label = text(name)
        node_id = f"sigma:{label}"
        return self.add_node(node_id, "sigma", label, source, evidence)

    def add_operon(self, operon_id: Any, label: str, source: str,
                   evidence: str = "") -> str:
        raw = text(operon_id)
        node_id = f"operon:{raw}"
        return self.add_node(node_id, "operon", text(label) or raw, source,
                             evidence)

    def add_gene(self, gene_id: Any, label: str, source: str,
                 evidence: str = "") -> str:
        raw = text(gene_id)
        node_id = f"gene:{raw}"
        return self.add_node(node_id, "gene", text(label) or raw, source,
                             evidence, status="annotation")

    def add_reaction(self, label: Any, source: str,
                     evidence: str = "") -> str:
        raw = text(label)
        node_id = f"reaction:{raw}"
        return self.add_node(node_id, "reaction", raw, source, evidence,
                             status="annotation")

    def add_metabolite(self, name: Any, source: str,
                       evidence: str = "") -> str:
        label = text(name)
        key = normalize_metabolite(label)
        if not key:
            return ""
        node_id = f"metabolite:{key}"
        previous = self._metabolite_pref.get(key)
        preference = _metabolite_label_preference(label)
        if previous is None or preference < previous:
            self._metabolite_label[key] = label
            self._metabolite_pref[key] = preference
        canonical = self._metabolite_label.get(key, label)
        node = self.add_node(node_id, "metabolite", canonical, source,
                             evidence)
        # La etiqueta canónica puede mejorar después de crear el nodo.
        self.nodes[node].label = canonical
        return node

    def add_condition(self, name: Any, source: str,
                      evidence: str = "") -> str:
        label = text(name)
        key = normalize_metabolite(label)
        if not key:
            return ""
        node_id = f"condition:{key}"
        return self.add_node(node_id, "condition", label, source, evidence)

    def add_environment(self, source: str, evidence: str = "") -> str:
        return self.add_node("environment:extracellular", "environment",
                             "extracellular", source, evidence)

    # -- aristas -------------------------------------------------------
    def add_edge(self, source: str, target: str, edge_type: str, *,
                 sign: str = "unknown", status: str = "unknown",
                 claim_level: str = "unknown", evidence: str = "",
                 source_artifact: str = "", source_ref: str = "",
                 conflict: bool = False) -> None:
        if edge_type not in EDGE_TYPES:
            raise ValueError(f"tipo de arista no soportado: {edge_type}")
        if source not in self.nodes or target not in self.nodes:
            raise KeyError(f"arista sin nodos: {source} -> {target}")
        new_sign = normalize_sign(sign)
        new_status = text(status) or "unknown"
        new_claim = normalize_claim(claim_level)
        key = (source, target, edge_type)
        row = self.edges.get(key)
        if row is None:
            self.edges[key] = {
                "source": source,
                "target": target,
                "edge_type": edge_type,
                "sign": new_sign,
                "status": new_status,
                "claim_level": new_claim,
                "evidence": [text(evidence)],
                "source_artifact": [text(source_artifact)],
                "source_ref": [text(source_ref)],
                "conflict": bool(conflict),
            }
            if conflict:
                self.edges[key]["status"] = "conflict"
                self.edges[key]["claim_level"] = "unknown"
                self.edges[key]["sign"] = "unknown"
            return

        self.merged_edges += 1
        row["evidence"].append(text(evidence))
        row["source_artifact"].append(text(source_artifact))
        row["source_ref"].append(text(source_ref))
        if conflict:
            row["conflict"] = True
        old_sign = text(row["sign"])
        if old_sign in {"+", "-"} and new_sign in {"+", "-"} \
                and old_sign != new_sign:
            row["conflict"] = True
        elif old_sign not in {"+", "-"} and new_sign in {"+", "-"} \
                and not row["conflict"]:
            row["sign"] = new_sign
        if row["conflict"]:
            row["sign"] = "unknown"
            row["status"] = "conflict"
            row["claim_level"] = "unknown"
            return
        if _STATUS_RANK.get(new_status, 2) > _STATUS_RANK.get(
                row["status"], 2):
            row["status"] = new_status
        if _CLAIM_RANK.get(new_claim, 0) > _CLAIM_RANK.get(
                row["claim_level"], 0):
            row["claim_level"] = new_claim

    # -- no resueltos --------------------------------------------------
    def add_unresolved(self, edge_type: str, *, source: str = "",
                       target: str = "", source_type: str = "",
                       target_type: str = "", reason: str,
                       detail: str = "", source_artifact: str = "",
                       source_ref: str = "", evidence: str = "",
                       status: str = "unresolved") -> None:
        key = (edge_type, source, target, reason, source_ref,
               source_artifact)
        if key in self._unresolved_seen:
            return
        self._unresolved_seen.add(key)
        if self.max_unresolved and len(self.unresolved) >= self.max_unresolved:
            self.truncated_unresolved += 1
            return
        self.unresolved.append({
            "edge_type": edge_type,
            "source": source,
            "target": target,
            "source_type": source_type,
            "target_type": target_type,
            "reason": reason,
            "detail": detail,
            "source_artifact": source_artifact,
            "source_ref": source_ref,
            "evidence": evidence,
            "status": status,
        })

    # -- cierre --------------------------------------------------------
    def finalize(self) -> None:
        """Calcula grado/estado de nodos y materializa filas ordenadas."""
        for row in self.edges.values():
            success = not row["conflict"]
            for node_id in (row["source"], row["target"]):
                node = self.nodes.get(node_id)
                if node is None:
                    continue
                node.degree += 1
                if success and _STATUS_RANK.get(row["status"], 2) > \
                        _STATUS_RANK.get(node.status, 0):
                    node.status = row["status"]

    def node_rows(self) -> list[dict[str, str]]:
        order = {node_type: index for index, node_type in
                 enumerate(NODE_TYPES)}
        rows = []
        for node in sorted(
                self.nodes.values(),
                key=lambda item: (order.get(item.node_type, 99),
                                  item.node_id)):
            status = node.status
            if node.degree == 0 and status == "observed":
                status = "isolated"
            evidence = list(node.evidence)
            if node.degree:
                evidence.append(f"degree={node.degree}")
            rows.append({
                "node_id": node.node_id,
                "node_type": node.node_type,
                "label": node.label,
                "source": _join_unique(node.sources),
                "evidence": _join_unique(evidence, " | "),
                "status": status,
            })
        return rows

    def edge_rows(self) -> list[dict[str, str]]:
        order = {edge_type: index for index, edge_type in
                 enumerate(EDGE_TYPES)}
        rows = []
        for key in sorted(self.edges, key=lambda item: (
                order.get(item[2], 99), item[0], item[1])):
            row = self.edges[key]
            source = self.nodes[row["source"]]
            target = self.nodes[row["target"]]
            rows.append({
                "edge_id": _edge_id(row["source"], row["target"],
                                    row["edge_type"]),
                "source": row["source"],
                "target": row["target"],
                "source_type": source.node_type,
                "target_type": target.node_type,
                "edge_type": row["edge_type"],
                "sign": row["sign"],
                "evidence": _join_unique(row["evidence"], " | "),
                "source_artifact": _join_unique(row["source_artifact"]),
                "source_ref": _join_unique(row["source_ref"]),
                "claim_level": row["claim_level"],
                "status": row["status"],
                "conflict": "yes" if row["conflict"] else "no",
            })
        return rows

    def unresolved_rows(self) -> list[dict[str, str]]:
        return [dict(row) for row in self.unresolved]


# ---------------------------------------------------------------------------
# Lectura de anotaciones
# ---------------------------------------------------------------------------
def _regulon_payload(path: Path) -> tuple[list[dict[str, Any]],
                                          dict[str, str], str]:
    """Devuelve (aristas, etiquetas de operón, genoma declarado)."""
    if not path.exists():
        return [], {}, ""
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return [], {}, ""
    if isinstance(data, list):
        return [row for row in data if isinstance(row, dict)], {}, ""
    if not isinstance(data, dict):
        return [], {}, ""
    edges = data.get("edges")
    edges = [row for row in edges if isinstance(row, dict)] \
        if isinstance(edges, list) else []
    labels: dict[str, str] = {}
    nodes = data.get("nodes")
    if isinstance(nodes, list):
        for node in nodes:
            if not isinstance(node, dict):
                continue
            node_id = first(node, "id", "operon_id")
            if node_id and first(node, "type") in {"", "operon"}:
                labels[node_id] = first(node, "label", "name") or node_id
    return edges, labels, first(data, "genome")


def _load_genes(path: Path) -> tuple[dict[str, dict[str, str]],
                                     dict[str, str]]:
    """Carga genes.tsv y un índice nombre/locus_tag → gene_id."""
    genes: dict[str, dict[str, str]] = {}
    index: dict[str, str] = {}
    for row in read_tsv(path):
        gene_id = first(row, "gene_id", "id", "protein_id")
        if not gene_id:
            continue
        info = {
            "gene_id": gene_id,
            "gene_name": first(row, "gene_name", "name") or gene_id,
            "locus_tag": first(row, "locus_tag", "bnumber"),
            "ec": first(row, "ec", "ec_number"),
            "acc": first(row, "acc", "uniprot", "uniprot_acc"),
            "product": first(row, "product", "description"),
            "status": first(row, "status"),
        }
        genes[gene_id] = info
        for token in (gene_id, info["gene_name"], info["locus_tag"]):
            key = normalize_name(token)
            if key:
                index.setdefault(key, gene_id)
    return genes, index


def _operon_labels(paths: InputPaths,
                   regulon_labels: Mapping[str, str]) -> dict[str, str]:
    labels = dict(regulon_labels)
    for row in read_tsv(paths.operons):
        operon_id = first(row, "operon_id", "id")
        if operon_id:
            labels[operon_id] = first(row, "label", "name") or operon_id
    return labels


def _resolve_gene(row: Mapping[str, Any], genes: Mapping[str, Mapping[str, str]],
                  index: Mapping[str, str]) -> tuple[str, str]:
    """Resuelve gene_id/protein_id/nombre contra genes.tsv."""
    for token in (first(row, "protein_id"), first(row, "gene")):
        if not token:
            continue
        if token in genes:
            return token, genes[token]["gene_name"]
        mapped = index.get(normalize_name(token))
        if mapped:
            return mapped, genes[mapped]["gene_name"]
    fallback = first(row, "protein_id", "gene")
    return fallback, first(row, "gene") or fallback


def _reaction_label(row: Mapping[str, Any],
                    gene_info: Mapping[str, Any] | None = None) -> str:
    """Primera EC válida; si no hay, ``RHEA:<master>``."""
    ecs = [ec for ec in split_tokens(first(row, "ec", "ec_number"))
           if _EC_RE.match(ec)]
    if ecs:
        return ecs[0]
    if gene_info:
        for ec in split_tokens(gene_info.get("ec")):
            if _EC_RE.match(ec):
                return ec
    master = _strip_rhea(first(row, "reaction_id", "rhea_id", "rhea"))
    return f"RHEA:{master}" if master else ""


# ---------------------------------------------------------------------------
# Constructores por tipo de arista
# ---------------------------------------------------------------------------
def _add_regulon(net: Network, paths: InputPaths, genome: str,
                 operon_labels: Mapping[str, str],
                 stats: Counter[str]) -> None:
    edges, _, declared_genome = _regulon_payload(paths.regulon)
    if declared_genome and declared_genome.casefold() != genome.casefold():
        stats["regulon_genome_mismatch"] += 1
        return
    artifact = _display(paths.regulon, paths.data_root, paths.out_root)
    for index, row in enumerate(edges, start=1):
        tf = first(row, "tf", "regulator", "tf_name")
        operon_id = first(row, "target_operon", "operon_id", "target")
        if not tf or not operon_id:
            net.add_unresolved(
                "tf_operon", source=tf, target=operon_id,
                source_type="tf", target_type="operon",
                reason="missing_field",
                detail="regulon.json sin tf o target_operon",
                source_artifact=artifact, source_ref=f"row={index}")
            stats["regulon_rows_invalid"] += 1
            continue
        label = (first(row, "target_label", "operon_label")
                 or operon_labels.get(operon_id, operon_id))
        tf_node = net.add_tf(
            tf, artifact, f"tf={tf}")
        operon_node = net.add_operon(
            operon_id, label, artifact, f"operon_id={operon_id}")
        source = first(row, "source").casefold()
        status_in = first(row, "status").casefold()
        if source == "documented" or status_in in {"validated", "documented"}:
            status, claim = "documented", "documented"
        elif source == "motif" or status_in in {"consensus", "motif"}:
            status, claim = "motif", "motif"
        elif source in {"external", "gapseq", "abasy"}:
            status, claim = "candidate", "candidate"
        else:
            status, claim = "candidate", "candidate"
        net.add_edge(
            tf_node, operon_node, "tf_operon",
            sign=first(row, "sign"),
            status=status,
            claim_level=claim,
            evidence=(first(row, "evidence", "attempted")
                      or f"source={source or 'unknown'}"),
            source_artifact=artifact,
            source_ref=(f"row={index};tf={tf};target_operon={operon_id};"
                        f"source={source or 'unknown'}"),
        )
        stats["tf_operon_edges"] += 1


def _add_sigma(net: Network, paths: InputPaths, genome: str,
               operon_labels: Mapping[str, str],
               stats: Counter[str]) -> None:
    if not paths.sigma.exists():
        return
    artifact = _display(paths.sigma, paths.data_root, paths.out_root)
    for index, row in enumerate(read_tsv(paths.sigma), start=1):
        if not _row_matches_genome(row, genome):
            stats["sigma_genome_mismatch"] += 1
            continue
        operon_id = first(row, "operon_id", "operon")
        sigma = first(row, "sigma", "sigma_factor")
        if not operon_id or not sigma:
            net.add_unresolved(
                "sigma_operon", source=sigma, target=operon_id,
                source_type="sigma", target_type="operon",
                reason="missing_field",
                detail="sigma_promoters.tsv sin operon_id o sigma",
                source_artifact=artifact, source_ref=f"row={index}")
            stats["sigma_rows_invalid"] += 1
            continue
        sigma_call = first(row, "sigma_status", "status").casefold()
        row_status = first(row, "status").casefold()
        if sigma_call == "unresolved" or row_status == "unresolved":
            net.add_unresolved(
                "sigma_operon", source=f"sigma:{sigma}",
                target=f"operon:{operon_id}",
                source_type="sigma", target_type="operon",
                reason="sigma_unresolved",
                detail=(f"sigma_status={sigma_call or 'unknown'};"
                        f"status={row_status or 'unknown'}"),
                source_artifact=artifact,
                source_ref=f"row={index};operon_id={operon_id};sigma={sigma}",
                evidence=first(row, "evidence"))
            stats["sigma_rows_unresolved"] += 1
            continue
        label = (first(row, "operon_label")
                 or operon_labels.get(operon_id, operon_id))
        sigma_node = net.add_sigma(
            sigma, artifact, f"sigma={sigma}")
        operon_node = net.add_operon(
            operon_id, label, artifact, f"operon_id={operon_id}")
        claim = "motif" if row_status == "consensus" else "candidate"
        net.add_edge(
            sigma_node, operon_node, "sigma_operon",
            sign="+",
            status=row_status or sigma_call or "candidate",
            claim_level=claim,
            evidence=(first(row, "evidence")
                      or (f"sigma={sigma};score={first(row, 'score')};"
                          f"pvalue={first(row, 'pvalue')}")),
            source_artifact=artifact,
            source_ref=(f"row={index};operon_id={operon_id};sigma={sigma};"
                        f"sigma_status={sigma_call or 'unknown'};"
                        f"status={row_status or 'unknown'}"),
        )
        stats["sigma_operon_edges"] += 1


def _add_operon_genes(net: Network, paths: InputPaths, genome: str,
                      operon_labels: Mapping[str, str],
                      genes: Mapping[str, Mapping[str, str]],
                      stats: Counter[str]) -> None:
    primary = read_tsv(paths.operon_genes)
    if primary:
        source_name = "operon_genes.tsv"
        artifact = _display(paths.operon_genes, paths.data_root,
                            paths.out_root)
        stats["operon_genes_source"] = source_name
        for index, row in enumerate(primary, start=1):
            if not _row_matches_genome(row, genome):
                stats["operon_gene_genome_mismatch"] += 1
                continue
            operon_id = first(row, "operon_id")
            gene_id = first(row, "gene_id", "id")
            gene_name = first(row, "gene_name", "name")
            if not operon_id or not (gene_id or gene_name):
                net.add_unresolved(
                    "operon_gene", source=operon_id, target=gene_id,
                    source_type="operon", target_type="gene",
                    reason="missing_field",
                    detail="operon_genes.tsv sin operon_id o gen",
                    source_artifact=artifact, source_ref=f"row={index}")
                stats["operon_gene_rows_invalid"] += 1
                continue
            gene_id = gene_id or gene_name
            info = genes.get(gene_id, {})
            label = gene_name or info.get("gene_name") or gene_id
            gene_node = net.add_gene(
                gene_id, label, artifact,
                f"gene={label};position={first(row, 'position')}")
            operon_node = net.add_operon(
                operon_id, operon_labels.get(operon_id, operon_id),
                artifact, f"operon_id={operon_id}")
            net.add_edge(
                operon_node, gene_node, "operon_gene",
                sign="+", status="structural",
                claim_level="structural_candidate",
                evidence=(f"gene={label};position={first(row, 'position')};"
                          f"link_rule={first(row, 'link_rule')};"
                          f"link_evidence={first(row, 'link_evidence')}"),
                source_artifact=artifact,
                source_ref=(f"row={index};operon_id={operon_id};"
                            f"gene={gene_id}"),
            )
            stats["operon_gene_edges"] += 1
        return

    rows = read_tsv(paths.operons)
    if not rows:
        return
    artifact = _display(paths.operons, paths.data_root, paths.out_root)
    stats["operon_genes_source"] = "operons.tsv"
    for index, row in enumerate(rows, start=1):
        if not _row_matches_genome(row, genome):
            continue
        operon_id = first(row, "operon_id", "id")
        if not operon_id:
            continue
        gene_ids = split_tokens(first(row, "genes", "gene_ids"))
        gene_names = split_tokens(first(row, "gene_names", "names"))
        for position, gene_id in enumerate(gene_ids, start=1):
            gene_name = (gene_names[position - 1]
                         if position - 1 < len(gene_names) else gene_id)
            gene_node = net.add_gene(
                gene_id, gene_name, artifact, f"gene={gene_name}")
            operon_node = net.add_operon(
                operon_id, operon_labels.get(operon_id, operon_id),
                artifact, f"operon_id={operon_id}")
            net.add_edge(
                operon_node, gene_node, "operon_gene",
                sign="+", status="structural",
                claim_level="structural_candidate",
                evidence=f"gene={gene_name};position={position}",
                source_artifact=artifact,
                source_ref=(f"row={index};operon_id={operon_id};"
                            f"gene={gene_id}"),
            )
            stats["operon_gene_edges"] += 1


def _add_metabolic_reused(net: Network, paths: InputPaths, genome: str,
                          genes: Mapping[str, Mapping[str, str]],
                          gene_index: Mapping[str, str],
                          stats: Counter[str]) -> None:
    artifact = _display(paths.metabolic_edges, paths.data_root,
                        paths.out_root)
    for index, row in enumerate(read_tsv(paths.metabolic_edges), start=1):
        if not _row_matches_genome(row, genome):
            stats["metabolic_edges_genome_mismatch"] += 1
            continue
        stats["metabolic_edges_rows"] += 1
        role = first(row, "role").casefold()
        status_in = first(row, "status").casefold()
        metabolite = first(row, "metabolite")
        gene_id, gene_label = _resolve_gene(row, genes, gene_index)
        label = _reaction_label(
            row, genes.get(gene_id) if gene_id else None)
        if not gene_id or not label:
            net.add_unresolved(
                "gene_reaction", source=gene_id, target=label,
                source_type="gene", target_type="reaction",
                reason="missing_field",
                detail="reaction_metabolite.tsv sin gen o reacción",
                source_artifact=artifact, source_ref=f"row={index}")
            stats["metabolic_edges_invalid"] += 1
            continue
        if f"gene:{gene_id}" not in net.nodes:
            net.add_gene(gene_id, gene_label, artifact,
                         f"gene={gene_label};source=reaction_metabolite.tsv")
            stats["metabolic_edges_unknown_genes"] += 1
        gene_node = f"gene:{gene_id}"
        reaction_node = net.add_reaction(
            label, artifact,
            (f"ec={first(row, 'ec')};rhea={first(row, 'rhea_id')};"
             f"reaction_id={first(row, 'reaction_id')}"))
        net.add_edge(
            gene_node, reaction_node, "gene_reaction",
            sign="+", status="curated_reference",
            claim_level="curated_reference",
            evidence=(f"gene={gene_label};role={role or 'unknown'};"
                      f"status={status_in or 'unknown'};"
                      f"rhea={first(row, 'rhea_id')}"),
            source_artifact=artifact,
            source_ref=(f"row={index};gene={gene_id};reaction={label};"
                        f"role={role or 'unknown'}"),
        )
        stats["gene_reaction_edges"] += 1

        if not metabolite:
            if role == "product":
                net.add_unresolved(
                    "reaction_metabolite", source=reaction_node, target="",
                    source_type="reaction", target_type="metabolite",
                    reason="missing_field",
                    detail="role=product sin metabolite",
                    source_artifact=artifact,
                    source_ref=f"row={index};gene={gene_id}")
                stats["metabolic_edges_invalid"] += 1
            continue
        if role not in {"product", "consume"}:
            net.add_unresolved(
                "reaction_metabolite", source=reaction_node,
                target=metabolite, source_type="reaction",
                target_type="metabolite", reason=f"role_{role or 'unknown'}",
                detail=f"role={role or 'unknown'}",
                source_artifact=artifact, source_ref=f"row={index}")
            stats["metabolic_edges_skipped"] += 1
            continue
        if role == "consume":
            stats["metabolic_edges_consumes"] += 1
            consume_node = net.add_metabolite(
                metabolite, artifact,
                f"role=consume;rhea={first(row, 'rhea_id')};"
                f"chebi={first(row, 'chebi')}")
            if not consume_node:
                stats["metabolic_edges_invalid"] += 1
                continue
            net.add_edge(
                reaction_node, consume_node, "reaction_consumes", sign="-",
                status="curated_reference", claim_level="curated_reference",
                evidence=(f"rhea={first(row, 'rhea_id')};role=consume;"
                          f"direction={first(row, 'direction')};"
                          f"substrate={metabolite};{first(row, 'evidence')}"),
                source_artifact=artifact,
                source_ref=(f"row={index};gene={gene_id};reaction={label};"
                            f"metabolite={metabolite}"),
            )
            stats["reaction_consumes_edges"] = stats.get(
                "reaction_consumes_edges", 0) + 1
            continue
        if status_in != "edge":
            net.add_unresolved(
                "reaction_metabolite", source=reaction_node,
                target=metabolite, source_type="reaction",
                target_type="metabolite",
                reason=(f"status_{status_in}" if status_in
                        else "status_missing"),
                detail=(f"role=product;status={status_in or 'unknown'};"
                        "solo status=edge es biosíntesis"),
                source_artifact=artifact,
                source_ref=f"row={index};gene={gene_id};reaction={label}",
                evidence=first(row, "evidence"))
            stats["metabolic_edges_products_skipped"] += 1
            continue
        metabolite_node = net.add_metabolite(
            metabolite, artifact,
            f"role=product;rhea={first(row, 'rhea_id')};"
            f"chebi={first(row, 'chebi')}")
        if not metabolite_node:
            net.add_unresolved(
                "reaction_metabolite", source=reaction_node,
                target=metabolite, source_type="reaction",
                target_type="metabolite", reason="empty_metabolite_key",
                detail=f"metabolite={metabolite!r}",
                source_artifact=artifact, source_ref=f"row={index}")
            stats["metabolic_edges_invalid"] += 1
            continue
        net.add_edge(
            reaction_node, metabolite_node, "reaction_metabolite",
            sign="+", status="curated_reference",
            claim_level="curated_reference",
            evidence=(f"rhea={first(row, 'rhea_id')};role=product;"
                      f"status=edge;direction={first(row, 'direction')};"
                      f"product={metabolite};{first(row, 'evidence')}"),
            source_artifact=artifact,
            source_ref=(f"row={index};gene={gene_id};reaction={label};"
                        f"metabolite={metabolite}"),
        )
        stats["reaction_metabolite_edges"] += 1


def _load_rhea_fallback(paths: InputPaths, genes: Mapping[str, Any],
                        stats: Counter[str]) -> tuple[
                            dict[str, list[dict[str, Any]]], dict[str, str]]:
    """Carga el mínimo de Rhea necesario para el respaldo.

    Devuelve ``master -> participantes elegidos`` y un mapa de nombres ChEBI.
    No se descarga nada: si faltan tablas, el respaldo no está disponible.
    """
    if not paths.rhea_participants.exists() or not paths.rhea2ec.exists():
        stats["rhea_fallback_available"] = 0
        return {}, {}

    names: dict[str, str] = {}
    for line in paths.chebi_names.read_text(
            encoding="utf-8-sig", errors="replace").splitlines() \
            if paths.chebi_names.exists() else []:
        parts = line.rstrip("\n").split("\t")
        if len(parts) < 2:
            continue
        chebi = text(parts[0]).upper()
        name = text(parts[1])
        if chebi.startswith("CHEBI:") and name:
            names[chebi] = name

    ecs = {ec for info in genes.values()
           for ec in split_tokens(info.get("ec")) if _EC_RE.match(ec)}
    accs = {text(info.get("acc")) for info in genes.values()
            if text(info.get("acc"))}
    ec_to_master: dict[str, set[str]] = defaultdict(set)
    for row in read_tsv(paths.rhea2ec):
        ec = first(row, "ID", "EC", "EC_NUMBER")
        master = _strip_rhea(first(row, "MASTER_ID", "RHEA_ID"))
        if ec in ecs and master:
            ec_to_master[ec].add(master)
    acc_to_master: dict[str, set[str]] = defaultdict(set)
    for row in read_tsv(paths.rhea2uniprot):
        acc = first(row, "ID", "ACC", "UNIPROT", "UNIPROT_ACC")
        master = _strip_rhea(first(row, "MASTER_ID", "RHEA_ID"))
        if acc in accs and master:
            acc_to_master[acc].add(master)

    relevant = {master for masters in ec_to_master.values()
                for master in masters}
    relevant.update(master for masters in acc_to_master.values()
                    for master in masters)
    grouped: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for row in read_tsv(paths.rhea_participants):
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
        grouped[master].append({
            "role": role,
            "chebi": chebi,
            "name": names.get(chebi, chebi),
            "direction": text(first(row, "DIRECTION_TYPE", "DIRECTION")).upper()
            or "UN",
            "transport": text(first(row, "TRANSPORT")).casefold() in {
                "true", "1", "yes", "t"},
        })

    chosen: dict[str, list[dict[str, Any]]] = {}
    for master, rows in grouped.items():
        directions = {row["direction"] for row in rows}
        direction = next((value for value in ("UN", "LR", "RL", "BI")
                          if value in directions), "UN")
        chosen[master] = [row for row in rows
                          if row["direction"] == direction]
    stats["rhea_fallback_available"] = 1
    stats["rhea_ec_mapped"] = len(ec_to_master)
    stats["rhea_acc_mapped"] = len(acc_to_master)
    stats["rhea_masters"] = len(chosen)
    return chosen, names


def _add_metabolic_rhea(net: Network, paths: InputPaths, genome: str,
                        genes: Mapping[str, Mapping[str, str]],
                        stats: Counter[str],
                        max_products: int) -> None:
    participants, _names = _load_rhea_fallback(paths, genes, stats)
    if not participants:
        stats["metabolic_edges_source"] = "not_available"
        return
    stats["metabolic_edges_source"] = "rhea_fallback"
    artifact = _join_unique((
        _display(paths.rhea_participants, paths.data_root, paths.out_root),
        _display(paths.rhea2ec, paths.data_root, paths.out_root)
        if paths.rhea2ec.exists() else "",
        _display(paths.rhea2uniprot, paths.data_root, paths.out_root)
        if paths.rhea2uniprot.exists() else "",
    ))

    # La EC del gen manda para la etiqueta; la accesión solo aporta masters.
    ec_to_master: dict[str, set[str]] = defaultdict(set)
    acc_to_master: dict[str, set[str]] = defaultdict(set)
    for row in read_tsv(paths.rhea2ec):
        ec = first(row, "ID", "EC", "EC_NUMBER")
        master = _strip_rhea(first(row, "MASTER_ID", "RHEA_ID"))
        if ec and master:
            ec_to_master[ec].add(master)
    for row in read_tsv(paths.rhea2uniprot):
        acc = first(row, "ID", "ACC", "UNIPROT", "UNIPROT_ACC")
        master = _strip_rhea(first(row, "MASTER_ID", "RHEA_ID"))
        if acc and master:
            acc_to_master[acc].add(master)

    for gene_id, info in sorted(genes.items()):
        ecs = [ec for ec in split_tokens(info.get("ec"))
               if _EC_RE.match(ec)]
        masters: set[str] = set()
        for ec in ecs:
            masters.update(ec_to_master.get(ec, ()))
        acc = text(info.get("acc"))
        if acc:
            masters.update(acc_to_master.get(acc, ()))
        if not masters:
            continue
        gene_label = info.get("gene_name") or gene_id
        gene_node = net.add_gene(
            gene_id, gene_label, artifact, f"gene={gene_label}")
        for master in sorted(masters):
            title = ecs[0] if ecs else f"RHEA:{master}"
            reaction_node = net.add_reaction(
                title, artifact,
                f"rhea={master};fallback=rhea_participants")
            net.add_edge(
                gene_node, reaction_node, "gene_reaction",
                sign="+", status="curated_reference",
                claim_level="curated_reference",
                evidence=(f"gene={gene_label};rhea={master};"
                          "fallback=rhea_participants"),
                source_artifact=artifact,
                source_ref=f"gene={gene_id};rhea={master}",
            )
            stats["gene_reaction_edges"] += 1
            rows = participants.get(master, [])
            transport = any(row["transport"] for row in rows)
            products = [row for row in rows if row["role"] == "products"]
            if transport:
                net.add_unresolved(
                    "reaction_metabolite", source=reaction_node,
                    target=products[0]["name"] if products else "",
                    source_type="reaction", target_type="metabolite",
                    reason="transport_reaction",
                    detail=(f"rhea={master};TRANSPORT=true;no se publica "
                            "biosíntesis ni importe"),
                    source_artifact=artifact,
                    source_ref=f"gene={gene_id};rhea={master}")
                stats["metabolic_edges_transport_reactions"] += 1
                continue
            for product in products[:max_products]:
                metabolite_node = net.add_metabolite(
                    product["name"], artifact,
                    f"rhea={master};chebi={product['chebi']};role=product")
                if not metabolite_node:
                    net.add_unresolved(
                        "reaction_metabolite", source=reaction_node,
                        target=product["name"], source_type="reaction",
                        target_type="metabolite",
                        reason="empty_metabolite_key",
                        detail=f"chebi={product['chebi']}",
                        source_artifact=artifact,
                        source_ref=f"gene={gene_id};rhea={master}")
                    continue
                net.add_edge(
                    reaction_node, metabolite_node, "reaction_metabolite",
                    sign="+", status="curated_reference",
                    claim_level="curated_reference",
                    evidence=(f"rhea={master};chebi={product['chebi']};"
                              "role=product;fallback=rhea_participants"),
                    source_artifact=artifact,
                    source_ref=(f"gene={gene_id};rhea={master};"
                                f"chebi={product['chebi']}"),
                )
                stats["reaction_metabolite_edges"] += 1
            if len(products) > max_products:
                stats["rhea_products_truncated"] += (
                    len(products) - max_products)


def _add_effectors(net: Network, paths: InputPaths, genome: str,
                   stats: Counter[str]) -> None:
    if not paths.effector_edges.exists():
        return
    artifact = _display(paths.effector_edges, paths.data_root,
                        paths.out_root)
    for index, row in enumerate(read_tsv(paths.effector_edges), start=1):
        if not _row_matches_genome(row, genome):
            stats["effector_genome_mismatch"] += 1
            continue
        stats["effector_rows"] += 1
        tf = first(row, "tf", "regulator")
        effector = first(row, "effector", "metabolite")
        status_in = first(row, "status").casefold()
        if not tf:
            net.add_unresolved(
                "metabolite_tf", source=effector, target="",
                source_type="metabolite", target_type="tf",
                reason="missing_field", detail="tf_effector_edges sin tf",
                source_artifact=artifact, source_ref=f"row={index}")
            stats["effector_rows_invalid"] += 1
            continue
        if not effector or status_in in {"no_data", "not_checked"}:
            stats["effector_rows_empty"] += 1
            continue
        effector_type = first(row, "effector_type", "type").casefold()
        if "protein" in effector_type:
            net.add_unresolved(
                "metabolite_tf", source=effector, target=f"tf:{tf}",
                source_type="metabolite", target_type="tf",
                reason="unsupported_effector_type",
                detail=f"effector_type={effector_type or 'unknown'}",
                source_artifact=artifact,
                source_ref=f"row={index};tf={tf};effector={effector}")
            stats["effector_protein_skipped"] += 1
            continue
        is_condition = ("condition" in effector_type
                        or "environment" in effector_type)
        is_import = ("import" in effector_type
                     or "transport" in effector_type)
        if is_condition:
            effector_node = net.add_condition(
                effector, artifact, f"effector={effector}")
            edge_type = "condition_tf"
            stats["condition_tf_rows"] += 1
        else:
            effector_node = net.add_metabolite(
                effector, artifact, f"effector={effector}")
            edge_type = "metabolite_tf"
            stats["metabolite_tf_rows"] += 1
        if not effector_node:
            net.add_unresolved(
                edge_type, source=effector, target=f"tf:{tf}",
                source_type=("condition" if is_condition else "metabolite"),
                target_type="tf", reason="empty_effector_key",
                detail=f"effector={effector!r}",
                source_artifact=artifact, source_ref=f"row={index}")
            stats["effector_rows_empty"] += 1
            continue
        tf_node = net.add_tf(tf, artifact, f"tf={tf}")
        declared_conflict = (
            first(row, "conflict").casefold() in {"yes", "true", "1"}
            or status_in == "conflict")
        status = "conflict" if declared_conflict else (status_in or "candidate")
        claim = first(row, "claim_level") or (
            "unknown" if declared_conflict else "candidate")
        net.add_edge(
            effector_node, tf_node, edge_type,
            sign=first(row, "sign"),
            status=status,
            claim_level=claim,
            evidence=(first(row, "evidence")
                      or (f"sources={first(row, 'sources')};"
                          f"source={first(row, 'source')}")),
            source_artifact=artifact,
            source_ref=(f"row={index};tf={tf};effector={effector};"
                        f"pmid={first(row, 'pmid')};"
                        f"n_sources={first(row, 'n_sources')}"),
            conflict=declared_conflict,
        )
        stats["effector_used"] += 1
        if is_import:
            stats["effector_import_rows"] += 1


def _add_ligand_evidence(net: Network, paths: InputPaths, genome: str,
                         stats: Counter[str]) -> None:
    if not paths.ligand_edges.exists():
        return
    artifact = _display(paths.ligand_edges, paths.data_root,
                        paths.out_root)
    for index, row in enumerate(read_tsv(paths.ligand_edges), start=1):
        if not _row_matches_genome(row, genome):
            stats["ligand_genome_mismatch"] += 1
            continue
        stats["ligand_rows"] += 1
        tf = first(row, "tf", "regulator")
        ligand = first(row, "ligand", "metabolite")
        status_in = first(row, "status").casefold()
        if not tf or not ligand or status_in in {"no_data", "not_checked"}:
            stats["ligand_rows_empty"] += 1
            continue
        ligand_type = first(row, "ligand_type", "type").casefold()
        if "protein" in ligand_type:
            net.add_unresolved(
                "metabolite_tf", source=ligand, target=f"tf:{tf}",
                source_type="metabolite", target_type="tf",
                reason="unsupported_ligand_type",
                detail=f"ligand_type={ligand_type or 'unknown'}",
                source_artifact=artifact,
                source_ref=f"row={index};tf={tf};ligand={ligand}")
            stats["ligand_protein_skipped"] += 1
            continue
        if "condition" in ligand_type or "environment" in ligand_type:
            ligand_node = net.add_condition(
                ligand, artifact, f"ligand={ligand}")
            edge_type = "condition_tf"
        else:
            ligand_node = net.add_metabolite(
                ligand, artifact, f"ligand={ligand}")
            edge_type = "metabolite_tf"
        if not ligand_node:
            net.add_unresolved(
                edge_type, source=ligand, target=f"tf:{tf}",
                source_type=("condition" if "condition" in ligand_type
                             else "metabolite"),
                target_type="tf", reason="empty_ligand_key",
                detail=f"ligand={ligand!r}",
                source_artifact=artifact, source_ref=f"row={index}")
            stats["ligand_rows_empty"] += 1
            continue
        tf_node = net.add_tf(tf, artifact, f"tf={tf}")
        claim = normalize_claim(
            first(row, "claim_level") or "structural_candidate")
        net.add_edge(
            ligand_node, tf_node, edge_type,
            sign="unknown",
            status=status_in or "ligand_candidate",
            claim_level=claim,
            evidence=(first(row, "evidence")
                      or (f"pocket_id={first(row, 'pocket_id')};"
                          f"source={first(row, 'source')}")),
            source_artifact=artifact,
            source_ref=(f"row={index};tf={tf};ligand={ligand};"
                        f"pocket_id={first(row, 'pocket_id')};"
                        f"ligand_type={ligand_type or 'unknown'}"),
        )
        stats["ligand_used"] += 1


def _add_transport(net: Network, paths: InputPaths, genome: str,
                   stats: Counter[str]) -> None:
    if not paths.transport_edges.exists():
        return
    artifact = _display(paths.transport_edges, paths.data_root,
                        paths.out_root)
    for index, row in enumerate(read_tsv(paths.transport_edges), start=1):
        if not _row_matches_genome(row, genome):
            stats["transport_genome_mismatch"] += 1
            continue
        stats["transport_rows"] += 1
        metabolite = first(row, "metabolite")
        status_in = first(row, "status").casefold()
        direction = first(row, "direction").casefold()
        if not metabolite:
            net.add_unresolved(
                "environment_metabolite", source="", target="",
                source_type="environment", target_type="metabolite",
                reason="missing_field",
                detail="transport_edges sin metabolite",
                source_artifact=artifact, source_ref=f"row={index}")
            continue
        if status_in != "transport_reviewed" or direction != "import":
            reasons = []
            if status_in != "transport_reviewed":
                reasons.append(f"status_{status_in or 'missing'}")
            if direction != "import":
                reasons.append(f"direction_{direction or 'missing'}")
            net.add_unresolved(
                "environment_metabolite", source="environment:extracellular",
                target=f"metabolite:{normalize_metabolite(metabolite)}",
                source_type="environment", target_type="metabolite",
                reason="+".join(reasons),
                detail=(f"status={status_in or 'unknown'};"
                        f"direction={direction or 'unknown'};"
                        "solo transport_reviewed/import es un importe"),
                source_artifact=artifact,
                source_ref=(f"row={index};metabolite={metabolite};"
                            f"transporter={first(row, 'transporter')}"),
                evidence=first(row, "evidence"))
            stats["transport_rows_not_import"] += 1
            continue
        environment_node = net.add_environment(
            artifact, f"direction={direction}")
        metabolite_node = net.add_metabolite(
            metabolite, artifact,
            f"transport={first(row, 'transporter')}")
        if not metabolite_node:
            net.add_unresolved(
                "environment_metabolite",
                source="environment:extracellular", target=metabolite,
                source_type="environment", target_type="metabolite",
                reason="empty_metabolite_key",
                detail=f"metabolite={metabolite!r}",
                source_artifact=artifact, source_ref=f"row={index}")
            continue
        net.add_edge(
            environment_node, metabolite_node, "environment_metabolite",
            sign="+", status="transport_reviewed",
            claim_level="curated_reference",
            evidence=(first(row, "evidence")
                      or (f"transporter={first(row, 'transporter')};"
                          f"rhea={first(row, 'rhea_id')}")),
            source_artifact=artifact,
            source_ref=(f"row={index};metabolite={metabolite};"
                        f"gene={first(row, 'gene')};"
                        f"transporter={first(row, 'transporter')};"
                        f"rhea={first(row, 'rhea_id')}"),
        )
        stats["environment_metabolite_edges"] += 1


# ---------------------------------------------------------------------------
# Construcción y resumen
# ---------------------------------------------------------------------------
def _warnings(paths: InputPaths, stats: Mapping[str, Any],
              nodes: Sequence[Mapping[str, Any]]) -> list[str]:
    warnings: list[str] = []
    if not paths.regulon.exists():
        warnings.append("Sin regulon.json: no hay aristas TF→operón.")
    elif not stats.get("tf_operon_edges"):
        warnings.append(
            "regulon.json existe pero no aportó aristas TF→operón válidas.")
    if not paths.sigma.exists():
        warnings.append(
            "Sin sigma_promoters.tsv: no hay aristas sigma→operón.")
    elif not stats.get("sigma_operon_edges"):
        warnings.append(
            "sigma_promoters.tsv existe pero no aportó aristas sigma→operón.")
    if not paths.operon_genes.exists() and not paths.operons.exists():
        warnings.append(
            "Sin operon_genes.tsv ni operons.tsv: no hay operón→gen.")
    if not paths.genes.exists():
        warnings.append(
            "Sin genes.tsv: los genes solo se etiquetan desde las tablas de "
            "operones.")
    if stats.get("metabolic_edges_source") == "reused":
        if not stats.get("reaction_metabolite_edges"):
            warnings.append(
                "reaction_metabolite.tsv no aportó aristas "
                "role=product/status=edge; no se inventa biosíntesis.")
    elif stats.get("metabolic_edges_source") == "rhea_fallback":
        warnings.append(
            "Sin reaction_metabolite.tsv: se usó Rhea como respaldo; no se "
            "recalculó la tabla de metabolic_edges.")
    elif stats.get("metabolic_edges_source") == "disabled":
        warnings.append(
            "Respaldo Rhea desactivado y sin reaction_metabolite.tsv: no hay "
            "gen→reacción→metabolito.")
    else:
        warnings.append(
            "Sin reaction_metabolite.tsv ni Rhea disponible: no hay "
            "gen→reacción→metabolito.")
    if not paths.effector_edges.exists():
        warnings.append(
            "Sin tf_effector_edges.tsv: no hay metabolito/condición→TF.")
    if not paths.transport_edges.exists():
        warnings.append(
            "Sin transport_edges.tsv: no hay environment→metabolito; no se "
            "inventa un importe.")
    elif not stats.get("environment_metabolite_edges"):
        warnings.append(
            "transport_edges.tsv no aportó status=transport_reviewed + "
            "direction=import; no se creó environment→metabolito.")
    conflict = stats.get("conflict_edges", 0)
    if conflict:
        warnings.append(
            f"{conflict} aristas quedaron en conflicto; el signo no se "
            "resolvió en silencio.")
    if stats.get("unresolved"):
        warnings.append(
            f"{stats['unresolved']} filas quedaron sin arista; revisa "
            "unresolved.tsv.")
    if not nodes:
        warnings.append("La red quedó vacía: no hay entradas utilizables.")
    return warnings




def _add_transport_inference(net: Network, paths: InputPaths, genome: str,
                             stats: Counter[str]) -> None:
    """Publica importe inferido como evidencia suave, nunca reviewed."""
    if not paths.transport_inference.exists():
        stats["transport_inference_edges"] = 0
        return
    artifact = _display(paths.transport_inference, paths.data_root,
                        paths.out_root)
    for index, row in enumerate(read_tsv(paths.transport_inference), start=1):
        if not _row_matches_genome(row, genome):
            continue
        direction = text(first(row, "direction")).casefold()
        status_in = text(first(row, "status")).casefold()
        if direction not in {"import_candidate", "import"} and status_in not in {
                "import_candidate", "transport_candidate"}:
            continue
        metabolite = first(row, "metabolite")
        if not metabolite:
            continue
        env = net.add_environment("environment:extracellular",
                                  "inferred-import")
        met = net.add_metabolite(metabolite, artifact, "transport-inference")
        if not met:
            continue
        net.add_edge(
            env, met, "environment_metabolite", sign="+",
            status="soft_inference", claim_level="soft_inference",
            evidence=(f"transport_inference;score={first(row, 'score')};"
                      f"reasons={first(row, 'reasons')};"
                      f"{first(row, 'evidence')}"),
            source_artifact=artifact,
            source_ref=(f"row={index};gene={first(row, 'gene')};"
                        f"direction={direction};"
                        f"transporter={first(row, 'transporter_family')}"),
        )
        stats["transport_inference_edges"] += 1

def _add_coding_edges(net: Network, genes: Mapping[str, Mapping[str, str]],
                      index: Mapping[str, str], stats: Counter[str]) -> None:
    """Conecta gen que codifica un TF con su nodo TF (solo autoregulación)."""
    tf_map = {normalize_name(node.label): node.node_id
              for node in net.nodes.values()
              if node.node_type == "tf"}
    for gene_id, info in genes.items():
        for token in (info.get("gene_name"), info.get("locus_tag"),
                      info.get("gene_id")):
            key = normalize_name(token)
            if not key:
                continue
            tf_node = tf_map.get(key, "")
            if tf_node and tf_node in net.nodes:
                gene_node = f"gene:{gene_id}"
                net.add_edge(
                    gene_node, tf_node, "gene_tf", sign="+",
                    status="coding", claim_level="structural_candidate",
                    evidence=f"gene={info.get('gene_name') or gene_id};"
                             "codifica el TF; no es arista regulatoria",
                    source_artifact="genes.tsv",
                    source_ref=f"gene={gene_id}")
                stats["gene_tf_edges"] += 1
                break


def build(data_root: Path, out_root: Path, genome: str,
          options: Mapping[str, Any] | None = None) -> dict[str, Any]:
    """Construye nodos/aristas/procedencia para un genoma, sin escribir."""
    opts = _options(options)
    paths = resolve_inputs(data_root, out_root, genome)
    net = Network(max_unresolved=int(opts["max_unresolved"]))
    stats: Counter[str] = Counter()
    stats["metabolic_edges_source"] = "not_available"

    regulon_edges, regulon_labels, _ = _regulon_payload(paths.regulon)
    operon_labels = _operon_labels(paths, regulon_labels)

    # 1. Genes: se publican todos los de genes.tsv como anotación.
    genes, gene_index = _load_genes(paths.genes)
    gene_artifact = _display(paths.genes, paths.data_root, paths.out_root)
    for gene_id, info in genes.items():
        evidence = f"gene_name={info['gene_name']}"
        if info.get("ec"):
            evidence += f";ec={info['ec']}"
        if info.get("acc"):
            evidence += f";acc={info['acc']}"
        net.add_gene(gene_id, info["gene_name"], gene_artifact, evidence)
    stats["genes_annotated"] = len(genes)

    # 2. TF→operón, sigma→operón, operón→gen.
    _add_regulon(net, paths, genome, operon_labels, stats)
    if opts["include_sigma"]:
        _add_sigma(net, paths, genome, operon_labels, stats)
    _add_operon_genes(net, paths, genome, operon_labels, genes, stats)
    _add_coding_edges(net, genes, gene_index, stats)

    # 3. Metabolismo: reutilizar tabla; Rhea solo si la tabla falta.
    if paths.metabolic_edges.exists():
        stats["metabolic_edges_source"] = "reused"
        _add_metabolic_reused(net, paths, genome, genes, gene_index, stats)
    elif opts["rhea_fallback"]:
        _add_metabolic_rhea(net, paths, genome, genes, stats,
                            int(opts["max_metabolites_per_reaction"]))
    else:
        stats["metabolic_edges_source"] = "disabled"

    # 4. Efectores y apoyo estructural.
    _add_effectors(net, paths, genome, stats)
    if opts["include_ligand_evidence"]:
        _add_ligand_evidence(net, paths, genome, stats)

    # 5. Transporte/importe.
    if opts["include_transport"]:
        _add_transport(net, paths, genome, stats)
    _add_transport_inference(net, paths, genome, stats)

    net.finalize()
    node_rows = net.node_rows()
    edge_rows = net.edge_rows()
    unresolved_rows = net.unresolved_rows()
    by_node_type = Counter(row["node_type"] for row in node_rows)
    by_edge_type = Counter(row["edge_type"] for row in edge_rows)
    for edge_type in EDGE_TYPES:
        stats[f"{edge_type}_edges"] = by_edge_type.get(edge_type, 0)
    stats["nodes"] = len(node_rows)
    stats["edges"] = len(edge_rows)
    stats["unresolved"] = len(unresolved_rows)
    stats["unresolved_truncated"] = net.truncated_unresolved
    stats["merged_edges"] = net.merged_edges
    stats["conflict_edges"] = sum(
        1 for row in edge_rows if row["conflict"] == "yes")
    stats["by_node_type"] = dict(sorted(by_node_type.items()))
    stats["by_edge_type"] = dict(sorted(by_edge_type.items()))

    warnings = _warnings(paths, stats, node_rows)
    regulation_sigma = (paths.data_root / "regulation" / genome /
                        "sigma_promoters.tsv")
    if not paths.sigma.exists():
        sigma_source = "missing"
    elif paths.sigma == regulation_sigma:
        sigma_source = "regulation"
    else:
        sigma_source = "data_sigma"
    sources = {
        "metabolic_edges": stats["metabolic_edges_source"],
        "sigma_promoters": sigma_source,
        "operon_genes": stats.get("operon_genes_source", "missing"),
        "transport_edges": (
            "reused" if paths.transport_edges.exists() else "missing"),
        "effector_consensus": (
            "reused" if paths.effector_edges.exists() else "missing"),
        "tf_ligand_evidence": (
            "reused" if paths.ligand_edges.exists() else "missing"),
    }
    summary = {
        "module": MODULE_ID,
        "version": VERSION,
        "genome": genome,
        "status": "ok" if node_rows else "empty",
        "contract": {
            "nodes": list(NODE_COLUMNS),
            "edges": list(EDGE_COLUMNS),
            "unresolved": list(UNRESOLVED_COLUMNS),
        },
        "inputs": paths.summary(sources),
        "counts": {
            "nodes": len(node_rows),
            "edges": len(edge_rows),
            "unresolved": len(unresolved_rows),
            "unresolved_truncated": net.truncated_unresolved,
            "merged_edges": net.merged_edges,
            "conflict_edges": stats["conflict_edges"],
            "by_node_type": stats["by_node_type"],
            "by_edge_type": stats["by_edge_type"],
            **{key: value for key, value in sorted(stats.items())
               if isinstance(value, int)
               and key not in {"nodes", "edges", "unresolved"}},
        },
        "warnings": warnings,
        "rules": list(RULES),
        "limitations": list(LIMITATIONS),
        "benchmark": {
            "status": "partial",
            "gold": "no_gold",
            "metric": ("nodos/aristas con procedencia, conflictos y "
                       "no resueltos"),
            "note": ("No hay gold universal de la red regulatoria por "
                     "genoma; no se reporta F1."),
        },
    }
    return {
        "genome": genome,
        "paths": paths,
        "options": opts,
        "nodes": node_rows,
        "edges": edge_rows,
        "unresolved": unresolved_rows,
        "stats": stats,
        "summary": summary,
        "warnings": warnings,
    }


# ---------------------------------------------------------------------------
# Escritura y ejecución
# ---------------------------------------------------------------------------
def write_tsv(path: Path, rows: Iterable[Mapping[str, Any]],
              columns: Sequence[str]) -> None:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(
            fh, fieldnames=list(columns), delimiter="\t",
            lineterminator="\n", extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow({column: row.get(column, "") for column in columns})


def write_result(result: Mapping[str, Any], out_root: Path) -> dict[str, Path]:
    """Escribe las cuatro salidas canónicas y devuelve sus rutas."""
    outdir = Path(out_root) / MODULE_ID / text(result["genome"])
    nodes = outdir / "nodes.tsv"
    edges = outdir / "edges.tsv"
    unresolved = outdir / "unresolved.tsv"
    summary = outdir / "summary.json"
    write_tsv(nodes, result["nodes"], NODE_COLUMNS)
    write_tsv(edges, result["edges"], EDGE_COLUMNS)
    write_tsv(unresolved, result["unresolved"], UNRESOLVED_COLUMNS)
    summary.parent.mkdir(parents=True, exist_ok=True)
    summary.write_text(
        json.dumps(result["summary"], ensure_ascii=False, indent=2),
        encoding="utf-8")
    return {"nodes": nodes, "edges": edges, "unresolved": unresolved,
            "summary": summary}


@credit("SRC:regulondb", "SRC:prodoric", "SRC:dbtbs", role="curaduría regulatoria")
@credit("SRC:rhea", "SRC:chebi", role="reacciones y metabolitos")
def run_fn(ctx: RunContext, genome: Any = None) -> ModuleResult:
    data = resolve_data_root(Path(ctx.data_root))
    out = resolve_out_root(Path(ctx.out_root))
    options = _options(ctx.config)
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
                error=("Selecciona un genoma (hay "
                       f"{len(available)} con genes.tsv)."))
    if not _safe_genome(genome):
        return ModuleResult(MODULE_ID, False, error="Genoma inválido.")

    paths = resolve_inputs(data, out, genome)
    if not any(path.exists() for path in (
            paths.regulon, paths.genes, paths.operon_genes,
            paths.metabolic_edges, paths.effector_edges)):
        return ModuleResult(
            MODULE_ID, False,
            error=(f"No hay entradas para {genome}: faltan regulon.json, "
                   "genes.tsv, operon_genes.tsv, metabolic_edges y "
                   "effector_consensus."))

    result = build(data, out, genome, options)
    outputs = write_result(result, out)
    metrics = {
        "nodes": len(result["nodes"]),
        "edges": len(result["edges"]),
        "unresolved": len(result["unresolved"]),
        "conflict_edges": result["stats"]["conflict_edges"],
        "by_edge_type": result["stats"]["by_edge_type"],
        "metabolic_edges_source": result["stats"]["metabolic_edges_source"],
    }
    return ModuleResult(
        MODULE_ID, True, outputs=outputs, metrics=metrics,
        warnings=result["warnings"])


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
    rhea = data / "metabolism" / "tsv"
    detail = {
        "n_genomes_with_genes": len(genomes),
        "genomes": genomes[:20],
        "rhea_participants": (rhea / "rhea_participants.tsv").exists(),
        "rhea2ec": (rhea / "rhea2ec.tsv").exists(),
        "sigma_alt": (data / "sigma").exists(),
        "note": ("out/metabolic_edges y out/transport_edges son opcionales; "
                 "si faltan se usa Rhea como respaldo."),
    }
    return ModuleStatus(not reasons, tuple(reasons), detail)


def _status_mode(data_root: Path, mode: str) -> ModuleStatus:
    if mode == "species":
        return _status(data_root)
    return ModuleStatus(False, (f"Modo no soportado: {mode}",))


def _selftest() -> str:
    import tempfile

    with tempfile.TemporaryDirectory(prefix="regulatory_network_selftest_") as tmp:
        root = Path(tmp)
        data = root / "data"
        out = root / "out"
        reg = data / "regulation" / "g"
        reg.mkdir(parents=True)
        (reg / "regulon.json").write_text(json.dumps({
            "genome": "g",
            "nodes": [{"id": "O1", "type": "operon", "label": "O1"}],
            "edges": [
                {"tf": "A", "target_operon": "O1", "target_label": "O1",
                 "sign": "-", "source": "documented", "status": "validated",
                 "target_genes": "gA", "evidence": "synthetic documented"},
                {"tf": "B", "target_operon": "O1", "sign": "+",
                 "source": "documented", "status": "validated",
                 "target_genes": "gA", "evidence": "synthetic documented"},
            ],
        }), encoding="utf-8")
        (reg / "operons.tsv").write_text(
            "operon_id\tlabel\tgenes\tgene_names\n"
            "O1\tO1\tgA\tgA\n", encoding="utf-8")
        (reg / "operon_genes.tsv").write_text(
            "operon_id\tposition\tgene_id\tgene_name\n"
            "O1\t1\tgA\tgA\n", encoding="utf-8")
        (reg / "genes.tsv").write_text(
            "genome\tgene_id\tgene_name\tec\tacc\tstatus\n"
            "g\tgA\tgA\t1.1.1.1\tP1\tvalidated\n", encoding="utf-8")
        (data / "sigma" / "g").mkdir(parents=True)
        (data / "sigma" / "g" / "sigma_promoters.tsv").write_text(
            "genome\toperon_id\toperon_label\tsigma\tsigma_status\tstatus\t"
            "confidence\tscore\tpvalue\tevidence\n"
            "g\tO1\tO1\tsigma70\tassigned\tconsensus\thigh\t9.0\t0.01\t"
            "synthetic PWM\n", encoding="utf-8")
        (out / "metabolic_edges" / "g").mkdir(parents=True)
        (out / "metabolic_edges" / "g" / "reaction_metabolite.tsv").write_text(
            "genome\tgene\tprotein_id\tec\trhea_id\treaction_id\tdirection\t"
            "metabolite\trole\tsource\tevidence\tstatus\n"
            "g\tgA\tNP_1\t1.1.1.1\tRHEA:100\tRHEA:100\tUN\tL-tryptophan\t"
            "product\tsynthetic\tproduct\tedge\n"
            "g\tgA\tNP_1\t1.1.1.1\tRHEA:100\tRHEA:100\tUN\tsubstrateX\t"
            "consume\tsynthetic\tconsume\tconsume\n"
            "g\tgA\tNP_1\t1.1.1.1\tRHEA:100\tRHEA:100\tUN\ttransportX\t"
            "product\tsynthetic\ttransport\ttransport_reaction\n",
            encoding="utf-8")
        (out / "transport_edges" / "g").mkdir(parents=True)
        (out / "transport_edges" / "g" / "transport_edges.tsv").write_text(
            "genome\tgene\tmetabolite\tdirection\ttransporter\trhea_id\t"
            "source\tevidence\tstatus\n"
            "g\tgA\tL-tryptophan\timport\tT1\tRHEA:300\tsynthetic\t"
            "reviewed\ttransport_reviewed\n"
            "g\tgA\tL-tryptophan\texport\tT1\tRHEA:300\tsynthetic\t"
            "not-import\ttransport_reviewed\n"
            "g\tgA\tL-tryptophan\timport\tT1\tRHEA:300\tsynthetic\t"
            "not-checked\tnot_checked\n", encoding="utf-8")
        (out / "effector_consensus" / "g").mkdir(parents=True)
        (out / "effector_consensus" / "g" / "tf_effector_edges.tsv").write_text(
            "genome\ttf\teffector\teffector_type\tsign\tstatus\tclaim_level\t"
            "conflict\tevidence\tpmid\tn_sources\tsources\n"
            "g\tA\tL-tryptophan\tmetabolite\t-\tconsensus\t"
            "curated_reference\tno\tsynthetic\t1\t2\tcurated\n"
            "g\tB\tL-tryptophan\tmetabolite\t+\tconsensus\t"
            "curated_reference\tno\tsynthetic\t1\t2\tcurated\n"
            "g\tA\tcAMP\tmetabolite\t+\tconflict\tcurated_reference\tyes\t"
            "synthetic\t2\t2\tcurated\n"
            "g\tB\tanaerobic\tcondition\t+\tconsensus\tcurated_reference\t"
            "no\tsynthetic\t3\t1\tcontext\n"
            "g\tA\tproteinX\tprotein\t+\tconsensus\tcandidate\tno\t"
            "synthetic\t4\t1\torthology\n",
            encoding="utf-8")
        (out / "tf_ligand_evidence" / "g").mkdir(parents=True)
        (out / "tf_ligand_evidence" / "g" / "tf_ligand_edges.tsv").write_text(
            "genome\ttf\tligand\tligand_type\tpocket_id\tsource\tevidence\t"
            "claim_level\tstatus\n"
            "g\tA\tL-tryptophan\tmetabolite\tP1\teffector_structure\t"
            "synthetic pocket\tstructural_candidate\tligand_candidate\n",
            encoding="utf-8")

        result = build(data, out, "g")
        edges = result["edges"]
        assert result["nodes"], result
        assert len(edges) == 12, result["summary"]["counts"]
        assert len(result["unresolved"]) == 4, result["unresolved"]
        assert any(row["edge_type"] == "tf_operon" and
                   row["conflict"] == "no" for row in edges)
        assert any(row["edge_type"] == "sigma_operon" for row in edges)
        assert any(row["edge_type"] == "operon_gene" for row in edges)
        assert any(row["edge_type"] == "gene_reaction" for row in edges)
        assert any(row["edge_type"] == "reaction_metabolite" for row in edges)
        assert any(row["edge_type"] == "reaction_consumes" for row in edges)
        assert any(row["edge_type"] == "metabolite_tf" and
                   row["conflict"] == "yes" for row in edges)
        assert any(row["edge_type"] == "environment_metabolite"
                   for row in edges)
        assert result["summary"]["benchmark"]["gold"] == "no_gold"
        assert any(row["reason"] in {"transport_reaction",
                                     "status_transport_reaction"}
                   for row in result["unresolved"])
    return ("OK regulatory_network: autoprueba sintética sin red "
            "(nodos/aristas/procedencia; sin ciclos)")


MODULE = Module(
    id=MODULE_ID,
    name="Red regulatoria canónica",
    summary="Externaliza nodos, aristas y procedencia para ciclos: TF/sigma→"
            "operón, operón→gen, gen→reacción→metabolito, efector/condición→"
            "TF y ambiente→metabolito. No enumera ciclos ni usa CASES/GT.",
    order=48,
    category="regulación",
    scope="catalog_species",
    modes=("species",),
    version=VERSION,
    consumes=("regulon", "sigma_promoters", "operons", "genes",
             "metabolic_edges", "transport_edges",
             "effector_consensus", "tf_ligand_evidence",),
    produces=("regulatory_network",),
    options=(
        Option("include_sigma", "Incluir sigma→operón", "bool", True,
               help="Publica el apoyo de promotor como arista sigma_operon; "
                    "no lo convierte en validación."),
        Option("include_ligand_evidence", "Incluir apoyo estructural",
               "bool", True,
               help="Añade tf_ligand_evidence como claim estructural; no "
                    "demuestra unión in vivo."),
        Option("include_transport", "Incluir ambiente→metabolito", "bool",
               True,
               help="Solo publica status=transport_reviewed y direction=import."),
        Option("rhea_fallback", "Respaldo Rhea", "bool", True,
               help="Si falta reaction_metabolite.tsv, deriva productos de "
                    "Rhea sin inventar reacciones."),
        Option("max_unresolved", "Máximo de no resueltos (0 = todos)", "int",
               20000, min=0, max=100000, advanced=True,
               help="Cota de unresolved.tsv; el resumen declara el "
                    "truncamiento."),
        Option("max_metabolites_per_reaction", "Máximo de productos por "
               "reacción", "int", 25, min=1, max=500, advanced=True,
               help="Solo aplica al respaldo Rhea; la tabla reutilizada ya "
                    "está acotada por metabolic_edges."),
    ),
    docs="modules/regulatory_network/README.md",
    input_kind="genome",
    run_label="Construir red canónica",
    deliverable="regulatory_network",
    run_fn=run_fn,
    selftest_fn=_selftest,
    status_fn=_status,
    mode_status_fn=_status_mode,
    estimate_fn=lambda _cfg: "~1–5 s por genoma (solo lee tablas)",
)
