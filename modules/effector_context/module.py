"""Contexto de operón/ruta para proponer efectores candidatos.

El módulo no adivina un efector por nombre ni por familia. Solo propone un
metabolito cuando existe una cadena explícita y verificable:

``TF -> operón regulado -> gen miembro -> paso de ruta curado -> metabolito``

Cada eslabón sale de una tabla del proyecto. Si falta un eslabón, la fila queda
``no_data`` o ``not_checked``, nunca con un efector inventado.
"""
from __future__ import annotations

import csv
import json
import re
import tempfile
from pathlib import Path
from typing import Any, Iterable, Mapping

from modules.base import Module, ModuleResult, ModuleStatus, Option, RunContext
from modules.credits import credit

MODULE_ID = "effector_context"

#: Contrato canónico común de la cadena de efectores (Fase 1).
CANONICAL_COLUMNS: tuple[str, ...] = (
    "genome", "tf", "reference_tf", "organism", "source_taxon",
    "effector", "effector_type", "ion", "condition", "sign", "mechanism",
    "source", "pmid", "identity", "coverage", "evalue", "evidence",
    "claim_level", "status", "n_sources", "sources", "conflict",
)

#: Columnas propias del contexto. Se añaden después del contrato canónico para
#: que un consumidor pueda leer las 22 columnas comunes sin cambiar el orden.
CONTEXT_COLUMNS: tuple[str, ...] = (
    "operon_id", "operon_genes", "target_genes", "target_gene",
    "pathway_id", "pathway", "target_id", "target", "step_ec", "step_rhea",
    "priority", "tier", "tf_edge_sign", "network_reaction", "context_kind",
)
OUTPUT_COLUMNS: tuple[str, ...] = CANONICAL_COLUMNS + CONTEXT_COLUMNS

CLAIM_LEVEL = "context_candidate"
STATUS_CANDIDATE = "context_candidate"

#: Signos de arista que se conservan en ``tf_edge_sign``. El campo canónico
#: ``sign`` queda ``unknown``: el contexto no demuestra el signo del efector.
_SIGN_MAP = {
    "+": "+", "activated": "+", "activation": "+", "activado": "+",
    "positive": "+", "up": "+",
    "-": "-", "repressed": "-", "repression": "-", "reprimido": "-",
    "negative": "-", "down": "-",
    "bend": "bend", "unknown": "unknown", "": "unknown",
}

#: Identificadores que pueden enlazar genes entre tablas.
_GENE_KEYS = ("gene_id", "locus_tag", "protein_id", "protein_accession",
              "acc", "gene_name")

_SPLIT_RE = re.compile(r"[;,]")


# ---------------------------------------------------------------------------
# Lectura tolerante
# ---------------------------------------------------------------------------
def _text(value: Any) -> str:
    return str(value or "").strip()


def _first(row: Mapping[str, Any], *keys: str) -> str:
    for key in keys:
        value = _text(row.get(key))
        if value:
            return value
    return ""


def _list(value: Any) -> list[str]:
    text = _text(value)
    if not text:
        return []
    return [part.strip() for part in _SPLIT_RE.split(text) if part.strip()]


def read_tsv(path: Path) -> list[dict[str, str]]:
    """Lee un TSV sin exigir columnas concretas; tolera BOM y filas vacías."""
    with path.open(encoding="utf-8-sig", errors="replace", newline="") as fh:
        return [row for row in csv.DictReader(fh, delimiter="\t")
                if any(_text(v) for v in row.values())]


def write_tsv(path: Path, rows: Iterable[Mapping[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(OUTPUT_COLUMNS),
                                delimiter="\t", lineterminator="\n",
                                extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow({column: row.get(column, "") for column in OUTPUT_COLUMNS})


def _relative(path: Path, root: Path) -> str:
    try:
        return path.resolve().relative_to(root.resolve()).as_posix()
    except (OSError, ValueError):
        return path.as_posix()


def _sign(value: Any) -> str:
    return _SIGN_MAP.get(_text(value).lower(), _text(value).lower() or "unknown")


def _unique(values: Iterable[Any]) -> list[str]:
    return sorted({_text(v) for v in values if _text(v)})


# ---------------------------------------------------------------------------
# Índices de contexto
# ---------------------------------------------------------------------------
def _gene_aliases(rows: Iterable[Mapping[str, Any]]) -> dict[str, str]:
    """Mapea cualquier identificador de ``genes.tsv`` al ``gene_id`` canónico."""
    aliases: dict[str, str] = {}
    for row in rows:
        canonical = _first(row, "gene_id", "locus_tag", "protein_id", "acc",
                           "gene_name")
        if not canonical:
            continue
        for key in _GENE_KEYS:
            value = _text(row.get(key))
            if value:
                aliases.setdefault(value, canonical)
    return aliases


def _operon_index(rows: Iterable[Mapping[str, Any]]) -> tuple[
        dict[str, list[dict[str, str]]], dict[str, str]]:
    by_operon: dict[str, list[dict[str, str]]] = {}
    by_gene: dict[str, str] = {}
    for row in rows:
        operon = _first(row, "operon_id", "operon")
        if not operon:
            continue
        by_operon.setdefault(operon, []).append(row)
        for key in ("gene_id", "gene_name", "locus_tag"):
            value = _text(row.get(key))
            if value:
                by_gene.setdefault(value, operon)
    for members in by_operon.values():
        members.sort(key=lambda r: (_safe_int(_first(r, "position")),
                                    _first(r, "gene_id")))
    return by_operon, by_gene


def _safe_int(value: Any) -> int:
    try:
        return int(float(_text(value)))
    except (TypeError, ValueError):
        return 10**12


def _regulon_edges(data_root: Path, genome: str) -> list[dict[str, Any]]:
    """Lee ``regulon.json`` y devuelve aristas TF->operón/gen(es).

    ``regulon.json`` puede ser un objeto con ``edges`` o una lista. No se
    inventan aristas: si no hay archivo o está roto, se devuelve una lista
    vacía y el resumen lo declara.
    """
    path = data_root / "regulation" / genome / "regulon.json"
    if not path.exists():
        return []
    try:
        payload = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError) as exc:
        raise ValueError(f"regulon.json inválido para {genome}: {exc}") from exc
    raw = payload.get("edges") if isinstance(payload, dict) else payload
    if not isinstance(raw, list):
        raise ValueError(
            f"regulon.json inválido para {genome}: se esperaba una lista "
            "de aristas o un objeto con 'edges'.")
    edges: list[dict[str, Any]] = []
    for item in raw:
        if not isinstance(item, dict):
            continue
        tf = _first(item, "tf", "regulator")
        if not tf:
            continue
        edges.append({
            "tf": tf,
            "operon": _first(item, "target_operon", "operon_id"),
            "genes": _list(_first(item, "target_genes", "genes")),
            "sign": _sign(item.get("sign")),
            "source": _first(item, "source", "status"),
            "evidence": _first(item, "evidence", "attempted"),
            "status": _first(item, "status"),
            "confidence": _first(item, "confidence"),
        })
    return edges


def _curated_rows(data_root: Path, genome: str) -> tuple[
        list[dict[str, str]], Path | None, bool]:
    path = (data_root / "metabolism" / "curated_pathways" / genome /
            "curated_pathways.tsv")
    if not path.exists():
        return [], path, False
    rows: list[dict[str, str]] = []
    for row in read_tsv(path):
        row_genome = _text(row.get("genome"))
        if row_genome and row_genome != genome:
            continue
        rows.append(row)
    return rows, path, True


def _targets_index(data_root: Path) -> tuple[dict[str, dict[str, str]], Path | None]:
    path = data_root / "metabolism" / "targets" / "targets.tsv"
    if not path.exists():
        return {}, path
    index: dict[str, dict[str, str]] = {}
    for row in read_tsv(path):
        target_id = _first(row, "target_id", "target")
        if target_id:
            index.setdefault(target_id, row)
    return index, path


def _curated_index(rows: Iterable[Mapping[str, Any]],
                   aliases: Mapping[str, str]) -> dict[str, list[dict[str, Any]]]:
    by_gene: dict[str, list[dict[str, Any]]] = {}
    for row in rows:
        gene = _first(row, "candidate_gene", "candidate_protein")
        target = _first(row, "target", "target_name", "target_id")
        if not gene or not target:
            continue
        record: dict[str, Any] = dict(row)
        record["_gene"] = gene
        record["_target"] = target
        record["_canonical_gene"] = aliases.get(gene, gene)
        for key in {gene, record["_canonical_gene"]}:
            by_gene.setdefault(key, []).append(record)
    return by_gene


def _network_index(data_root: Path, genome: str) -> tuple[set[str], Path, bool]:
    """Reacciones Rhea de la red metabólica opcional del genoma.

    El tercer valor distingue "red ausente o ilegible" de "red leída": solo la
    segunda permite afirmar que una reacción no está en la red.
    """
    path = data_root / "metabolism" / f"{genome}_network.json"
    reactions: set[str] = set()
    if not path.exists():
        return reactions, path, False
    try:
        payload = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return reactions, path, False
    if not isinstance(payload, dict) or not isinstance(payload.get("nodes"), list):
        return reactions, path, False
    nodes = payload.get("nodes")
    for node in nodes or []:
        if not isinstance(node, dict):
            continue
        node_id = _text(node.get("id"))
        if node.get("type") == "reaction" or node_id.upper().startswith("RHEA:"):
            reactions.add(_normalize_rhea(node_id))
    links = payload.get("links") if isinstance(payload, dict) else None
    for link in links or []:
        if not isinstance(link, dict):
            continue
        for key in ("source", "target"):
            value = _text(link.get(key))
            if value.upper().startswith("RHEA:"):
                reactions.add(_normalize_rhea(value))
    reactions.discard("")
    return reactions, path, True


def _normalize_rhea(value: Any) -> str:
    text = _text(value).upper()
    if not text:
        return ""
    if text.startswith("RHEA:"):
        return text
    if text.isdigit():
        return "RHEA:" + text
    return text


def _network_status(step_rhea: str, reactions: set[str], *,
                    network_present: bool) -> str:
    if not network_present:
        return "not_checked"
    rheas = [_normalize_rhea(item) for item in _list(step_rhea)]
    rheas = [item for item in rheas if item]
    if not rheas:
        return "not_checked"
    return "yes" if any(item in reactions for item in rheas) else "no"


# ---------------------------------------------------------------------------
# Construcción de contexto
# ---------------------------------------------------------------------------
def _edge_operons(edge: Mapping[str, Any], by_gene: Mapping[str, str]) -> set[str]:
    operons: set[str] = set()
    operon = _text(edge.get("operon"))
    if operon:
        operons.add(operon)
    for gene in edge.get("genes") or ():
        mapped = by_gene.get(_text(gene))
        if mapped:
            operons.add(mapped)
    return operons


def _member_name(row: Mapping[str, Any]) -> str:
    return _first(row, "gene_name", "gene_id", "locus_tag")


def _candidate_evidence(tf: str, edge: Mapping[str, Any], operon: str,
                        member: Mapping[str, Any],
                        curated: Mapping[str, Any]) -> str:
    pieces = [
        f"tf={tf}",
        f"regulon_source={_text(edge.get('source')) or 'regulon'}",
        f"tf_edge_sign={_text(edge.get('sign')) or 'unknown'}",
        f"operon={operon}",
        f"member={_first(member, 'gene_id', 'gene_name')}",
        f"curated_gene={_text(curated.get('_gene'))}",
        f"target={_text(curated.get('_target'))}",
    ]
    pathway = _first(curated, "pathway", "pathway_id")
    if pathway:
        pieces.append(f"pathway={pathway}")
    step_ec = _first(curated, "step_ec", "ec")
    if step_ec:
        pieces.append(f"step_ec={step_ec}")
    step_rhea = _first(curated, "step_rhea", "rhea")
    if step_rhea:
        pieces.append(f"step_rhea={step_rhea}")
    return ";".join(pieces)


def _blank_row(genome: str, tf: str) -> dict[str, str]:
    row = {column: "" for column in OUTPUT_COLUMNS}
    row.update({
        "genome": genome,
        "tf": tf,
        "claim_level": CLAIM_LEVEL,
        "source": MODULE_ID,
        "n_sources": "0",
        "sources": "",
        "conflict": "no",
    })
    return row


def _reason(status: str, detail: str) -> dict[str, str]:
    return {"status": status, "detail": detail}


def analyze(data_root: Path, genome: str, *,
            max_tfs: int = 0,
            include_no_data: bool = True,
            use_network: bool = True) -> tuple[list[dict[str, str]], dict[str, Any]]:
    """Construye las filas de contexto y el resumen, sin escribir en disco."""
    root = Path(data_root)
    if (not genome or "/" in genome or "\\" in genome
            or genome in {".", ".."}):
        raise ValueError(f"genoma inválido: {genome!r}")
    genome_path = root / "regulation" / genome
    operon_path = genome_path / "operon_genes.tsv"
    if not operon_path.exists():
        raise FileNotFoundError(
            f"Falta regulation/{genome}/operon_genes.tsv para {genome}.")
    if not (genome_path / "regulon.json").exists():
        raise FileNotFoundError(
            f"Falta regulation/{genome}/regulon.json: sin regulón no hay "
            "lista de TF que consultar.")

    operon_rows = read_tsv(operon_path)
    by_operon, operon_by_gene = _operon_index(operon_rows)

    genes_path = genome_path / "genes.tsv"
    gene_rows = read_tsv(genes_path) if genes_path.exists() else []
    aliases = _gene_aliases(gene_rows)

    curated_rows, curated_path, curated_present = _curated_rows(root, genome)
    targets, targets_path = _targets_index(root)
    for row in curated_rows:
        target_id = _first(row, "target_id")
        template = targets.get(target_id, {})
        for key in ("target", "pathway", "ec", "rhea", "priority", "tier"):
            if not _text(row.get(key)) and _text(template.get(key)):
                row[key] = _text(template.get(key))

    curated_by_gene = _curated_index(curated_rows, aliases)

    network_reactions: set[str] = set()
    network_path = root / "metabolism" / f"{genome}_network.json"
    network_requested = bool(use_network and network_path.exists())
    network_present = False
    if network_requested:
        network_reactions, _, network_present = _network_index(root, genome)

    edges = _regulon_edges(root, genome)
    edges_by_tf: dict[str, list[dict[str, Any]]] = {}
    for edge in edges:
        edges_by_tf.setdefault(edge["tf"], []).append(edge)

    tf_names = sorted(edges_by_tf, key=str.casefold)
    if max_tfs and max_tfs > 0:
        tf_names = tf_names[:max_tfs]

    candidates: dict[tuple[str, str, str], dict[str, Any]] = {}
    reasons: dict[str, dict[str, str]] = {}
    context_sources: set[str] = {_relative(operon_path, root)}
    if genes_path.exists():
        context_sources.add(_relative(genes_path, root))
    if curated_path and curated_path.exists():
        context_sources.add(_relative(curated_path, root))
    if targets_path and targets_path.exists():
        context_sources.add(_relative(targets_path, root))
    if network_present:
        context_sources.add(_relative(network_path, root))

    for tf in tf_names:
        tf_edges = edges_by_tf.get(tf, [])
        regulated_operons: set[str] = set()
        target_genes: set[str] = set()
        edge_signs: set[str] = set()
        edge_evidence: list[str] = []
        for edge in tf_edges:
            regulated_operons |= _edge_operons(edge, operon_by_gene)
            target_genes.update(edge.get("genes") or ())
            edge_signs.add(_text(edge.get("sign")) or "unknown")
            if _text(edge.get("evidence")):
                edge_evidence.append(_text(edge.get("evidence")))

        found = False
        for operon in sorted(regulated_operons):
            members = by_operon.get(operon, [])
            if not members:
                continue
            for member in members:
                raw_gene = _first(member, "gene_id", "locus_tag")
                canonical = aliases.get(raw_gene, raw_gene)
                linked: list[dict[str, Any]] = []
                seen: set[int] = set()
                for key in (raw_gene, canonical):
                    for record in curated_by_gene.get(key, []):
                        if id(record) in seen:
                            continue
                        seen.add(id(record))
                        linked.append(record)
                for curated in linked:
                    target = _text(curated.get("_target"))
                    if not target:
                        continue
                    effector_type = _first(curated, "effector_type") or "metabolite"
                    key = (tf, target.casefold(), effector_type.casefold())
                    record = candidates.setdefault(key, {
                        "tf": tf,
                        "effector": target,
                        "effector_type": effector_type,
                        "operon_ids": set(),
                        "operon_genes": set(),
                        "target_genes": set(),
                        "target_gene": set(),
                        "pathway_ids": set(),
                        "pathways": set(),
                        "target_ids": set(),
                        "step_ecs": set(),
                        "step_rheas": set(),
                        "edge_signs": set(),
                        "priorities": set(),
                        "tiers": set(),
                        "network": set(),
                        "evidence": [],
                    })
                    record["operon_ids"].add(operon)
                    name = _member_name(member)
                    if name:
                        record["operon_genes"].add(name)
                    if raw_gene:
                        record["target_gene"].add(raw_gene)
                    record["target_genes"].update(edge.get("genes") or ())
                    for column, bucket in (
                            ("pathway_id", "pathway_ids"),
                            ("pathway", "pathways"),
                            ("target_id", "target_ids"),
                            ("step_ec", "step_ecs"),
                            ("step_rhea", "step_rheas"),
                            ("priority", "priorities"),
                            ("tier", "tiers")):
                        value = _text(curated.get(column))
                        if value:
                            record[bucket].add(value)
                    record["edge_signs"].update(edge_signs)
                    network_state = _network_status(
                        _first(curated, "step_rhea", "rhea"),
                        network_reactions, network_present=network_present)
                    record["network"].add(network_state)
                    record["evidence"].append(
                        _candidate_evidence(tf, edge, operon, member, curated))
                    found = True

        if not found:
            if not curated_present:
                reasons[tf] = _reason(
                    "not_checked",
                    "curated_pathways_ausente: no hay tabla de rutas curadas "
                    "para este genoma; no se propone efector.")
            elif not regulated_operons:
                reasons[tf] = _reason(
                    "no_data", "sin_operon_regulado: el regulón no enlaza este "
                    "TF con un operón de operon_genes.tsv.")
            elif not any(by_operon.get(operon) for operon in regulated_operons):
                reasons[tf] = _reason(
                    "no_data", "operon_sin_genes: el regulón apunta a un "
                    "operón que no aparece en operon_genes.tsv.")
            elif not curated_rows:
                reasons[tf] = _reason(
                    "no_data", "curated_pathways_sin_filas_para_genoma: la "
                    "tabla existe pero no aporta pasos para este genoma.")
            elif not aliases and rows_need_alias(curated_rows, by_operon):
                reasons[tf] = _reason(
                    "no_data", "sin_genes_tsv: no se pueden enlazar "
                    "identificadores de operón y de ruta sin genes.tsv.")
            else:
                reasons[tf] = _reason(
                    "no_data", "sin_paso_curado: el operón regulado no contiene "
                    "un gen enlazado a un paso de ruta curado.")
            reasons[tf]["operons"] = ";".join(sorted(regulated_operons))
            reasons[tf]["target_genes"] = ";".join(sorted(target_genes))
            reasons[tf]["tf_edge_sign"] = ";".join(sorted(edge_signs)) or "unknown"
            reasons[tf]["edge_evidence"] = " | ".join(
                dict.fromkeys(edge_evidence))

    out: list[dict[str, str]] = []
    for record in candidates.values():
        row = _blank_row(genome, record["tf"])
        network_states = record["network"]
        if "yes" in network_states:
            network_state = "yes"
        elif "no" in network_states:
            network_state = "no"
        else:
            network_state = "not_checked"
        sources = sorted(context_sources)
        row.update({
            "effector": record["effector"],
            "effector_type": record["effector_type"],
            "ion": "",
            "condition": "",
            "sign": "unknown",
            "mechanism": "",
            "source": "curated_pathways",
            "pmid": "",
            "identity": "",
            "coverage": "",
            "evalue": "",
            "evidence": " || ".join(dict.fromkeys(record["evidence"])),
            "claim_level": CLAIM_LEVEL,
            "status": STATUS_CANDIDATE,
            "n_sources": str(len(sources)),
            "sources": ";".join(sources),
            "conflict": "no",
            "operon_id": ";".join(sorted(record["operon_ids"])),
            "operon_genes": ";".join(sorted(record["operon_genes"])),
            "target_genes": ";".join(sorted(record["target_genes"])),
            "target_gene": ";".join(sorted(record["target_gene"])),
            "pathway_id": ";".join(sorted(record["pathway_ids"])),
            "pathway": ";".join(sorted(record["pathways"])),
            "target_id": ";".join(sorted(record["target_ids"])),
            "target": record["effector"],
            "step_ec": ";".join(sorted(record["step_ecs"])),
            "step_rhea": ";".join(sorted(record["step_rheas"])),
            "priority": ";".join(sorted(record["priorities"])),
            "tier": ";".join(sorted(record["tiers"])),
            "tf_edge_sign": ";".join(sorted(record["edge_signs"])) or "unknown",
            "network_reaction": network_state,
            "context_kind": "operon_pathway",
        })
        out.append(row)

    if include_no_data:
        for tf in tf_names:
            if any(row["tf"] == tf and row["effector"] for row in out):
                continue
            if any(row["tf"] == tf and not row["effector"] for row in out):
                continue
            reason = reasons.get(tf) or _reason(
                "no_data", "sin_contexto: no se encontró una asociación explícita.")
            row = _blank_row(genome, tf)
            row.update({
                "evidence": reason["detail"],
                "status": reason["status"],
                "n_sources": str(len(context_sources)),
                "sources": ";".join(sorted(context_sources)),
                "operon_id": reason.get("operons", ""),
                "target_genes": reason.get("target_genes", ""),
                "tf_edge_sign": reason.get("tf_edge_sign", "unknown"),
                "network_reaction": "not_checked",
                "context_kind": "no_context",
            })
            out.append(row)

    out.sort(key=lambda row: (row["tf"].casefold(), row["effector"].casefold(),
                              row["status"]))
    summary = _summary(genome, out, {
        "operon_genes": True,
        "genes": genes_path.exists(),
        "curated_pathways": curated_present,
        "targets": bool(targets_path and targets_path.exists()),
        "metabolism_network": network_present,
    }, len(tf_names), len(operon_rows), len(curated_rows),
        len(targets), len(network_reactions))
    return out, summary


def rows_need_alias(curated_rows: Iterable[Mapping[str, Any]],
                    by_operon: Mapping[str, list[dict[str, str]]]) -> bool:
    """¿Hay identificadores que probablemente necesiten ``genes.tsv``?"""
    operon_ids = {_first(row, "gene_id", "locus_tag")
                  for members in by_operon.values() for row in members}
    operon_ids.discard("")
    for row in curated_rows:
        gene = _first(row, "candidate_gene", "candidate_protein")
        if gene and gene not in operon_ids:
            return True
    return False


def _summary(genome: str, rows: list[dict[str, str]], inputs: dict[str, bool],
             n_tfs: int, n_operon_rows: int, n_curated_rows: int,
             n_targets: int, n_network_reactions: int) -> dict[str, Any]:
    by_status: dict[str, int] = {}
    by_effector_type: dict[str, int] = {}
    for row in rows:
        by_status[row["status"]] = by_status.get(row["status"], 0) + 1
        if row["effector_type"]:
            by_effector_type[row["effector_type"]] = (
                by_effector_type.get(row["effector_type"], 0) + 1)
    candidate_rows = [row for row in rows if row["effector"]]
    warnings = [
        "context_candidate no es un efector demostrado: solo indica que el "
        "TF regula un operón con un gen de un paso de ruta curado.",
        "El signo del efector queda unknown; la arista TF→operón se conserva "
        "en tf_edge_sign y no se interpreta como activación/represión del "
        "efector.",
        "No hay gold universal TF→efector; el benchmark es partial/no_gold.",
    ]
    if not inputs["curated_pathways"]:
        warnings.append(
            "Sin curated_pathways.tsv no se puede proponer contexto; las filas "
            "quedan not_checked, no no_data.")
    if not inputs["targets"]:
        warnings.append(
            "Sin targets.tsv no se añade priority/tier; no se inventan.")
    if not inputs["metabolism_network"]:
        warnings.append(
            "Sin red metabólica (o red ilegible) la columna "
            "network_reaction queda not_checked; no se usa como ausencia.")
    if n_tfs == 0:
        warnings.append(
            "El regulón no aportó TF consultables; la tabla queda vacía y no "
            "se inventan filas.")
    return {
        "module": MODULE_ID,
        "genome": genome,
        "claim_level": CLAIM_LEVEL,
        "benchmark": {
            "status": "partial",
            "gold": False,
            "metric": "cobertura de contexto explícito",
            "note": "No hay gold universal TF→efector; no se reporta F1.",
        },
        "inputs": inputs,
        "n_tfs": n_tfs,
        "n_rows": len(rows),
        "n_candidates": len(candidate_rows),
        "n_context_candidate": len(candidate_rows),
        "n_no_data": by_status.get("no_data", 0),
        "n_not_checked": by_status.get("not_checked", 0),
        "n_operon_rows": n_operon_rows,
        "n_curated_rows": n_curated_rows,
        "n_targets": n_targets,
        "n_network_reactions": n_network_reactions,
        "n_candidate_tfs": len({row["tf"] for row in candidate_rows}),
        "candidate_tfs": sorted({row["tf"] for row in candidate_rows},
                                key=str.casefold),
        "by_status": dict(sorted(by_status.items())),
        "by_effector_type": dict(sorted(by_effector_type.items())),
        "warnings": warnings,
    }


# ---------------------------------------------------------------------------
# Contrato del módulo
# ---------------------------------------------------------------------------
def status_fn(data_root: Path) -> ModuleStatus:
    root = Path(data_root)
    regulation = root / "regulation"
    if not regulation.exists():
        return ModuleStatus(False, ("Falta data/regulation/.",))
    operons = sorted(regulation.glob("*/operon_genes.tsv"))
    if not operons:
        return ModuleStatus(
            False, ("No hay regulation/<genoma>/operon_genes.tsv.",))
    genomes = [path.parent.name for path in operons]
    with_curated = [g for g in genomes
                    if (root / "metabolism" / "curated_pathways" / g /
                        "curated_pathways.tsv").exists()]
    detail = {
        "n_genomes_with_operon_genes": len(genomes),
        "n_genomes_with_curated_pathways": len(with_curated),
        "targets": (root / "metabolism" / "targets" / "targets.tsv").exists(),
        "hint": "sin curated_pathways.tsv el contexto queda not_checked",
    }
    return ModuleStatus(True, detail=detail)


@credit("SRC:kegg", "SRC:rhea", "SRC:uniprot", role="rutas y anotación")
def run_fn(ctx: RunContext, genome: Any) -> ModuleResult:
    genome = _text(genome)
    if not genome:
        return ModuleResult(MODULE_ID, False,
                            error="Selecciona un genoma.")
    config = dict(ctx.config or {})
    try:
        rows, summary = analyze(
            Path(ctx.data_root), genome,
            max_tfs=int(config.get("max_tfs") or 0),
            include_no_data=bool(config.get("include_no_data", True)),
            use_network=bool(config.get("use_network", True)),
        )
    except (FileNotFoundError, ValueError) as exc:
        return ModuleResult(MODULE_ID, False, error=str(exc))
    outdir = Path(ctx.out_root) / MODULE_ID / genome
    outdir.mkdir(parents=True, exist_ok=True)
    tsv = outdir / "tf_effector_context.tsv"
    summary_path = outdir / "summary.json"
    write_tsv(tsv, rows)
    summary_path.write_text(
        json.dumps(summary, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8")
    ctx.results[MODULE_ID] = [tsv, summary_path]
    return ModuleResult(
        MODULE_ID, True,
        outputs={"tsv": tsv, "table": tsv, "summary": summary_path},
        metrics={
            "n_tfs": summary["n_tfs"],
            "n_rows": summary["n_rows"],
            "n_context_candidate": summary["n_context_candidate"],
            "n_no_data": summary["n_no_data"],
            "n_not_checked": summary["n_not_checked"],
        },
        warnings=list(summary["warnings"]),
    )


def selftest_fn() -> str:
    """Autoprueba sintética, sin red y sin datos del proyecto."""
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp) / "data"
        genome = "g"
        reg = root / "regulation" / genome
        reg.mkdir(parents=True)
        (reg / "genes.tsv").write_text(
            "genome\tgene_id\tgene_name\tlocus_tag\n"
            "g\tp1\tg1\tb1\n", encoding="utf-8")
        (reg / "operon_genes.tsv").write_text(
            "operon_id\tposition\tgene_id\tgene_name\n"
            "op1\t1\tp1\tg1\n", encoding="utf-8")
        (reg / "regulon.json").write_text(json.dumps({
            "edges": [{"tf": "T1", "target_operon": "op1",
                       "target_genes": "b1", "sign": "-",
                       "source": "synthetic", "evidence": "test"}]}),
            encoding="utf-8")
        curated = root / "metabolism" / "curated_pathways" / genome
        curated.mkdir(parents=True)
        (curated / "curated_pathways.tsv").write_text(
            "genome\tpathway_id\tpathway\ttarget_id\ttarget\tstep_ec\t"
            "step_rhea\tcandidate_gene\tstatus\n"
            "g\tmapX\tPath X\tmapX::met\tmet\t1.1.1.1\tRHEA:1\tp1\tcomplete\n",
            encoding="utf-8")
        rows, summary = analyze(root, genome)
        assert len(rows) == 1, rows
        assert rows[0]["effector"] == "met", rows[0]
        assert rows[0]["claim_level"] == CLAIM_LEVEL
        assert rows[0]["status"] == STATUS_CANDIDATE
        assert rows[0]["sign"] == "unknown"
        assert rows[0]["tf_edge_sign"] == "-"
        assert summary["n_context_candidate"] == 1
    return ("effector_context OK: regulón→operón→gen→paso curado, sin red; "
            "sin asociación no se inventa efector")


MODULE = Module(
    id=MODULE_ID,
    name="Contexto de efectores",
    summary="Propone metabolito/condición candidata solo si el TF regula un "
            "operón con un gen de un paso de ruta curado; si no, no_data.",
    order=39,
    category="regulación",
    scope="catalog_species",
    modes=("species",),
    version="0.1.0",
    options=(
        Option("max_tfs", "Máximo de TF (0 = todos)", "int", 0,
               min=0, max=100000,
               help="Limita la tabla para pruebas; el resumen refleja el "
                    "subconjunto."),
        Option("include_no_data", "Incluir TF sin contexto", "bool", True,
               help="Emite una fila no_data/not_checked para cada TF sin "
                    "asociación explícita."),
        Option("use_network", "Consultar red metabólica", "bool", True,
               help="Comprueba si la reacción del paso existe en "
                    "metabolism/<genoma>_network.json; no infiere reacciones."),
    ),
    docs="modules/effector_context/README.md",
    input_kind="genome",
    run_label="Buscar contexto de efectores",
    consumes=("regulon", "operon_genes", "genes", "curated_pathways",
             "target_catalog",),
    produces=("tf_effector_context",),
    deliverable="tf_effector_context",
    run_fn=run_fn,
    selftest_fn=selftest_fn,
    status_fn=status_fn,
    estimate_fn=lambda cfg: "~1 s por genoma (solo lee tablas)",
)

__all__ = [
    "CANONICAL_COLUMNS", "CLAIM_LEVEL", "CONTEXT_COLUMNS", "MODULE",
    "MODULE_ID", "OUTPUT_COLUMNS", "STATUS_CANDIDATE", "analyze", "read_tsv",
    "run_fn", "selftest_fn", "status_fn", "write_tsv",
]
