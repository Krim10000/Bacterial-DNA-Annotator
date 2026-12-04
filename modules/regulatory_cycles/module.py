"""Ciclos regulatorios genéricos, sin ``CASES``.

El módulo lee artefactos ya producidos por el proyecto y construye un grafo
tipado TF/operón/gen/reacción/metabolito/condición/ambiente. Detecta ciclos
simples, motivos feed-forward, lazos incompletos y sensado por
transporte/condición. Usa Rhea participants para productos/sustratos y una
fuente global de metabolito (cualquier gen con EC/Rhea), no solo el operón
diana. **No** usa ``CASES`` ni RegulonDB GT como entrada: GT solo se consulta
si se activa el benchmark opcional.

La salida distingue explícitamente ``topological_candidate`` de un lazo
demostrado. Un ciclo cerrado con todas sus aristas no es una validación
experimental: es una hipótesis topológica con evidencia declarada.
"""
from __future__ import annotations

import csv
import json
from collections import Counter
from pathlib import Path
from typing import Any, Iterable, Mapping, Sequence

from modules.base import Module, ModuleResult, ModuleStatus, Option, RunContext
from modules.regulatory_cycles.graph import (
    Cycle,
    EDGE_TYPES,
    Graph,
    analyze,
    benchmark_gt,
    build_graph,
    resolve_data_root,
    resolve_inputs,
    read_tsv,
    text,
)

MODULE_ID = "regulatory_cycles"
VERSION = "0.4.0"

#: Contrato mínimo de ``cycles.tsv``.
CYCLE_COLUMNS: tuple[str, ...] = (
    "genome", "cycle_id", "cycle_type", "nodes", "edges", "sign_product",
    "tf", "operon", "enzyme", "metabolite", "condition", "n_edges",
    "n_missing", "missing", "claim_level", "status",
)

#: Detalle de las aristas de cada ciclo.
CYCLE_EDGE_COLUMNS: tuple[str, ...] = (
    "genome", "cycle_id", "cycle_type", "position", "source", "target",
    "source_type", "target_type", "edge_type", "sign", "status",
    "claim_level", "confidence", "condition", "source_ref", "evidence",
    "citation", "mechanism",
)

#: Faltantes conservados por ciclo.
CYCLE_MISSING_COLUMNS: tuple[str, ...] = (
    "genome", "cycle_id", "cycle_type", "tf", "operon", "missing",
    "missing_type", "detail", "claim_level", "status",
)

#: Opciones y valores por defecto. Se validan/clampan en ``_options``.
DEFAULTS: dict[str, Any] = {
    "max_cycles": 500,
    "max_depth": 8,
    "include_feed_forward": True,
    "max_feed_forward": 100,
    "include_incomplete": True,
    "max_incomplete": 200,
    "max_metabolites_per_reaction": 25,
    "use_rhea_participants": True,
    "include_transport": True,
    "max_transport_edges": 2000,
    "include_condition_sensing": True,
    "benchmark_gt": False,
}

LIMITATIONS: tuple[str, ...] = (
    "Un ciclo topológico no es un lazo demostrado: status="
    "topological_candidate solo indica que el grafo cierra.",
    "Las aristas motif son heurísticas; las aristas documented siguen siendo "
    "evidencia externa, no validación en este organismo.",
    "gene→tf es una arista de codificación, no una modulación regulatoria; "
    "solo se usa para representar autoregulación.",
    "feed_forward es un motivo de dos brazos, no un ciclo simple.",
    "Sin effector_consensus no hay cierre metabolito→TF; no se inventa.",
    "reaction→metabolite se limita a productos Rhea, rutas curadas y "
    "targets; los sustratos se usan para demostrar consumo, no producción.",
    "La normalización de metabolitos descarta prefijos L-/D-/alpha-/beta-: "
    "la estereoquímica queda en la etiqueta/evidencia, no crea nodos "
    "distintos.",
    "Las tablas de transporte son globales o por genoma; si no cubren el "
    "metabolito el estado es not_checked y no se inventa un importe.",
    "Si existe out/regulatory_network/<genoma>/{edges,nodes}.tsv se prefiere "
    "ese grafo canónico: no se reconstruyen aristas ni se relee Rhea/"
    "transporte.",
    "regulatory_network no publica gene→tf; en modo de reuso no se enumeran "
    "autoregulación ni feed-forward, porque no se inventan aristas ausentes "
    "del conector.",
    "El conector puede publicar nodos TF duplicados por mayúsculas "
    "(tf:TrpR/tf:trpR); este módulo los fusiona por nombre normalizado para "
    "cerrar el lazo, sin crear aristas nuevas.",
    "Si existe out/metabolic_edges/<genoma>/reaction_metabolite.tsv se "
    "reutiliza; solo se recalcula desde Rhea crudo cuando la tabla falta.",
    "Si existe out/transport_edges/<genoma>/transport_edges.tsv, solo "
    "status=transport_reviewed y direction=import crean "
    "environment→metabolito; otros estados son diagnóstico.",
    "Un productor global fuera del operón diana no cierra el lazo: se "
    "reporta como incomplete con global_source.",
    "La asignación de sigma es apoyo de promotor, no una arista del ciclo.",
    "No hay gold universal de ciclos regulatorios; no se reporta F1.",
)


# ---------------------------------------------------------------------------
# Opciones y utilidades de escritura
# ---------------------------------------------------------------------------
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
    out["max_cycles"] = max(1, min(int(out["max_cycles"]), 5000))
    out["max_depth"] = max(3, min(int(out["max_depth"]), 12))
    out["max_feed_forward"] = max(0, min(int(out["max_feed_forward"]), 2000))
    out["max_incomplete"] = max(0, min(int(out["max_incomplete"]), 5000))
    out["max_metabolites_per_reaction"] = max(
        1, min(int(out["max_metabolites_per_reaction"]), 500))
    out["max_transport_edges"] = max(
        0, min(int(out["max_transport_edges"]), 20000))
    return out


def write_tsv(path: Path, rows: Iterable[Mapping[str, Any]],
              columns: Sequence[str]) -> None:
    """Escribe un TSV con columnas fijas; ``None`` se escribe vacío."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(
            fh, fieldnames=list(columns), delimiter="\t",
            lineterminator="\n", extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow({column: row.get(column, "") for column in columns})


def _safe_genome(genome: str) -> bool:
    return bool(genome) and "/" not in genome and "\\" not in genome \
        and ".." not in genome


# ---------------------------------------------------------------------------
# Construcción del resultado (sin escribir)
# ---------------------------------------------------------------------------
def build(data_root: Path, out_root: Path, genome: str,
          options: Mapping[str, Any] | None = None) -> dict[str, Any]:
    """Construye grafo, ciclos y resumen para un genoma."""
    genome = text(genome)
    if not _safe_genome(genome):
        raise ValueError("Genoma inválido.")
    opts = _options(options)
    paths = resolve_inputs(Path(data_root), Path(out_root), genome)
    network_present = (paths.regulatory_network_edges.exists()
                       and paths.regulatory_network_nodes.exists())
    if not network_present:
        if not paths.regulon.exists():
            raise FileNotFoundError(
                f"Falta data/regulation/{genome}/regulon.json.")
        if not paths.operon_genes.exists() and not paths.operons.exists():
            raise FileNotFoundError(
                f"Falta data/regulation/{genome}/operon_genes.tsv "
                f"(o alternativamente operons.tsv).")
    graph, stats, warnings = build_graph(paths, opts)
    analysis = analyze(graph, opts)
    cycles: list[Cycle] = analysis["cycles"]
    summary = _summary(paths, graph, stats, cycles, analysis, opts, warnings)
    return {
        "genome": genome,
        "graph": graph,
        "cycles": cycles,
        "stats": stats,
        "summary": summary,
    }


def _summary(paths, graph: Graph, stats: Mapping[str, Any],
             cycles: Sequence[Cycle], analysis: Mapping[str, Any],
             options: Mapping[str, Any],
             warnings: Sequence[str]) -> dict[str, Any]:
    by_type = Counter(cycle.cycle_type for cycle in cycles)
    by_status = Counter(cycle.status for cycle in cycles)
    by_claim = Counter(cycle.claim_level for cycle in cycles)
    by_sign = Counter(cycle.sign_product for cycle in cycles)
    n_simple = sum(by_type[key] for key in (
        "autoregulation", "feedback_metabolic", "feedback_regulatory",
        "sensing_transport", "sensing_environment", "redox_sensing"))
    feedback_metabolic = [cycle for cycle in cycles
                          if cycle.cycle_type == "feedback_metabolic"]
    feedback_regulatory = [cycle for cycle in cycles
                           if cycle.cycle_type == "feedback_regulatory"]
    n_feedback_negative = sum(
        1 for cycle in feedback_metabolic + feedback_regulatory
        if cycle.sign_product == "-")
    n_feedback_positive = sum(
        1 for cycle in feedback_metabolic + feedback_regulatory
        if cycle.sign_product == "+")
    n_edges = sum(len(cycle.edges) for cycle in cycles)
    n_missing = sum(len(cycle.missing) for cycle in cycles)
    n_missing_cycles = sum(1 for cycle in cycles if cycle.missing)

    inputs = paths.summary()
    network_source = stats.get("regulatory_network_source", "computed")
    inputs["regulatory_network"].update({
        "source": network_source,
        "n_rows_nodes": stats.get("regulatory_network_nodes_rows", 0),
        "n_rows_edges": stats.get("regulatory_network_edges_rows", 0),
        "n_nodes": stats.get("regulatory_network_nodes_used", 0),
        "n_edges": stats.get("regulatory_network_edges_added", 0),
        "n_edges_applied": stats.get("regulatory_network_edges_used", 0),
        "n_edges_added": stats.get("regulatory_network_edges_added", 0),
        "n_edges_merged": max(
            int(stats.get("regulatory_network_edges_used", 0))
            - int(stats.get("regulatory_network_edges_added", 0)), 0),
        "n_edges_skipped": stats.get("regulatory_network_edges_skipped", 0),
        "n_nodes_skipped": stats.get("regulatory_network_nodes_skipped", 0),
        "n_sigma_edges_skipped": stats.get(
            "regulatory_network_sigma_edges_skipped", 0),
        "by_edge_type": stats.get("regulatory_network_by_edge_type", {}),
    })
    inputs["regulatory_network_source"] = network_source
    metabolic_source = stats.get("metabolic_edges_source", "computed")
    transport_source = stats.get("transport_edges_source", "not_checked")
    reused_metabolic = metabolic_source.startswith("reused")
    reused_transport = transport_source.startswith("reused")
    inputs["metabolic_edges"].update({
        "source": metabolic_source,
        "n_rows": stats.get("metabolic_edges_rows", 0),
        "n_used": stats.get("metabolic_edges_used", 0),
        "n_products": stats.get("metabolic_edges_products", 0),
        "n_consumes": stats.get("metabolic_edges_consumes", 0),
        "n_transport_reactions": stats.get(
            "metabolic_edges_transport_reactions", 0),
        "n_skipped": stats.get("metabolic_edges_skipped", 0),
        "n_reactions": stats.get("metabolic_edges_reactions", 0),
        "reused_by": ("regulatory_network" if network_source == "reused"
                      else "regulatory_cycles"),
    })
    inputs["metabolic_edges_source"] = metabolic_source
    inputs["transport_edges"].update({
        "source": transport_source,
        "n_rows": stats.get("transport_rows", 0) if reused_transport else 0,
        "n_edges": stats.get("transport_edges", 0),
        "n_reviewed_import": (stats.get(
            "transport_supported_metabolites", 0) if reused_transport else 0),
        "checked": bool(stats.get("transport_checked")
                        or stats.get("transport_tables")),
        "reused_by": ("regulatory_network" if network_source == "reused"
                      else "regulatory_cycles"),
    })
    inputs["transport_edges_source"] = transport_source
    inputs["regulon"].update({
        "n_edges": stats.get("regulon_edges", 0),
        "n_documented": stats.get("regulon_documented", 0),
        "n_motif": stats.get("regulon_motif", 0),
    })
    inputs["sigma_promoters"].update({
        "n_rows": stats.get("sigma_rows", 0),
        "n_assigned": stats.get("sigma_assigned", 0),
    })
    inputs["operon_genes"].update({
        "n_rows": stats.get("operon_gene_rows", 0),
        "source": stats.get("operon_genes_source", ""),
    })
    inputs["genes"].update({
        "n_annotated": stats.get("genes_annotated", 0),
        "n_with_ec": stats.get("genes_with_ec", 0),
        "n_with_acc": stats.get("genes_with_acc", 0),
    })
    inputs["effector_consensus"].update({
        "n_rows": stats.get("effector_rows", 0),
        "n_used": stats.get("effector_used", 0),
        "n_protein_skipped": stats.get("effector_protein_skipped", 0),
        "n_condition": stats.get("effector_condition", 0),
        "n_import": stats.get("effector_import", 0),
        "by_status": stats.get("effector_statuses", {}),
    })
    inputs["curated_pathways"].update({
        "n_rows": stats.get("curated_pathway_rows", 0),
    })
    inputs["target_tables"] = [
        {"path": str(path), "present": True,
         "n_rows": len(read_tsv(path))}
        for path in paths.target_tables
    ]
    inputs["rhea"] = {
        "rhea_participants": {
            "path": str(paths.rhea_participants),
            "present": paths.rhea_participants.exists(),
            "n_rows": stats.get("rhea_participant_rows", 0),
        },
        "rhea2ec": {
            "path": str(paths.rhea2ec),
            "present": paths.rhea2ec.exists(),
            "n_rows": stats.get("rhea2ec_rows", 0),
        },
        "rhea2uniprot": {
            "path": str(paths.rhea2uniprot),
            "present": paths.rhea2uniprot.exists(),
        },
        "chebi_names": {
            "path": str(paths.chebi_names),
            "present": paths.chebi_names.exists(),
        },
        "n_ec_mapped": stats.get("rhea_ec_mapped", 0),
        "n_acc_mapped": stats.get("rhea_acc_mapped", 0),
        "n_relevant_masters": stats.get("rhea_relevant_masters", 0),
        "n_products": stats.get("rhea_products", 0),
        "n_substrates": stats.get("rhea_substrates", 0),
        "n_reaction_metabolite_edges": stats.get(
            "rhea_reaction_metabolite_edges", 0),
        "n_gene_reaction_edges": stats.get("rhea_gene_reaction_edges", 0),
        "n_global_producer_metabolites": stats.get(
            "global_producer_metabolites", 0),
        "n_global_producer_entries": stats.get(
            "global_producer_entries", 0),
        "source": ("reused_via_regulatory_network"
                   if network_source == "reused" else
                   ("reused_via_metabolic_edges"
                    if metabolic_source == "reused" else "computed")),
    }
    inputs["transport"] = {
        "tables": [
            {"path": str(path), "present": path.exists()}
            for path in paths.transport_tables
        ],
        "checked": bool(stats.get("transport_checked")
                        or stats.get("transport_tables")),
        "n_rows": stats.get("transport_rows", 0),
        "n_supported_index": stats.get("transport_supported_index", 0),
        "n_edges": stats.get("transport_edges", 0),
        "n_supported_metabolites": stats.get(
            "transport_supported_metabolites", 0),
        "n_local_transport_reactions": stats.get(
            "local_transport_reactions", 0),
        "by_status": stats.get("transport_statuses", {}),
        "by_table": stats.get("transport_by_table", []),
        "source": transport_source,
        "reused_by": ("regulatory_network" if network_source == "reused"
                      else "regulatory_cycles"),
    }
    inputs["reaction_links"] = {
        "n_links": stats.get("reaction_links", 0),
        "n_curated": stats.get("curated_links", 0),
        "n_target": stats.get("target_links", 0),
        "n_rhea": stats.get("rhea_reaction_metabolite_edges", 0),
        "n_truncated": stats.get("reaction_links_truncated", 0),
        "max_metabolites_per_reaction": stats.get(
            "max_metabolites_per_reaction", 0),
    }

    warnings_out = list(dict.fromkeys(
        list(warnings) + list(LIMITATIONS)))
    if not cycles:
        warnings_out.append(
            "Sin ciclos detectados con las entradas disponibles; no se "
            "rellena un lazo con datos ausentes.")
    if stats.get("effector_used", 0) == 0:
        warnings_out.append(
            "Sin aristas metabolito→TF: no hay cierre metabólico; solo se "
            "pueden detectar ciclos transcripcionales/autoregulación.")
    if not reused_metabolic \
            and not stats.get("rhea_relevant_masters"):
        warnings_out.append(
            "Sin Rhea participants/EC para este genoma: no se puede demostrar "
            "qué productos genera una reacción; los faltantes lo declaran.")
    if not reused_transport \
            and not stats.get("transport_supported_metabolites") \
            and not stats.get("local_transport_reactions"):
        warnings_out.append(
            "Sin transporte/import respaldado para los efectores: el estado "
            "es not_checked; no se agrega environment→metabolito.")
    if analysis["cycle_meta"].get("truncated"):
        warnings_out.append(
            f"Búsqueda de ciclos truncada en max_cycles="
            f"{options['max_cycles']} o max_depth={options['max_depth']}.")
    if analysis["ffl_meta"].get("truncated"):
        warnings_out.append(
            f"Feed-forward truncado en max_feed_forward="
            f"{options['max_feed_forward']}.")
    if analysis["incomplete_meta"].get("truncated"):
        warnings_out.append(
            f"Incompletos truncados en max_incomplete="
            f"{options['max_incomplete']}.")
    warnings_out = list(dict.fromkeys(warnings_out))

    benchmark = {
        "status": "partial" if stats.get("effector_used", 0) else "no_gold",
        "gold": False,
        "metric": "ciclos topológicos, faltantes y cobertura de entradas",
        "note": (
            "Hay efector_consensus: el benchmark es parcial, no un gold de "
            "ciclos."
            if stats.get("effector_used", 0)
            else "Sin efector_consensus: benchmark no_gold; solo topología "
                 "y autoregulación."
        ),
    }
    gt_result: dict[str, Any] = {
        "enabled": False,
        "used_as_input": False,
        "note": "RegulonDB GT no se usa como entrada.",
    }
    if options.get("benchmark_gt"):
        gt_result = benchmark_gt(graph, paths.gt_tus, paths.genome)

    return {
        "module": MODULE_ID,
        "version": VERSION,
        "genome": paths.genome,
        "status": "ok" if cycles else "no_cycles",
        "options": dict(options),
        "inputs": inputs,
        "graph": {
            "n_nodes": stats.get("nodes", len(graph.nodes)),
            "n_edges": stats.get("edges", len(graph.edges)),
            "by_node_type": stats.get("by_node_type", {}),
            "by_edge_type": stats.get("by_edge_type", {}),
            "n_reaction_nodes": stats.get("by_node_type", {}).get(
                "reaction", 0),
            "n_environment_nodes": stats.get("by_node_type", {}).get(
                "environment", 0),
            "n_gene_reaction_edges": stats.get("by_edge_type", {}).get(
                "gene_reaction", 0),
            "n_reaction_metabolite_edges": stats.get(
                "by_edge_type", {}).get("reaction_metabolite", 0),
            "n_transport_edges": stats.get("by_edge_type", {}).get(
                "transport_metabolite", 0),
            "n_gene_tf_edges": stats.get("by_edge_type", {}).get(
                "gene_tf", 0),
            "n_global_producer_metabolites": stats.get(
                "global_producer_metabolites", 0),
            "n_global_producer_entries": stats.get(
                "global_producer_entries", 0),
        },
        "n_rows": len(cycles),
        "n_simple_cycles": n_simple,
        "n_autoregulation": by_type.get("autoregulation", 0),
        "n_feedback_metabolic": by_type.get("feedback_metabolic", 0),
        "n_feedback_regulatory": by_type.get("feedback_regulatory", 0),
        "n_feedback_negative": n_feedback_negative,
        "n_feedback_positive": n_feedback_positive,
        "n_sensing_transport": by_type.get("sensing_transport", 0),
        "n_sensing_environment": by_type.get("sensing_environment", 0),
        "n_redox_sensing": by_type.get("redox_sensing", 0),
        "n_feed_forward": by_type.get("feed_forward", 0),
        "n_incomplete": by_type.get("incomplete", 0),
        "n_cycle_edges": n_edges,
        "n_missing": n_missing,
        "n_missing_cycles": n_missing_cycles,
        "by_type": dict(sorted(by_type.items())),
        "by_status": dict(sorted(by_status.items())),
        "by_claim_level": dict(sorted(by_claim.items())),
        "by_sign_product": dict(sorted(by_sign.items())),
        "search": {
            "cycles": analysis["cycle_meta"],
            "feed_forward": analysis["ffl_meta"],
            "incomplete": analysis["incomplete_meta"],
            "condition_sensing": analysis["incomplete_meta"].get(
                "condition_sensing", {}),
        },
        "benchmark": benchmark,
        "benchmark_gt": gt_result,
        "warnings": warnings_out,
        "limitations": list(LIMITATIONS),
    }


# ---------------------------------------------------------------------------
# Serialización de filas
# ---------------------------------------------------------------------------
def _cycle_row(genome: str, cycle: Cycle) -> dict[str, Any]:
    return {
        "genome": genome,
        "cycle_id": cycle.cycle_id,
        "cycle_type": cycle.cycle_type,
        "nodes": cycle.nodes_text,
        "edges": cycle.edges_text,
        "sign_product": cycle.sign_product,
        "tf": cycle.tf,
        "operon": cycle.operon,
        "enzyme": cycle.enzyme,
        "metabolite": cycle.metabolite,
        "condition": cycle.condition,
        "n_edges": len(cycle.edges),
        "n_missing": len(cycle.missing),
        "missing": ";".join(cycle.missing),
        "claim_level": cycle.claim_level,
        "status": cycle.status,
    }


def _cycle_edge_rows(genome: str, cycles: Sequence[Cycle],
                     graph: Graph) -> list[dict[str, Any]]:
    rows: list[dict[str, Any]] = []
    for cycle in cycles:
        for position, edge in enumerate(cycle.edges, 1):
            rows.append({
                "genome": genome,
                "cycle_id": cycle.cycle_id,
                "cycle_type": cycle.cycle_type,
                "position": position,
                "source": edge.source,
                "target": edge.target,
                "source_type": graph.node_type(edge.source),
                "target_type": graph.node_type(edge.target),
                "edge_type": edge.type,
                "sign": edge.sign,
                "status": edge.status,
                "claim_level": edge.claim_level,
                "confidence": edge.confidence,
                "condition": edge.condition,
                "source_ref": edge.source_ref,
                "evidence": edge.evidence,
                "citation": edge.citation,
                "mechanism": edge.mechanism,
            })
    return rows


def _missing_rows(genome: str, cycles: Sequence[Cycle]
                  ) -> list[dict[str, Any]]:
    rows: list[dict[str, Any]] = []
    for cycle in cycles:
        for item in cycle.missing:
            kind, _, detail = item.partition(":")
            rows.append({
                "genome": genome,
                "cycle_id": cycle.cycle_id,
                "cycle_type": cycle.cycle_type,
                "tf": cycle.tf,
                "operon": cycle.operon,
                "missing": item,
                "missing_type": kind,
                "detail": detail,
                "claim_level": cycle.claim_level,
                "status": cycle.status,
            })
    return rows


# ---------------------------------------------------------------------------
# Adaptador público al GenomeIR
# ---------------------------------------------------------------------------
def export_ir_edges(data_root: Path, out_root: Path, genome: str) -> dict[str, Any]:
    """Adaptador público del módulo al GenomeIR.

    Contrato del adaptador (ver ``modules/genome_ir/adapters.py``): lee las
    tablas ya publicadas en ``out/regulatory_cycles/<genoma>/`` y devuelve
    ``{module, present, source, rows, edges, cycle_edges, warnings, counts}``:

    - ``rows``: filas crudas de ``cycles.tsv`` (los circuitos topológicos).
    - ``edges``: aristas de ``cycle_edges.tsv`` normalizadas al esquema del IR
      (``artifact="regulatory_cycles"``); el ``edge_type`` ya es canónico.
    - ``cycle_edges``: las mismas aristas agrupadas por ``cycle_id`` y en el
      orden publicado (``position``), para que el IR resuelva el camino de
      cada circuito sin reinterpretarlo.

    No recalcula ciclos, ni cambia señales, estados o claim. Este módulo no
    escribe nada aquí.
    """
    g = text(genome)
    base = Path(out_root) / MODULE_ID / g
    cycles_path = base / "cycles.tsv"
    edges_path = base / "cycle_edges.tsv"
    cycle_rows = read_tsv(cycles_path)
    edge_rows = read_tsv(edges_path)
    warnings: list[str] = []
    out_edges: list[dict[str, Any]] = []
    grouped: dict[str, list[tuple[int, int, dict[str, Any]]]] = {}
    for index, row in enumerate(edge_rows):
        normalized = {
            "source": str(row.get("source") or "").strip(),
            "target": str(row.get("target") or "").strip(),
            "edge_type": str(row.get("edge_type") or "").strip(),
            "sign": str(row.get("sign") or "").strip(),
            "artifact": "regulatory_cycles",
            "claim_level": str(row.get("claim_level") or "").strip(),
            "status": str(row.get("status") or "").strip(),
            "evidence": ";".join(
                part for part in (
                    str(row.get("evidence") or "").strip(),
                    (f"source_ref={str(row.get('source_ref')).strip()}"
                     if str(row.get("source_ref") or "").strip() else ""),
                    (f"mechanism={str(row.get('mechanism')).strip()}"
                     if str(row.get("mechanism") or "").strip() else ""),
                ) if part),
        }
        out_edges.append(normalized)
        cycle_id = str(row.get("cycle_id") or "").strip()
        if not cycle_id:
            continue
        try:
            position = int(str(row.get("position") or ""))
        except (TypeError, ValueError):
            position = 10**9
        grouped.setdefault(cycle_id, []).append((position, index, normalized))
    # Orden publicado (``position``) para que el IR resuelva el camino exacto.
    cycle_edges = {
        cycle_id: [row for _position, _index, row in sorted(items)]
        for cycle_id, items in grouped.items()
    }
    if cycles_path.exists() and not edges_path.exists():
        warnings.append(
            f"regulatory_cycles: falta {edges_path.name}; los circuitos quedan "
            "sin aristas en el IR")
    missing_edges = [cid for cid in
                     {str(row.get("cycle_id") or "").strip()
                      for row in cycle_rows}
                     if cid and cid not in cycle_edges]
    if missing_edges:
        warnings.append(
            f"regulatory_cycles: {len(missing_edges)} ciclo(s) sin filas en "
            f"{edges_path.name} (sin aristas en el IR)")
    return {
        "module": MODULE_ID,
        "present": cycles_path.exists() or edges_path.exists(),
        "source": str(base),
        "rows": cycle_rows,
        "edges": out_edges,
        "cycle_edges": cycle_edges,
        "warnings": warnings,
        "counts": {"cycles": len(cycle_rows), "edges": len(out_edges),
                   "cycles_with_edges": len(cycle_edges)},
    }


# ---------------------------------------------------------------------------
# Contrato del módulo
# ---------------------------------------------------------------------------
def status_fn(data_root: Path) -> ModuleStatus:
    data = resolve_data_root(Path(data_root))
    network_dirs = (
        data.parent / "out" / "regulatory_network",
        data / "out" / "regulatory_network",
        data / "regulatory_network",
    )
    network_present = any(
        child.is_dir()
        and (child / "edges.tsv").exists()
        and (child / "nodes.tsv").exists()
        for path in network_dirs if path.is_dir()
        for child in path.iterdir())
    if not (data / "regulation").exists() and not network_present:
        return ModuleStatus(False, ("Falta data/regulation/.",))
    regulons = sorted((data / "regulation").glob("*/regulon.json"))
    if not regulons and not network_present:
        return ModuleStatus(
            False, ("No hay regulation/<genoma>/regulon.json.",))
    sigma = list((data / "sigma").glob("*/sigma_promoters.tsv"))
    sigma_reg = list((data / "regulation").glob(
        "*/sigma_promoters.tsv"))
    out_candidates = (
        data.parent / "out" / "effector_consensus",
        data / "out" / "effector_consensus",
        data / "effector_consensus",
    )
    effector_present = any(path.exists() for path in out_candidates)
    return ModuleStatus(True, detail={
        "hint": "prefiere out/regulatory_network/<genoma>/{edges,nodes}.tsv "
                "y solo enumera ciclos; si no existe, reutiliza "
                "out/metabolic_edges y out/transport_edges o cae al cálculo "
                "interno. No recalcula lo ya escrito.",
        "regulatory_network_present": network_present,
        "n_genomes_with_regulon": len(regulons),
        "n_genomes_with_sigma": len(sigma) + len(sigma_reg),
        "effector_consensus_present": effector_present,
        "curated_pathways_present": (
            data / "metabolism" / "curated_pathways").exists(),
        "targets_present": (
            data / "metabolism" / "targets" / "targets.tsv").exists(),
        "rhea_participants_present": (
            data / "metabolism" / "tsv" /
            "rhea_participants.tsv").exists(),
        "rhea2ec_present": (
            data / "metabolism" / "tsv" / "rhea2ec.tsv").exists(),
        "transport_tables_present": bool(
            list((data / "metabolism").glob("transport*.tsv"))),
        "requires": "out/regulatory_network/<genoma>/{edges,nodes}.tsv o "
                    "regulon.json + operon_genes.tsv (u operons.tsv)",
    })


def run_fn(ctx: RunContext, genome: Any) -> ModuleResult:
    genome = text(genome)
    if not genome:
        return ModuleResult(MODULE_ID, False,
                            error="Selecciona un genoma.")
    if not _safe_genome(genome):
        return ModuleResult(MODULE_ID, False, error="Genoma inválido.")
    options = _options(ctx.config)
    try:
        result = build(Path(ctx.data_root), Path(ctx.out_root), genome,
                       options)
    except (FileNotFoundError, ValueError, OSError) as exc:
        return ModuleResult(MODULE_ID, False, error=str(exc))
    graph = result["graph"]
    cycles = result["cycles"]
    summary = result["summary"]
    genome = result["genome"]
    outdir = Path(ctx.out_root) / MODULE_ID / genome
    cycles_path = outdir / "cycles.tsv"
    edges_path = outdir / "cycle_edges.tsv"
    missing_path = outdir / "cycle_missing.tsv"
    summary_path = outdir / "summary.json"
    write_tsv(cycles_path, [_cycle_row(genome, cycle) for cycle in cycles],
              CYCLE_COLUMNS)
    write_tsv(edges_path, _cycle_edge_rows(genome, cycles, graph),
              CYCLE_EDGE_COLUMNS)
    write_tsv(missing_path, _missing_rows(genome, cycles),
              CYCLE_MISSING_COLUMNS)
    summary_path.write_text(
        json.dumps(summary, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8")
    ctx.results[MODULE_ID] = [cycles_path, edges_path, missing_path,
                              summary_path]
    return ModuleResult(
        MODULE_ID, True,
        outputs={
            "cycles": cycles_path,
            "cycle_edges": edges_path,
            "cycle_missing": missing_path,
            "summary": summary_path,
        },
        metrics={
            "n_rows": summary["n_rows"],
            "n_simple_cycles": summary["n_simple_cycles"],
            "n_autoregulation": summary["n_autoregulation"],
            "n_feedback_metabolic": summary["n_feedback_metabolic"],
            "n_feedback_regulatory": summary["n_feedback_regulatory"],
            "n_feedback_negative": summary["n_feedback_negative"],
            "n_feedback_positive": summary["n_feedback_positive"],
            "n_sensing_transport": summary["n_sensing_transport"],
            "n_sensing_environment": summary["n_sensing_environment"],
            "n_redox_sensing": summary["n_redox_sensing"],
            "n_feed_forward": summary["n_feed_forward"],
            "n_incomplete": summary["n_incomplete"],
            "n_cycle_edges": summary["n_cycle_edges"],
            "n_missing": summary["n_missing"],
            "n_nodes": summary["graph"]["n_nodes"],
            "n_edges": summary["graph"]["n_edges"],
            "n_transport_edges": summary["graph"]["n_transport_edges"],
        },
        warnings=list(summary["warnings"]),
    )


# ---------------------------------------------------------------------------
# Autoprueba sintética (sin red ni datos del proyecto)
# ---------------------------------------------------------------------------
def _selftest_fixture(root: Path) -> tuple[Path, Path]:
    data = root / "data"
    out = root / "out"
    reg = data / "regulation" / "g"
    reg.mkdir(parents=True)
    edges = [
        {"tf": "A", "target_operon": "O1", "target_label": "O1",
         "sign": "-", "source": "documented", "status": "validated",
         "target_genes": "gA"},
        {"tf": "B", "target_operon": "O1", "target_label": "O1",
         "sign": "+", "source": "documented", "status": "validated",
         "target_genes": "gA"},
        {"tf": "A", "target_operon": "O2", "target_label": "O2",
         "sign": "+", "source": "documented", "status": "validated",
         "target_genes": "gB"},
        {"tf": "A", "target_operon": "O3", "target_label": "O3",
         "sign": "+", "source": "motif", "status": "consensus",
         "target_genes": "gA"},
        {"tf": "C", "target_operon": "O1", "target_label": "O1",
         "sign": "", "source": "motif", "status": "consensus",
         "target_genes": "gA"},
        {"tf": "D", "target_operon": "O2", "target_label": "O2",
         "sign": "+", "source": "motif", "status": "consensus",
         "target_genes": "gB"},
    ]
    (reg / "regulon.json").write_text(
        json.dumps({"genome": "g", "edges": edges}), encoding="utf-8")
    (reg / "operon_genes.tsv").write_text(
        "operon_id\tposition\tgene_id\tgene_name\n"
        "O1\t1\tgA\tA\nO2\t1\tgB\tB\nO3\t1\tgA\tA\n",
        encoding="utf-8")
    (reg / "genes.tsv").write_text(
        "genome\tgene_id\tlocus_tag\tgene_name\tec\tproduct\tstatus\n"
        "g\tgA\tb1\tA\t1.1.1.1\tenzyme A\tvalidated\n"
        "g\tgB\tb2\tB\t2.2.2.2\tenzyme B\tvalidated\n",
        encoding="utf-8")
    rhea = data / "metabolism" / "tsv"
    rhea.mkdir(parents=True)
    (rhea / "rhea2ec.tsv").write_text(
        "RHEA_ID\tDIRECTION\tMASTER_ID\tID\n"
        "100\tUN\t100\t1.1.1.1\n"
        "200\tUN\t200\t2.2.2.2\n"
        "300\tUN\t300\t9.9.9.9\n",
        encoding="utf-8")
    (rhea / "rhea_participants.tsv").write_text(
        "# RHEA_ID\tDIRECTION_TYPE\tROLE\tCHEBI_ID\tTRANSPORT\tMASTER_ID\n"
        "100\tUN\tproducts\tCHEBI:1\tfalse\t100\n"
        "200\tUN\tproducts\tCHEBI:2\tfalse\t200\n"
        "300\tUN\tsubstrates\tCHEBI:1\ttrue\t300\n"
        "300\tUN\tproducts\tCHEBI:1\ttrue\t300\n",
        encoding="utf-8")
    (rhea / "chebiId_name.tsv").write_text(
        "CHEBI:1\tM1\nCHEBI:2\tM2\n", encoding="utf-8")
    (data / "metabolism" / "transport_evidence.tsv").write_text(
        "genome\tgap\tchebi\ttransport_rhea\ttransporter_acc\n"
        "g\tM1\tCHEBI:1\tRHEA:300\tT1\n",
        encoding="utf-8")
    (reg / "sigma_promoters.tsv").write_text(
        "genome\toperon_id\toperon_label\tsigma\tstatus\n"
        "g\tO1\tO1\tsigma70\tassigned\n"
        "g\tO3\tO3\tsigma70\tassigned\n",
        encoding="utf-8")
    pathways = data / "metabolism" / "curated_pathways" / "g"
    pathways.mkdir(parents=True)
    (pathways / "curated_pathways.tsv").write_text(
        "genome\tpathway_id\tpathway\ttarget_id\ttarget\tstep_ec\t"
        "priority\tevidence\n"
        "g\tp1\tpathway 1\tm1\tM1\t1.1.1.1\tP1\tcurated\n"
        "g\tp2\tpathway 2\tm2\tM2\t2.2.2.2\tP1\tcurated\n",
        encoding="utf-8")
    effector = out / "effector_consensus" / "g"
    effector.mkdir(parents=True)
    (effector / "tf_effector_edges.tsv").write_text(
        "genome\ttf\teffector\teffector_type\tsign\tcondition\t"
        "claim_level\tstatus\tsources\tevidence\tpmid\tconflict\n"
        "g\tA\tM1\tmetabolite\t-\t\tcurated_reference\tconsensus\t"
        "curated\tcurated\t\t\n"
        "g\tB\tM1\tmetabolite\t-\t\tcurated_reference\tconsensus\t"
        "curated\tcurated\t\t\n"
        "g\tC\tM2\tmetabolite\t-\t\tcontext_candidate\tconsensus\t"
        "pathways\tcontext\t\t\n"
        "g\tD\tM2\tmetabolite\t\t\tcontext_candidate\tconsensus\t"
        "pathways\tcontext\t\t\n",
        encoding="utf-8")
    return data, out


def _selftest_network(out: Path) -> None:
    """Escribe un ``regulatory_network`` sintético para el selftest."""
    directory = out / "regulatory_network" / "g"
    directory.mkdir(parents=True)
    nodes = [
        ["tf:A", "tf", "A"], ["tf:B", "tf", "B"], ["tf:C", "tf", "C"],
        ["tf:D", "tf", "D"], ["tf:E", "tf", "E"],
        ["operon:O1", "operon", "O1"], ["operon:O2", "operon", "O2"],
        ["operon:O3", "operon", "O3"],
        ["gene:gA", "gene", "A"], ["gene:gB", "gene", "B"],
        ["reaction:1.1.1.1", "reaction", "1.1.1.1"],
        ["reaction:2.2.2.2", "reaction", "2.2.2.2"],
        ["metabolite:M1", "metabolite", "M1"],
        ["metabolite:M2", "metabolite", "M2"],
        ["condition:stress", "condition", "stress"],
        ["sigma:sigma70", "sigma", "sigma70"],
    ]
    edges = [
        ["tf:A", "operon:O1", "tf", "operon", "tf_operon", "-", "documented"],
        ["tf:B", "operon:O1", "tf", "operon", "tf_operon", "+", "documented"],
        ["tf:A", "operon:O2", "tf", "operon", "tf_operon", "+", "documented"],
        ["tf:A", "operon:O3", "tf", "operon", "tf_operon", "+", "motif"],
        ["tf:C", "operon:O1", "tf", "operon", "tf_operon", "", "motif"],
        ["tf:D", "operon:O2", "tf", "operon", "tf_operon", "+", "motif"],
        ["operon:O1", "gene:gA", "operon", "gene", "operon_gene", "+",
         "structural"],
        ["operon:O2", "gene:gB", "operon", "gene", "operon_gene", "+",
         "structural"],
        ["operon:O3", "gene:gA", "operon", "gene", "operon_gene", "+",
         "structural"],
        ["gene:gA", "reaction:1.1.1.1", "gene", "reaction", "gene_reaction",
         "+", "curated_reference"],
        ["gene:gB", "reaction:2.2.2.2", "gene", "reaction", "gene_reaction",
         "+", "curated_reference"],
        ["reaction:1.1.1.1", "metabolite:M1", "reaction", "metabolite",
         "reaction_metabolite", "+", "curated_reference"],
        ["reaction:2.2.2.2", "metabolite:M2", "reaction", "metabolite",
         "reaction_metabolite", "+", "curated_reference"],
        ["metabolite:M1", "tf:A", "metabolite", "tf", "metabolite_tf", "-",
         "curated_reference"],
        ["metabolite:M1", "tf:B", "metabolite", "tf", "metabolite_tf", "-",
         "curated_reference"],
        ["metabolite:M2", "tf:C", "metabolite", "tf", "metabolite_tf", "-",
         "curated_reference"],
        ["metabolite:M2", "tf:D", "metabolite", "tf", "metabolite_tf", "",
         "curated_reference"],
        ["condition:stress", "tf:E", "condition", "tf", "condition_tf", "+",
         "curated_reference"],
        ["sigma:sigma70", "operon:O1", "sigma", "operon", "sigma_operon",
         "+", "candidate"],
    ]
    node_text = "node_id\tnode_type\tlabel\tsource\tevidence\tstatus\n"
    for node_id, node_type, label in nodes:
        node_text += (f"{node_id}\t{node_type}\t{label}\tsynthetic\t"
                      f"selftest\tstructural\n")
    (directory / "nodes.tsv").write_text(node_text, encoding="utf-8")
    edge_text = ("edge_id\tsource\ttarget\tsource_type\ttarget_type\t"
                 "edge_type\tsign\tevidence\tsource_artifact\tsource_ref\t"
                 "claim_level\tstatus\tconflict\n")
    for index, (source, target, source_type, target_type, edge_type, sign,
                claim) in enumerate(edges, 1):
        edge_text += (
            f"edge:{index}\t{source}\t{target}\t{source_type}\t{target_type}\t"
            f"{edge_type}\t{sign}\tselftest\tsynthetic\trow={index}\t{claim}\t"
            f"{claim}\tno\n")
    (directory / "edges.tsv").write_text(edge_text, encoding="utf-8")


def selftest_fn() -> str:
    """Autoprueba sintética, sin red y sin leer ``data/`` del proyecto."""
    import tempfile

    with tempfile.TemporaryDirectory() as tmp:
        data, out = _selftest_fixture(Path(tmp))
        result = build(data, out, "g")
        cycles = result["cycles"]
        types = {cycle.cycle_type for cycle in cycles}
        expected = {"autoregulation", "feedback_metabolic", "feed_forward",
                    "incomplete"}
        assert expected <= types, sorted(types)
        positive = [cycle for cycle in cycles
                    if cycle.cycle_type == "feedback_metabolic"
                    and cycle.sign_product == "+"]
        negative = [cycle for cycle in cycles
                    if cycle.cycle_type == "feedback_metabolic"
                    and cycle.sign_product == "-"]
        assert positive and negative
        assert result["summary"]["graph"]["n_transport_edges"] >= 1
        assert result["summary"]["inputs"]["rhea"]["n_products"] >= 2
        auto = [cycle for cycle in cycles
                if cycle.cycle_type == "autoregulation"]
        assert auto and auto[0].status == "topological_candidate"
        ffl = [cycle for cycle in cycles
               if cycle.cycle_type == "feed_forward"]
        assert ffl and ffl[0].sign_product in {"+", "-"}
        incomplete = [cycle for cycle in cycles
                      if cycle.cycle_type == "incomplete"]
        assert incomplete and all(cycle.missing for cycle in incomplete)
        assert result["summary"]["benchmark"]["status"] == "partial"
        assert result["summary"]["benchmark"]["gold"] is False
        assert result["summary"]["inputs"]["metabolic_edges_source"] == \
            "computed"
        assert result["summary"]["inputs"]["transport_edges_source"] == \
            "computed"
        assert result["summary"]["inputs"]["regulatory_network_source"] == \
            "computed"
        assert not hasattr(__import__(__name__, fromlist=["x"]), "CASES")

        _selftest_network(out)
        reused = build(data, out, "g")
        reused_summary = reused["summary"]
        assert reused_summary["inputs"]["regulatory_network_source"] == \
            "reused"
        assert reused_summary["inputs"]["metabolic_edges_source"] == \
            "reused_via_regulatory_network"
        assert reused_summary["inputs"]["transport_edges_source"] == \
            "reused_via_regulatory_network"
        assert reused_summary["inputs"]["rhea"]["source"] == \
            "reused_via_regulatory_network"
        assert reused_summary["inputs"]["regulatory_network"]["n_edges"] > 0
        assert reused_summary["inputs"]["regulatory_network"][
            "n_sigma_edges_skipped"] == 1
        assert "sigma_operon" not in reused_summary["graph"]["by_edge_type"]
        reused_types = {cycle.cycle_type for cycle in reused["cycles"]}
        assert {"feedback_metabolic", "incomplete"} <= reused_types
    return ("regulatory_cycles OK: autoregulación, feedback metabólico, "
            "feed-forward, incompletos con faltantes, Rhea y transporte en "
            "modo interno; regulatory_network reutilizado sin reconstruir "
            "aristas; sin CASES ni gold")


MODULE = Module(
    id=MODULE_ID,
    name="Ciclos regulatorios",
    summary="Prefiere el grafo canónico de regulatory_network y solo enumera "
            "ciclos, feed-forward e incompletos; si no existe, reutiliza "
            "metabolic_edges/transport_edges o cae al cálculo interno. Sin "
            "CASES.",
    order=49,
    category="regulación",
    scope="catalog_species",
    modes=("species",),
    version=VERSION,
    consumes=("regulatory_network", "regulon", "operons", "genes", "sigma",
              "effector_consensus", "curated_pathways", "rhea",
              "transport", "metabolic_edges", "transport_edges"),
    produces=("regulatory_cycles", "cycle_edges"),
    deliverable="regulatory_cycles",
    options=(
        Option("max_cycles", "Máximo de ciclos", "int", 500, min=1,
               max=5000,
               help="Cota de ciclos simples enumerados por genoma."),
        Option("max_depth", "Profundidad máxima", "int", 8, min=3, max=12,
               help="Máximo de aristas por ciclo simple."),
        Option("include_feed_forward", "Detectar feed-forward", "bool", True,
               help="Añade motivos de dos brazos; no son ciclos simples."),
        Option("max_feed_forward", "Máximo feed-forward", "int", 100,
               min=0, max=2000),
        Option("include_incomplete", "Incluir incompletos", "bool", True,
               help="Emite lazos que no cierran por gen/reacción/metabolito "
                    "faltante."),
        Option("max_incomplete", "Máximo incompletos", "int", 200,
               min=0, max=5000),
        Option("max_metabolites_per_reaction", "Metabolitos por reacción",
               "int", 25, min=1, max=500, advanced=True,
               help="Cota de aristas reacción→metabolito por EC/Rhea."),
        Option("use_rhea_participants", "Usar Rhea participants", "bool",
               True, advanced=True,
               help="Permite reusar metabolic_edges; si falta la tabla, "
                    "deriva productos/sustratos de rhea_participants.tsv y "
                    "Rhea por accesión UniProt. No usa CASES."),
        Option("include_transport", "Incluir transporte/importe", "bool",
               True, advanced=True,
               help="Añade environment→metabolito solo si una tabla de "
                    "transporte/import lo respalda; si no, not_checked."),
        Option("max_transport_edges", "Máximo aristas de transporte", "int",
               2000, min=0, max=20000, advanced=True),
        Option("include_condition_sensing", "Incluir sensado ambiental",
               "bool", True,
               help="Emite rutas abiertas condition→TF→operón como "
                    "sensing_environment/redox_sensing."),
        Option("benchmark_gt", "Benchmark RegulonDB GT", "bool", False,
               advanced=True,
               help="Compara TF→operón con GT solo como benchmark; GT nunca "
                    "entra al grafo."),
    ),
    docs="modules/regulatory_cycles/README.md",
    input_kind="genome",
    run_label="Detectar ciclos regulatorios",
    run_fn=run_fn,
    selftest_fn=selftest_fn,
    status_fn=status_fn,
    estimate_fn=lambda cfg: (
        "~2–8 s por genoma (reusa tablas metabólicas/transporte o lee Rhea)"),
)

__all__ = [
    "CYCLE_COLUMNS", "CYCLE_EDGE_COLUMNS", "CYCLE_MISSING_COLUMNS",
    "DEFAULTS", "LIMITATIONS", "MODULE", "MODULE_ID", "VERSION", "build",
    "export_ir_edges", "run_fn", "selftest_fn", "status_fn", "write_tsv",
]
