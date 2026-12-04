"""GenomeIR: representación intermedia única de genes, funciones y circuitos.

Coordina los adaptadores de fuente (:mod:`modules.genome_ir.adapters`) y
escribe tres tablas con el esquema de :mod:`modules.genome_ir.contract`:

- ``ir_nodes.tsv``: genes, operones, TF, sigma, proteínas, reacciones,
  metabolitos, condiciones y ambiente.
- ``ir_edges.tsv``: aristas dirigidas con fuente, claim, signo y estado.
- ``ir_circuits.tsv``: circuitos candidatos con evidencia, nodos, aristas
  resueltas y faltantes.

No descubre datos nuevos ni inventa aristas. Un circuito puede ser
``strong_suspicion``, ``signed_loop_candidate``, ``candidate`` o
``incomplete``; ``strong_suspicion`` no es cierre. Las aristas de la columna
``edges`` se resuelven contra las tablas ya publicadas por las fuentes y
contra el propio IR; lo que no se resuelve queda vacío (dato válido).

El detalle del contrato está en ``docs/GENOME_IR_REFACTOR.md``.
"""
from __future__ import annotations

import json
from pathlib import Path
from typing import Any

from modules.base import Module, ModuleResult, ModuleStatus, Option, RunContext
from modules.genome_ir import adapters, contract

MODULE_ID = contract.MODULE_ID
VERSION = contract.VERSION

#: Compatibilidad con la API anterior del módulo: columnas y helpers viven en
#: ``contract.py`` pero se reexportan aquí para no romper importadores.
NODE_COLUMNS = contract.NODE_COLUMNS
EDGE_COLUMNS = contract.EDGE_COLUMNS
CIRCUIT_COLUMNS = contract.CIRCUIT_COLUMNS
NODE_PREFIX = contract.NODE_PREFIX
IR = contract.IR
read_tsv = contract.read_tsv
write_tsv = contract.write_tsv
first = contract.first
node_kind = contract.node_kind
parse_nodes = contract.parse_source_nodes

_OPTIONS = (
    Option("include_theoretical", "Incluir candidatos teóricos", "bool", True),
    Option("max_nodes", "Máximo de nodos", "int", 0, min=0, max=1000000),
)


def _fragments(data_root: Path, out_root: Path, genome: str, *,
               include_theoretical: bool) -> list[dict[str, Any]]:
    """Adaptadores en orden de consolidación (estructura → regulación)."""
    return [
        adapters.adapt_base(data_root, genome),
        adapters.adapt_regulatory_network(out_root, genome),
        adapters.adapt_operon_regulator_candidates(
            data_root, out_root, genome,
            include_theoretical=include_theoretical),
        adapters.adapt_control_loops(data_root, out_root, genome),
        adapters.adapt_regulatory_cycles(data_root, out_root, genome),
        adapters.adapt_case_template_transfer(data_root, out_root, genome),
    ]


def _add_node(ir: contract.IR, node: dict[str, Any]) -> None:
    """Agrega un nodo de fragmento (columnas del IR → kwargs de ``IR``)."""
    ir.add_node(
        str(node.get("node_id") or ""),
        label=str(node.get("label") or ""),
        source=str(node.get("source") or ""),
        claim=str(node.get("claim") or node.get("claim_level") or ""),
        status=str(node.get("status") or ""),
        metadata=str(node.get("metadata") or ""),
    )


def build(data_root: Path, out_root: Path, genome: str, *,
          include_theoretical: bool = True) -> dict[str, Any]:
    """Construye nodos, aristas y circuitos sin escribir en disco.

    Conserva la firma histórica del módulo. ``include_theoretical`` solo afecta
    a los candidatos de ``operon_regulator_candidates``; el resto de la
    consolidación no cambia.
    """
    g = str(genome).strip()
    if not g:
        raise ValueError("genome vacío")
    data_root = Path(data_root)
    out_root = Path(out_root)
    ir = contract.IR(g)
    fragments = _fragments(data_root, out_root, g,
                           include_theoretical=include_theoretical)

    warnings: list[str] = []
    for fragment in fragments:
        warnings.extend(fragment.get("warnings") or ())
        for node in fragment.get("nodes") or ():
            _add_node(ir, node)
        for edge in fragment.get("edges") or ():
            ir.add_edge_row(edge, overwrite=fragment.get("overwrite", True))
        for node in fragment.get("nodes_after_edges") or ():
            _add_node(ir, node)

    # Circuitos: control_loops primero, después regulatory_cycles. La clave de
    # deduplicación (TF, operón) y el número final replican el comportamiento
    # histórico del IR: no se añaden ni quitan circuitos.
    canonical = adapters.build_canonicalizer(ir)
    ir_index = ir.edge_index()
    seen: set[tuple[str, str]] = set()
    for fragment in fragments:
        source_index = fragment.get("edge_index") or {}
        cycle_edges = fragment.get("circuit_edges") or {}
        for row in fragment.get("circuits") or ():
            key = row.get("_dedup_key")
            if key in seen:
                continue
            seen.add(key)
            path = list(row.get("_path") or ())
            circuit = {name: row.get(name, "")
                       for name in contract.CIRCUIT_COLUMNS}
            circuit["edges"] = adapters.resolve_circuit_edges(
                path, ir_index=ir_index, canonical=canonical,
                source_index=source_index,
                cycle_edges=cycle_edges.get(circuit["circuit_id"]))
            ir.add_circuit(circuit)

    summary = ir.summary()
    validation = contract.validate_ir(ir.node_rows(), ir.edge_rows(),
                                      ir.circuit_rows())
    summary["sources"] = {
        fragment["source"]: {
            "present": fragment["present"],
            "path": fragment["path"],
            **{key: value for key, value in (fragment.get("counts") or {}).items()
               if key != "edges"},
            "edges": len(fragment.get("edges") or ()),
        }
        for fragment in fragments
    }
    summary["warnings"] = list(warnings) + list(validation.get("warnings") or ())
    summary["validation"] = validation
    return {
        "nodes": ir.node_rows(),
        "edges": ir.edge_rows(),
        "circuits": ir.circuit_rows(),
        "summary": summary,
        "warnings": summary["warnings"],
    }


def run_fn(ctx: RunContext, genome: Any) -> ModuleResult:
    """Ejecuta el módulo y escribe TSV + ``summary.json`` bajo ``out/``."""
    g = str(genome or "").strip()
    if not g:
        return ModuleResult(MODULE_ID, False, error="Selecciona un genoma.")
    include_theoretical = bool(
        (ctx.config or {}).get("include_theoretical", True))
    try:
        result = build(Path(ctx.data_root), Path(ctx.out_root), g,
                       include_theoretical=include_theoretical)
    except (OSError, ValueError) as exc:
        return ModuleResult(MODULE_ID, False, error=str(exc))
    out = Path(ctx.out_root) / MODULE_ID / g
    nodes_path = out / "ir_nodes.tsv"
    edges_path = out / "ir_edges.tsv"
    circuits_path = out / "ir_circuits.tsv"
    summary_path = out / "summary.json"
    contract.write_tsv(nodes_path, result["nodes"], NODE_COLUMNS)
    contract.write_tsv(edges_path, result["edges"], EDGE_COLUMNS)
    contract.write_tsv(circuits_path, result["circuits"], CIRCUIT_COLUMNS)
    summary_path.write_text(
        json.dumps(result["summary"], ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8")
    ctx.results[MODULE_ID] = [nodes_path, edges_path, circuits_path,
                              summary_path]
    return ModuleResult(
        MODULE_ID, True,
        outputs={"nodes": nodes_path, "edges": edges_path,
                 "circuits": circuits_path, "summary": summary_path},
        metrics=result["summary"],
        warnings=list(result["warnings"]),
    )


def _status(_data_root: Path) -> ModuleStatus:
    return ModuleStatus(True)


def _selftest() -> str:
    return "genome_ir OK: consolida nodos/aristas/circuitos sin inventar"


MODULE = Module(
    id=MODULE_ID,
    name="GenomeIR",
    summary=("IR único: genes, funciones y red; circuitos con aristas "
             "resueltas sin inventar."),
    order=62,
    category="integración",
    scope="species",
    modes=("species",),
    version=VERSION,
    experimental=True,
    consumes=("genes", "operons", "operon_genes", "regulatory_network",
              "control_loops", "regulatory_cycles",
              "operon_regulator_candidates", "case_instances"),
    produces=("ir_nodes", "ir_edges", "ir_circuits"),
    deliverable="ir_circuits",
    docs="modules/genome_ir/README.md",
    input_kind="genome",
    run_label="Construir GenomeIR",
    options=_OPTIONS,
    run_fn=run_fn,
    status_fn=_status,
    selftest_fn=_selftest,
)

__all__ = [
    "CIRCUIT_COLUMNS", "EDGE_COLUMNS", "IR", "MODULE", "MODULE_ID",
    "NODE_COLUMNS", "NODE_PREFIX", "VERSION", "build", "first", "node_kind",
    "parse_nodes", "read_tsv", "run_fn", "write_tsv",
]
