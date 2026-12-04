"""Adaptadores de fuentes al GenomeIR.

GenomeIR no descubre datos: consolida tablas que otros módulos ya publicaron en
``out/`` (o en ``data/``) y las normaliza al contrato de
:mod:`modules.genome_ir.contract`. Cada fuente tiene aquí una función
documentada y pequeña; el módulo ``genome_ir.module`` solo coordina el orden,
la deduplicación de circuitos y la escritura.

Contrato de adaptador
---------------------
Toda fuente nueva que quiera alimentar el IR debe exponer en su propio módulo
una función pública con esta forma::

    export_ir_edges(data_root, out_root, genome) -> dict

que devuelve al menos::

    {
      "module": "<id del módulo fuente>",
      "present": bool,          # ¿existe la tabla publicada?
      "source": "<ruta legible>",
      "rows": [...],            # filas crudas de la tabla fuente (opcional)
      "edges": [ {source, target, edge_type, sign, artifact, claim_level,
                  status, evidence}, ... ],
      "warnings": [...],        # problemas de lectura, nunca excepciones
    }

Reglas del adaptador:

1. **No recalcula ni inventa**: solo lee tablas ya escritas. Si la tabla falta,
   ``present=False`` y listas vacías.
2. **Normaliza el vocabulario** de ``edge_type`` al del IR
   (:data:`modules.genome_ir.contract.EDGE_TYPES`) y conserva signo, estado,
   claim y evidencia de origen. La procedencia va en ``artifact``.
3. **No reescribe** el IR ya consolidado: el adaptador del IR usa
   ``overwrite=False`` para fuentes que se suman (control_loops,
   regulatory_cycles, operon_regulator_candidates, case_template_transfer).
4. **Nunca cambia estados ni conclusiones**: si una arista ya existe con otro
   claim, se conserva la fila previa; el adaptador solo aporta claves nuevas.

Este contrato está documentado para el usuario en
``docs/GENOME_IR_REFACTOR.md``.
"""
from __future__ import annotations

import importlib
from pathlib import Path
from typing import Any, Iterable, Mapping

from modules.genome_ir import contract


# ---------------------------------------------------------------------------
# Utilidades de fragmento
# ---------------------------------------------------------------------------
def _fragment(source: str, present: bool, *, path: Any = "",
              nodes: Iterable[Mapping[str, Any]] = (),
              edges: Iterable[Mapping[str, Any]] = (),
              nodes_after_edges: Iterable[Mapping[str, Any]] = (),
              circuits: Iterable[Mapping[str, Any]] = (),
              circuit_edges: Mapping[str, list[dict[str, Any]]] | None = None,
              overwrite: bool = True,
              warnings: Iterable[str] = (),
              counts: Mapping[str, Any] | None = None,
              notes: str = "") -> dict[str, Any]:
    """Estructura común que devuelve cada adaptador al coordinador."""
    edge_rows = [dict(row) for row in edges]
    return {
        "source": source,
        "present": bool(present),
        "path": str(path or ""),
        "nodes": [dict(row) for row in nodes],
        "edges": edge_rows,
        "nodes_after_edges": [dict(row) for row in nodes_after_edges],
        "circuits": [dict(row) for row in circuits],
        "circuit_edges": dict(circuit_edges or {}),
        "edge_index": index_edges(edge_rows),
        "overwrite": bool(overwrite),
        "warnings": [str(item) for item in warnings],
        "counts": dict(counts or {}),
        "notes": notes,
    }


def index_edges(edges: Iterable[Mapping[str, Any]]
                ) -> dict[tuple[str, str], list[dict[str, Any]]]:
    """Índice ``(source, target) -> aristas`` para resolver caminos."""
    index: dict[tuple[str, str], list[dict[str, Any]]] = {}
    for row in edges:
        if not row.get("source") or not row.get("target"):
            continue
        index.setdefault((str(row["source"]), str(row["target"])), []).append(
            dict(row))
    return index


def build_canonicalizer(ir: contract.IR):
    """Devuelve ``canonical(token) -> node_id`` para resolver referencias.

    - Si el token ya es un ``node_id`` del IR, se conserva.
    - Si no, se busca por etiqueta única ``(tipo, etiqueta)`` (p. ej.
      ``gene:lacZ`` → ``gene:NP_...``). Es una normalización documentada, no
      una equivalencia inventada: solo se usa una etiqueta única presente en
      el propio IR.
    - Los ids de operón sin prefijo (p. ej. ``ecoli_k12:NC_...:+``) se
      convierten en ``operon:...`` si ese nodo existe.
    """
    by_label = contract.build_alias_index(ir)
    node_ids = set(ir.nodes)

    def canonical(token: Any) -> str:
        text = str(token or "").strip()
        if not text or text in node_ids:
            return text
        if ":" in text:
            kind, _, label = text.partition(":")
            hit = by_label.get((kind, label.strip().lower()))
            if hit:
                return hit
            prefixed = f"operon:{text}"
            if prefixed in node_ids:
                return prefixed
        return text

    return canonical


# ---------------------------------------------------------------------------
# Contrato mínimo de las funciones públicas de los módulos fuente
# ---------------------------------------------------------------------------
EXPORT_FUNCTION = "export_ir_edges"
_EXPORT_KEYS = ("module", "present", "source", "edges", "warnings")


def _call_export(module_id: str, data_root: Path, out_root: Path,
                 genome: str) -> dict[str, Any] | None:
    """Importa perezosamente ``export_ir_edges`` de un módulo fuente.

    El import es perezoso para evitar ciclos (los módulos fuente pueden
    importar ``genome_ir`` en el futuro sin caer en import circular).
    Devuelve ``None`` si el módulo no expone el adaptador.
    """
    try:
        module = importlib.import_module(f"modules.{module_id}.module")
    except Exception:  # noqa: BLE001 - un módulo roto no debe tumbar el IR
        return None
    export = getattr(module, EXPORT_FUNCTION, None)
    if not callable(export):
        return None
    return export(Path(data_root), Path(out_root), str(genome))


def _normalized_fragment(module_id: str, data: dict[str, Any] | None, *,
                         default_warnings: Iterable[str] = (),
                         overwrite: bool = False) -> dict[str, Any]:
    """Convierte la salida de ``export_ir_edges`` en fragmento del IR."""
    if not data or not data.get("present"):
        warnings = list(default_warnings)
        if data is not None:
            warnings.extend(str(w) for w in data.get("warnings") or ())
        return _fragment(module_id, False, warnings=warnings,
                         overwrite=overwrite)
    missing = [key for key in _EXPORT_KEYS if key not in data]
    warnings = [str(w) for w in data.get("warnings") or ()]
    if missing:
        warnings.append(
            f"{module_id}: export_ir_edges sin claves {missing}; "
            "se ignora la fuente")
        return _fragment(module_id, False, warnings=warnings,
                         overwrite=overwrite)
    warnings.extend(default_warnings)
    return _fragment(
        module_id, True, path=data.get("source", ""),
        nodes=data.get("nodes") or (),
        edges=data.get("edges") or (),
        nodes_after_edges=data.get("nodes_after_edges") or (),
        circuits=data.get("circuits") or (),
        circuit_edges=(data.get("cycle_edges")
                       or data.get("circuit_edges") or {}),
        overwrite=overwrite,
        warnings=warnings,
        counts=data.get("counts") or {},
        notes=str(data.get("notes") or ""),
    )


# ---------------------------------------------------------------------------
# Adaptadores por fuente
# ---------------------------------------------------------------------------
def adapt_base(data_root: Path, genome: str) -> dict[str, Any]:
    """Genes, operones y membresía operón→gen (tablas de ``data/``).

    Es la capa estructural del IR: no depende de ``out/``. El nodo de gen usa
    el nombre como etiqueta; la membrana operón→gen es la arista
    ``operon_gene`` con signo ``+`` y claim ``structural``.
    """
    base = Path(data_root) / "regulation" / str(genome)
    genes_path = base / "genes.tsv"
    operons_path = base / "operons.tsv"
    operon_genes_path = base / "operon_genes.tsv"
    nodes: list[dict[str, Any]] = []
    edges: list[dict[str, Any]] = []
    for row in contract.read_tsv(genes_path):
        gene_id = contract.first(row, "gene_id")
        if not gene_id:
            continue
        nodes.append({
            "node_id": f"gene:{gene_id}",
            "label": contract.first(row, "gene_name", "gene_id"),
            "source": "genes.tsv", "claim_level": "structural",
            "status": "coding",
        })
    for row in contract.read_tsv(operons_path):
        operon_id = contract.first(row, "operon_id")
        if not operon_id:
            continue
        nodes.append({
            "node_id": f"operon:{operon_id}",
            "label": contract.first(row, "label", "operon_id"),
            "source": "operons.tsv", "claim_level": "structural",
            "status": "operon",
        })
    for row in contract.read_tsv(operon_genes_path):
        operon_id = contract.first(row, "operon_id")
        gene_id = contract.first(row, "gene_id")
        if not operon_id or not gene_id:
            continue
        edges.append({
            "source": f"operon:{operon_id}", "target": f"gene:{gene_id}",
            "edge_type": "operon_gene", "sign": "+",
            "artifact": "operon_genes.tsv", "claim_level": "structural",
            "status": "structural",
            "evidence": f"gene={contract.first(row, 'gene_name')}",
        })
    return _fragment(
        "base", base.is_dir(), path=base, nodes=nodes, edges=edges,
        counts={"genes": sum(1 for n in nodes if n["node_id"].startswith("gene:")),
                "operons": sum(1 for n in nodes
                               if n["node_id"].startswith("operon:")),
                "operon_gene_edges": len(edges)},
        notes="tablas estructurales de data/regulation/<genoma>/")


def adapt_regulatory_network(out_root: Path, genome: str) -> dict[str, Any]:
    """Aristas del conector canónico ``regulatory_network``.

    Conserva el mapeo histórico del IR: ``source_artifact`` tal como lo publica
    el conector, ``claim_level`` y ``status`` propios. Es la fuente principal
    de aristas tf_operón, sigma_operón, metabolito↔TF y metabolismo.
    """
    path = Path(out_root) / "regulatory_network" / str(genome) / "edges.tsv"
    edges: list[dict[str, Any]] = []
    for row in contract.read_tsv(path):
        edges.append({
            "source": contract.first(row, "source"),
            "target": contract.first(row, "target"),
            "edge_type": contract.first(row, "edge_type"),
            "sign": contract.first(row, "sign"),
            "artifact": contract.first(row, "source_artifact"),
            "claim_level": contract.first(row, "claim_level"),
            "status": contract.first(row, "status"),
            "evidence": contract.first(row, "evidence"),
        })
    return _fragment(
        "regulatory_network", path.exists(), path=path, edges=edges,
        counts={"edges": len(edges)},
        notes="conector canónico de aristas del proyecto")


def adapt_control_loops(data_root: Path, out_root: Path,
                        genome: str) -> dict[str, Any]:
    """Aristas normalizadas y circuitos de ``control_loops``.

    Las aristas vienen de ``export_ir_edges`` del módulo fuente, que mapea los
    tipos del grafo de control al vocabulario del IR (documentado en
    ``modules/control_loops/module.py``). Los circuitos se construyen desde
    ``control_loops.tsv`` replicando la regla histórica del IR: un circuito por
    lazo, con ``circuit_type=control_loop`` y ``circuit_id=control:<loop_id>``.
    El camino de nodos publicado por la fuente se usa para resolver las
    aristas; los pares que no existen en el IR se omiten (no se inventan).
    """
    data = _call_export("control_loops", Path(data_root), Path(out_root),
                        genome)
    if data is None:
        return _fragment("control_loops", False,
                         warnings=["control_loops no expone export_ir_edges"])
    fragment = _normalized_fragment("control_loops", data, overwrite=False)
    if not fragment["present"]:
        return fragment
    circuits: list[dict[str, Any]] = []
    for row in data.get("rows") or ():
        nodes = contract.parse_source_nodes(contract.first(row, "nodes"))
        tf = next((node.split(":", 1)[1] for node in nodes
                   if node.startswith("tf:")), "")
        operon = next((node for node in nodes if node.startswith("operon:")), "")
        circuits.append({
            "genome": str(genome),
            "circuit_id": f"control:{contract.first(row, 'loop_id')}",
            "circuit_type": "control_loop",
            "status": contract.first(row, "status") or "candidate",
            "suspicion": contract.first(row, "suspicion") or "candidate",
            "sign": contract.first(row, "sign") or "unknown",
            "condition": contract.first(row, "condition"),
            "nodes": contract.join_circuit_nodes(nodes),
            "edges": "",
            "evidence": contract.first(row, "nodes"),
            "missing": contract.first(row, "missing"),
            "claim_level": "signed_loop_candidate",
            # metadatos internos de coordinación (no se escriben)
            "_dedup_key": (tf.lower(), operon),
            "_path": nodes,
        })
    fragment["circuits"] = circuits
    fragment["counts"] = dict(fragment["counts"],
                              circuits=len(circuits),
                              edges=len(fragment["edges"]))
    return fragment


def adapt_regulatory_cycles(data_root: Path, out_root: Path,
                            genome: str) -> dict[str, Any]:
    """Aristas y circuitos de ``regulatory_cycles``.

    Las aristas vienen de ``export_ir_edges`` del módulo fuente (lee
    ``cycle_edges.tsv`` normalizado al vocabulario del IR). Los circuitos se
    construyen desde ``cycles.tsv`` replicando la regla histórica del IR: un
    circuito por ciclo no deduplicado, con ``circuit_type`` del ciclo y
    ``suspicion=topology_only``. El ``claim_level`` del ciclo es
    ``topological_candidate``: cierre topológico, no lazo demostrado.
    """
    data = _call_export("regulatory_cycles", Path(data_root), Path(out_root),
                        genome)
    if data is None:
        return _fragment("regulatory_cycles", False,
                         warnings=["regulatory_cycles no expone export_ir_edges"])
    fragment = _normalized_fragment("regulatory_cycles", data, overwrite=False)
    if not fragment["present"]:
        return fragment
    circuits: list[dict[str, Any]] = []
    for row in data.get("rows") or ():
        nodes = contract.parse_source_nodes(contract.first(row, "nodes"))
        operon = next((node for node in nodes
                       if node.startswith("operon:")), "")
        circuits.append({
            "genome": str(genome),
            "circuit_id": contract.first(row, "cycle_id"),
            "circuit_type": contract.first(row, "cycle_type"),
            "status": ("incomplete"
                       if contract.first(row, "status") == "incomplete"
                       else "candidate"),
            "suspicion": "topology_only",
            "sign": contract.first(row, "sign_product"),
            "condition": contract.first(row, "condition"),
            "nodes": contract.join_circuit_nodes(nodes),
            "edges": "",
            "evidence": contract.first(row, "nodes"),
            "missing": contract.first(row, "missing"),
            "claim_level": "topological_candidate",
            "_dedup_key": (contract.first(row, "tf").lower(), operon),
            "_path": nodes,
        })
    fragment["circuits"] = circuits
    fragment["counts"] = dict(fragment["counts"],
                              circuits=len(circuits),
                              edges=len(fragment["edges"]),
                              cycles_with_edges=len(fragment["circuit_edges"]))
    return fragment


def adapt_operon_regulator_candidates(data_root: Path, out_root: Path,
                                      genome: str, *,
                                      include_theoretical: bool = True
                                      ) -> dict[str, Any]:
    """Candidatos teóricos TF→operón de ``operon_regulator_candidates``.

    Aporta aristas ``tf_operon`` con ``claim_level=theoretical_candidate`` y el
    estado que publica la fuente (``candidate``/``theoretical_candidate``).
    No crea circuitos. Si ``include_theoretical=False`` (opción del módulo) no
    se cargan, igual que en la versión anterior.
    """
    data = _call_export("operon_regulator_candidates", Path(data_root),
                        Path(out_root), genome)
    fragment = _normalized_fragment(
        "operon_regulator_candidates", data, overwrite=False)
    if not include_theoretical:
        fragment["edges"] = []
        fragment["nodes_after_edges"] = []
        fragment["edge_index"] = {}
        fragment["counts"] = dict(fragment["counts"], excluded=1)
        fragment["notes"] = ("candidatos teóricos excluidos por "
                             "include_theoretical=False")
    return fragment


def adapt_case_template_transfer(data_root: Path, out_root: Path,
                                 genome: str) -> dict[str, Any]:
    """Transferencias de plantilla documentada (``case_template_transfer``).

    Una instancia ``template_complete``/``template_partial`` aporta la arista
    ``tf_operon`` que la plantilla propone para el genoma destino, con
    ``claim_level=template_transfer``. No es una unión demostrada: el estado de
    la plantilla y los componentes faltantes viajan en ``status``/``evidence``.
    No crea circuitos (el número y estado de circuitos lo fijan
    control_loops/regulatory_cycles).
    """
    data = _call_export("case_template_transfer", Path(data_root),
                        Path(out_root), genome)
    return _normalized_fragment("case_template_transfer", data,
                                overwrite=False)


# ---------------------------------------------------------------------------
# Resolución de aristas de un circuito
# ---------------------------------------------------------------------------
def resolve_circuit_edges(tokens: Iterable[str], *,
                          ir_index: Mapping[tuple[str, str],
                                            list[dict[str, Any]]],
                          canonical=None,
                          source_index: Mapping[tuple[str, str],
                                                list[dict[str, Any]]] | None = None,
                          cycle_edges: Iterable[Mapping[str, Any]] | None = None
                          ) -> str:
    """Resuelve las aristas de un circuito a partir de su camino de nodos.

    Estrategia, en orden:

    1. Si la fuente publica las aristas exactas del ciclo (``cycle_edges``),
       se usan en su orden, canonicalizando los extremos. Son aristas ya
       publicadas por la fuente: no se inventa nada.
    2. Si no, se recorren los pares consecutivos del camino y se buscan en
       ``ir_edges`` (índice del IR consolidado) y, como reserva, en las aristas
       normalizadas de la propia fuente.
    3. Lo que no se resuelve se omite. Un ``edges`` vacío es un dato válido:
       significa que el camino publicado no tiene aristas en el IR.
    """
    canonical = canonical or (lambda token: str(token or "").strip())
    resolved: list[dict[str, Any]] = []
    seen: set[tuple[str, str, str]] = set()

    def emit(row: Mapping[str, Any]) -> None:
        source = canonical(row.get("source"))
        target = canonical(row.get("target"))
        edge_type = str(row.get("edge_type") or "").strip()
        key = contract.edge_key(source, target, edge_type)
        if key in seen:
            return
        seen.add(key)
        resolved.append({
            "source": source, "target": target, "edge_type": edge_type,
            "sign": str(row.get("sign") or "").strip(),
        })

    if cycle_edges:
        for row in cycle_edges:
            emit(row)
        return contract.format_circuit_edges(resolved)

    canon = [canonical(token) for token in tokens]
    for source, target in zip(canon, canon[1:]):
        rows = list(ir_index.get((source, target), ()))
        if not rows and source_index is not None:
            rows = list(source_index.get((source, target), ()))
        for row in rows:
            emit(row)
    return contract.format_circuit_edges(resolved)


__all__ = [
    "EXPORT_FUNCTION", "adapt_base", "adapt_case_template_transfer",
    "adapt_control_loops", "adapt_operon_regulator_candidates",
    "adapt_regulatory_cycles", "adapt_regulatory_network",
    "build_canonicalizer", "index_edges", "resolve_circuit_edges",
]
