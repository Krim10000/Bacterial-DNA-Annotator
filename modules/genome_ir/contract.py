"""Contrato del GenomeIR: columnas, formato de aristas y validación.

Este archivo es la **única definición** del esquema que comparten las fuentes
(adaptadores), el módulo ``genome_ir`` y los consumidores (GUI, herramientas y
tests). No lee datos del proyecto ni conoce módulos concretos: solo describe
tablas, formato de ``ir_circuits.edges``, reglas de mezcla y validación.

Tablas
------
``ir_nodes.tsv``
    Nodos tipados: genes, operones, TF, sigma, proteínas, reacciones,
    metabolitos, condiciones y ambiente. ``node_type`` se deriva del prefijo
    del ``node_id`` (``tipo:etiqueta``).
``ir_edges.tsv``
    Aristas dirigidas con ``edge_type``, ``sign``, procedencia
    (``source_artifact``), nivel de claim, estado y evidencia.
``ir_circuits.tsv``
    Circuitos candidatos con sus nodos en orden de camino y la columna
    ``edges`` con las aristas resueltas (formato compacto, ver abajo).

Formato de ``ir_circuits.edges``
--------------------------------
``source->target(edge_type,sign)`` separado por ``;``. Ejemplo::

    tf:LacI->operon:...:361249:-(tf_operon,-);operon:...->gene:NP_...(operon_gene,+)

- ``source``/``target`` son ``node_id`` canónicos de ``ir_edges.tsv``.
- ``edge_type`` es el vocabulario canónico del IR (``EDGE_TYPES``).
- ``sign`` es ``+``, ``-``, ``unknown``, ``bend`` o ``""`` normalizado a
  ``unknown`` al formatear.
- Es un dato válido que quede vacío: significa que el camino publicado por la
  fuente no se pudo resolver contra las tablas del IR. Nunca se inventan
  aristas.

Reglas de mezcla
----------------
- Nodo: primer registro fija ``label``/``claim_level``/``status``; las fuentes
  se acumulan en ``source`` (separadas por ``;``, sin duplicar).
- Arista: clave ``(source, target, edge_type)``. La primera fila gana; una fila
  nueva solo reemplaza si ``overwrite=True`` y su ``claim_level`` es
  ``documented``/``curated_reference`` (comportamiento histórico del IR). Los
  adaptadores de fuentes que se suman al consolidado usan ``overwrite=False``
  para no reescribir estados ya publicados.
- Circuito: clave ``circuit_id``; el primero gana. Los circuitos no se
  reordenan ni se recalculan aquí: el número y estado los fija la fuente.
"""
from __future__ import annotations

import csv
import re
from collections import Counter
from pathlib import Path
from typing import Any, Iterable, Mapping

MODULE_ID = "genome_ir"
VERSION = "0.2.0"

#: Columnas estables de ``ir_nodes.tsv``.
NODE_COLUMNS: tuple[str, ...] = (
    "genome", "node_id", "node_type", "label", "source", "claim_level",
    "status", "metadata",
)

#: Columnas estables de ``ir_edges.tsv``.
EDGE_COLUMNS: tuple[str, ...] = (
    "genome", "edge_id", "source", "target", "edge_type", "sign",
    "source_artifact", "claim_level", "status", "evidence",
)

#: Columnas estables de ``ir_circuits.tsv``.
CIRCUIT_COLUMNS: tuple[str, ...] = (
    "genome", "circuit_id", "circuit_type", "status", "suspicion", "sign",
    "condition", "nodes", "edges", "evidence", "missing", "claim_level",
)

#: Prefijo de nodo aceptado (``tipo:etiqueta``) y nombre del tipo.
NODE_PREFIX: dict[str, str] = {
    "tf": "tf", "operon": "operon", "gene": "gene", "reaction": "reaction",
    "metabolite": "metabolite", "condition": "condition", "protein": "protein",
    "sigma": "sigma", "environment": "environment",
}

#: Vocabulario canónico de ``edge_type`` en el IR. Una fuente nueva debe
#: mapear sus tipos a este conjunto o documentar la ampliación en
#: ``docs/GENOME_IR_REFACTOR.md``.
EDGE_TYPES: frozenset[str] = frozenset({
    # regulación
    "tf_operon", "sigma_operon", "metabolite_tf", "condition_tf",
    "protein_tf", "gene_tf",
    # estructura / metabolismo
    "operon_gene", "gene_metabolite", "gene_reaction", "reaction_metabolite",
    "reaction_consumes", "environment_metabolite",
})

#: Signos admitidos en una arista.
SIGN_VALUES: tuple[str, ...] = ("", "+", "-", "unknown", "bend")

#: Estados de circuito publicados hoy por las fuentes consolidadas.
CIRCUIT_STATUSES: tuple[str, ...] = (
    "strong_suspicion", "signed_loop_candidate", "candidate", "incomplete",
    "role_suspected",
)

#: Grados de sospecha admitidos; ``strong_suspicion`` no es cierre.
CIRCUIT_SUSPICIONS: tuple[str, ...] = (
    "strong_suspicion", "weak_suspicion", "role_suspected",
    "incomplete_components", "topology_only", "candidate",
)

#: Niveles de claim conocidos; se usa para diagnosticar, no para bloquear.
CLAIM_LEVELS: frozenset[str] = frozenset({
    "structural", "structural_candidate", "curated_reference", "documented",
    "candidate", "motif", "unknown", "ortholog_candidate",
    "theoretical_candidate", "template_transfer", "soft_inference",
    "consensus", "ligand_candidate", "transport_reviewed", "signed_loop_candidate",
    "topological_candidate",
})

#: Separador entre aristas dentro de la columna ``edges``.
EDGE_TEXT_SEPARATOR = ";"
#: Flecha del formato compacto (se acepta ``→`` al leer tablas viejas).
EDGE_TEXT_ARROW = "->"
#: Regex de una arista del formato compacto. El ``edge_type`` va entre paréntesis
#: junto al signo: ``src->tgt(tipo,signo)``.
_EDGE_TEXT_RE = re.compile(
    r"^(?P<source>.+?)" + re.escape(EDGE_TEXT_ARROW) +
    r"(?P<target>.+?)\((?P<edge_type>[a-z_]+),(?P<sign>[^,()]*)\)$")

#: Claims que pueden reemplazar una arista ya presente (histórico del IR).
OVERWRITE_CLAIMS = frozenset({"documented", "curated_reference"})


# ---------------------------------------------------------------------------
# Entrada/salida TSV
# ---------------------------------------------------------------------------
def read_tsv(path: Path | str) -> list[dict[str, str]]:
    """Lee un TSV a lista de dicts; vacío si no existe (nunca lanza por ENOENT)."""
    p = Path(path)
    if not p.exists():
        return []
    with p.open(encoding="utf-8", errors="replace", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def write_tsv(path: Path | str, rows: Iterable[Mapping[str, Any]],
              columns: Iterable[str]) -> None:
    """Escribe un TSV con columnas fijas; crea la carpeta si falta."""
    p = Path(path)
    p.parent.mkdir(parents=True, exist_ok=True)
    cols = list(columns)
    with p.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=cols, delimiter="\t",
                                extrasaction="ignore", lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({column: row.get(column, "") for column in cols})


def first(row: Mapping[str, Any], *keys: str) -> str:
    """Primer valor no vacío entre ``keys``; ``""`` si no hay ninguno."""
    for key in keys:
        value = str(row.get(key) or "").strip()
        if value:
            return value
    return ""


# ---------------------------------------------------------------------------
# Nodos
# ---------------------------------------------------------------------------
def node_kind(node_id: str) -> str:
    """Tipo de nodo a partir del prefijo: ``tf:LacI`` → ``tf``."""
    return node_id.split(":", 1)[0] if ":" in node_id else "unknown"


def parse_source_nodes(text: str) -> list[str]:
    """Nodos de una tabla fuente: separados por ``→`` o ``->``.

    Los ids conservan el prefijo de tipo. Los fragmentos sin ``:`` se descartan
    (no son nodos del IR), igual que en la versión anterior.
    """
    out: list[str] = []
    for part in re.split(r"→|->", text or ""):
        part = part.strip()
        if part and ":" in part:
            out.append(part)
    return out


def split_circuit_nodes(text: str) -> list[str]:
    """Nodos de la columna ``ir_circuits.nodes`` (separados por ``;``).

    Es tolerante con datos históricos que aún usaban ``→``: si no hay ``;``
    pero sí flecha, se parsea como tabla fuente.
    """
    raw = str(text or "").strip()
    if not raw:
        return []
    parts = [part.strip() for part in raw.split(";") if part.strip()]
    if len(parts) <= 1 and ("→" in raw or EDGE_TEXT_ARROW in raw):
        return parse_source_nodes(raw)
    return parts


def join_circuit_nodes(nodes: Iterable[str]) -> str:
    """Serializa la lista ordenada de nodos de un circuito."""
    return EDGE_TEXT_SEPARATOR.join(str(node).strip() for node in nodes
                                    if str(node).strip())


# ---------------------------------------------------------------------------
# Aristas de circuito: formato compacto
# ---------------------------------------------------------------------------
def format_edge(source: str, target: str, edge_type: str,
                sign: str = "") -> str:
    """Una arista en formato compacto ``src->tgt(tipo,signo)``."""
    sign_value = str(sign or "").strip() or "unknown"
    return (f"{source}{EDGE_TEXT_ARROW}{target}"
            f"({str(edge_type or '').strip()},{sign_value})")


def format_circuit_edges(rows: Iterable[Mapping[str, Any]]) -> str:
    """Serializa una lista de aristas (dicts con source/target/edge_type/sign)."""
    text = [format_edge(row.get("source", ""), row.get("target", ""),
                        row.get("edge_type", ""), row.get("sign", ""))
            for row in rows]
    return EDGE_TEXT_SEPARATOR.join(item for item in text if item)


def parse_circuit_edges(text: str) -> list[dict[str, str]]:
    """Inverso de :func:`format_circuit_edges`; ignora fragmentos inválidos.

    Devuelve dicts con ``source``, ``target``, ``edge_type`` y ``sign``. Una
    arista malformada se descarta para que el IR nunca quede corrupto.
    """
    out: list[dict[str, str]] = []
    raw = str(text or "").strip()
    if not raw:
        return out
    for item in raw.split(EDGE_TEXT_SEPARATOR):
        item = item.strip().replace("→", EDGE_TEXT_ARROW)
        if not item:
            continue
        match = _EDGE_TEXT_RE.match(item)
        if not match:
            continue
        out.append({
            "source": match.group("source").strip(),
            "target": match.group("target").strip(),
            "edge_type": match.group("edge_type").strip(),
            "sign": match.group("sign").strip(),
        })
    return out


def edge_key(source: str, target: str, edge_type: str) -> tuple[str, str, str]:
    """Clave de mezcla/unicidad de una arista."""
    return (str(source or "").strip(), str(target or "").strip(),
            str(edge_type or "").strip())


# ---------------------------------------------------------------------------
# Acumulador del IR
# ---------------------------------------------------------------------------
class IR:
    """Acumula nodos, aristas y circuitos aplicando el contrato de mezcla.

    No escribe en disco ni conoce fuentes: los adaptadores la rellenan y
    ``genome_ir.module`` la serializa.
    """

    def __init__(self, genome: str) -> None:
        self.genome = str(genome)
        self.nodes: dict[str, dict[str, Any]] = {}
        self.edges: dict[tuple[str, str, str], dict[str, Any]] = {}
        self.circuits: list[dict[str, Any]] = []

    # -- nodos -----------------------------------------------------------
    def add_node(self, node_id: str, label: str = "", source: str = "",
                 claim: str = "", status: str = "",
                 metadata: str = "") -> None:
        """Agrega/actualiza un nodo según el contrato (primera fila gana)."""
        if not node_id:
            return
        current = self.nodes.get(node_id)
        if current is None:
            self.nodes[node_id] = {
                "genome": self.genome, "node_id": node_id,
                "node_type": node_kind(node_id),
                "label": label or node_id.split(":", 1)[-1],
                "source": source, "claim_level": claim, "status": status,
                "metadata": metadata,
            }
            return
        if source and source not in current["source"]:
            current["source"] = ";".join(
                x for x in (current["source"], source) if x)
        if claim and not current["claim_level"]:
            current["claim_level"] = claim
        if status and not current["status"]:
            current["status"] = status

    # -- aristas ---------------------------------------------------------
    def add_edge(self, source: str, target: str, edge_type: str,
                 sign: str = "", artifact: str = "", claim: str = "",
                 status: str = "", evidence: str = "", *,
                 overwrite: bool = True) -> None:
        """Agrega una arista con clave ``(source, target, edge_type)``.

        ``overwrite=False`` conserva la fila existente: lo usan los adaptadores
        que se suman a un IR ya consolidado para no reescribir claims/estados.
        """
        if not source or not target:
            return
        self.add_node(source, source=artifact, claim=claim, status=status)
        self.add_node(target, source=artifact, claim=claim, status=status)
        key = edge_key(source, target, edge_type)
        row = {
            "genome": self.genome,
            "edge_id": f"ir:{source}->{target}:{edge_type}",
            "source": source, "target": target, "edge_type": edge_type,
            "sign": sign, "source_artifact": artifact, "claim_level": claim,
            "status": status, "evidence": evidence,
        }
        current = self.edges.get(key)
        if current is None:
            self.edges[key] = row
        elif overwrite and claim in OVERWRITE_CLAIMS:
            self.edges[key] = row

    def add_edge_row(self, row: Mapping[str, Any], *,
                     overwrite: bool = True) -> None:
        """Agrega una arista ya normalizada por un adaptador."""
        self.add_edge(
            str(row.get("source") or ""), str(row.get("target") or ""),
            str(row.get("edge_type") or ""), str(row.get("sign") or ""),
            str(row.get("artifact") or row.get("source_artifact") or ""),
            str(row.get("claim") or row.get("claim_level") or ""),
            str(row.get("status") or ""), str(row.get("evidence") or ""),
            overwrite=overwrite,
        )

    # -- circuitos -------------------------------------------------------
    def add_circuit(self, row: Mapping[str, Any]) -> bool:
        """Agrega un circuito si su ``circuit_id`` no existe; ``True`` si entra.

        No recalcula estado, sospecha ni número de circuitos: eso lo fija la
        fuente. La columna ``edges`` debe venir ya resuelta por el adaptador.
        """
        circuit_id = str(row.get("circuit_id") or "").strip()
        if not circuit_id:
            return False
        if any(c.get("circuit_id") == circuit_id for c in self.circuits):
            return False
        self.circuits.append({
            column: row.get(column, "") for column in CIRCUIT_COLUMNS
        })
        return True

    # -- índices y resumen ----------------------------------------------
    def edge_index(self) -> dict[tuple[str, str], list[dict[str, Any]]]:
        """Índice ``(source, target) -> [aristas]`` para resolver caminos."""
        index: dict[tuple[str, str], list[dict[str, Any]]] = {}
        for row in self.edges.values():
            index.setdefault((row["source"], row["target"]), []).append(row)
        return index

    def node_rows(self) -> list[dict[str, Any]]:
        """Nodos en orden estable de inserción (para escribir el TSV)."""
        return list(self.nodes.values())

    def edge_rows(self) -> list[dict[str, Any]]:
        """Aristas en orden estable de inserción."""
        return list(self.edges.values())

    def circuit_rows(self) -> list[dict[str, Any]]:
        """Circuitos en el orden en que los fijaron las fuentes."""
        return list(self.circuits)

    def summary(self) -> dict[str, Any]:
        """Resumen serializable del IR (compatible con el anterior)."""
        status_counts = Counter(c.get("status", "") for c in self.circuits)
        suspicion_counts = Counter(c.get("suspicion", "") for c in self.circuits)
        with_edges = sum(1 for c in self.circuits if c.get("edges"))
        n_circuit_edges = sum(len(parse_circuit_edges(c.get("edges", "")))
                              for c in self.circuits)
        artifacts = Counter(r.get("source_artifact", "") for r in self.edges.values())
        return {
            "genome": self.genome,
            "nodes": len(self.nodes),
            "edges": len(self.edges),
            "circuits": len(self.circuits),
            "by_type": dict(Counter(r["node_type"]
                                    for r in self.nodes.values())),
            "by_status": dict(status_counts),
            "by_suspicion": dict(suspicion_counts),
            "circuit_edges": {
                "circuits_with_edges": with_edges,
                "circuits_empty": len(self.circuits) - with_edges,
                "n_edges": n_circuit_edges,
            },
            "edge_sources": dict(artifacts),
        }


def build_alias_index(ir: IR) -> dict[tuple[str, str], str]:
    """Índice ``(tipo, etiqueta_en_minúsculas) -> node_id`` para canonicalizar.

    Permite resolver referencias por nombre (p. ej. ``gene:lacZ``) contra el
    id canónico del IR (``gene:NP_...``) sin inventar correspondencias: solo si
    la etiqueta es única en el IR.
    """
    index: dict[tuple[str, str], str] = {}
    for node_id, row in ir.nodes.items():
        label = str(row.get("label") or "").strip().lower()
        if not label:
            continue
        index.setdefault((row.get("node_type", ""), label), node_id)
    return index


# ---------------------------------------------------------------------------
# Validación
# ---------------------------------------------------------------------------
def validate_nodes(rows: Iterable[Mapping[str, Any]]) -> list[str]:
    """Problemas del esquema de nodos (lista vacía si todo está bien)."""
    issues: list[str] = []
    seen: set[str] = set()
    for row in rows:
        node_id = str(row.get("node_id") or "").strip()
        if not node_id:
            issues.append("nodo sin node_id")
            continue
        if node_id in seen:
            issues.append(f"nodo duplicado: {node_id}")
        seen.add(node_id)
        if not str(row.get("genome") or "").strip():
            issues.append(f"nodo sin genome: {node_id}")
        kind = node_kind(node_id)
        if kind not in NODE_PREFIX:
            issues.append(f"tipo de nodo no reconocido: {node_id}")
        elif node_kind(node_id) != str(row.get("node_type") or ""):
            issues.append(f"node_type inconsistente: {node_id}")
    return issues


def validate_edges(rows: Iterable[Mapping[str, Any]]) -> list[str]:
    """Problemas del esquema de aristas."""
    issues: list[str] = []
    seen_ids: set[str] = set()
    seen_keys: set[tuple[str, str, str]] = set()
    for row in rows:
        source = str(row.get("source") or "").strip()
        target = str(row.get("target") or "").strip()
        edge_type = str(row.get("edge_type") or "").strip()
        edge_id = str(row.get("edge_id") or "").strip()
        if not source or not target:
            issues.append(f"arista sin source/target: {edge_id!r}")
            continue
        if edge_id:
            if edge_id in seen_ids:
                issues.append(f"edge_id duplicado: {edge_id}")
            seen_ids.add(edge_id)
        key = edge_key(source, target, edge_type)
        if key in seen_keys:
            issues.append(f"arista duplicada: {source}->{target} ({edge_type})")
        seen_keys.add(key)
        if edge_type not in EDGE_TYPES:
            issues.append(f"edge_type fuera del vocabulario: {edge_type!r}")
        sign = str(row.get("sign") or "").strip()
        if sign not in SIGN_VALUES:
            issues.append(f"sign no admitido: {sign!r} en {edge_id!r}")
    return issues


def validate_circuits(rows: Iterable[Mapping[str, Any]]) -> list[str]:
    """Problemas del esquema de circuitos y del texto de ``edges``."""
    issues: list[str] = []
    seen: set[str] = set()
    for row in rows:
        circuit_id = str(row.get("circuit_id") or "").strip()
        if not circuit_id:
            issues.append("circuito sin circuit_id")
            continue
        if circuit_id in seen:
            issues.append(f"circuito duplicado: {circuit_id}")
        seen.add(circuit_id)
        status = str(row.get("status") or "").strip()
        if status and status not in CIRCUIT_STATUSES:
            issues.append(f"estado de circuito no listado: {status!r} "
                          f"en {circuit_id}")
        suspicion = str(row.get("suspicion") or "").strip()
        if suspicion and suspicion not in CIRCUIT_SUSPICIONS:
            issues.append(f"sospecha no listada: {suspicion!r} en {circuit_id}")
        edge_text = str(row.get("edges") or "").strip()
        if edge_text:
            parsed = parse_circuit_edges(edge_text)
            if not parsed:
                issues.append(f"edges ilegible en {circuit_id}")
            elif len(parsed) != len(edge_text.split(EDGE_TEXT_SEPARATOR)):
                issues.append(f"edges con fragmentos inválidos en {circuit_id}")
    return issues


def validate_ir(nodes: Iterable[Mapping[str, Any]],
                edges: Iterable[Mapping[str, Any]],
                circuits: Iterable[Mapping[str, Any]]) -> dict[str, Any]:
    """Valida las tres tablas y la referencialidad de las aristas de circuito.

    Devuelve ``{"ok": bool, "errors": {...}, "warnings": [...]}``. Las aristas
    de circuito que no existen en ``ir_edges.tsv`` se reportan como warning
    (dato incompleto, no error: puede venir de una fuente desactualizada).
    """
    node_rows = list(nodes)
    edge_rows = list(edges)
    circuit_rows = list(circuits)
    errors = {
        "nodes": validate_nodes(node_rows),
        "edges": validate_edges(edge_rows),
        "circuits": validate_circuits(circuit_rows),
    }
    edge_keys = {edge_key(r.get("source", ""), r.get("target", ""),
                          r.get("edge_type", "")) for r in edge_rows}
    unresolved: list[str] = []
    n_edge_refs = 0
    for circuit in circuit_rows:
        for edge in parse_circuit_edges(circuit.get("edges", "")):
            n_edge_refs += 1
            if edge_key(edge["source"], edge["target"],
                        edge["edge_type"]) not in edge_keys:
                unresolved.append(
                    f"{circuit.get('circuit_id')}: "
                    f"{edge['source']}->{edge['target']} ({edge['edge_type']})")
    warnings = []
    if unresolved:
        warnings.append(
            f"{len(unresolved)} arista(s) de circuito no están en ir_edges: "
            + "; ".join(unresolved[:5]))
        if len(unresolved) > 5:
            warnings[-1] += f" (+{len(unresolved) - 5})"
    return {
        "ok": not any(errors.values()) and not unresolved,
        "errors": {name: items for name, items in errors.items() if items},
        "warnings": warnings,
        "circuit_edge_refs": n_edge_refs,
    }


__all__ = [
    "CIRCUIT_COLUMNS", "CIRCUIT_STATUSES", "CIRCUIT_SUSPICIONS",
    "CLAIM_LEVELS", "EDGE_COLUMNS", "EDGE_TEXT_ARROW",
    "EDGE_TEXT_SEPARATOR", "EDGE_TYPES", "IR", "MODULE_ID", "NODE_COLUMNS",
    "NODE_PREFIX", "OVERWRITE_CLAIMS", "SIGN_VALUES", "VERSION",
    "build_alias_index", "edge_key", "first", "format_circuit_edges",
    "format_edge", "join_circuit_nodes", "node_kind", "parse_circuit_edges",
    "parse_source_nodes", "read_tsv", "split_circuit_nodes", "validate_circuits",
    "validate_edges", "validate_ir", "validate_nodes", "write_tsv",
]
