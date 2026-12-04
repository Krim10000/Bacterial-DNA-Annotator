#!/usr/bin/env python3
"""Benchmark de lazos regulatorios para una especie nueva.

El objetivo es medir si ``regulatory_cycles`` encuentra lazos usando
evidencia **independiente** de la lista de 49 lazos y de las aristas
``documented``/``curated_reference``. La comparación con el benchmark 49 es
solo una referencia: no hay gold universal de ciclos regulatorios.

Clasificación por ciclo (solo aristas ``tf_operon`` y ``metabolite_tf``):

* ``documented_only``: todas las aristas relevantes son
  ``documented``/``curated_reference``.
* ``independent``: al menos una arista relevante viene de ``motif``,
  ``soft_inference``, ``metabolic``, ``transport``, ``structure`` o
  ``de_novo``, y ninguna es documentada.
* ``mixed``: cualquier otra combinación (evidencia fuerte + débil, solo
  evidencia no clasificada, o un ciclo sin aristas regulatorias).

La procedencia se lee de ``status``/``claim_level`` de la arista en la red
regulatoria. Si el identificador de la arista no coincide por normalización
(TF en mayúsculas/minúsculas, ``L-tryptophan`` vs ``tryptophan``, etc.) se
usa ``cycle_edges.tsv`` como respaldo y se declara en ``notes``.

Salidas (en ``--out``):

* ``new_species_loop_benchmark.tsv``
* ``summary.json``

Uso::

    python tools/regulation/benchmark_new_species.py --genome ecoli_k12
    python tools/regulation/benchmark_new_species.py --genome subtilis \\
        --network results/five_species/regulatory_network/subtilis/edges.tsv

No modifica módulos, datos ni la webapp. No escribe gold ni usa GT como
entrada.
"""
from __future__ import annotations

import argparse
import csv
import json
import re
import sys
import unicodedata
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any, Iterable, Mapping, Sequence

ROOT = Path(__file__).resolve().parents[2]
DEFAULT_BENCH = ROOT / "docs" / "documented_regulatory_loops.tsv"
DEFAULT_OUT_ROOT = ROOT / "out" / "new_species_loop_benchmark"
MODULE = "benchmark_new_species"
VERSION = "0.1.0"
DOC_DATE = "2026-11-30"

RELEVANT_EDGE_TYPES = ("tf_operon", "metabolite_tf")
DOCUMENTED_LEVELS = frozenset({
    "documented", "curated_reference", "documented_reference",
})
INDEPENDENT_LEVELS = frozenset({
    "motif", "soft_inference", "metabolic", "transport", "structure",
    "de_novo",
})
# Variantes reales de los artefactos del proyecto. Se normalizan al vocabulario
# del benchmark; no se inventan niveles nuevos.
LEVEL_ALIASES = {
    "structural": "structure",
    "structure_contact": "structure",
    "transport_reviewed": "transport",
    "transport_candidate": "transport",
    "transport_inference": "transport",
    "de_novo_motif": "de_novo",
    "denovo": "de_novo",
    "soft_assignment": "soft_inference",
    "soft": "soft_inference",
    "metabolic_edge": "metabolic",
}
KNOWN_GENOMES = {
    "ecoli_k12", "subtilis", "paeruginosa", "saureus", "mtb_h37rv",
    "vcholerae", "cdifficile",
}
GENOME_ALIASES = (
    ("escherichia coli", "ecoli_k12"),
    ("e. coli", "ecoli_k12"),
    ("bacillus subtilis", "subtilis"),
    ("b. subtilis", "subtilis"),
    ("pseudomonas aeruginosa", "paeruginosa"),
    ("p. aeruginosa", "paeruginosa"),
    ("staphylococcus aureus", "saureus"),
    ("s. aureus", "saureus"),
    ("mycobacterium tuberculosis", "mtb_h37rv"),
    ("m. tuberculosis", "mtb_h37rv"),
    ("vibrio cholerae", "vcholerae"),
    ("v. cholerae", "vcholerae"),
    ("clostridioides difficile", "cdifficile"),
    ("clostridium difficile", "cdifficile"),
    ("c. difficile", "cdifficile"),
)

BENCH_COLUMNS = (
    "genome", "loop_id", "tf", "cycle_type", "status", "evidence_class",
    "n_edges", "n_independent", "matched_expected", "notes",
)


# ---------------------------------------------------------------------------
# Utilidades de E/S y normalización
# ---------------------------------------------------------------------------
def _text(value: Any) -> str:
    return "" if value is None else str(value).strip()


def read_tsv(path: Path) -> list[dict[str, str]]:
    """Lee un TSV UTF-8; devuelve filas como diccionarios de texto."""
    with path.open(encoding="utf-8", errors="replace", newline="") as fh:
        return [
            {(k or ""): _text(v) for k, v in row.items()}
            for row in csv.DictReader(fh, delimiter="\t")
        ]


def write_tsv(path: Path, columns: Sequence[str],
              rows: Iterable[Mapping[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(
            fh, fieldnames=list(columns), delimiter="\t",
            lineterminator="\n", extrasaction="ignore",
        )
        writer.writeheader()
        for row in rows:
            writer.writerow({key: row.get(key, "") for key in columns})


def _display(path: Path) -> str:
    """Ruta relativa al repo cuando es posible, para un summary portable."""
    try:
        return str(path.resolve().relative_to(ROOT))
    except (ValueError, OSError):
        return str(path)


def _norm_tf(value: str) -> str:
    """Normaliza un TF para comparar nombres entre tablas.

    No es una validación de identidad: solo elimina prefijos, estado de
    fosforilación, alias entre paréntesis y separadores.
    """
    raw = _text(value).casefold()
    if raw.startswith("tf:"):
        raw = raw[3:]
    raw = re.sub(r"\([^)]*\)", " ", raw)
    raw = re.sub(r"(?:~|-)_?p\b", " ", raw)
    raw = re.sub(r"(?:~|-)(?:phosphate|fosfato)\b", " ", raw)
    raw = unicodedata.normalize("NFKD", raw)
    raw = raw.encode("ascii", "ignore").decode("ascii")
    return re.sub(r"[^a-z0-9]+", "", raw)


def _tf_tokens(value: str) -> list[str]:
    """Separa TFs compuestos (``AbrB;SinR``) sin perder el orden."""
    parts = re.split(r"[;,]", _text(value))
    return [_norm_tf(part) for part in parts if _norm_tf(part)]


def _norm_metabolite(value: str) -> str:
    """Normaliza nombres de metabolito para el cruce red ↔ ciclo.

    Es una heurística declarada: quita prefijos de estereoquímica y
    variantes ``alpha``, unifica cAMP y estados de oxidación metálicos.
    Los casos no cubiertos caen al respaldo ``cycle_edges.tsv``.
    """
    raw = _text(value).casefold()
    if raw.startswith("metabolite:"):
        raw = raw[len("metabolite:"):]
    raw = re.sub(r"^\(?\d*[rs]\)?[-_ ]*", "", raw)
    raw = re.sub(r"^(?:(?:alpha|beta|gamma)[-_ ,]*)+", "", raw)
    raw = re.sub(r"^[ld][-_ ]+", "", raw)
    raw = raw.replace("’", "-").replace("'", "-")
    raw = re.sub(r"[^a-z0-9]+", "-", raw).strip("-")
    if "cyclic" in raw and "amp" in raw:
        return "camp"
    aliases = {
        "camp": "camp",
        "camp-cyclic-amp": "camp",
        "cyclic-amp": "camp",
        "fe2": "fe",
        "fe3": "fe",
        "mn2": "mn",
        "zn2": "zn",
        "cu2": "cu",
        "mg2": "mg",
        "ca2": "ca",
    }
    return aliases.get(raw, raw)


def _norm_condition(value: str) -> str:
    raw = _text(value).casefold()
    if raw.startswith("condition:"):
        raw = raw[len("condition:"):]
    raw = unicodedata.normalize("NFKD", raw)
    raw = raw.encode("ascii", "ignore").decode("ascii")
    return re.sub(r"[^a-z0-9]+", "-", raw).strip("-")


def _norm_node(node_id: str) -> str:
    """Normaliza solo los nodos donde el proyecto usa etiquetas, no IDs."""
    node_id = _text(node_id)
    if node_id.startswith("tf:"):
        return "tf:" + _norm_tf(node_id)
    if node_id.startswith("metabolite:"):
        return "metabolite:" + _norm_metabolite(node_id)
    if node_id.startswith("condition:"):
        return "condition:" + _norm_condition(node_id)
    if node_id.startswith("environment:"):
        return "environment:" + _norm_condition(node_id)
    # Genes y operones son identificadores: no se casefold para no fusionar
    # accesiones que difieren en mayúsculas.
    return node_id


def _canonical_level(value: str) -> str:
    raw = _text(value).casefold().replace(" ", "_")
    return LEVEL_ALIASES.get(raw, raw)


def _parse_bool(value: str) -> bool:
    return _text(value).casefold() in {
        "1", "true", "yes", "y", "si", "sí", "closed", "cerrado",
    }


def canonical_genome(value: str, requested: str = "") -> str:
    """Mapea nombre completo o ID corto al ID usado por los artefactos."""
    raw = _text(value)
    if not raw:
        return ""
    if requested and raw == requested:
        return requested
    key = raw.casefold()
    if key in KNOWN_GENOMES:
        return key
    if requested and key == requested.casefold():
        return requested
    for needle, genome in GENOME_ALIASES:
        if needle in key:
            return genome
    return key


# ---------------------------------------------------------------------------
# Ciclos y aristas
# ---------------------------------------------------------------------------
def parse_cycle_edges(value: str) -> list[dict[str, str]]:
    """Convierte ``cycles.tsv:edges`` en aristas individuales.

    Formato de cada tramo: ``source→target(tipo, signo)``. Los huecos
    (``?``/``⇢ ? ⇢``) se conservan como aristas sin tipo para no inventar
    una conexión.
    """
    parsed: list[dict[str, str]] = []
    for part in _text(value).split(" | "):
        part = part.strip()
        if not part:
            continue
        if "→" not in part or not part.endswith(")"):
            parsed.append({
                "source": "", "target": "", "edge_type": "", "sign": "",
                "raw": part,
            })
            continue
        head, meta = part.rsplit("(", 1)
        edge_type, _, sign = meta[:-1].partition(",")
        if "→" not in head:
            parsed.append({
                "source": "", "target": "", "edge_type": "", "sign": "",
                "raw": part,
            })
            continue
        source, target = head.split("→", 1)
        parsed.append({
            "source": source.strip(),
            "target": target.strip(),
            "edge_type": edge_type.strip(),
            "sign": sign.strip(),
            "raw": part,
        })
    return parsed


class NetworkIndex:
    """Índice de ``edges.tsv`` con búsqueda exacta y normalizada."""

    def __init__(self, rows: Sequence[Mapping[str, str]]):
        self.rows = list(rows)
        self.exact: dict[tuple[str, str, str],
                         list[Mapping[str, str]]] = defaultdict(list)
        self.normalized: dict[tuple[str, str, str],
                              list[Mapping[str, str]]] = defaultdict(list)
        for row in self.rows:
            key = (row.get("source", ""), row.get("target", ""),
                   row.get("edge_type", ""))
            self.exact[key].append(row)
            nkey = (_norm_node(key[0]), _norm_node(key[1]), key[2])
            self.normalized[nkey].append(row)

    def lookup(self, source: str, target: str,
               edge_type: str) -> tuple[list[Mapping[str, str]], str]:
        rows = self.exact.get((source, target, edge_type))
        if rows:
            return rows, "exact"
        rows = self.normalized.get(
            (_norm_node(source), _norm_node(target), edge_type))
        if rows:
            return rows, "normalized"
        return [], ""


class CycleEdgeIndex:
    """Índice de respaldo de ``cycle_edges.tsv`` (misma carpeta de ciclos)."""

    def __init__(self, rows: Sequence[Mapping[str, str]]):
        self.rows = list(rows)
        self.exact: dict[tuple[str, str, str, str],
                         list[Mapping[str, str]]] = defaultdict(list)
        self.normalized: dict[tuple[str, str, str, str],
                              list[Mapping[str, str]]] = defaultdict(list)
        for row in self.rows:
            key = (row.get("cycle_id", ""), row.get("source", ""),
                   row.get("target", ""), row.get("edge_type", ""))
            self.exact[key].append(row)
            nkey = (key[0], _norm_node(key[1]), _norm_node(key[2]), key[3])
            self.normalized[nkey].append(row)

    def lookup(self, cycle_id: str, source: str, target: str,
               edge_type: str) -> list[Mapping[str, str]]:
        rows = self.exact.get((cycle_id, source, target, edge_type))
        if rows:
            return rows
        return self.normalized.get(
            (cycle_id, _norm_node(source), _norm_node(target), edge_type), [])


def load_cycle_edges(cycles_path: Path) -> tuple[CycleEdgeIndex | None, Path]:
    path = cycles_path.parent / "cycle_edges.tsv"
    if not path.exists():
        return None, path
    return CycleEdgeIndex(read_tsv(path)), path


# ---------------------------------------------------------------------------
# Evidencia de una arista y clasificación del ciclo
# ---------------------------------------------------------------------------
def _evidence_tokens(rows: Sequence[Mapping[str, str]]) -> set[str]:
    """Reúne status/claim_level y etiquetas ``source=...`` de la arista."""
    tokens: set[str] = set()
    for row in rows:
        for field in ("status", "claim_level"):
            token = _canonical_level(row.get(field, ""))
            if token:
                tokens.add(token)
        for field in ("source_ref", "evidence"):
            for match in re.finditer(
                    r"(?:^|[;| ])source=([A-Za-z0-9_.:-]+)",
                    row.get(field, "")):
                token = _canonical_level(match.group(1))
                if token:
                    tokens.add(token)
    return tokens


def edge_provenance(rows: Sequence[Mapping[str, str]]) -> str:
    """Devuelve ``documented``, ``independent``, ``other`` o ``unknown``.

    Documentado gana sobre independiente si una arista fusionada conserva
    ambas procedencias: así el benchmark no sobrecuenta descubrimiento
    independiente.
    """
    if not rows:
        return "unknown"
    tokens = _evidence_tokens(rows)
    if tokens & DOCUMENTED_LEVELS:
        return "documented"
    if tokens & INDEPENDENT_LEVELS:
        return "independent"
    return "other"


def _status_detail(rows: Sequence[Mapping[str, str]]) -> str:
    if not rows:
        return "missing"
    statuses = sorted({row.get("status", "") or "?" for row in rows})
    claims = sorted({row.get("claim_level", "") or "?" for row in rows})
    return f"{'|'.join(statuses)}/{'|'.join(claims)}"


def classify_cycle(provenances: Sequence[str]) -> tuple[str, int, str]:
    """Clasifica un ciclo a partir de la procedencia de sus aristas.

    Devuelve ``(evidence_class, n_independent, motivo)``. ``mixed`` también
    cubre ciclos sin aristas regulatorias: no se puede afirmar que sean
    documentados ni independientes.
    """
    provs = list(provenances)
    n_independent = sum(1 for value in provs if value == "independent")
    if not provs:
        return "mixed", 0, "sin_aristas_regulatorias"
    if all(value == "documented" for value in provs):
        return "documented_only", n_independent, ""
    if n_independent and not any(value == "documented" for value in provs):
        return "independent", n_independent, ""
    if all(value in {"other", "unknown"} for value in provs):
        return "mixed", 0, "solo_evidencia_no_clasificada"
    if any(value == "documented" for value in provs) and n_independent:
        return "mixed", n_independent, "documentada_mas_independiente"
    return "mixed", n_independent, "documentada_mas_no_clasificada"


# ---------------------------------------------------------------------------
# Benchmark 49 (solo referencia)
# ---------------------------------------------------------------------------
def load_bench(path: Path, requested_genome: str) -> list[dict[str, Any]]:
    """Lee el benchmark 49 tolerando el corpus crudo o la tabla derivada."""
    rows = read_tsv(path)
    out: list[dict[str, Any]] = []
    for row in rows:
        if "expected_closed" in row and row["expected_closed"]:
            expected = _parse_bool(row["expected_closed"])
            closure = row.get("closure_status", "")
        else:
            closure = row.get("closure_status", "")
            expected = closure.casefold().startswith("closed")
        genome = canonical_genome(
            row.get("genome", "") or row.get("species", ""),
            requested_genome,
        )
        tf_raw = row.get("tf", "") or row.get("regulator", "")
        out.append({
            "loop_id": row.get("loop_id", "") or row.get("id", ""),
            "genome": genome,
            "tf_raw": tf_raw,
            "tf_tokens": _tf_tokens(tf_raw),
            "expected_closed": expected,
            "closure_status": closure,
            "species": row.get("species", ""),
        })
    return out


def _bench_hits(tf_tokens: Sequence[str],
                bench_by_tf: Mapping[str, Sequence[Mapping[str, Any]]],
                expected: bool) -> list[str]:
    hits: list[str] = []
    for token in tf_tokens:
        for row in bench_by_tf.get(token, []):
            if bool(row["expected_closed"]) is expected:
                loop_id = row.get("loop_id", "")
                if loop_id and loop_id not in hits:
                    hits.append(loop_id)
    return hits


def _ratio(num: int, den: int) -> float | None:
    return round(num / den, 6) if den else None


# ---------------------------------------------------------------------------
# Programa principal
# ---------------------------------------------------------------------------
def _candidate_paths(genome: str) -> list[Path]:
    return [
        ROOT / "out" / "regulatory_network" / genome / "edges.tsv",
        ROOT / "results" / "five_species" / "regulatory_network" / genome
        / "edges.tsv",
        ROOT / "results" / "other_species" / "regulatory_network" / genome
        / "edges.tsv",
    ]


def _candidate_cycle_paths(genome: str) -> list[Path]:
    return [
        ROOT / "out" / "regulatory_cycles" / genome / "cycles.tsv",
        ROOT / "results" / "five_species" / "regulatory_cycles" / genome
        / "cycles.tsv",
        ROOT / "results" / "other_species" / "regulatory_cycles" / genome
        / "cycles.tsv",
    ]


def _fail(message: str) -> int:
    print(f"[{MODULE}] error: {message}", file=sys.stderr)
    return 2


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description=(
            "Clasifica lazos de una especie nueva por evidencia independiente "
            "y los compara (solo como referencia) con el benchmark 49."
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=(
            "Ejemplos:\n"
            "  python tools/regulation/benchmark_new_species.py "
            "--genome ecoli_k12\n"
            "  python tools/regulation/benchmark_new_species.py "
            "--genome subtilis \\\n"
            "    --network "
            "results/five_species/regulatory_network/subtilis/edges.tsv\n"
        ),
    )
    parser.add_argument(
        "--genome", required=True,
        help="ID del genoma (ecoli_k12, subtilis, GCF_...).",
    )
    parser.add_argument(
        "--cycles", type=Path, default=None,
        help="cycles.tsv (default: out/regulatory_cycles/<genoma>/cycles.tsv).",
    )
    parser.add_argument(
        "--network", type=Path, default=None,
        help="edges.tsv (default: out/regulatory_network/<genoma>/edges.tsv).",
    )
    parser.add_argument(
        "--bench", type=Path, default=DEFAULT_BENCH,
        help=f"Benchmark 49 (default: {_display(DEFAULT_BENCH)}).",
    )
    parser.add_argument(
        "--out", type=Path, default=None,
        help=("Directorio de salida "
              "(default: out/new_species_loop_benchmark/<genoma>)."),
    )
    return parser


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    genome = _text(args.genome)
    if not genome:
        return _fail("--genome no puede estar vacío")

    cycles_path = args.cycles or (
        ROOT / "out" / "regulatory_cycles" / genome / "cycles.tsv")
    network_path = args.network or (
        ROOT / "out" / "regulatory_network" / genome / "edges.tsv")
    out_dir = args.out or (DEFAULT_OUT_ROOT / genome)
    bench_path = Path(args.bench)

    if not cycles_path.exists():
        candidates = [p for p in _candidate_cycle_paths(genome)
                      if p.exists() and p != cycles_path]
        extra = ("\n  encontrados: " + ", ".join(_display(p) for p in candidates)
                 if candidates else "")
        return _fail(f"no existe --cycles: {_display(cycles_path)}{extra}")
    if not network_path.exists():
        candidates = [p for p in _candidate_paths(genome)
                      if p.exists() and p != network_path]
        extra = ("\n  encontrados: " + ", ".join(_display(p) for p in candidates)
                 if candidates else "")
        return _fail(f"no existe --network: {_display(network_path)}{extra}")
    if not bench_path.exists():
        return _fail(f"no existe --bench: {_display(bench_path)}")

    cycles = read_tsv(cycles_path)
    network_rows = read_tsv(network_path)
    network = NetworkIndex(network_rows)
    cycle_edge_index, cycle_edges_path = load_cycle_edges(cycles_path)
    bench_rows = load_bench(bench_path, genome)

    warnings: list[str] = [
        "no_gold: no hay gold universal de lazos regulatorios; los conteos "
        "no son F1 ni validación experimental.",
    ]
    if any(row.get("genome", "") and
           canonical_genome(row["genome"], genome) != genome
           for row in cycles):
        warnings.append(
            "genome_mismatch: cycles.tsv declara un genoma distinto de "
            f"{genome}; se conserva el de cada fila en notes.")
    if not cycles:
        warnings.append("cycles.tsv no tiene filas: no hay lazos que clasificar.")
    if not network_rows:
        warnings.append("edges.tsv no tiene filas: la procedencia no se pudo leer.")

    bench_for_genome = [
        row for row in bench_rows
        if row["genome"] == genome.casefold() or row["genome"] == genome
    ]
    bench_closed = [row for row in bench_for_genome if row["expected_closed"]]
    bench_open = [row for row in bench_for_genome if not row["expected_closed"]]
    if not bench_for_genome:
        warnings.append(
            f"bench_sin_filas_para_genoma: {genome} no aparece en "
            f"{_display(bench_path)}; matched_expected queda en 'no'.")
    if not bench_closed:
        warnings.append(
            "bench_sin_lazos_cerrados_para_genoma: no hay expected_closed "
            "para comparar.")
    bench_by_tf: dict[str, list[Mapping[str, Any]]] = defaultdict(list)
    for row in bench_for_genome:
        for token in row["tf_tokens"]:
            bench_by_tf[token].append(row)

    output_rows: list[dict[str, Any]] = []
    evidence_counts: Counter[str] = Counter()
    status_counts: Counter[str] = Counter()
    type_counts: Counter[str] = Counter()
    edge_provenance_counts: Counter[str] = Counter()
    n_relevant_edges = 0
    n_missing_edges = 0
    n_fallback_edges = 0
    n_network_normalized = 0
    recovered_any: set[str] = set()
    recovered_independent: set[str] = set()
    n_matched = 0
    n_matched_independent = 0
    n_matched_open = 0
    crosstab = Counter()

    for cycle in cycles:
        cycle_id = cycle.get("cycle_id", "")
        cycle_tf = cycle.get("tf", "")
        cycle_type = cycle.get("cycle_type", "")
        cycle_status = cycle.get("status", "")
        cycle_genome = canonical_genome(
            cycle.get("genome", "") or genome, genome) or genome
        tf_tokens = _tf_tokens(cycle_tf)

        parsed_edges = parse_cycle_edges(cycle.get("edges", ""))
        relevant: list[tuple[dict[str, str], list[Mapping[str, str]], str]] = []
        note_bits: list[str] = []
        for edge in parsed_edges:
            edge_type = edge["edge_type"]
            if edge_type not in RELEVANT_EDGE_TYPES:
                continue
            n_relevant_edges += 1
            rows, origin = network.lookup(
                edge["source"], edge["target"], edge_type)
            if not rows and cycle_edge_index is not None:
                rows = cycle_edge_index.lookup(
                    cycle_id, edge["source"], edge["target"], edge_type)
                if rows:
                    origin = "cycle_edges"
                    n_fallback_edges += 1
            if not rows:
                origin = "missing"
                n_missing_edges += 1
            elif origin == "normalized":
                n_network_normalized += 1
            relevant.append((edge, rows, origin))

        provenances = [edge_provenance(rows) for _, rows, _ in relevant]
        for prov in provenances:
            edge_provenance_counts[prov] += 1
        evidence_class, n_independent, reason = classify_cycle(provenances)
        if reason:
            note_bits.append(reason)
        missing_here = sum(
            1 for _, rows, origin in relevant if origin == "missing")
        if missing_here:
            note_bits.append(f"missing_network={missing_here}")
        if any(origin == "cycle_edges" for _, _, origin in relevant):
            note_bits.append("fallback=cycle_edges")

        detail = ", ".join(
            f"{edge['edge_type']}={prov}({_status_detail(rows)})"
            for (edge, rows, _), prov in zip(relevant, provenances)
        )
        if detail:
            note_bits.append(f"procedencia: {detail}")

        closed_hits = _bench_hits(tf_tokens, bench_by_tf, expected=True)
        open_hits = _bench_hits(tf_tokens, bench_by_tf, expected=False)
        matched = "yes" if closed_hits else "no"
        if closed_hits:
            note_bits.append("expected_closed=" + ";".join(closed_hits))
        elif open_hits:
            note_bits.append("expected_open_only=" + ";".join(open_hits))
        else:
            note_bits.append("bench_no_match")

        if cycle_genome != genome:
            note_bits.append(f"genome_decl={cycle_genome}")

        raw_n_edges = cycle.get("n_edges", "")
        try:
            n_edges = int(raw_n_edges)
        except (TypeError, ValueError):
            n_edges = sum(1 for edge in parsed_edges if edge["edge_type"])

        output_rows.append({
            "genome": genome,
            "loop_id": cycle_id,
            "tf": cycle_tf,
            "cycle_type": cycle_type,
            "status": cycle_status,
            "evidence_class": evidence_class,
            "n_edges": n_edges,
            "n_independent": n_independent,
            "matched_expected": matched,
            "notes": "; ".join(note_bits),
        })
        evidence_counts[evidence_class] += 1
        status_counts[cycle_status] += 1
        type_counts[cycle_type] += 1
        if closed_hits:
            n_matched += 1
            recovered_any.update(closed_hits)
        if open_hits and not closed_hits:
            n_matched_open += 1
        if evidence_class == "independent":
            if closed_hits:
                n_matched_independent += 1
                recovered_independent.update(closed_hits)
        crosstab[("expected_closed" if closed_hits else "not_expected_closed",
                  "independent" if evidence_class == "independent"
                  else "not_independent")] += 1

    out_dir.mkdir(parents=True, exist_ok=True)
    tsv_path = out_dir / "new_species_loop_benchmark.tsv"
    summary_path = out_dir / "summary.json"
    write_tsv(tsv_path, BENCH_COLUMNS, output_rows)

    n_expected = len(bench_rows)
    n_expected_closed = sum(1 for row in bench_rows if row["expected_closed"])
    n_expected_for_genome = len(bench_for_genome)
    n_expected_closed_for_genome = len(bench_closed)
    summary = {
        "module": MODULE,
        "version": VERSION,
        "date": DOC_DATE,
        "genome": genome,
        "status": "ok",
        "options": {
            "cycles": _display(cycles_path),
            "network": _display(network_path),
            "bench": _display(bench_path),
            "out": _display(out_dir),
            "relevant_edge_types": list(RELEVANT_EDGE_TYPES),
            "documented_levels": sorted(DOCUMENTED_LEVELS),
            "independent_levels": sorted(INDEPENDENT_LEVELS),
            "fallback": "cycle_edges.tsv" if cycle_edge_index is not None
            else "none",
        },
        "inputs": {
            "cycles": {
                "path": _display(cycles_path),
                "n_rows": len(cycles),
            },
            "network": {
                "path": _display(network_path),
                "n_edges": len(network_rows),
                "n_relevant_edges": sum(
                    1 for row in network_rows
                    if row.get("edge_type") in RELEVANT_EDGE_TYPES),
            },
            "bench": {
                "path": _display(bench_path),
                "n_rows": n_expected,
                "n_for_genome": n_expected_for_genome,
                "n_expected_closed_for_genome":
                    n_expected_closed_for_genome,
            },
            "cycle_edges_fallback": {
                "path": _display(cycle_edges_path),
                "present": cycle_edge_index is not None,
                "n_used": n_fallback_edges,
            },
        },
        "counts": {
            "n_cycles": len(output_rows),
            "by_evidence_class": {
                key: evidence_counts.get(key, 0)
                for key in ("documented_only", "independent", "mixed")
            },
            "by_status": dict(sorted(status_counts.items())),
            "by_cycle_type": dict(sorted(type_counts.items())),
            "n_relevant_edges": n_relevant_edges,
            "by_edge_provenance": {
                key: edge_provenance_counts.get(key, 0)
                for key in ("documented", "independent", "other", "unknown")
            },
            "n_cycles_with_independent":
                evidence_counts.get("independent", 0),
            "n_cycles_documented_only":
                evidence_counts.get("documented_only", 0),
            "n_cycles_mixed": evidence_counts.get("mixed", 0),
            "n_cycles_matched_expected_closed": n_matched,
            "n_cycles_matched_expected_open_only": n_matched_open,
            "n_independent_cycles_matched_expected_closed":
                n_matched_independent,
            "n_network_normalized_edges": n_network_normalized,
            "n_cycle_edges_fallback": n_fallback_edges,
            "n_missing_network_edges": n_missing_edges,
        },
        "benchmark_49": {
            "used_as_gold": False,
            "match_rule": "genoma + TF normalizado; no valida nodos ni signo",
            "n_expected_rows": n_expected,
            "n_expected_closed": n_expected_closed,
            "n_expected_for_genome": n_expected_for_genome,
            "n_expected_closed_for_genome": n_expected_closed_for_genome,
            "n_expected_open_for_genome": len(bench_open),
            "n_expected_closed_recovered_any": len(recovered_any),
            "n_expected_closed_recovered_independent":
                len(recovered_independent),
            "recall_reference_any": _ratio(
                len(recovered_any), n_expected_closed_for_genome),
            "recall_reference_independent": _ratio(
                len(recovered_independent), n_expected_closed_for_genome),
            "crosstab_cycles": {
                "expected_closed_independent":
                    crosstab.get(("expected_closed", "independent"), 0),
                "expected_closed_not_independent":
                    crosstab.get(("expected_closed", "not_independent"), 0),
                "not_expected_closed_independent":
                    crosstab.get(("not_expected_closed", "independent"), 0),
                "not_expected_closed_not_independent":
                    crosstab.get(
                        ("not_expected_closed", "not_independent"), 0),
            },
            "note": (
                "Solo referencia: expected_closed vs independent. "
                "No es F1, no demuestra el lazo y no se usa como entrada."
            ),
        },
        "benchmark": {
            "status": "no_gold",
            "gold": False,
            "warning": "no_gold",
            "note": (
                "No hay gold universal de ciclos regulatorios. Los conteos "
                "describen topología y evidencia, no validación experimental."
            ),
        },
        "warning": "no_gold",
        "warnings": warnings,
        "limitations": [
            "La coincidencia con el benchmark 49 es solo por genoma y TF; "
            "no valida nodos, dirección, signo ni tipo de lazo.",
            "documented_only describe la procedencia de las aristas, no que "
            "el lazo esté demostrado en este organismo.",
            "independent agrupa canales de evidencia débiles o inferidos; "
            "no implica que el lazo sea correcto.",
            "La normalización de metabolitos es heurística; los casos no "
            "cubiertos usan cycle_edges.tsv y se declaran en notes.",
            "No se infiere dirección de un efector ni un importe de "
            "transporte que la fuente no declare.",
        ],
        "credits": [
            "Camilo Rojas Bravo: diseño del proyecto y decisiones de evidencia.",
            "DeepSeek Harness (DSH): asistencia de desarrollo y documentación.",
            "RegulonDB, PRODORIC, BSGatlas y Rhea: datos y artefactos de "
            "entrada ya declarados por el proyecto (ver CREDITOS.md).",
        ],
    }
    summary_path.write_text(
        json.dumps(summary, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8",
    )

    print(f"[{MODULE}] genome={genome} cycles={len(output_rows)} "
          f"network_edges={len(network_rows)}")
    print("  evidence_class: " + ", ".join(
        f"{key}={evidence_counts.get(key, 0)}"
        for key in ("documented_only", "independent", "mixed")))
    print(f"  matched_expected(closed)={n_matched} "
          f"independent_matched={n_matched_independent} "
          f"expected_closed_for_genome={n_expected_closed_for_genome}")
    print(f"  wrote {_display(tsv_path)}")
    print(f"  wrote {_display(summary_path)}")
    print("  warning: no_gold")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
