#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Precalculador de evidencia por canal para ``metabolic_completeness_audit``.

Herramienta de evaluación (no un módulo de la GUI). Precalcula, para uno o
varios genomas, la evidencia estática de los tres canales que el módulo audita:

* ``domains.tsv`` — dominios HMM (``hmmsearch --domtblout``) del proteoma
  contra el panel de targets (15 modelos) y los paneles Pfam de cierre
  (144 modelos) y foco (18 modelos). Se conservan los hits con
  ``min(E-value, i-Evalue) <= 1e-5``; una fila por ``(protein_id, domain)``
  con el mejor E-value.
* ``diamond_swissprot.tsv`` — homología remota (``diamond blastp``) del
  proteoma contra SwissProt (``data/db/swissprot.dmnd``), 5 hits por query y
  ``E-value <= 1e-3``, con título del hit.
* ``pockets.tsv`` — bolsillos P2Rank sobre las estructuras AFDB disponibles
  (``data/structures/afdb/<genoma>/*.pdb``), con mapping accesión UniProt →
  ``protein_id`` (columna ``acc`` de ``genes.tsv`` o, si no existe, top-hit
  DIAMOND) y columnas compatibles con el catálogo de bolsillos.

Salidas (una por genoma)::

    out/channel_evidence/<genoma>/
        domains.tsv
        diamond_swissprot.tsv
        pockets.tsv
        metadata.json

El productor nunca ejecuta el módulo ni escribe en ``data/``: solo lee. Las
escrituras van a ``<out-root>/channel_evidence/`` con *tmp + rename* para no
dejar ficheros a medias. Si falta un binario o una base, se declara el aviso y
se salta ese canal sin fallar. Las filas se ordenan de forma determinista y
``metadata.json`` registra comandos, versiones, entradas, conteos, tiempos y
avisos.

Uso
---
::

    cd dna_poc

    # corrida real completa (dominios/homología completos; bolsillos AFDB)
    python -m tools.metabolism.precompute_channel_evidence \
        --genomes ecoli_k12 subtilis --threads 8

    # si P2Rank es lento: subconjunto determinista de estructuras
    python -m tools.metabolism.precompute_channel_evidence \
        --genomes subtilis --max-structures 20

    # plan sin escribir nada
    python -m tools.metabolism.precompute_channel_evidence \
        --genomes ecoli_k12 subtilis --dry-run

Límites honestos
----------------
- Es un precalculador de evidencia estática: no mide función in vivo,
  actividad enzimática ni flujo metabólico.
- P2Rank se ejecuta secuencialmente, una invocación por estructura (JVM por
  estructura). ``--max-structures`` selecciona un subconjunto determinista
  (muestreo uniforme sobre el orden por accesión) y lo declara en
  ``metadata.json``/``warnings``: los bolsillos del subconjunto no son el
  catálogo completo del genoma.
- El mapping accesión→protein_id usa ``genes.tsv:acc`` cuando existe; si no
  (p. ej. *B. subtilis*, ``acc`` vacío), usa el top-hit DIAMOND. Las
  estructuras sin mapping se omiten con aviso.
- Si un canal se salta, no se escribe su TSV (se conserva un fichero previo si
  existía; se avisa). El módulo consumidor degrada a su ruta histórica.
- Los tests unitarios no ejecutan las herramientas reales: monkeypatch de
  :func:`run_command` y fixtures recortadas de ``domtblout`` y ``predictions``
  CSV.
"""

from __future__ import annotations

import argparse
import csv
import io
import json
import os
import re
import shutil
import subprocess
import sys
import time
from dataclasses import dataclass, field
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Iterable, Mapping, Sequence

# ---------------------------------------------------------------------------
# Identidad, rutas y constantes
# ---------------------------------------------------------------------------
TOOL_ID = "precompute_channel_evidence"
TOOL_VERSION = "0.2.0"

_HERE = Path(__file__).resolve()
#: Raíz del proyecto ``dna_poc/`` (el fichero vive en ``tools/metabolism/``).
PROJECT_ROOT = _HERE.parents[2]

GENOMES_DEFAULT: tuple[str, ...] = ("ecoli_k12", "subtilis")
#: Subdirectorio de artefactos dentro de ``out_root`` (que ya es ``out/``).
OUT_SUBDIR = Path("channel_evidence")
DEFAULT_DATA_ROOT = PROJECT_ROOT / "data"
DEFAULT_OUT_ROOT = PROJECT_ROOT / "out"
#: Hilos por defecto para hmmsearch/diamond/p2rank.
DEFAULT_THREADS = max(1, min(8, os.cpu_count() or 4))

#: Paneles HMM: ``(perfil, ruta relativa a data_root)``.
HMM_PANELS: tuple[tuple[str, Path], ...] = (
    ("panel", Path("metabolism") / "targets" / "panel.hmm"),
    ("panel_domain_closure", Path("db") / "pfam" / "panel_domain_closure.hmm"),
    ("panel_focus", Path("db") / "pfam" / "panel_focus.hmm"),
    # Panel Pfam local de membrana/transporte (255 modelos): amplía la
    # cobertura de dominios esperados en pasos de envoltura/transporte sin
    # depender de Pfam-A completo (no está en el repo).
    ("membrane_panel", Path("membrane") / "pfam_panel" / "membrane_panel.hmm"),
)
SWISSPROT_DB = Path("db") / "swissprot.dmnd"
REGULATION = Path("regulation")
STRUCTURES_AFDB = Path("structures") / "afdb"

#: Umbrales y topes de los canales.
DOMAIN_EVALUE_MAX = 1e-5
DIAMOND_EVALUE_MAX = 1e-3
DIAMOND_MAX_TARGET_SEQS = 5
MAX_POCKETS_PER_PROTEIN = 5
P2RANK_LOW_CONFIDENCE = 0.5
#: Tope de longitud de una celda TSV (evita celdas absurdas; no trunca residuos
#: habituales, que rondan los cientos de caracteres).
MAX_CELL = 4000

#: Timeouts (segundos) de los binarios externos.
HMMSEARCH_TIMEOUT = 1800
DIAMOND_TIMEOUT = 3600
P2RANK_TIMEOUT = 600
VERSION_TIMEOUT = 20

#: Columnas exactas de cada TSV (orden obligatorio).
DOMAINS_COLUMNS: tuple[str, ...] = (
    "protein_id", "gene_id", "domain", "evalue", "profile", "source",
)
DIAMOND_COLUMNS: tuple[str, ...] = (
    "query", "subject", "pident", "length", "mismatch", "gapopen",
    "qstart", "qend", "sstart", "send", "evalue", "bitscore", "stitle",
)
POCKETS_COLUMNS: tuple[str, ...] = (
    "accession", "tier", "genome", "protein_id", "pocket_rank", "score",
    "probability", "residues", "ligand", "foldseek_top",
    "uniprot_feature_types", "evidence", "confidence", "status", "source",
)

#: Cuarto producto (global, nivel proyecto, no por genoma): dominios esperados
#: por Rhea a partir de las referencias UniProt-SwissProt de cada reacción.
PATHWAY_REACTIONS = Path("kegg") / "pathway_reactions.tsv"
RHEA2UNIPROT_SPROT = Path("metabolism") / "tsv" / "rhea2uniprot_sprot.tsv"
UNIPROT_SPROT_FASTA = Path("db") / "uniprot_sprot.fasta"
EXPECTED_DOMAINS_FILENAME = "expected_domains.tsv"
EXPECTED_DOMAINS_COLUMNS: tuple[str, ...] = (
    "rhea", "domain", "n_refs", "n_support", "support", "source",
)
#: Criterio declarado para publicar un ``(rhea, domain)``.
EXPECTED_MIN_N_SUPPORT = 2
EXPECTED_MIN_SUPPORT_FRACTION = 0.5
EXPECTED_CRITERION: dict[str, Any] = {
    "support": "n_support/n_refs",
    "n_refs": "accesiones de referencia de la Rhea con secuencia en "
              "data/db/uniprot_sprot.fasta",
    "n_support": "accesiones de referencia con el dominio (HMM, "
                 "min(E-value, i-Evalue) <= 1e-5)",
    "evalue_max": DOMAIN_EVALUE_MAX,
    "min_n_support": EXPECTED_MIN_N_SUPPORT,
    "min_support_fraction": EXPECTED_MIN_SUPPORT_FRACTION,
}

#: Texto declarativo de determinismo (va tal cual a ``metadata.json``).
DETERMINISM_NOTE = (
    "Filas ordenadas de forma determinista: domains por (protein_id, domain); "
    "diamond_swissprot por (query, evalue, bitscore desc, subject); pockets "
    "por (accession, pocket_rank). Una misma entrada produce el mismo TSV; "
    "solo varían entre corridas generated_at, runtime_seconds y los tiempos "
    "por canal de metadata.json."
)

_GENOME_RE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9_.-]*$")


# ---------------------------------------------------------------------------
# Utilidades de ficheros (tmp + rename, celdas limpias)
# ---------------------------------------------------------------------------
def _clean_cell(value: Any, limit: int = MAX_CELL) -> str:
    """Convierte un valor en celda TSV: sin tabs/saltos y con longitud tope."""
    text = "" if value is None else str(value)
    text = text.replace("\t", " ").replace("\r", " ").replace("\n", " ")
    if len(text) > limit:
        text = text[:limit]
    return text


def _fmt_evalue(value: float) -> str:
    """Formato estable y compacto de un E-value (2 decimales de mantisa)."""
    if value <= 0:
        return "0"
    return f"{value:.2e}"


def _to_float(value: Any) -> float | None:
    try:
        return float(str(value).strip())
    except (TypeError, ValueError):
        return None


def _display_path(path: Path, base: Path | None = None) -> str:
    """Ruta relativa al proyecto si cuelga de él; si no, ruta absoluta posix."""
    base = PROJECT_ROOT if base is None else base
    try:
        return Path(path).resolve().relative_to(Path(base).resolve()).as_posix()
    except (ValueError, OSError):
        return Path(path).as_posix()


def _read_text(path: Path) -> str:
    """Lee texto UTF-8 (tolerante a BOM); ``""`` si no se puede."""
    try:
        return path.read_text(encoding="utf-8-sig", errors="replace")
    except OSError:
        return ""


def _write_tsv_atomic(path: Path, columns: Sequence[str],
                      rows: Iterable[Mapping[str, Any]]) -> None:
    """Escribe un TSV determinista con ``tmp + rename`` (sin dejar a medias)."""
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(f".{path.name}.tmp{os.getpid()}")
    try:
        with tmp.open("w", encoding="utf-8", newline="") as fh:
            writer = csv.writer(fh, delimiter="\t", lineterminator="\n")
            writer.writerow(list(columns))
            for row in rows:
                writer.writerow([_clean_cell(row.get(column)) for column in columns])
        os.replace(tmp, path)
    finally:
        if tmp.exists():
            tmp.unlink(missing_ok=True)


def _write_json_atomic(path: Path, payload: Mapping[str, Any]) -> None:
    """Escribe un JSON determinista con ``tmp + rename``."""
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(f".{path.name}.tmp{os.getpid()}")
    try:
        with tmp.open("w", encoding="utf-8", newline="\n") as fh:
            json.dump(payload, fh, ensure_ascii=False, indent=2)
            fh.write("\n")
        os.replace(tmp, path)
    finally:
        if tmp.exists():
            tmp.unlink(missing_ok=True)


# ---------------------------------------------------------------------------
# Ejecución controlada de binarios externos
# ---------------------------------------------------------------------------
def run_command(argv: Sequence[Any], *, timeout: float | None = None,
                cwd: Path | None = None) -> subprocess.CompletedProcess:
    """Ejecuta un comando externo sin shell y captura texto.

    Es el **único** punto que lanza ``subprocess``; los tests lo monkeypatchean
    para no ejecutar DIAMOND/HMMER/P2Rank reales.
    """
    return subprocess.run(
        [str(arg) for arg in argv],
        capture_output=True,
        text=True,
        timeout=timeout,
        cwd=None if cwd is None else str(cwd),
    )


#: Patrones de versión aceptados en la salida de los binarios.
_VERSION_PATTERNS: tuple[re.Pattern[str], ...] = (
    re.compile(r"diamond\s+version\s+([0-9][\w.\-]*)", re.I),
    re.compile(r"#\s*HMMER\s+([0-9][\w.]*)"),
    re.compile(r"P2Rank\s+([0-9][\w.\-]*)", re.I),
    re.compile(r"\bversion\s+([0-9][\w.\-]*)", re.I),
    re.compile(r"\bv?([0-9]+\.[0-9]+(?:\.[0-9]+)?)\b"),
)


def parse_version_text(text: str) -> str:
    """Extrae un número de versión de la salida de un binario; ``""`` si no."""
    for pattern in _VERSION_PATTERNS:
        match = pattern.search(text or "")
        if match:
            return match.group(1)
    return ""


@dataclass(frozen=True)
class ToolInfo:
    """Disponibilidad y versión de un binario externo."""

    name: str
    binary: str
    version: str

    @property
    def available(self) -> bool:
        return bool(self.binary)

    def as_json(self) -> dict[str, Any]:
        return {
            "binary": self.binary,
            "version": self.version,
            "available": self.available,
        }


def resolve_binary(name: str) -> str:
    """Ruta del binario en ``PATH`` (``shutil.which``) o ``""`` si falta."""
    try:
        return shutil.which(name) or ""
    except (OSError, ValueError):  # pragma: no cover - defensivo
        return ""


def capture_version(name: str, binary: str) -> str:
    """Versión reportada por el binario, con subprocess controlado.

    Se intenta ``--version`` (contrato preferido); si el binario no lo acepta
    (p. ej. ``hmmsearch``) se reintenta con ``-h`` y se parsea la cabecera.
    """
    if not binary:
        return "missing"
    attempts: tuple[tuple[str, ...], ...] = (
        (binary, "--version"), (binary, "-version"), (binary, "-h"),
    )
    for argv in attempts:
        try:
            proc = run_command(argv, timeout=VERSION_TIMEOUT)
        except (OSError, subprocess.SubprocessError):
            continue
        text = f"{proc.stdout or ''}\n{proc.stderr or ''}"
        version = parse_version_text(text)
        if version:
            return version
    return "available"


def detect_tools() -> dict[str, ToolInfo]:
    """Resuelve los tres binarios y captura su versión (una vez por corrida)."""
    names = {
        "diamond_swissprot": "diamond",
        "hmmsearch": "hmmsearch",
        "p2rank": "p2rank",
    }
    tools: dict[str, ToolInfo] = {}
    for key, binary_name in names.items():
        binary = resolve_binary(binary_name)
        tools[key] = ToolInfo(name=key, binary=binary,
                              version=capture_version(key, binary))
    return tools


# ---------------------------------------------------------------------------
# genes.tsv: protein_id ↔ gene_id y accesión UniProt → protein_id
# ---------------------------------------------------------------------------
@dataclass(frozen=True)
class GeneIndex:
    """Índices derivados de ``genes.tsv`` (solo lectura)."""

    by_protein: Mapping[str, str]
    acc_to_protein: Mapping[str, str]
    acc_duplicates: int
    has_acc_column: bool
    warnings: tuple[str, ...] = ()


def _read_tsv_dicts(path: Path) -> list[dict[str, str]]:
    """Lee un TSV con cabecera como lista de dicts (UTF-8, tolerante a BOM)."""
    if not path.is_file():
        return []
    try:
        with path.open(encoding="utf-8-sig", errors="replace", newline="") as fh:
            reader = csv.DictReader(fh, delimiter="\t")
            rows: list[dict[str, str]] = []
            for row in reader:
                rows.append({(key or "").strip().lstrip("\ufeff"):
                             (value or "").strip()
                             for key, value in row.items()})
            return rows
    except (OSError, csv.Error):
        return []


def load_gene_index(genes_path: Path) -> GeneIndex:
    """Construye protein→gene_id y accesión→protein desde ``genes.tsv``.

    ``protein_id`` es el identificador de ``proteins.faa``; en los genomas
    reales coincide con la columna ``gene_id``. La accesión UniProt solo se
    indexa si la columna ``acc`` existe y tiene valores (E. coli sí; B.
    subtilis la declara vacía, por lo que el llamador cae al top-hit DIAMOND).
    """
    rows = _read_tsv_dicts(genes_path)
    if not rows:
        return GeneIndex({}, {}, 0, False,
                         (f"sin genes.tsv legible en {_display_path(genes_path)}; "
                          "gene_id y accesiones quedan vacíos",))
    has_acc_column = "acc" in rows[0]
    by_protein: dict[str, str] = {}
    acc_to_protein: dict[str, str] = {}
    acc_duplicates = 0
    for row in rows:
        gene_id = row.get("gene_id", "")
        protein = (row.get("protein_id") or row.get("protein")
                   or gene_id)
        if not protein:
            continue
        gid = gene_id or protein
        for key in (protein, gene_id, row.get("locus_tag", "")):
            if key:
                by_protein.setdefault(key, gid)
        acc = row.get("acc", "")
        if acc:
            previous = acc_to_protein.get(acc)
            if previous is not None and previous != protein:
                acc_duplicates += 1
                continue
            acc_to_protein.setdefault(acc, protein)
    warnings: list[str] = []
    if acc_duplicates:
        warnings.append(
            f"genes.tsv: {acc_duplicates} accesiones UniProt ambiguas "
            "(varias proteínas); se usa la primera fila")
    return GeneIndex(by_protein, acc_to_protein, acc_duplicates,
                     has_acc_column, tuple(warnings))


def subject_accession(subject: str) -> str:
    """``sp|P00561|AK1H_ECOLI`` → ``P00561``; si no trae ``|``, tal cual."""
    text = (subject or "").strip()
    parts = text.split("|")
    if len(parts) >= 2 and parts[1].strip():
        return parts[1].strip()
    return text


def diamond_acc_map(rows: Sequence[Mapping[str, str]]) -> dict[str, str]:
    """Invierte el **top-hit** DIAMOND: accesión del sujeto → query (proteína).

    El top-hit de cada query es su primera fila (las filas llegan ordenadas por
    ``query, evalue, bitscore desc``). Si varias queries comparten accesión se
    conserva la de mejor hit: ``(evalue, -bitscore, query)``.
    """
    best_per_query: dict[str, tuple[float, float, str]] = {}
    for row in rows:
        query = (row.get("query") or "").strip()
        if not query or query in best_per_query:
            continue
        evalue = _to_float(row.get("evalue"))
        bitscore = _to_float(row.get("bitscore"))
        if evalue is None or bitscore is None:
            continue
        best_per_query[query] = (evalue, bitscore, row.get("subject", ""))
    acc_map: dict[str, tuple[tuple[float, float, str], str]] = {}
    for query, (evalue, bitscore, subject) in best_per_query.items():
        acc = subject_accession(subject)
        if not acc:
            continue
        key = (evalue, -bitscore, query)
        previous = acc_map.get(acc)
        if previous is None or key < previous[0]:
            acc_map[acc] = (key, query)
    return {acc: query for acc, (_key, query) in sorted(acc_map.items())}


def choose_acc_map(gene_index: GeneIndex, diamond_rows: Sequence[Mapping[str, str]],
                   genome: str) -> tuple[dict[str, str], str, list[str]]:
    """Elige el mapa accesión→protein_id: ``genes.tsv:acc`` o top-hit DIAMOND."""
    warnings: list[str] = []
    if gene_index.acc_to_protein:
        return dict(gene_index.acc_to_protein), "genes.tsv:acc", warnings
    fallback = diamond_acc_map(diamond_rows)
    if fallback:
        warnings.append(
            f"{genome}: genes.tsv sin accesiones UniProt utilizables; mapping "
            f"accesión→protein_id por top-hit DIAMOND ({len(fallback)} "
            "accesiones)")
        return fallback, "diamond_swissprot:top_hit", warnings
    warnings.append(
        f"{genome}: sin mapa accesión→protein_id (genes.tsv sin acc y DIAMOND "
        "no disponible); no se pueden atribuir bolsillos a proteínas")
    return {}, "none", warnings


# ---------------------------------------------------------------------------
# Canal de dominios HMM (parser domtblout)
# ---------------------------------------------------------------------------
@dataclass(frozen=True)
class DomainHit:
    """Un hit de dominio de ``hmmsearch --domtblout``."""

    protein_id: str
    domain: str
    evalue: float
    profile: str
    source: str


def parse_domtblout(text: str, *, profile: str, source: str,
                    evalue_max: float = DOMAIN_EVALUE_MAX) -> list[DomainHit]:
    """Parsea ``--domtblout`` y filtra por ``min(E-value, i-Evalue)``.

    Columnas HMMER3 (1-based): 1 target, 4 query NAME, 7 E-value de la
    secuencia completa, 13 i-Evalue independiente del dominio. Un hit entra si
    ``E-value`` **o** ``i-Evalue`` es ``<= evalue_max``; el E-value publicado es
    el mínimo de ambos (siempre ``<= evalue_max``).
    """
    hits: list[DomainHit] = []
    for line in (text or "").splitlines():
        if not line.strip() or line.startswith("#"):
            continue
        fields = line.split()
        if len(fields) < 22:
            continue
        full_evalue = _to_float(fields[6])
        i_evalue = _to_float(fields[12])
        if full_evalue is None or i_evalue is None:
            continue
        if min(full_evalue, i_evalue) > evalue_max:
            continue
        protein = fields[0].strip()
        domain = fields[3].strip()
        if not protein or not domain:
            continue
        hits.append(DomainHit(protein_id=protein, domain=domain,
                              evalue=min(full_evalue, i_evalue),
                              profile=profile, source=source))
    return hits


def merge_domain_hits(
        hits_per_panel: Sequence[Sequence[DomainHit]],
        gene_index: GeneIndex,
) -> list[dict[str, str]]:
    """Deduplica por ``(protein_id, domain)`` quedándose con el mejor E-value.

    En empate exacto gana el panel que aparece antes en la lista (orden fijo de
    :data:`HMM_PANELS`), de modo que la salida es determinista.
    """
    best: dict[tuple[str, str], tuple[float, int, DomainHit]] = {}
    for order, panel_hits in enumerate(hits_per_panel):
        for hit in panel_hits:
            key = (hit.protein_id, hit.domain)
            current = best.get(key)
            candidate = (hit.evalue, order, hit)
            if current is None or candidate[:2] < current[:2]:
                best[key] = candidate
    rows: list[dict[str, str]] = []
    for (protein, domain), (_evalue, _order, hit) in sorted(best.items()):
        rows.append({
            "protein_id": protein,
            "gene_id": gene_index.by_protein.get(protein, ""),
            "domain": domain,
            "evalue": _fmt_evalue(hit.evalue),
            "profile": hit.profile,
            "source": hit.source,
        })
    return rows


# ---------------------------------------------------------------------------
# Canal de homología (parser DIAMOND)
# ---------------------------------------------------------------------------
def parse_diamond_rows(text: str,
                       evalue_max: float = DIAMOND_EVALUE_MAX) -> list[dict[str, str]]:
    """Parsea la salida tabular de DIAMOND (13 columnas con ``stitle``).

    Descarta filas mal formadas y ``E-value > evalue_max`` (el binario ya
    filtra, pero el parser no confía en ello) y ordena por
    ``(query, evalue, bitscore desc, subject)``.
    """
    parsed: list[tuple[tuple[Any, ...], dict[str, str]]] = []
    for line in (text or "").splitlines():
        if not line.strip():
            continue
        fields = line.rstrip("\n").split("\t")
        if len(fields) < 12:
            continue
        if len(fields) > len(DIAMOND_COLUMNS):
            # Un ``stitle`` con tabs inesperados se rejunta en una sola celda.
            fields = fields[:12] + [" ".join(fields[12:])]
        row = {column: fields[index].strip()
               for index, column in enumerate(DIAMOND_COLUMNS)}
        evalue = _to_float(row["evalue"])
        bitscore = _to_float(row["bitscore"])
        if evalue is None or bitscore is None or evalue > evalue_max:
            continue
        if not row["query"] or not row["subject"]:
            continue
        key = (row["query"], evalue, -bitscore, row["subject"],
               row["pident"], row["qstart"], row["sstart"])
        parsed.append((key, row))
    parsed.sort(key=lambda item: item[0])
    return [row for _key, row in parsed]


# ---------------------------------------------------------------------------
# Canal de bolsillos (parser P2Rank)
# ---------------------------------------------------------------------------
@dataclass(frozen=True)
class Pocket:
    """Bolsillo predicho por P2Rank."""

    rank: int
    score: str
    probability: str
    residues: str


def _normalize_p2rank_header(header: Sequence[str]) -> list[str]:
    return [re.sub(r"\s+", "_", (name or "").strip().lstrip("\ufeff").lower())
            for name in header]


def parse_p2rank_predictions(text: str) -> list[Pocket]:
    """Parsea ``<pdb>_predictions.csv`` de P2Rank 2.x y ordena por rank.

    Acepta los alias de cabecera ``name``/``pocket`` para el nombre y
    ``residue_ids``/``residues`` para los residuos (P2Rank 2.5.1 escribe
    ``name,...,residue_ids``). Ignora bolsillos sin rank parseable.
    """
    cleaned = (text or "").lstrip("\ufeff")
    if not cleaned.strip():
        return []
    reader = csv.DictReader(io.StringIO(cleaned))
    header = _normalize_p2rank_header(reader.fieldnames or [])
    reader.fieldnames = header
    pockets: list[Pocket] = []
    for raw in reader:
        row = {(key or "").strip(): (value or "").strip()
               for key, value in raw.items()}
        rank = _to_float(row.get("rank"))
        if rank is None:
            name = row.get("name") or row.get("pocket") or ""
            match = re.search(r"(\d+)", name)
            rank = float(match.group(1)) if match else None
        if rank is None:
            continue
        residues = row.get("residue_ids") or row.get("residues") or ""
        pockets.append(Pocket(
            rank=int(rank),
            score=row.get("score", ""),
            probability=row.get("probability", ""),
            residues=" ".join(residues.split()),
        ))
    pockets.sort(key=lambda pocket: (pocket.rank, -(_to_float(pocket.score) or 0.0)))
    return pockets


# ---------------------------------------------------------------------------
# Estructuras AFDB y selección determinista del subconjunto
# ---------------------------------------------------------------------------
def list_structures(structures_dir: Path) -> list[Path]:
    """Estructuras ``*.pdb`` disponibles, ordenadas por accesión (stem)."""
    if not structures_dir.is_dir():
        return []
    paths = [path for path in structures_dir.glob("*.pdb") if path.is_file()]
    return sorted(paths, key=lambda path: (path.stem, path.name))


def select_structures(paths: Sequence[Path],
                      max_structures: int | None) -> list[Path]:
    """Selecciona hasta ``max_structures`` de forma determinista y uniforme.

    Sin tope devuelve todas. Con tope y ``len > tope`` se toman índices
    equiespaciados sobre la lista ordenada por accesión (subconjunto
    reproducible, no sesgado a las primeras accesiones).
    """
    ordered = list(paths)
    if max_structures is None or max_structures <= 0 or len(ordered) <= max_structures:
        return ordered
    count = len(ordered)
    if max_structures == 1:
        return [ordered[0]]
    selected: list[Path] = []
    seen: set[int] = set()
    for index in range(max_structures):
        position = int(round(index * (count - 1) / (max_structures - 1)))
        position = min(max(position, 0), count - 1)
        while position in seen and position < count - 1:
            position += 1
        while position in seen and position > 0:
            position -= 1
        seen.add(position)
        selected.append(ordered[position])
    return sorted(selected, key=lambda path: (path.stem, path.name))


# ---------------------------------------------------------------------------
# Resultado de un canal
# ---------------------------------------------------------------------------
@dataclass
class ChannelResult:
    """Filas, comandos, avisos y estado de un canal precalculado."""

    rows: list[dict[str, str]] = field(default_factory=list)
    commands: list[list[str]] = field(default_factory=list)
    warnings: list[str] = field(default_factory=list)
    seconds: float = 0.0
    #: ``ok`` (completo), ``partial`` (algunas entradas fallaron),
    #: ``skipped`` (no aplicable/sin binario/flag) o ``failed`` (todo falló).
    status: str = "ok"
    reason: str = ""
    extra: dict[str, Any] = field(default_factory=dict)


def _as_argv(argv: Sequence[Any]) -> list[str]:
    return [str(arg) for arg in argv]


# ---------------------------------------------------------------------------
# Canal 1: dominios HMM
# ---------------------------------------------------------------------------
def collect_domains(data_root: Path, faa_path: Path, gene_index: GeneIndex,
                    hmmsearch: ToolInfo, threads: int,
                    work_dir: Path) -> ChannelResult:
    """Ejecuta ``hmmsearch --domtblout`` contra los paneles disponibles."""
    started = time.perf_counter()
    result = ChannelResult()
    if not hmmsearch.available:
        result.status = "skipped"
        result.reason = "binario hmmsearch no disponible en PATH"
        result.warnings.append(
            "canal domains omitido: hmmsearch no está en PATH")
        result.seconds = time.perf_counter() - started
        return result
    if not faa_path.is_file():
        result.status = "skipped"
        result.reason = f"falta el proteoma {_display_path(faa_path)}"
        result.warnings.append(f"canal domains omitido: {result.reason}")
        result.seconds = time.perf_counter() - started
        return result

    groups: list[list[DomainHit]] = []
    panels_used: list[str] = []
    panels_missing: list[str] = []
    attempted = 0
    succeeded = 0
    for profile, relative_panel in HMM_PANELS:
        panel = data_root / relative_panel
        if not panel.is_file():
            panels_missing.append(profile)
            result.warnings.append(
                f"canal domains: falta el panel {profile} "
                f"({_display_path(panel)}); se omite")
            continue
        attempted += 1
        domtbl = work_dir / f"domtbl_{profile}.txt"
        source = _display_path(panel)
        argv = _as_argv([
            hmmsearch.binary, "--domtblout", domtbl, "--noali",
            "--cpu", threads, panel, faa_path,
        ])
        result.commands.append(argv)
        try:
            proc = run_command(argv, timeout=HMMSEARCH_TIMEOUT)
        except (OSError, subprocess.SubprocessError) as exc:
            result.warnings.append(
                f"canal domains: hmmsearch falló para el panel {profile}: {exc}")
            continue
        if proc.returncode != 0:
            result.warnings.append(
                f"canal domains: hmmsearch devolvió {proc.returncode} para el "
                f"panel {profile}")
            continue
        text = _read_text(domtbl)
        if not text.strip():
            result.warnings.append(
                f"canal domains: domtblout vacío para el panel {profile}")
            continue
        succeeded += 1
        panels_used.append(profile)
        groups.append(parse_domtblout(text, profile=profile, source=source))

    result.rows = merge_domain_hits(groups, gene_index)
    result.extra = {
        "panels_used": panels_used,
        "panels_missing": panels_missing,
        "panels_ok": succeeded,
        "panels_attempted": attempted,
    }
    if attempted == 0:
        result.status = "skipped"
        result.reason = "ningún panel HMM disponible"
    elif succeeded == 0:
        result.status = "failed"
        result.reason = "todos los paneles HMM fallaron"
    elif succeeded < attempted:
        result.status = "partial"
        result.reason = f"{attempted - succeeded} panel(es) fallaron"
    else:
        result.status = "ok"
    result.seconds = time.perf_counter() - started
    return result


# ---------------------------------------------------------------------------
# Canal 2: homología remota DIAMOND
# ---------------------------------------------------------------------------
def collect_diamond(data_root: Path, genome_dir: Path, diamond: ToolInfo,
                    threads: int) -> ChannelResult:
    """Ejecuta ``diamond blastp`` contra SwissProt y parsea la salida."""
    started = time.perf_counter()
    result = ChannelResult()
    faa_path = genome_dir / "proteins.faa"
    database = data_root / SWISSPROT_DB
    if not diamond.available:
        result.status = "skipped"
        result.reason = "binario diamond no disponible en PATH"
        result.warnings.append("canal diamond_swissprot omitido: diamond no está en PATH")
        result.seconds = time.perf_counter() - started
        return result
    if not database.is_file():
        result.status = "skipped"
        result.reason = f"falta la base SwissProt {_display_path(database)}"
        result.warnings.append(f"canal diamond_swissprot omitido: {result.reason}")
        result.seconds = time.perf_counter() - started
        return result
    if not faa_path.is_file():
        result.status = "skipped"
        result.reason = f"falta el proteoma {_display_path(faa_path)}"
        result.warnings.append(f"canal diamond_swissprot omitido: {result.reason}")
        result.seconds = time.perf_counter() - started
        return result

    argv = _as_argv([
        diamond.binary, "blastp",
        "--query", faa_path, "--db", database,
        "--outfmt", "6", "qseqid", "sseqid", "pident", "length", "mismatch",
        "gapopen", "qstart", "qend", "sstart", "send", "evalue", "bitscore",
        "stitle",
        "--max-target-seqs", DIAMOND_MAX_TARGET_SEQS,
        "--evalue", f"{DIAMOND_EVALUE_MAX:g}",
        "--threads", threads, "--quiet",
    ])
    result.commands.append(argv)
    try:
        proc = run_command(argv, timeout=DIAMOND_TIMEOUT)
    except (OSError, subprocess.SubprocessError) as exc:
        result.status = "failed"
        result.reason = f"diamond no se pudo ejecutar: {exc}"
        result.warnings.append(f"canal diamond_swissprot: {result.reason}")
        result.seconds = time.perf_counter() - started
        return result
    if proc.returncode != 0:
        result.status = "failed"
        result.reason = f"diamond devolvió {proc.returncode}"
        result.warnings.append(f"canal diamond_swissprot: {result.reason}")
        result.seconds = time.perf_counter() - started
        return result
    result.rows = parse_diamond_rows(proc.stdout or "")
    result.status = "ok"
    result.seconds = time.perf_counter() - started
    return result


# ---------------------------------------------------------------------------
# Canal 3: bolsillos P2Rank
# ---------------------------------------------------------------------------
def _pocket_rows_for_structure(structure: Path, pockets: Sequence[Pocket],
                               acc_map: Mapping[str, str], genome: str,
                               limit: int = MAX_POCKETS_PER_PROTEIN
                               ) -> tuple[list[dict[str, str]], str]:
    """Convierte los bolsillos de una estructura en filas del TSV.

    Devuelve ``(filas, motivo_descarte)``; si la accesión no se mapea, la
    segunda componente explica el descarte y las filas quedan vacías.
    """
    accession = structure.stem
    protein_id = acc_map.get(accession, "")
    if not protein_id:
        return [], "sin_protein_id"
    structure_ref = _display_path(structure)
    rows: list[dict[str, str]] = []
    for pocket in list(pockets)[:limit]:
        probability = _to_float(pocket.probability)
        if probability is not None and probability < P2RANK_LOW_CONFIDENCE:
            confidence = "low"
        else:
            confidence = "medium"
        rows.append({
            "accession": accession,
            "tier": "priority",
            "genome": genome,
            "protein_id": protein_id,
            "pocket_rank": str(pocket.rank),
            "score": pocket.score,
            "probability": pocket.probability,
            "residues": pocket.residues,
            "ligand": "not_available",
            "foldseek_top": "not_available",
            "uniprot_feature_types": "not_available",
            "evidence": f"p2rank:{structure_ref}",
            "confidence": confidence,
            "status": "pocket_only",
            "source": structure_ref,
        })
    return rows, ""


def collect_pockets(genome: str, structures: Sequence[Path],
                    acc_map: Mapping[str, str], mapping_source: str,
                    p2rank: ToolInfo, threads: int, work_dir: Path,
                    max_structures: int | None) -> ChannelResult:
    """Corre P2Rank por estructura, agrega top-5 bolsillos por proteína."""
    started = time.perf_counter()
    result = ChannelResult()
    if not p2rank.available:
        result.status = "skipped"
        result.reason = "binario p2rank no disponible en PATH"
        result.warnings.append("canal pockets omitido: p2rank no está en PATH")
        result.seconds = time.perf_counter() - started
        return result
    selected = select_structures(structures, max_structures)
    if not selected:
        result.status = "skipped"
        result.reason = "no hay estructuras AFDB disponibles"
        result.warnings.append(
            f"canal pockets omitido: no hay *.pdb para {genome}")
        result.seconds = time.perf_counter() - started
        return result
    if not acc_map:
        result.status = "skipped"
        result.reason = "sin mapa accesión→protein_id"
        result.warnings.append(f"canal pockets omitido: {result.reason}")
        result.seconds = time.perf_counter() - started
        return result

    if max_structures is not None and len(structures) > max_structures:
        result.warnings.append(
            f"pockets: subconjunto declarado {len(selected)}/{len(structures)} "
            "estructuras AFDB (muestreo uniforme por accesión, "
            "--max-structures); el catálogo de bolsillos NO es completo")
    result.extra = {
        "structures_available": len(structures),
        "structures_selected": len(selected),
        "mapping_source": mapping_source,
        "max_structures": max_structures,
    }

    rows: list[dict[str, str]] = []
    unmapped: list[str] = []
    failed: list[str] = []
    used = 0
    for structure in selected:
        output_dir = work_dir / f"p2rank_{structure.stem}"
        output_dir.mkdir(parents=True, exist_ok=True)
        argv = _as_argv([
            p2rank.binary, "predict",
            "-f", structure.resolve(),
            "-o", output_dir.resolve(),
            "-threads", threads,
            "-visualizations", "0",
        ])
        result.commands.append(argv)
        try:
            proc = run_command(argv, timeout=P2RANK_TIMEOUT)
        except (OSError, subprocess.SubprocessError) as exc:
            failed.append(structure.stem)
            result.warnings.append(
                f"pockets: p2rank falló en {structure.stem}: {exc}")
            continue
        if proc.returncode != 0:
            failed.append(structure.stem)
            result.warnings.append(
                f"pockets: p2rank devolvió {proc.returncode} en "
                f"{structure.stem}")
            continue
        predictions = sorted(output_dir.glob("*_predictions.csv"))
        if len(predictions) != 1:
            failed.append(structure.stem)
            result.warnings.append(
                f"pockets: salida P2Rank inesperada para {structure.stem} "
                f"({len(predictions)} predictions.csv)")
            continue
        pockets = parse_p2rank_predictions(_read_text(predictions[0]))
        structure_rows, discard = _pocket_rows_for_structure(
            structure, pockets, acc_map, genome)
        if discard:
            unmapped.append(structure.stem)
            continue
        used += 1
        rows.extend(structure_rows)

    rows.sort(key=lambda row: (row["accession"],
                               int(row["pocket_rank"]) if row["pocket_rank"] else 0))
    result.rows = rows
    result.extra.update({
        "structures_used": used,
        "structures_failed": len(failed),
        "structures_unmapped": len(unmapped),
    })
    if unmapped:
        sample = ", ".join(sorted(unmapped)[:5])
        result.warnings.append(
            f"pockets: {len(unmapped)} estructura(s) sin mapping "
            f"accesión→protein_id y omitidas (p. ej. {sample})")
    if failed:
        result.warnings.append(
            f"pockets: {len(failed)} estructura(s) sin predicción P2Rank "
            f"(p. ej. {', '.join(sorted(failed)[:5])})")
    if used == 0:
        result.status = "failed"
        result.reason = "ninguna estructura produjo bolsillos atribuibles"
    elif failed or unmapped:
        result.status = "partial"
        result.reason = (f"{len(failed)} fallidas, {len(unmapped)} sin mapping, "
                         f"{used} usadas")
    else:
        result.status = "ok"
    result.seconds = time.perf_counter() - started
    return result


# ---------------------------------------------------------------------------
# Canal 4 (global): dominios esperados por Rhea desde referencias SwissProt
# ---------------------------------------------------------------------------
def normalize_rhea(value: Any) -> str:
    """``RHEA:12345``/``12345`` → ``RHEA:12345``; ``""`` si no hay número."""
    match = re.search(r"(\d+)", str(value or ""))
    return f"RHEA:{int(match.group(1))}" if match else ""


def _rhea_sort_key(rhea: str) -> tuple[int, str]:
    """Orden numérico de Rhea (``RHEA:9999`` antes que ``RHEA:10000``)."""
    match = re.fullmatch(r"RHEA:(\d+)", rhea or "")
    return (int(match.group(1)) if match else 10 ** 9, rhea)


def load_pathway_rheas(path: Path) -> tuple[set[str], bool]:
    """Rheas distintas de ``data/kegg/pathway_reactions.tsv`` (normalizadas)."""
    if not path.is_file():
        return set(), False
    rheas: set[str] = set()
    try:
        with path.open(encoding="utf-8-sig", errors="replace",
                       newline="") as fh:
            reader = csv.DictReader(fh, delimiter="\t")
            fields = {(name or "").strip().lower(): name
                      for name in (reader.fieldnames or [])}
            key = fields.get("rhea") or next(
                (original for low, original in fields.items()
                 if "rhea" in low), "")
            if not key:
                return set(), False
            for row in reader:
                rhea = normalize_rhea(row.get(key))
                if rhea:
                    rheas.add(rhea)
    except (OSError, csv.Error):
        return set(), False
    return rheas, True


def load_rhea2uniprot_refs(
        path: Path, wanted_rheas: Iterable[str],
) -> tuple[dict[str, tuple[str, ...]], bool]:
    """Rhea → accesiones SwissProt, restringido a ``wanted_rheas`` (streaming)."""
    if not path.is_file():
        return {}, False
    wanted = set(wanted_rheas)
    mapping: dict[str, set[str]] = {}
    try:
        with path.open(encoding="utf-8-sig", errors="replace",
                       newline="") as fh:
            reader = csv.DictReader(fh, delimiter="\t")
            fields = {(name or "").strip().lower(): name
                      for name in (reader.fieldnames or [])}
            rhea_key = fields.get("rhea_id") or fields.get("rhea")
            acc_key = (fields.get("id") or fields.get("uniprot")
                       or fields.get("accession"))
            if not rhea_key or not acc_key:
                return {}, False
            for row in reader:
                rhea = normalize_rhea(row.get(rhea_key))
                acc = (row.get(acc_key) or "").strip()
                if not rhea or rhea not in wanted or not acc:
                    continue
                mapping.setdefault(rhea, set()).add(acc)
    except (OSError, csv.Error):
        return {}, False
    return ({rhea: tuple(sorted(accessions))
             for rhea, accessions in sorted(mapping.items())}, True)


def fasta_accession(defline: str) -> str:
    """``sp|P00561|AK1H_ECOLI`` → ``P00561``; sin ``|``, el primer token."""
    token = (defline or "").strip().split(" ")[0] if (defline or "").strip() else ""
    if "|" in token:
        parts = token.split("|")
        if len(parts) >= 2 and parts[1].strip():
            return parts[1].strip()
    return token


def subset_reference_fasta(
        fasta_path: Path, wanted_accs: Iterable[str], out_path: Path,
) -> tuple[set[str], int]:
    """Escribe un FASTA con solo las accesiones pedidas, en streaming.

    Devuelve ``(accesiones_encontradas, nº de secuencias escritas)``. Los
    headers del subconjunto se reducen a ``>ACCESIÓN`` para que hmmsearch
    devuelva la accesión como *target name*.
    """
    wanted = set(wanted_accs)
    found: set[str] = set()
    written = 0
    current = ""
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with fasta_path.open(encoding="utf-8-sig", errors="replace") as fh, \
            out_path.open("w", encoding="utf-8", newline="\n") as out:
        for line in fh:
            if line.startswith(">"):
                accession = fasta_accession(line[1:])
                if accession and accession in wanted:
                    current = accession
                    found.add(accession)
                    written += 1
                    out.write(f">{accession}\n")
                else:
                    current = ""
            elif current:
                out.write(line if line.endswith("\n") else f"{line}\n")
    return found, written


def _domain_hit_from_fields(fields: Sequence[str], *, profile: str,
                            source: str,
                            evalue_max: float = DOMAIN_EVALUE_MAX) -> DomainHit | None:
    """Convierte una fila ``--domtblout`` en :class:`DomainHit` o ``None``."""
    if len(fields) < 22:
        return None
    full_evalue = _to_float(fields[6])
    i_evalue = _to_float(fields[12])
    if full_evalue is None or i_evalue is None:
        return None
    if min(full_evalue, i_evalue) > evalue_max:
        return None
    protein = fields[0].strip()
    domain = fields[3].strip()
    if not protein or not domain:
        return None
    return DomainHit(protein_id=protein, domain=domain,
                     evalue=min(full_evalue, i_evalue),
                     profile=profile, source=source)


def iter_domtblout_file(path: Path, *, profile: str, source: str,
                        evalue_max: float = DOMAIN_EVALUE_MAX):
    """Itera hits filtrados de un ``--domtblout`` sin cargarlo en memoria."""
    if not path.is_file():
        return
    try:
        with path.open(encoding="utf-8-sig", errors="replace") as fh:
            for line in fh:
                if not line.strip() or line.startswith("#"):
                    continue
                hit = _domain_hit_from_fields(line.split(), profile=profile,
                                              source=source,
                                              evalue_max=evalue_max)
                if hit is not None:
                    yield hit
    except OSError:
        return


def aggregate_expected_domains(
        wanted_rheas: Iterable[str],
        refs_by_rhea: Mapping[str, Sequence[str]],
        acc_domains: Mapping[str, Mapping[str, int]],
        panel_sources: Mapping[int, str],
        *,
        min_n_support: int = EXPECTED_MIN_N_SUPPORT,
        min_support_fraction: float = EXPECTED_MIN_SUPPORT_FRACTION,
) -> list[dict[str, str]]:
    """Agrega accesión→dominios en filas ``(rhea, domain)`` con soporte.

    ``refs_by_rhea`` debe contener solo accesiones de referencia **con
    secuencia**; ``support = n_support/n_refs``. Se conservan dominios con
    ``n_support >= min_n_support`` y ``support >= min_support_fraction``.
    El ``source`` es el panel donde primero apareció el dominio (orden fijo de
    :data:`HMM_PANELS`). Orden de salida: Rhea numérica asc, dominio asc.
    """
    rows: list[dict[str, str]] = []
    for rhea in sorted(set(wanted_rheas), key=_rhea_sort_key):
        refs = tuple(refs_by_rhea.get(rhea, ()))
        n_refs = len(refs)
        if n_refs == 0:
            continue
        support: dict[str, int] = {}
        panel_choice: dict[str, int] = {}
        for accession in refs:
            for domain, order in (acc_domains.get(accession) or {}).items():
                support[domain] = support.get(domain, 0) + 1
                if domain not in panel_choice or order < panel_choice[domain]:
                    panel_choice[domain] = order
        for domain in sorted(support):
            n_support = support[domain]
            if n_support < min_n_support:
                continue
            fraction = n_support / n_refs
            if fraction < min_support_fraction:
                continue
            rows.append({
                "rhea": rhea,
                "domain": domain,
                "n_refs": str(n_refs),
                "n_support": str(n_support),
                "support": f"{fraction:.4f}",
                "source": panel_sources.get(panel_choice.get(domain, -1), ""),
            })
    return rows


def collect_expected_domains(data_root: Path, hmmsearch: ToolInfo,
                             threads: int, work_dir: Path) -> ChannelResult:
    """Precalcula ``expected_domains.tsv`` (producto global, una sola vez).

    Restringe ``rhea2uniprot_sprot.tsv`` a las Rheas de rutas, escribe un
    subset FASTA de ``uniprot_sprot.fasta`` con solo las accesiones de
    referencia y corre una pasada de hmmsearch por panel de dominios.
    """
    started = time.perf_counter()
    result = ChannelResult()
    data_root = Path(data_root)

    def _skip(reason: str) -> ChannelResult:
        result.status = "skipped"
        result.reason = reason
        result.warnings.append(f"expected_domains omitido: {reason}")
        result.seconds = time.perf_counter() - started
        return result

    if not hmmsearch.available:
        return _skip("binario hmmsearch no disponible en PATH")
    pathways_path = data_root / PATHWAY_REACTIONS
    rheas, rheas_ok = load_pathway_rheas(pathways_path)
    if not rheas_ok:
        return _skip(f"no se pudo leer {_display_path(pathways_path)}")
    if not rheas:
        return _skip(f"sin Rheas en {_display_path(pathways_path)}")
    refs_path = data_root / RHEA2UNIPROT_SPROT
    refs, refs_ok = load_rhea2uniprot_refs(refs_path, rheas)
    if not refs_ok:
        return _skip(f"no se pudo leer {_display_path(refs_path)}")
    if not refs:
        return _skip("sin referencias UniProt-SwissProt para las Rheas de rutas")
    fasta_path = data_root / UNIPROT_SPROT_FASTA
    if not fasta_path.is_file():
        return _skip(f"falta {_display_path(fasta_path)}")
    wanted_accs = {acc for accessions in refs.values() for acc in accessions}
    subset_path = work_dir / "uniprot_sprot_refs.fasta"
    try:
        found, n_written = subset_reference_fasta(fasta_path, wanted_accs,
                                                  subset_path)
    except OSError as exc:
        return _skip(f"no se pudo leer {_display_path(fasta_path)}: {exc}")
    if not found:
        return _skip("ninguna accesión de referencia tiene secuencia en "
                     + _display_path(fasta_path))

    acc_domains: dict[str, dict[str, int]] = {}
    panels_used: list[str] = []
    panels_missing: list[str] = []
    attempted = 0
    succeeded = 0
    for order, (profile, relative_panel) in enumerate(HMM_PANELS):
        panel = data_root / relative_panel
        if not panel.is_file():
            panels_missing.append(profile)
            result.warnings.append(
                f"expected_domains: falta el panel {profile} "
                f"({_display_path(panel)}); se omite")
            continue
        attempted += 1
        domtbl = work_dir / f"expected_domtbl_{profile}.txt"
        argv = _as_argv([
            hmmsearch.binary, "--domtblout", domtbl, "--noali",
            "--cpu", threads, panel, subset_path,
        ])
        result.commands.append(argv)
        try:
            proc = run_command(argv, timeout=HMMSEARCH_TIMEOUT)
        except (OSError, subprocess.SubprocessError) as exc:
            result.warnings.append(
                f"expected_domains: hmmsearch falló para el panel "
                f"{profile}: {exc}")
            continue
        if proc.returncode != 0:
            result.warnings.append(
                f"expected_domains: hmmsearch devolvió {proc.returncode} "
                f"para el panel {profile}")
            continue
        if not domtbl.is_file():
            result.warnings.append(
                f"expected_domains: sin domtblout para el panel {profile}")
            continue
        succeeded += 1
        panels_used.append(profile)
        source = _display_path(panel)
        for hit in iter_domtblout_file(domtbl, profile=profile,
                                      source=source):
            current = acc_domains.setdefault(hit.protein_id, {})
            previous = current.get(hit.domain)
            if previous is None or order < previous:
                current[hit.domain] = order

    found_refs = {rhea: tuple(acc for acc in accessions if acc in found)
                  for rhea, accessions in refs.items()}
    panel_sources = {order: _display_path(data_root / relative_panel)
                     for order, (_profile, relative_panel)
                     in enumerate(HMM_PANELS)}
    result.rows = aggregate_expected_domains(rheas, found_refs, acc_domains,
                                             panel_sources)
    n_rheas_with_rows = len({row["rhea"] for row in result.rows})
    result.extra = {
        "criterion": EXPECTED_CRITERION,
        "n_rheas_wanted": len(rheas),
        "n_rheas_with_refs": sum(1 for accessions in found_refs.values()
                                 if accessions),
        "n_rheas_with_rows": n_rheas_with_rows,
        "n_rheas_without_rows": len(rheas) - n_rheas_with_rows,
        "n_refs_needed": len(wanted_accs),
        "n_refs_with_sequence": len(found),
        "n_refs_written": n_written,
        "panels_used": panels_used,
        "panels_missing": panels_missing,
    }
    if attempted == 0:
        result.status = "skipped"
        result.reason = "ningún panel HMM disponible"
    elif succeeded == 0:
        result.status = "failed"
        result.reason = "todos los paneles HMM fallaron"
    elif succeeded < attempted:
        result.status = "partial"
        result.reason = f"{attempted - succeeded} panel(es) fallaron"
    else:
        result.status = "ok"
    result.seconds = time.perf_counter() - started
    return result


def _channel_metadata(result: ChannelResult, *,
                      output: str | None = None) -> dict[str, Any]:
    """Resumen de canal apto para ``metadata.json``."""
    payload: dict[str, Any] = {
        "status": result.status,
        "rows": len(result.rows),
        "seconds": round(result.seconds, 3),
        "reason": result.reason,
        **result.extra,
    }
    if output is not None:
        payload["output"] = output
    return payload


def _skipped_expected_result(out_root: Path, reason: str,
                             status: str = "skipped") -> ChannelResult:
    """Resultado de un canal expected_domains omitido (conserva TSV previo)."""
    result = ChannelResult(status=status, reason=reason,
                           warnings=[f"canal expected_domains omitido: {reason}"])
    path = out_root / OUT_SUBDIR / EXPECTED_DOMAINS_FILENAME
    if path.is_file():
        result.warnings.append(
            "expected_domains: se conserva el expected_domains.tsv previo "
            "(no se regeneró en esta corrida)")
    return result


def compute_expected_domains(*, data_root: Path, out_root: Path,
                             hmmsearch: ToolInfo, threads: int,
                             ) -> tuple[Path | None, ChannelResult]:
    """Calcula una vez el producto global y lo escribe con tmp+rename."""
    master = out_root / OUT_SUBDIR
    work_dir = master / ".tmp_expected"
    if work_dir.exists():
        shutil.rmtree(work_dir, ignore_errors=True)
    work_dir.mkdir(parents=True, exist_ok=False)
    try:
        result = collect_expected_domains(data_root, hmmsearch, threads,
                                          work_dir)
    finally:
        shutil.rmtree(work_dir, ignore_errors=True)
    path = master / EXPECTED_DOMAINS_FILENAME
    if result.status in {"ok", "partial"}:
        _write_tsv_atomic(path, EXPECTED_DOMAINS_COLUMNS, result.rows)
        return path, result
    if path.is_file():
        message = ("expected_domains: se conserva el expected_domains.tsv "
                   "previo (no se regeneró en esta corrida)")
        if message not in result.warnings:
            result.warnings.append(message)
    return None, result


def plan_expected_domains(data_root: Path, hmmsearch: ToolInfo,
                          skip_expected: bool,
                          out_root: Path | None = None) -> dict[str, Any]:
    """Planifica el producto global sin escribir ni ejecutar (dry-run)."""
    data_root = Path(data_root)
    warnings: list[str] = []
    inputs = {
        "pathway_reactions": _display_path(data_root / PATHWAY_REACTIONS),
        "rhea2uniprot_sprot": _display_path(data_root / RHEA2UNIPROT_SPROT),
        "uniprot_sprot_fasta": _display_path(data_root / UNIPROT_SPROT_FASTA),
        "hmm_panels": [
            {"profile": profile, "source": _display_path(data_root / rel)}
            for profile, rel in HMM_PANELS
        ],
        "criterion": EXPECTED_CRITERION,
    }
    if skip_expected:
        warnings.append("--skip-expected-domains: el producto global no se "
                        "calcularía")
    else:
        if not hmmsearch.available:
            warnings.append("binario hmmsearch no disponible: el producto "
                            "global se saltaría")
        for relative, label in ((PATHWAY_REACTIONS, "pathway_reactions.tsv"),
                                (RHEA2UNIPROT_SPROT,
                                 "rhea2uniprot_sprot.tsv"),
                                (UNIPROT_SPROT_FASTA,
                                 "uniprot_sprot.fasta")):
            if not (data_root / relative).is_file():
                warnings.append(f"falta {label}: el producto global se saltaría")
    master = (Path(out_root) if out_root is not None
              else DEFAULT_OUT_ROOT) / OUT_SUBDIR
    output_path = master / EXPECTED_DOMAINS_FILENAME
    return {
        "status": "skipped" if skip_expected else "planned",
        "output": str(output_path),
        "outputs": [str(output_path)],
        "inputs": inputs,
        "warnings": warnings,
    }


def update_metadata_expected(metadata_path: Path, expected: ChannelResult,
                             expected_path: Path | None) -> bool:
    """Incorpora el producto global al ``metadata.json`` de un genoma."""
    if not metadata_path.is_file():
        return False
    try:
        metadata = json.loads(metadata_path.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return False
    if not isinstance(metadata, dict):
        return False
    counts = metadata.setdefault("counts", {})
    counts["expected_domains"] = len(expected.rows)
    channel_seconds = metadata.setdefault("channel_runtime_seconds", {})
    channel_seconds["expected_domains"] = round(expected.seconds, 3)
    channels = metadata.setdefault("channels", {})
    channels["expected_domains"] = _channel_metadata(
        expected,
        output=(_display_path(expected_path) if expected_path else None))
    warnings = metadata.setdefault("warnings", [])
    if not isinstance(warnings, list):
        warnings = []
        metadata["warnings"] = warnings
    seen = set(warnings)
    for warning in expected.warnings:
        if warning not in seen:
            warnings.append(warning)
            seen.add(warning)
    commands = metadata.setdefault("commands", [])
    if not isinstance(commands, list):
        commands = []
        metadata["commands"] = commands
    for command in expected.commands:
        if command not in commands:
            commands.append(command)
    _write_json_atomic(metadata_path, metadata)
    return True


# ---------------------------------------------------------------------------
# Planificación de una corrida (dry-run)
# ---------------------------------------------------------------------------
def validate_genome(genome: Any, data_root: Path) -> str:
    """Valida un identificador de genoma contra ``data/regulation/``.

    Rechaza traversal e identificadores vacíos y genomas sin datos. Lanza
    ``ValueError`` con mensaje en español.
    """
    if not isinstance(genome, str):
        raise ValueError("El genoma debe ser un identificador de texto.")
    gid = genome.strip()
    if not gid:
        raise ValueError("Identificador de genoma vacío.")
    if (".." in gid or "/" in gid or "\\" in gid
            or _GENOME_RE.match(gid) is None):
        raise ValueError(f"Nombre de genoma no válido: {genome!r}.")
    genome_dir = data_root / REGULATION / gid
    if not (genome_dir / "proteins.faa").is_file():
        available = sorted(
            path.name for path in (data_root / REGULATION).glob("*")
            if (path / "proteins.faa").is_file()) if (data_root / REGULATION).is_dir() else []
        hint = (f" Disponibles: {', '.join(available)}." if available else "")
        raise ValueError(
            f"Genoma sin datos en {_display_path(genome_dir)} "
            f"(falta proteins.faa).{hint}")
    return gid


def _metadata_inputs(data_root: Path, genome_dir: Path, structures: Sequence[Path],
                     selected: Sequence[Path], max_structures: int | None) -> dict[str, Any]:
    panels = []
    panels_missing = []
    for profile, relative_panel in HMM_PANELS:
        panel = data_root / relative_panel
        item = {"profile": profile, "source": _display_path(panel)}
        (panels if panel.is_file() else panels_missing).append(item)
    structures_dir = data_root / STRUCTURES_AFDB / genome_dir.name
    return {
        "data_root": _display_path(data_root),
        "proteome": _display_path(genome_dir / "proteins.faa"),
        "genes": (_display_path(genome_dir / "genes.tsv")
                  if (genome_dir / "genes.tsv").is_file() else None),
        "hmm_panels": panels,
        "hmm_panels_missing": panels_missing,
        "swissprot_db": (_display_path(data_root / SWISSPROT_DB)
                         if (data_root / SWISSPROT_DB).is_file() else None),
        "structures_dir": (_display_path(structures_dir)
                           if structures_dir.is_dir() else None),
        "structures_available": len(structures),
        "structures_selected": len(selected),
        "max_structures": max_structures,
    }


def plan_genome(genome: str, *, data_root: Path, out_root: Path,
                tools: Mapping[str, ToolInfo], skip_pockets: bool,
                max_structures: int | None) -> dict[str, Any]:
    """Planifica una corrida sin ejecutar comandos ni escribir ficheros."""
    genome_dir = data_root / REGULATION / genome
    structures = list_structures(data_root / STRUCTURES_AFDB / genome)
    selected = select_structures(structures, max_structures)
    out_genome = out_root / OUT_SUBDIR / genome
    warnings: list[str] = []
    for key in ("hmmsearch", "diamond_swissprot", "p2rank"):
        if not tools[key].available:
            warnings.append(f"binario {tools[key].name} no disponible (canal "
                            "correspondiente se saltaría)")
    if skip_pockets:
        warnings.append("--skip-pockets: el canal de bolsillos no se ejecutaría")
    if not (data_root / SWISSPROT_DB).is_file():
        warnings.append("falta data/db/swissprot.dmnd: homología se saltaría")
    filenames = ["domains.tsv", "diamond_swissprot.tsv"]
    if not skip_pockets:
        filenames.append("pockets.tsv")
    filenames.append("metadata.json")
    outputs = [str(out_genome / name) for name in filenames]
    return {
        "genome": genome,
        "inputs": _metadata_inputs(data_root, genome_dir, structures, selected,
                                   max_structures),
        "tools": {key: info.as_json() for key, info in tools.items()},
        "outputs": outputs,
        "warnings": warnings,
        "dry_run": True,
    }


# ---------------------------------------------------------------------------
# Corrida real de un genoma
# ---------------------------------------------------------------------------
def run_genome(genome: str, *, data_root: Path, out_root: Path, threads: int,
               tools: Mapping[str, ToolInfo], skip_pockets: bool,
               max_structures: int | None,
               expected: ChannelResult | None = None,
               expected_output: str | None = None) -> dict[str, Any]:
    """Precalcula los canales de un genoma y escribe TSV + metadata.json.

    ``expected`` es el producto global ya calculado una sola vez por corrida;
    se registra en el ``metadata.json`` de este genoma (conteo, tiempo, estado
    y avisos) sin recalcularlo.
    """
    started = time.perf_counter()
    genome_dir = data_root / REGULATION / genome
    out_genome = out_root / OUT_SUBDIR / genome
    out_genome.mkdir(parents=True, exist_ok=True)

    warnings: list[str] = []
    commands: list[list[str]] = []
    channels: dict[str, dict[str, Any]] = {}
    channel_seconds: dict[str, float] = {}
    counts: dict[str, int] = {"domains": 0, "diamond": 0, "pockets": 0,
                               "structures_used": 0, "expected_domains": 0}
    paths: dict[str, str | None] = {
        "domains": None, "diamond_swissprot": None, "pockets": None,
        "expected_domains": expected_output,
        "metadata": str(out_genome / "metadata.json"),
    }
    if expected is not None:
        # Producto global (una sola vez por corrida): se refleja aquí sin
        # recalcularlo, para que cada metadata.json declare sus counts/tiempo/
        # avisos/comandos.
        warnings.extend(expected.warnings)
        commands.extend(expected.commands)
        counts["expected_domains"] = len(expected.rows)
        channel_seconds["expected_domains"] = round(expected.seconds, 3)
        channels["expected_domains"] = _channel_metadata(
            expected, output=expected_output)

    gene_index = load_gene_index(genome_dir / "genes.tsv")
    warnings.extend(gene_index.warnings)
    structures = list_structures(data_root / STRUCTURES_AFDB / genome)
    selected = select_structures(structures, max_structures)

    def _warn_skipped(name: str, reason: str, filename: str) -> dict[str, Any]:
        """Avisa de un canal saltado y deja intacto un TSV previo si existe."""
        warnings.append(f"canal {name} omitido: {reason}")
        existing = out_genome / filename
        if existing.is_file():
            warnings.append(
                f"canal {name}: se conserva el {filename} previo (no se "
                "regeneró en esta corrida)")
        return {"status": "skipped", "rows": 0, "seconds": 0.0,
                "reason": reason}

    work_dir = out_genome / ".tmp_work"
    if work_dir.exists():
        shutil.rmtree(work_dir, ignore_errors=True)
    work_dir.mkdir(parents=True, exist_ok=False)
    try:

        # -- dominios HMM ---------------------------------------------------
        domain_result = collect_domains(
            data_root, genome_dir / "proteins.faa", gene_index,
            tools["hmmsearch"], threads, work_dir)
        warnings.extend(domain_result.warnings)
        commands.extend(domain_result.commands)
        channel_seconds["domains"] = round(domain_result.seconds, 3)
        if domain_result.status in {"ok", "partial"}:
            path = out_genome / "domains.tsv"
            _write_tsv_atomic(path, DOMAINS_COLUMNS, domain_result.rows)
            counts["domains"] = len(domain_result.rows)
            paths["domains"] = str(path)
            unmapped_genes = sum(1 for row in domain_result.rows
                                 if not row["gene_id"])
            if unmapped_genes:
                warnings.append(
                    f"domains: {unmapped_genes} fila(s) con gene_id vacío "
                    "(proteína sin fila en genes.tsv)")
            channels["domains"] = {
                "status": domain_result.status,
                "rows": len(domain_result.rows),
                "seconds": round(domain_result.seconds, 3),
                "reason": domain_result.reason,
                **domain_result.extra,
            }
        else:
            channels["domains"] = _warn_skipped(
                "domains", domain_result.reason, "domains.tsv")

        # -- homología DIAMOND ---------------------------------------------
        diamond_result = collect_diamond(
            data_root, genome_dir, tools["diamond_swissprot"], threads)
        warnings.extend(diamond_result.warnings)
        commands.extend(diamond_result.commands)
        channel_seconds["diamond_swissprot"] = round(diamond_result.seconds, 3)
        if diamond_result.status in {"ok", "partial"}:
            path = out_genome / "diamond_swissprot.tsv"
            _write_tsv_atomic(path, DIAMOND_COLUMNS, diamond_result.rows)
            counts["diamond"] = len(diamond_result.rows)
            paths["diamond_swissprot"] = str(path)
            channels["diamond_swissprot"] = {
                "status": diamond_result.status,
                "rows": len(diamond_result.rows),
                "seconds": round(diamond_result.seconds, 3),
                "reason": diamond_result.reason,
            }
        else:
            channels["diamond_swissprot"] = _warn_skipped(
                "diamond_swissprot", diamond_result.reason,
                "diamond_swissprot.tsv")

        # -- bolsillos P2Rank ----------------------------------------------
        pockets_skip_reason = ""
        if skip_pockets:
            pockets_skip_reason = "--skip-pockets solicitado"
        elif not tools["p2rank"].available:
            pockets_skip_reason = "binario p2rank no disponible en PATH"
        elif not selected:
            pockets_skip_reason = f"no hay estructuras AFDB para {genome}"
        if pockets_skip_reason:
            channels["pockets"] = _warn_skipped(
                "pockets", pockets_skip_reason, "pockets.tsv")
        else:
            acc_map, mapping_source, map_warnings = choose_acc_map(
                gene_index, diamond_result.rows, genome)
            warnings.extend(map_warnings)
            pockets_result = collect_pockets(
                genome, structures, acc_map, mapping_source,
                tools["p2rank"], threads, work_dir, max_structures)
            warnings.extend(pockets_result.warnings)
            commands.extend(pockets_result.commands)
            channel_seconds["pockets"] = round(pockets_result.seconds, 3)
            counts["structures_used"] = int(
                pockets_result.extra.get("structures_used", 0))
            if pockets_result.status in {"ok", "partial"}:
                path = out_genome / "pockets.tsv"
                _write_tsv_atomic(path, POCKETS_COLUMNS, pockets_result.rows)
                counts["pockets"] = len(pockets_result.rows)
                paths["pockets"] = str(path)
                channels["pockets"] = {
                    "status": pockets_result.status,
                    "rows": len(pockets_result.rows),
                    "seconds": round(pockets_result.seconds, 3),
                    "reason": pockets_result.reason,
                    **pockets_result.extra,
                }
            else:
                channels["pockets"] = _warn_skipped(
                    "pockets",
                    pockets_result.reason or "sin bolsillos atribuibles",
                    "pockets.tsv")

    finally:
        shutil.rmtree(work_dir, ignore_errors=True)

    runtime = round(time.perf_counter() - started, 3)
    metadata = {
        "genome": genome,
        "generated_at": datetime.now(timezone.utc).replace(
            microsecond=0).isoformat(),
        "generator": {"tool": TOOL_ID, "version": TOOL_VERSION},
        "tools": {key: info.as_json() for key, info in tools.items()},
        "inputs": _metadata_inputs(data_root, genome_dir, structures, selected,
                                   max_structures),
        "counts": counts,
        "runtime_seconds": runtime,
        "channel_runtime_seconds": channel_seconds,
        "channels": channels,
        "warnings": warnings,
        "commands": commands,
        "determinism": DETERMINISM_NOTE,
    }
    _write_json_atomic(out_genome / "metadata.json", metadata)

    return {
        "genome": genome,
        "counts": counts,
        "seconds": runtime,
        "channel_seconds": channel_seconds,
        "channels": channels,
        "warnings": warnings,
        "paths": paths,
        "metadata": metadata,
    }


# ---------------------------------------------------------------------------
# Orquestación de la corrida
# ---------------------------------------------------------------------------
def run(data_root: Path, out_root: Path, genomes: Sequence[str], *,
        threads: int = DEFAULT_THREADS, skip_pockets: bool = False,
        max_structures: int | None = None, dry_run: bool = False,
        quiet: bool = False,
        skip_expected_domains: bool = False) -> dict[str, Any]:
    """Precalcula la evidencia de ``genomes`` y devuelve el resumen.

    El producto global ``expected_domains.tsv`` se calcula **una sola vez por
    corrida** (no por genoma) y su resumen se incorpora al metadata de cada
    genoma procesado.
    """
    data_root = Path(data_root)
    out_root = Path(out_root)
    tools = detect_tools()
    expected_result: ChannelResult | None = None
    expected_path: Path | None = None
    if dry_run:
        expected_summary: dict[str, Any] = plan_expected_domains(
            data_root, tools["hmmsearch"], skip_expected_domains,
            out_root)
    elif skip_expected_domains:
        expected_result = _skipped_expected_result(
            out_root, "--skip-expected-domains solicitado")
        expected_summary = _channel_metadata(expected_result)
    else:
        expected_path, expected_result = compute_expected_domains(
            data_root=data_root, out_root=out_root,
            hmmsearch=tools["hmmsearch"], threads=threads)
        expected_summary = _channel_metadata(
            expected_result,
            output=(_display_path(expected_path) if expected_path else None))
    expected_output = (_display_path(expected_path) if expected_path else None)
    results: dict[str, Any] = {}
    for genome in genomes:
        if dry_run:
            results[genome] = plan_genome(
                genome, data_root=data_root, out_root=out_root, tools=tools,
                skip_pockets=skip_pockets, max_structures=max_structures)
        else:
            results[genome] = run_genome(
                genome, data_root=data_root, out_root=out_root, threads=threads,
                tools=tools, skip_pockets=skip_pockets,
                max_structures=max_structures, expected=expected_result,
                expected_output=expected_output)
    return {
        "tool": {"id": TOOL_ID, "version": TOOL_VERSION},
        "data_root": _display_path(data_root),
        "out_root": _display_path(out_root),
        "dry_run": bool(dry_run),
        "threads": threads,
        "skip_pockets": bool(skip_pockets),
        "max_structures": max_structures,
        "tools": {key: info.as_json() for key, info in tools.items()},
        "expected_domains": expected_summary,
        "genomes": results,
    }


def run_expected_only(data_root: Path, out_root: Path,
                      genomes: Sequence[str], *,
                      threads: int = DEFAULT_THREADS,
                      dry_run: bool = False) -> dict[str, Any]:
    """Recalcula solo el producto global y actualiza metadata existentes."""
    data_root = Path(data_root)
    out_root = Path(out_root)
    tools = detect_tools()
    if dry_run:
        return {
            "tool": {"id": TOOL_ID, "version": TOOL_VERSION},
            "dry_run": True,
            "threads": threads,
            "tools": {key: info.as_json() for key, info in tools.items()},
            "expected_domains": plan_expected_domains(
                data_root, tools["hmmsearch"], False, out_root),
            "genomes_updated": [],
        }
    expected_path, expected = compute_expected_domains(
        data_root=data_root, out_root=out_root,
        hmmsearch=tools["hmmsearch"], threads=threads)
    warnings = list(expected.warnings)
    updated: list[str] = []
    for genome in genomes:
        metadata_path = out_root / OUT_SUBDIR / genome / "metadata.json"
        if update_metadata_expected(metadata_path, expected, expected_path):
            updated.append(genome)
        else:
            warnings.append(
                f"{genome}: sin metadata.json previo en "
                f"{_display_path(metadata_path)}; el producto global no se "
                "registró en ese genoma")
    return {
        "tool": {"id": TOOL_ID, "version": TOOL_VERSION},
        "dry_run": False,
        "threads": threads,
        "tools": {key: info.as_json() for key, info in tools.items()},
        "expected_domains": _channel_metadata(
            expected,
            output=(_display_path(expected_path) if expected_path else None)),
        "genomes_updated": updated,
        "warnings": warnings,
    }


# ---------------------------------------------------------------------------
# Resumen legible
# ---------------------------------------------------------------------------
def format_summary(result: Mapping[str, Any]) -> str:
    """Resumen legible por stdout (tabla por genoma y canal)."""
    genomes = result.get("genomes") or {}
    dry_run = bool(result.get("dry_run"))
    lines: list[str] = []
    header = (f"{TOOL_ID} v{TOOL_VERSION} | "
              + ("dry-run (sin escrituras)" if dry_run else "corrida real"))
    lines.append(header)
    tools = result.get("tools") or {}
    lines.append("herramientas: " + ", ".join(
        f"{name}={info.get('version') or 'missing'}"
        for name, info in tools.items()))
    lines.append("")
    columns = ("genoma".ljust(14) + "domains".rjust(10)
               + "diamond".rjust(10) + "pockets".rjust(10)
               + "e_dom".rjust(8) + "struct".rjust(8) + "t(s)".rjust(10))
    lines.append(columns)
    lines.append("-" * len(columns))
    total_seconds = 0.0
    for genome, payload in genomes.items():
        counts = payload.get("counts") or {}
        seconds = float(payload.get("seconds") or 0.0)
        total_seconds += seconds
        lines.append(
            str(genome).ljust(14)
            + str(counts.get("domains", 0)).rjust(10)
            + str(counts.get("diamond", 0)).rjust(10)
            + str(counts.get("pockets", 0)).rjust(10)
            + str(counts.get("expected_domains", 0)).rjust(8)
            + str(counts.get("structures_used", 0)).rjust(8)
            + f"{seconds:.1f}".rjust(10))
    expected = result.get("expected_domains") or {}
    if dry_run:
        lines.append("")
        for genome, payload in genomes.items():
            lines.append(f"plan {genome}:")
            for path in payload.get("outputs") or ():
                lines.append(f"  -> {path}")
            warnings = list(payload.get("warnings") or ())
            lines.extend(f"  aviso: {warning}" for warning in warnings)
        lines.append("")
        lines.append("plan expected_domains (global, una vez por corrida):")
        lines.append(f"  estado: {expected.get('status', 'planned')}")
        for path in expected.get("outputs") or ():
            lines.append(f"  -> {path}")
        lines.extend(f"  aviso: {warning}"
                     for warning in expected.get("warnings") or ())
    else:
        lines.append("")
        for genome, payload in genomes.items():
            paths = payload.get("paths") or {}
            metadata_path = paths.get("metadata")
            output_dir = Path(metadata_path).parent if metadata_path else "?"
            lines.append(f"salida {genome}: {output_dir}")
            channel_seconds = payload.get("channel_seconds") or {}
            if channel_seconds:
                lines.append(
                    "  tiempos por canal: " + ", ".join(
                        f"{name}={value:.1f}s"
                        for name, value in channel_seconds.items()))
            warnings = list(payload.get("warnings") or ())
            lines.extend(f"  aviso: {warning}" for warning in warnings)
        lines.append("")
        lines.append("producto global expected_domains (una vez por corrida):")
        if expected:
            lines.append(
                f"  estado: {expected.get('status', '?')} | filas: "
                f"{expected.get('rows', 0)} | Rheas con filas: "
                f"{expected.get('n_rheas_with_rows', '?')}/"
                f"{expected.get('n_rheas_wanted', '?')} | "
                f"tiempo: {float(expected.get('seconds') or 0.0):.1f}s")
            if expected.get("output"):
                lines.append(f"  -> {expected['output']}")
            lines.extend(f"  aviso: {warning}"
                         for warning in expected.get("warnings") or ())
    lines.append("")
    lines.append(f"tiempo total (suma de genomas): {total_seconds:.1f}s")
    lines.append("nota: evidencia estática precalculada; no mide función in "
                 "vivo ni flujo metabólico.")
    return "\n".join(lines)


def format_expected_only_summary(result: Mapping[str, Any]) -> str:
    """Resumen legible de una corrida ``--only-expected-domains``."""
    expected = result.get("expected_domains") or {}
    lines: list[str] = [
        f"{TOOL_ID} v{TOOL_VERSION} | expected_domains (producto global)",
        f"estado: {expected.get('status', '?')} | filas: "
        f"{expected.get('rows', 0)} | Rheas con filas: "
        f"{expected.get('n_rheas_with_rows', '?')}/"
        f"{expected.get('n_rheas_wanted', '?')} | tiempo: "
        f"{float(expected.get('seconds') or 0.0):.1f}s",
    ]
    if expected.get("output"):
        lines.append(f"salida: {expected['output']}")
    updated = result.get("genomes_updated") or ()
    if updated:
        lines.append("metadata actualizado: " + ", ".join(updated))
    warnings = list(result.get("warnings") or ())
    warnings.extend(warning for warning in (expected.get("warnings") or ())
                    if warning not in warnings)
    lines.extend(f"aviso: {warning}" for warning in warnings)
    criterion = expected.get("criterion") or {}
    if criterion:
        lines.append(
            "criterio: n_support >= "
            f"{criterion.get('min_n_support', '?')} y support >= "
            f"{criterion.get('min_support_fraction', '?')} "
            f"(evalue <= {criterion.get('evalue_max', '?')})")
    return "\n".join(lines)


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------
def _build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="precompute_channel_evidence",
        description=("Precalcula evidencia por canal (dominios HMM, homología "
                     "DIAMOND SwissProt y bolsillos P2Rank) para "
                     "metabolic_completeness_audit, en "
                     "out/channel_evidence/<genoma>/, más el mapa global de "
                     "dominios esperados por Rhea en "
                     "out/channel_evidence/expected_domains.tsv."))
    parser.add_argument(
        "--genomes", nargs="+", default=list(GENOMES_DEFAULT), metavar="GENOMA",
        help="Genomas a precalcular (default: ecoli_k12 subtilis).")
    parser.add_argument(
        "--data-root", type=Path, default=DEFAULT_DATA_ROOT, metavar="DIR",
        help="Raíz de datos de entrada (default: data/ del proyecto).")
    parser.add_argument(
        "--out-root", type=Path, default=DEFAULT_OUT_ROOT, metavar="DIR",
        help=("Raíz de artefactos de salida (default: out/ del proyecto). Las "
              "tablas se escriben en <out-root>/channel_evidence/<genoma>/."))
    parser.add_argument(
        "--threads", type=int, default=DEFAULT_THREADS, metavar="N",
        help=f"Hilos para hmmsearch/diamond/p2rank (default: {DEFAULT_THREADS}).")
    parser.add_argument(
        "--skip-pockets", action="store_true",
        help="No ejecutar P2Rank (no escribe pockets.tsv).")
    parser.add_argument(
        "--max-structures", type=int, default=None, metavar="N",
        help=("Máximo de estructuras AFDB por genoma (subconjunto uniforme "
              "declarado en metadata.json/warnings). Sin tope por default."))
    parser.add_argument(
        "--skip-expected-domains", action="store_true",
        help=("No calcular el producto global expected_domains.tsv (se "
              "conserva el previo si existía)."))
    parser.add_argument(
        "--only-expected-domains", action="store_true",
        help=("Recalcular solo el producto global expected_domains.tsv y "
              "actualizar los metadata.json de los genomas indicados; no "
              "repite dominios/homología/bolsillos."))
    parser.add_argument(
        "--dry-run", action="store_true",
        help="Planifica y valida sin ejecutar herramientas ni escribir nada.")
    parser.add_argument(
        "--quiet", action="store_true", help="No imprime el resumen legible.")
    return parser


def main(argv: Sequence[str] | None = None) -> int:
    """Punto de entrada CLI; 0 si la corrida terminó (aunque haya avisos)."""
    args = _build_parser().parse_args(list(argv) if argv is not None else None)
    data_root = Path(args.data_root)
    out_root = Path(args.out_root)
    if args.threads < 1:
        print("Error: --threads debe ser >= 1.", file=sys.stderr)
        return 2
    if args.max_structures is not None and args.max_structures < 1:
        print("Error: --max-structures debe ser >= 1.", file=sys.stderr)
        return 2
    if args.only_expected_domains and args.skip_expected_domains:
        print("Error: --only-expected-domains y --skip-expected-domains son "
              "incompatibles.", file=sys.stderr)
        return 2
    if not data_root.is_dir():
        print(f"Error: no existe la raíz de datos {data_root}.", file=sys.stderr)
        return 2
    try:
        genomes = [validate_genome(genome, data_root)
                   for genome in args.genomes]
    except ValueError as exc:
        print(f"Error: {exc}", file=sys.stderr)
        return 2
    try:
        if args.only_expected_domains:
            result = run_expected_only(
                data_root, out_root, genomes, threads=args.threads,
                dry_run=args.dry_run)
            if not args.quiet:
                print(format_expected_only_summary(result))
            return 0
        result = run(
            data_root, out_root, genomes, threads=args.threads,
            skip_pockets=args.skip_pockets,
            max_structures=args.max_structures, dry_run=args.dry_run,
            quiet=args.quiet,
            skip_expected_domains=args.skip_expected_domains)
    except (OSError, ValueError) as exc:
        print(f"Error: {exc}", file=sys.stderr)
        return 2
    if not args.quiet:
        print(format_summary(result))
    return 0


if __name__ == "__main__":  # pragma: no cover
    raise SystemExit(main())
