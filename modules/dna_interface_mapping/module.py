"""Mapeo de cadenas proteicas de PDB con contactos de ADN a genes/TF.

El módulo une dos mundos que hasta ahora estaban separados:

* el **diccionario estructural** ``dna_interface_dictionary`` (contactos
  atómicos proteína–ADN, firma de interfaz y k-mer por cadena), y
* el **genoma** (proteoma, tabla de genes y candidatos a factor de
  transcripción).

La unidad de trabajo es la cadena proteica de un PDB. Para cada cadena se
extrae su secuencia de residuos ``ATOM``, se alinea contra ``proteins.faa``
con DIAMOND (o con un índice k-mer exacto si DIAMOND falla), se conserva el
mejor hit que cumpla identidad y cobertura, y se une con
``contacts.tsv`` por ``(pdb_id, protein_chain)`` para recuperar la firma de
interfaz y los k-mers.

La salida es deliberadamente conservadora:

* ``claim_level=structural_match``: hay una cadena PDB que coincide por
  secuencia con una proteína del genoma y esa cadena tiene contactos de ADN
  en el diccionario;
* **no** demuestra que la proteína una ese ADN *in vivo*, no mide afinidad,
  especificidad ni función, y no cierra ningún lazo regulador;
* solo se publica como TF si ``tf_candidates.tsv`` lo declara
  ``tf_candidate=yes`` o le asigna una ``tf_family`` no genérica. Si no hay
  fila de TF, la fila queda ``status=not_checked`` y con ``tf`` vacío: no se
  fuerza una etiqueta de TF.

El contrato de módulo (``MODULE``) y las funciones de este archivo son la
fuente de verdad. Ver ``README.md`` y ``docs/DNA_INTERFACE_MAPPING.md``.
"""
from __future__ import annotations

import argparse
import csv
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
import time
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass, field
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Iterable, Sequence

from modules.base import Module, ModuleResult, ModuleStatus, Option, RunContext
from modules.credits import credit

# ---------------------------------------------------------------------------
# Constantes públicas
# ---------------------------------------------------------------------------

MODULE_ID = "dna_interface_mapping"
VERSION = "0.1.0"

CLAIM_LEVEL = "structural_match"
STATUS_CANDIDATE = "candidate"
STATUS_NOT_CHECKED = "not_checked"
STATUSES = (STATUS_CANDIDATE, STATUS_NOT_CHECKED)

DEFAULT_GENOMES = ("ecoli_k12", "subtilis")

#: Orden exacto de columnas de ``tf_interface_map.tsv``.
FIELDS = [
    "genome", "tf", "protein_id", "gene", "pdb_id", "chain", "identity",
    "coverage", "pdb_organism", "interface_signature", "kmers", "n_contacts",
    "claim_level", "status",
]

#: Familias que no identifican un TF. Cualquier otro valor no vacío se acepta
#: como evidencia de familia TF (p. ej. ``sigma``, ``response_regulator``).
GENERIC_TF_FAMILIES = frozenset({
    "", "-", "na", "n/a", "none", "null", "other", "unknown", "generic",
    "no", "unclassified", "tf_like",
})

_YES = frozenset({"yes", "true", "1", "y", "si", "sí"})

#: Traducción de residuos PDB a una letra. Solo estos residuos cuentan como
#: proteína; ``DA/DC/DG/DT`` y demás quedan fuera. ``MSE``/``SEC``/``PYL`` se
#: incluyen si aparecen como ``ATOM`` (no se convierten desde ``HETATM``).
AA_3TO1 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
    "MSE": "M", "SEC": "U", "PYL": "O", "ASX": "B", "GLX": "Z",
    "UNK": "X",
}
AA_RESIDUES = frozenset(AA_3TO1)

_GENOME_RE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9._-]*$")
_KMER_RE = re.compile(r"^[A-Za-z*]+$")

#: Límites del benchmark y del contrato, repetidos en summary.json.
_BENCHMARK = {
    "level": "partial",
    "gold": False,
    "task": "mapeo secuencia PDB -> gen/TF; no es evaluación de unión",
    "metrics": [],
    "reason": "No hay gold de interfaz proteína-ADN ni de asignación TF-PDB "
              "en el repositorio; la referencia es parcial y heterogénea.",
}

_LIMITS = (
    "La identidad y la cobertura son de secuencia, no de estructura ni de función.",
    "Un contacto estructural no demuestra unión in vivo, afinidad ni especificidad.",
    "No se cierra ningún lazo regulador ni se asigna un gen diana al TF.",
    "pdb_organism es el metadato SOURCE del PDB, no una verificación del genoma mapeado.",
    "El mejor hit es el mejor que cumple los umbrales; no se prueban todos los homólogos.",
    "El fallback k-mer usa semillas exactas con extensión sin gaps: aproxima identidad.",
    "Las cadenas sin contactos en contacts.tsv no se publican.",
    "No se recomputan contactos ni distancias; se confía en el diccionario de entrada.",
)

# ---------------------------------------------------------------------------
# Estructuras de datos
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class ChainSequence:
    """Cadena proteica extraída de un PDB."""

    pdb_id: str
    file_stem: str
    chain: str
    sequence: str
    organism: str
    path: str

    @property
    def aliases(self) -> tuple[str, ...]:
        """Identificadores con los que ``contacts.tsv`` puede nombrar el PDB."""
        out: list[str] = []
        for value in (self.pdb_id, self.file_stem):
            value = (value or "").strip().upper()
            if value and value not in out:
                out.append(value)
        return tuple(out)


@dataclass(frozen=True)
class Hit:
    """Mejor alineamiento de una cadena contra un proteoma."""

    protein_id: str
    identity: float          # porcentaje 0–100
    coverage: float          # fracción 0–1 de la cadena consultada
    method: str
    bitscore: float = 0.0
    evalue: float = 0.0
    aligned_length: int = 0


@dataclass
class ContactAggregate:
    """Contactos/interface agregados para ``(pdb_id, protein_chain)``."""

    n_contacts: int = 0
    signatures: Counter = field(default_factory=Counter)
    kmers: set[str] = field(default_factory=set)

    def signature(self) -> str:
        if not self.signatures:
            return ""
        return self.signatures.most_common(1)[0][0]

    def signature_conflict(self) -> bool:
        return len(self.signatures) > 1


@dataclass
class KmerIndex:
    """Índice de k-mers exactos sobre un proteoma."""

    k: int
    proteins: tuple[tuple[str, str], ...]
    index: dict[str, list[tuple[int, int]]]


# ---------------------------------------------------------------------------
# Utilidades pequeñas
# ---------------------------------------------------------------------------


def _clean(value: Any) -> str:
    return " ".join(str(value or "").split()).strip()


def _lower(value: Any) -> str:
    return _clean(value).lower()


def _as_bool(value: Any) -> bool:
    return _lower(value) in _YES


def _to_float(value: Any, default: float = 0.0) -> float:
    try:
        return float(str(value).strip())
    except (TypeError, ValueError):
        return default


def _to_int(value: Any, default: int = 0) -> int:
    try:
        return int(float(str(value).strip()))
    except (TypeError, ValueError):
        return default


def _normalize_sequence(sequence: str) -> str:
    """Mayúsculas, sin espacios ni caracteres de parada."""
    return re.sub(r"[^A-Za-z]", "", (sequence or "").upper())


def _normalize_organism(value: str) -> str:
    return " ".join((value or "").replace(";", " ").split())


def _fmt(value: float) -> Any:
    """Número redondeado sin notación científica."""
    return round(float(value), 4)


# ---------------------------------------------------------------------------
# Lectura de PDB
# ---------------------------------------------------------------------------


def _header_id(line: str) -> str:
    """ID de ``HEADER`` en columnas 63–66 (0-based 62:66)."""
    value = line[62:66].strip() if len(line) >= 66 else ""
    if value and re.fullmatch(r"[0-9A-Za-z]+", value):
        return value.upper()
    return ""


def _source_organism(lines: Sequence[str]) -> str:
    """Primer ``ORGANISM_SCIENTIFIC`` del bloque ``SOURCE``."""
    text = " ".join(line[10:] for line in lines)
    match = re.search(r"ORGANISM_SCIENTIFIC\s*:\s*([^;]+)", text, re.I)
    if not match:
        return ""
    return _normalize_organism(match.group(1))


def _parse_pdb_worker(path: str) -> tuple[list[ChainSequence], str]:
    """Extrae cadenas proteicas del primer modelo de un PDB.

    Devuelve ``(cadenas, error)``. Un archivo ilegible no tumba la corrida.
    """
    p = Path(path)
    header_id = ""
    source_lines: list[str] = []
    residues: dict[str, dict[tuple[str, str], str]] = {}
    order: dict[str, list[tuple[str, str]]] = {}
    model_seen = False
    try:
        with p.open(encoding="utf-8", errors="replace") as fh:
            for line in fh:
                tag = line[:6]
                if line.startswith("HEADER"):
                    header_id = _header_id(line)
                    continue
                if line.startswith("SOURCE"):
                    # El bloque SOURCE precede a ATOM; se conserva para el
                    # organismo. No se guardan miles de líneas.
                    if len(source_lines) < 500:
                        source_lines.append(line.rstrip("\r\n"))
                    continue
                if line.startswith("MODEL"):
                    if model_seen:
                        break
                    model_seen = True
                    continue
                if line.startswith("ENDMDL"):
                    break
                if tag != "ATOM  ":
                    continue
                resname = line[17:20].strip().upper()
                aa = AA_3TO1.get(resname)
                if aa is None:
                    continue
                chain = line[21:22].strip()
                resseq = line[22:26].strip()
                icode = line[26:27].strip()
                key = (resseq, icode)
                chain_residues = residues.get(chain)
                if chain_residues is None:
                    chain_residues = residues[chain] = {}
                    order[chain] = []
                if key in chain_residues:
                    # alternate location / segundo átomo del mismo residuo
                    continue
                chain_residues[key] = aa
                order[chain].append(key)
    except OSError as exc:
        return [], f"{p.name}: {exc}"

    organism = _source_organism(source_lines)
    pdb_id = header_id or p.stem.upper()
    stem = p.stem.upper()
    chains: list[ChainSequence] = []
    for chain, keys in order.items():
        sequence = "".join(residues[chain][key] for key in keys)
        if not sequence:
            continue
        chains.append(ChainSequence(
            pdb_id=pdb_id, file_stem=stem, chain=chain,
            sequence=sequence, organism=organism, path=str(p),
        ))
    return chains, ""


def parse_pdb_protein_chains(path: str | os.PathLike[str]
                             ) -> tuple[list[ChainSequence], str]:
    """API pública de parseo de un PDB."""
    return _parse_pdb_worker(str(path))


def parse_pdb_files(paths: Sequence[Path], *, workers: int = 0,
                    log: Any = None) -> tuple[list[ChainSequence], dict[str, Any]]:
    """Parsea PDB en paralelo; cae a secuencial si el pool falla."""
    stats: dict[str, Any] = {
        "files": len(paths), "parsed": 0, "failed": 0,
        "chains": 0, "errors": [], "workers": 1,
    }
    if not paths:
        return [], stats
    if workers <= 0:
        workers = min(8, os.cpu_count() or 1)
    workers = max(1, min(int(workers), len(paths)))
    results: list[tuple[list[ChainSequence], str]] = []

    def _consume(pairs: Iterable[tuple[list[ChainSequence], str]]) -> None:
        for chains, error in pairs:
            if error:
                stats["failed"] += 1
                if len(stats["errors"]) < 50:
                    stats["errors"].append(error)
            else:
                stats["parsed"] += 1
            results.extend(chains)

    if workers > 1:
        try:
            with ProcessPoolExecutor(max_workers=workers) as pool:
                _consume(pool.map(_parse_pdb_worker, [str(p) for p in paths],
                                  chunksize=4))
            stats["workers"] = workers
        except Exception as exc:  # noqa: BLE001 - fallback deliberado
            stats["pool_error"] = str(exc)
            results.clear()
            stats["parsed"] = stats["failed"] = 0
            stats["errors"].clear()
            if log:
                log(f"[{MODULE_ID}] pool de parseo falló ({exc}); "
                    f"se usa modo secuencial")
            _consume(_parse_pdb_worker(str(p)) for p in paths)
    else:
        _consume(_parse_pdb_worker(str(p)) for p in paths)

    stats["chains"] = len(results)
    return results, stats


# ---------------------------------------------------------------------------
# Lectura de FASTA y TSV
# ---------------------------------------------------------------------------


def read_fasta(path: str | os.PathLike[str]) -> dict[str, str]:
    """FASTA → {primer token de cabecera: secuencia}."""
    out: dict[str, str] = {}
    name = ""
    buf: list[str] = []
    with Path(path).open(encoding="utf-8", errors="replace") as fh:
        for line in fh:
            line = line.rstrip("\r\n")
            if line.startswith(">"):
                if name:
                    out[name] = _normalize_sequence("".join(buf))
                name = line[1:].split()[0] if line[1:].split() else ""
                buf = []
            elif name:
                buf.append(line.strip())
        if name:
            out[name] = _normalize_sequence("".join(buf))
    return {key: value for key, value in out.items() if value}


def read_tsv(path: str | os.PathLike[str]) -> list[dict[str, str]]:
    """TSV pequeño con ``csv.DictReader``; vacío si no existe."""
    p = Path(path)
    if not p.exists():
        return []
    with p.open(encoding="utf-8", errors="replace", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def load_proteome(path: str | os.PathLike[str]) -> dict[str, str]:
    """Proteoma del genoma, ordenado por ID para una corrida determinista."""
    proteome = read_fasta(path)
    return dict(sorted(proteome.items()))


def load_genes(path: str | os.PathLike[str]) -> dict[str, dict[str, str]]:
    """``genes.tsv`` indexado por ``gene_id`` y, si es único, por proteína."""
    rows = read_tsv(path)
    by_id: dict[str, dict[str, str]] = {}
    for row in rows:
        gene_id = _clean(row.get("gene_id") or row.get("protein_id"))
        if gene_id:
            by_id[gene_id] = row
    return by_id


def load_tf_candidates(path: str | os.PathLike[str]
                       ) -> tuple[dict[str, dict[str, str]],
                                  dict[str, dict[str, str]]]:
    """Devuelve índices ``(por protein_id, por gen único)``."""
    by_protein: dict[str, dict[str, str]] = {}
    by_gene: dict[str, dict[str, str]] = {}
    duplicated_genes: set[str] = set()
    for row in read_tsv(path):
        protein_id = _clean(row.get("protein_id") or row.get("gene_id"))
        if protein_id:
            by_protein[protein_id] = row
        gene = _clean(row.get("gene") or row.get("gene_name"))
        if gene:
            if gene in by_gene and by_gene[gene] is not row:
                duplicated_genes.add(gene)
            by_gene[gene] = row
    for gene in duplicated_genes:
        by_gene.pop(gene, None)
    return by_protein, by_gene


def classify_tf(tf_row: dict[str, str] | None) -> tuple[bool | None, str]:
    """Decide si una fila de ``tf_candidates.tsv`` permite publicar como TF.

    - ``True``: ``tf_candidate=yes`` o ``tf_family`` no genérica.
    - ``False``: fila presente que no cumple ninguna condición.
    - ``None``: no hay fila; el estado es ``not_checked`` y ``tf`` queda vacío.
    """
    if not tf_row:
        return None, "sin fila en tf_candidates.tsv"
    candidate = _as_bool(tf_row.get("tf_candidate"))
    family = _clean(tf_row.get("tf_family"))
    if candidate:
        return True, "tf_candidate=yes"
    if family and _lower(family) not in GENERIC_TF_FAMILIES:
        return True, f"tf_family={family}"
    return False, (f"tf_candidate={_clean(tf_row.get('tf_candidate')) or 'NA'}; "
                   f"tf_family={family or 'NA'} (genérica)")


def is_tf_row(tf_row: dict[str, str] | None) -> bool:
    """Atajo booleano de :func:`classify_tf` (``None`` → ``False``)."""
    return classify_tf(tf_row)[0] is True


# ---------------------------------------------------------------------------
# Alineamiento: DIAMOND y fallback k-mer exacto
# ---------------------------------------------------------------------------


def resolve_diamond(diamond_bin: str = "/usr/local/bin/diamond") -> str:
    """Ruta usable de DIAMOND, o ``""`` si no está disponible."""
    candidate = Path(diamond_bin)
    if candidate.is_file() and os.access(candidate, os.X_OK):
        return str(candidate)
    found = shutil.which(diamond_bin) or shutil.which("diamond")
    return found or ""


def diamond_version(diamond_bin: str = "/usr/local/bin/diamond") -> str:
    binary = resolve_diamond(diamond_bin)
    if not binary:
        return ""
    try:
        proc = subprocess.run([binary, "version"], capture_output=True,
                              text=True, timeout=30, check=False)
    except (OSError, subprocess.SubprocessError):
        return ""
    text = (proc.stdout or proc.stderr or "").strip().splitlines()
    return text[0].strip() if text else ""


def _write_query_fasta(chains: Sequence[ChainSequence], path: Path) -> None:
    with path.open("w", encoding="utf-8") as fh:
        for index, chain in enumerate(chains):
            fh.write(f">q{index}\n")
            seq = chain.sequence
            for start in range(0, len(seq), 60):
                fh.write(seq[start:start + 60] + "\n")


def align_diamond(
    chains: Sequence[ChainSequence],
    proteome_path: str | os.PathLike[str],
    *,
    diamond_bin: str = "/usr/local/bin/diamond",
    threads: int = 4,
    log: Any = None,
) -> tuple[dict[str, Hit], dict[str, Any]]:
    """Alinea cadenas contra el proteoma con DIAMOND ``blastp``.

    Devuelve ``{qid: Hit}`` con todos los hits (incluidos los que no pasan
    umbrales); el filtro se aplica después. En error, devuelve un dict vacío y
    metadatos con ``error`` para que el llamador decida el fallback.
    """
    binary = resolve_diamond(diamond_bin)
    meta: dict[str, Any] = {
        "mode": "diamond", "records": len(chains), "rows": 0,
        "diamond": binary, "error": "",
    }
    if not binary:
        meta["error"] = "DIAMOND no disponible"
        return {}, meta
    if not chains:
        return {}, meta
    proteome_path = Path(proteome_path).resolve()
    threads = max(1, int(threads or 1))
    try:
        with tempfile.TemporaryDirectory(prefix="dna_map_") as tmp:
            tmpdir = Path(tmp)
            query = tmpdir / "chains.faa"
            database = tmpdir / "proteome"
            out = tmpdir / "hits.tsv"
            _write_query_fasta(chains, query)
            makedb = subprocess.run(
                [binary, "makedb", "--in", str(proteome_path),
                 "--db", str(database), "--quiet"],
                capture_output=True, text=True, check=False, timeout=900,
            )
            if makedb.returncode != 0:
                meta["error"] = ("makedb: "
                                 + (makedb.stderr or makedb.stdout or "")
                                 .strip()[-500:])
                return {}, meta
            blast = subprocess.run(
                [binary, "blastp", "--query", str(query),
                 "--db", str(database), "--out", str(out),
                 "--outfmt", "6", "qseqid", "sseqid", "pident", "length",
                 "mismatch", "gapopen", "qstart", "qend", "sstart", "send",
                 "evalue", "bitscore", "qlen", "slen",
                 "--max-target-seqs", "5", "--evalue", "100",
                 "--masking", "0", "--threads", str(threads), "--quiet"],
                capture_output=True, text=True, check=False, timeout=3600,
            )
            if blast.returncode != 0:
                meta["error"] = ("blastp: "
                                 + (blast.stderr or blast.stdout or "")
                                 .strip()[-500:])
                return {}, meta
            if not out.exists():
                meta["error"] = "blastp no produjo salida"
                return {}, meta

            best: dict[str, tuple[float, float, float, Hit]] = {}
            rows = 0
            with out.open(encoding="utf-8", errors="replace") as fh:
                for line in fh:
                    parts = line.rstrip("\n").split("\t")
                    if len(parts) < 14:
                        continue
                    rows += 1
                    qseqid, sseqid = parts[0], parts[1]
                    pident = _to_float(parts[2])
                    qstart, qend = _to_int(parts[6]), _to_int(parts[7])
                    evalue = _to_float(parts[10])
                    bitscore = _to_float(parts[11])
                    qlen = _to_int(parts[12]) or 1
                    qcov = max(0.0, min(1.0, (qend - qstart + 1) / qlen))
                    hit = Hit(protein_id=sseqid, identity=pident,
                              coverage=qcov, method="diamond",
                              bitscore=bitscore, evalue=evalue,
                              aligned_length=max(0, qend - qstart + 1))
                    key = (hit.identity, hit.coverage, hit.bitscore)
                    previous = best.get(qseqid)
                    if previous is None or key > previous[:3]:
                        best[qseqid] = (*key, hit)
            meta["rows"] = rows
            meta["error"] = ""
            if log:
                log(f"[{MODULE_ID}] DIAMOND: {rows} filas para "
                    f"{len(chains)} cadenas")
            return {qid: value[3] for qid, value in best.items()}, meta
    except (OSError, subprocess.SubprocessError) as exc:
        meta["error"] = str(exc)
        return {}, meta


def build_kmer_index(proteome: dict[str, str], k: int = 5,
                     *, max_positions: int = 50000) -> KmerIndex:
    """Índice exacto k-mer → [(índice de proteína, posición)]."""
    k = max(2, int(k))
    proteins = tuple(proteome.items())
    index: dict[str, list[tuple[int, int]]] = defaultdict(list)
    for protein_index, (_pid, sequence) in enumerate(proteins):
        length = len(sequence)
        if length < k:
            continue
        for position in range(length - k + 1):
            kmer = sequence[position:position + k]
            if len(set(kmer)) < 2:  # baja complejidad: evita listas enormes
                continue
            bucket = index[kmer]
            if len(bucket) >= max_positions:
                continue
            bucket.append((protein_index, position))
    return KmerIndex(k=k, proteins=proteins, index=dict(index))


def align_sequence_kmer(sequence: str, proteome: dict[str, str],
                        *, k: int = 5,
                        index: KmerIndex | None = None,
                        max_candidates: int = 25) -> Hit | None:
    """Fallback: semillas k-mer exactas + extensión sin gaps.

    Para cada proteína se elige la diagonal con más semillas; sobre esa
    diagonal se calculan identidad y cobertura del tramo solapado. Es una
    aproximación explícita: no modela indels ni hace alineamiento global.
    """
    query = _normalize_sequence(sequence)
    if not query or not proteome:
        return None
    index = index or build_kmer_index(proteome, k)
    k = index.k
    length = len(query)
    if length < k:
        for protein_id, protein in index.proteins:
            if query in protein:
                return Hit(protein_id=protein_id, identity=100.0,
                           coverage=1.0, method="kmer_exact",
                           aligned_length=length)
        return None

    counts: dict[tuple[int, int], int] = defaultdict(int)
    for position in range(length - k + 1):
        for protein_index, subject_position in index.index.get(
                query[position:position + k], ()):
            counts[(protein_index, position - subject_position)] += 1
    if not counts:
        return None

    best_diagonal: dict[int, tuple[int, int]] = {}
    for (protein_index, diagonal), count in counts.items():
        current = best_diagonal.get(protein_index)
        if current is None or count > current[0]:
            best_diagonal[protein_index] = (count, diagonal)

    candidates = sorted(best_diagonal.items(),
                        key=lambda item: (-item[1][0], item[0]))[:max_candidates]
    best: tuple[tuple[float, float, int], Hit] | None = None
    for protein_index, (count, diagonal) in candidates:
        protein_id, protein = index.proteins[protein_index]
        query_start = max(0, -diagonal)
        subject_start = query_start + diagonal
        if subject_start < 0:
            continue
        query_end = min(length, len(protein) + diagonal)
        aligned = query_end - query_start
        if aligned <= 0 or subject_start >= len(protein):
            continue
        matches = sum(
            1 for offset in range(aligned)
            if query[query_start + offset] == protein[subject_start + offset]
        )
        identity = 100.0 * matches / aligned
        coverage = aligned / length
        hit = Hit(protein_id=protein_id, identity=identity,
                  coverage=coverage, method="kmer_exact",
                  aligned_length=aligned)
        key = (identity, coverage, count)
        if best is None or key > best[0]:
            best = (key, hit)
    return best[1] if best else None


def align_chains(
    chains: Sequence[ChainSequence],
    proteome: dict[str, str],
    proteome_path: str | os.PathLike[str],
    *,
    method: str = "auto",
    kmer: int = 5,
    threads: int = 4,
    diamond_bin: str = "/usr/local/bin/diamond",
    log: Any = None,
) -> tuple[dict[str, Hit], dict[str, Any]]:
    """Alinea todas las cadenas; ``auto`` intenta DIAMOND y cae a k-mer."""
    method = (method or "auto").lower()
    meta: dict[str, Any] = {"requested": method, "used": "", "diamond_error": "",
                            "n_hits": 0}
    hits: dict[str, Hit] = {}
    if method in {"auto", "diamond"}:
        hits, diamond_meta = align_diamond(
            chains, proteome_path, diamond_bin=diamond_bin,
            threads=threads, log=log,
        )
        meta["diamond"] = diamond_meta
        meta["diamond_error"] = diamond_meta.get("error", "")
        if not diamond_meta.get("error") and (hits or not chains):
            meta["used"] = "diamond"
            meta["n_hits"] = len(hits)
            return hits, meta
        if method == "diamond" and log:
            log(f"[{MODULE_ID}] DIAMOND falló; se usa fallback k-mer: "
                f"{meta['diamond_error']}")

    # Fallback exacto (o método forzado). Se construye un índice por proteoma.
    if log:
        log(f"[{MODULE_ID}] índice k-mer k={kmer} sobre "
            f"{len(proteome)} proteínas")
    index = build_kmer_index(proteome, kmer)
    hits = {}
    for position, chain in enumerate(chains):
        hit = align_sequence_kmer(chain.sequence, proteome, index=index)
        if hit is not None:
            hits[f"q{position}"] = hit
    meta["used"] = "kmer_exact"
    meta["n_hits"] = len(hits)
    return hits, meta


def passes_thresholds(hit: Hit, min_identity: float = 80.0,
                      min_coverage: float = 0.6) -> bool:
    """Umbrales inclusivos; identidad en % y cobertura en fracción."""
    return (float(hit.identity) + 1e-9 >= float(min_identity)
            and float(hit.coverage) + 1e-12 >= float(min_coverage))


# ---------------------------------------------------------------------------
# Unión con el diccionario de contactos
# ---------------------------------------------------------------------------


def aggregate_contacts(
    path: str | os.PathLike[str],
    wanted: set[tuple[str, str]],
    *,
    log: Any = None,
) -> tuple[dict[tuple[str, str], ContactAggregate], dict[str, Any]]:
    """Agrega ``contacts.tsv`` solo para las claves pedidas.

    ``wanted`` contiene ``(pdb_id, protein_chain)``. Se conserva la firma más
    frecuente por cadena y todos los k-mers válidos. La lectura es manual (no
    ``csv.DictReader``) porque la tabla expandida tiene millones de filas.
    """
    meta: dict[str, Any] = {"path": str(path), "present": Path(path).exists(),
                            "rows": 0, "matched_rows": 0, "error": ""}
    aggregates: dict[tuple[str, str], ContactAggregate] = {}
    if not wanted:
        return aggregates, meta
    p = Path(path)
    if not p.exists():
        meta["error"] = "contacts.tsv no existe"
        return aggregates, meta
    try:
        with p.open(encoding="utf-8", errors="replace") as fh:
            header_line = fh.readline().rstrip("\r\n")
            if not header_line:
                meta["error"] = "contacts.tsv vacío"
                return aggregates, meta
            header = header_line.split("\t")
            try:
                i_pdb = header.index("pdb_id")
                i_chain = header.index("protein_chain")
                i_signature = header.index("interface_signature")
                i_kmer = header.index("kmer")
                i_valid = header.index("kmer_valid")
            except ValueError as exc:
                meta["error"] = f"faltan columnas en contacts.tsv: {exc}"
                return aggregates, meta
            needed = max(i_pdb, i_chain, i_signature, i_kmer, i_valid)
            for line in fh:
                meta["rows"] += 1
                parts = line.rstrip("\r\n").split("\t")
                if len(parts) <= needed:
                    continue
                key = (parts[i_pdb].strip(), parts[i_chain].strip())
                if key not in wanted:
                    continue
                meta["matched_rows"] += 1
                aggregate = aggregates.get(key)
                if aggregate is None:
                    aggregate = aggregates[key] = ContactAggregate()
                aggregate.n_contacts += 1
                signature = parts[i_signature].strip()
                if signature:
                    aggregate.signatures[signature] += 1
                kmer = parts[i_kmer].strip()
                valid = _lower(parts[i_valid]) in {"true", "1", "yes"}
                if kmer and valid:
                    aggregate.kmers.add(kmer)
    except OSError as exc:
        meta["error"] = str(exc)
        return aggregates, meta
    if log:
        log(f"[{MODULE_ID}] contactos: {meta['matched_rows']} filas de "
            f"{meta['rows']} para {len(aggregates)} cadenas")
    return aggregates, meta


def read_interface_kmer_dictionary(
    path: str | os.PathLike[str],
) -> tuple[dict[tuple[str, str], int], dict[str, Any]]:
    """Lee el diccionario agregado y devuelve ``(firma, kmer) → frecuencia``.

    No es imprescindible para el mapeo; se usa para auditar que los k-mers de
    las cadenas existen en el diccionario global.
    """
    meta: dict[str, Any] = {"path": str(path), "present": Path(path).exists(),
                            "entries": 0, "chain_signature_entries": 0,
                            "error": ""}
    known: dict[tuple[str, str], int] = {}
    p = Path(path)
    if not p.exists():
        return known, meta
    try:
        with p.open(encoding="utf-8", errors="replace") as fh:
            header = fh.readline().rstrip("\r\n").split("\t")
            try:
                i_type = header.index("entry_type")
                i_signature = header.index("interface_signature")
                i_kmer = header.index("kmer")
            except ValueError as exc:
                meta["error"] = f"faltan columnas: {exc}"
                return known, meta
            needed = max(i_type, i_signature, i_kmer)
            for line in fh:
                parts = line.rstrip("\r\n").split("\t")
                if len(parts) <= needed:
                    continue
                meta["entries"] += 1
                if parts[i_type] != "chain_signature":
                    continue
                meta["chain_signature_entries"] += 1
                key = (parts[i_signature].strip(), parts[i_kmer].strip())
                known[key] = known.get(key, 0) + 1
    except OSError as exc:
        meta["error"] = str(exc)
    return known, meta


# ---------------------------------------------------------------------------
# Resolución de gen y TF
# ---------------------------------------------------------------------------


def resolve_gene(
    hit: Hit,
    genes: dict[str, dict[str, str]],
    tf_by_protein: dict[str, dict[str, str]],
    tf_by_gene: dict[str, dict[str, str]],
) -> tuple[str, dict[str, str] | None, dict[str, str] | None]:
    """Devuelve ``(símbolo de gen, fila de genes, fila de TF)``.

    El símbolo prefiere ``gene_name``; si no hay, ``locus_tag`` y, por último,
    el identificador de proteína. Un gen ausente de ``tf_candidates.tsv``
    devuelve fila TF ``None`` (no se inventa una familia).
    """
    gene_row = genes.get(hit.protein_id)
    tf_row = tf_by_protein.get(hit.protein_id)
    gene = ""
    if gene_row:
        gene = _clean(gene_row.get("gene_name") or gene_row.get("locus_tag")
                      or gene_row.get("gene_id"))
    if tf_row is None:
        tf_row = tf_by_gene.get(gene) if gene else None
    if not gene and tf_row:
        # Sin genes.tsv, la propia tabla de TF puede aportar el símbolo.
        gene = _clean(tf_row.get("gene") or tf_row.get("gene_name"))
    if not gene:
        gene = hit.protein_id
    return gene, gene_row, tf_row


# ---------------------------------------------------------------------------
# Configuración, descubrimiento y escritura
# ---------------------------------------------------------------------------


_OPTIONS = (
    Option("genomes", "Genomas", "text", "ecoli_k12,subtilis",
           help="Lista separada por comas; por defecto los dos genomas iniciales."),
    Option("min_identity", "Identidad mínima (%)", "float", 80.0,
           min=0.0, max=100.0, step=1.0),
    Option("min_coverage", "Cobertura mínima de la cadena", "float", 0.6,
           min=0.0, max=1.0, step=0.05),
    Option("alignment", "Alineamiento", "select", "auto",
           choices=("auto", "diamond", "kmer"),
           help="auto intenta DIAMOND y cae al índice k-mer exacto."),
    Option("kmer", "k del índice exacto", "int", 5, min=3, max=8,
           help="Solo se usa si DIAMOND falla o si alignment=kmer."),
    Option("min_chain_length", "Longitud mínima de cadena", "int", 10,
           min=3, max=100,
           help="Cadenas más cortas se omiten para evitar hits triviales."),
    Option("workers", "Procesos de parseo (0=auto)", "int", 0, min=0, max=32),
    Option("max_pdbs", "Máximo de PDB (0=todos)", "int", 0, min=0),
    Option("pdb_dir", "Directorio PDB", "text",
           "structures/pdb_contacts_expanded"),
    Option("contacts_tsv", "contacts.tsv", "text",
           "dna_interface_dictionary_expanded/contacts.tsv"),
    Option("diamond_bin", "Binario DIAMOND", "text",
           "/usr/local/bin/diamond"),
)


def _params(config: dict[str, Any] | None) -> dict[str, Any]:
    raw = config or {}
    return {
        option.key: option.clean(raw.get(option.key, option.default))
        for option in _OPTIONS
    }


def _selected_genomes(inputs: Any, params: dict[str, Any]) -> list[str]:
    if isinstance(inputs, str) and inputs.strip():
        raw: Any = inputs
    elif isinstance(inputs, (list, tuple)) and inputs:
        raw = list(inputs)
    elif isinstance(inputs, dict):
        raw = inputs.get("genomes") or inputs.get("genome") or ""
    else:
        raw = params.get("genomes") or ""
    if isinstance(raw, str):
        values = re.split(r"[,;\s]+", raw)
    else:
        values = [str(value) for value in raw]
    out: list[str] = []
    for value in values:
        value = value.strip()
        if value and value not in out:
            out.append(value)
    return out


def _valid_genome(genome: str) -> bool:
    return bool(genome) and genome not in {".", ".."} and bool(
        _GENOME_RE.match(genome)) and ".." not in genome


def discover_pdb_files(
    data_root: Path, pdb_dir: str = "structures/pdb_contacts_expanded",
    max_files: int = 0,
) -> tuple[list[Path], Path]:
    """Descubre PDB bajo ``data_root/pdb_dir`` (o ruta absoluta)."""
    root = Path(data_root)
    base = Path(pdb_dir)
    candidates = [base] if base.is_absolute() else [root / base]
    if not base.is_absolute():
        candidates.append(root / "structures" / "pdb_contacts_expanded")
        candidates.append(root / "pdb_contacts_expanded")
    chosen = next((path for path in candidates if path.is_dir()), candidates[0])
    files = sorted(chosen.glob("*.pdb")) if chosen.is_dir() else []
    if not files and chosen.is_dir():
        files = sorted(chosen.rglob("*.pdb"))
    if max_files and max_files > 0:
        files = files[:max_files]
    return files, chosen


def _contacts_path(root: Path, out_root: Path, value: str) -> Path:
    raw = Path(value)
    if raw.is_absolute():
        return raw
    for candidate in (out_root / raw, root / raw, root.parent / raw):
        if candidate.exists():
            return candidate
    return out_root / raw


def write_tsv(path: Path, fields: Sequence[str],
              rows: Iterable[dict[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(fields), delimiter="\t",
                                lineterminator="\n", extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow({key: row.get(key, "") for key in fields})


def _empty_summary(genome: str, params: dict[str, Any]) -> dict[str, Any]:
    return {
        "module": MODULE_ID,
        "version": VERSION,
        "genome": genome,
        "status": "no_data",
        "params": params,
        "counts": {},
        "benchmark": _BENCHMARK,
        "limits": list(_LIMITS),
        "warnings": [],
        "errors": [],
        "outputs": {},
    }


def _write_json(path: Path, payload: dict[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, ensure_ascii=False, indent=2,
                               sort_keys=True) + "\n", encoding="utf-8")


# ---------------------------------------------------------------------------
# Núcleo del mapeo
# ---------------------------------------------------------------------------


def _genome_paths(ctx: RunContext, genome: str) -> dict[str, Path]:
    regulation = Path(ctx.data_root) / "regulation" / genome
    tf_data = Path(ctx.data_root) / "tf_candidates" / genome / "tf_candidates.tsv"
    tf_alt = regulation / "tf_candidates.tsv"
    return {
        "proteome": regulation / "proteins.faa",
        "genes": regulation / "genes.tsv",
        "tf": tf_data if tf_data.exists() else tf_alt,
    }


def _map_genome_hits(
    genome: str,
    chains: Sequence[ChainSequence],
    paths: dict[str, Path],
    params: dict[str, Any],
    hits: dict[str, Hit],
    *,
    log: Any = None,
) -> tuple[list[dict[str, Any]], dict[str, int], list[str]]:
    """Aplica umbrales y compuerta TF. Devuelve registros intermedios."""
    genes = load_genes(paths["genes"])
    tf_by_protein, tf_by_gene = load_tf_candidates(paths["tf"])
    records: list[dict[str, Any]] = []
    counts = Counter()
    warnings: list[str] = []

    if not paths["tf"].exists():
        warnings.append(
            f"{genome}: falta tf_candidates.tsv; todas las filas mapeadas "
            f"quedarán status=not_checked y tf vacío."
        )
    if not paths["genes"].exists():
        warnings.append(f"{genome}: falta genes.tsv; se usa el protein_id como gen.")

    for position, chain in enumerate(chains):
        counts["chains_total"] += 1
        hit = hits.get(f"q{position}")
        if hit is None:
            counts["chains_without_hit"] += 1
            continue
        counts["chains_with_hit"] += 1
        if not passes_thresholds(hit, params["min_identity"],
                                 params["min_coverage"]):
            counts["below_threshold"] += 1
            continue
        counts["chains_passing"] += 1
        gene, _gene_row, tf_row = resolve_gene(hit, genes, tf_by_protein,
                                               tf_by_gene)
        verdict, reason = classify_tf(tf_row)
        if verdict is False:
            counts["excluded_non_tf"] += 1
            continue
        if verdict is None:
            counts["not_checked"] += 1
            status = STATUS_NOT_CHECKED
            tf_name = ""
        else:
            counts["tf_candidates"] += 1
            status = STATUS_CANDIDATE
            tf_name = gene or hit.protein_id
        records.append({
            "genome": genome,
            "tf": tf_name,
            "protein_id": hit.protein_id,
            "gene": gene or hit.protein_id,
            "identity": _fmt(hit.identity),
            "coverage": _fmt(hit.coverage),
            "chain": chain,
            "status": status,
            "tf_reason": reason,
            "alignment_method": hit.method,
            "bitscore": hit.bitscore,
            "evalue": hit.evalue,
        })
    return records, dict(counts), warnings


def _contact_for_chain(
    chain: ChainSequence,
    aggregates: dict[tuple[str, str], ContactAggregate],
) -> tuple[str, ContactAggregate] | tuple[None, None]:
    for alias in chain.aliases:
        aggregate = aggregates.get((alias, chain.chain))
        if aggregate is not None:
            return alias, aggregate
    return None, None


def _rows_for_genome(
    genome: str,
    records: Sequence[dict[str, Any]],
    aggregates: dict[tuple[str, str], ContactAggregate],
    known_kmers: dict[tuple[str, str], int],
) -> tuple[list[dict[str, str]], dict[str, int], list[str]]:
    rows: list[dict[str, str]] = []
    counts = Counter()
    warnings: list[str] = []
    for record in records:
        chain: ChainSequence = record["chain"]
        pdb_id, aggregate = _contact_for_chain(chain, aggregates)
        if aggregate is None:
            counts["without_contacts"] += 1
            continue
        signature = aggregate.signature()
        kmers = sorted(aggregate.kmers)
        if aggregate.signature_conflict():
            counts["signature_conflicts"] += 1
        if known_kmers and signature:
            unknown = [kmer for kmer in kmers
                       if (signature, kmer) not in known_kmers]
            if unknown:
                counts["kmers_unverified"] += 1
        rows.append({
            "genome": genome,
            "tf": record["tf"],
            "protein_id": record["protein_id"],
            "gene": record["gene"],
            "pdb_id": pdb_id or chain.pdb_id,
            "chain": chain.chain,
            "identity": record["identity"],
            "coverage": record["coverage"],
            "pdb_organism": chain.organism,
            "interface_signature": signature,
            "kmers": ";".join(kmers),
            "n_contacts": aggregate.n_contacts,
            "claim_level": CLAIM_LEVEL,
            "status": record["status"],
        })
    if counts["signature_conflicts"]:
        warnings.append(
            f"{genome}: {counts['signature_conflicts']} cadenas con más de una "
            f"interface_signature; se conservó la más frecuente."
        )
    if counts["kmers_unverified"]:
        warnings.append(
            f"{genome}: {counts['kmers_unverified']} cadenas con k-mers "
            f"ausentes del diccionario agregado."
        )
    rows.sort(key=lambda row: (row["pdb_id"], row["chain"], row["protein_id"]))
    return rows, dict(counts), warnings


def _summarize_genome(
    genome: str, params: dict[str, Any], counts: dict[str, int],
    *, method: dict[str, Any], paths: dict[str, Path],
    output: Path, summary_path: Path, warnings: Sequence[str],
    errors: Sequence[str], status: str,
) -> dict[str, Any]:
    return {
        "module": MODULE_ID,
        "version": VERSION,
        "generated": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "genome": genome,
        "status": status,
        "params": {
            "min_identity": params["min_identity"],
            "min_coverage": params["min_coverage"],
            "kmer": params["kmer"],
            "min_chain_length": params["min_chain_length"],
            "alignment_requested": params["alignment"],
            "alignment_used": method.get("used", ""),
        },
        "inputs": {
            "proteome": str(paths["proteome"]),
            "genes": str(paths["genes"]),
            "tf_candidates": str(paths["tf"]),
            "tf_candidates_present": paths["tf"].exists(),
        },
        "counts": counts,
        "benchmark": _BENCHMARK,
        "limits": list(_LIMITS),
        "warnings": list(warnings)[:50],
        "errors": list(errors)[:50],
        "outputs": {"tf_interface_map": str(output),
                    "summary": str(summary_path)},
    }


@credit("SRC:pdb", role="estructuras PDB locales")
def run_fn(ctx: RunContext, inputs: Any = None) -> ModuleResult:
    """Ejecuta el mapeo para uno o varios genomas y escribe las salidas."""
    started = time.time()
    data_root = Path(ctx.data_root)
    out_root = Path(ctx.out_root)
    out_dir = out_root / MODULE_ID
    params = _params(ctx.config)
    log = ctx.log if callable(ctx.log) else None
    genomes = _selected_genomes(inputs, params)
    warnings: list[str] = []
    errors: list[str] = []

    if not genomes:
        return ModuleResult(MODULE_ID, False,
                            error="No hay genomas seleccionados.")
    invalid = [genome for genome in genomes if not _valid_genome(genome)]
    if invalid:
        return ModuleResult(MODULE_ID, False,
                            error=f"Nombre de genoma inválido: {invalid}")
    genomes = [genome for genome in genomes if (
        data_root / "regulation" / genome / "proteins.faa").exists()]
    if not genomes:
        return ModuleResult(
            MODULE_ID, False,
            error="Ningún genoma tiene regulation/<genoma>/proteins.faa.")

    pdb_files, pdb_base = discover_pdb_files(
        data_root, params["pdb_dir"], int(params["max_pdbs"]))
    contacts_path = _contacts_path(data_root, out_root,
                                   params["contacts_tsv"])
    dictionary_path = contacts_path.parent / "interface_kmer_dictionary.tsv"
    if log:
        log(f"[{MODULE_ID}] {len(pdb_files)} PDB en {pdb_base}; "
            f"genomas={genomes}; identidad>={params['min_identity']}%; "
            f"cobertura>={params['min_coverage']}")

    # --- Sin PDB: salidas vacías explícitas, no un éxito silencioso.
    if not pdb_files:
        outputs: dict[str, Path] = {}
        per_genome: dict[str, Any] = {}
        for genome in genomes:
            genome_dir = out_dir / genome
            tsv = genome_dir / "tf_interface_map.tsv"
            summary_path = genome_dir / "summary.json"
            write_tsv(tsv, FIELDS, [])
            summary = _empty_summary(genome, params)
            summary["status"] = "no_data"
            summary["errors"] = [f"No hay PDB en {pdb_base}."]
            summary["outputs"] = {"tf_interface_map": str(tsv),
                                  "summary": str(summary_path)}
            _write_json(summary_path, summary)
            outputs[f"{genome}/tf_interface_map"] = tsv
            outputs[f"{genome}/summary"] = summary_path
            per_genome[genome] = summary
        root_summary = {
            "module": MODULE_ID, "version": VERSION,
            "generated": datetime.now(timezone.utc).isoformat(timespec="seconds"),
            "status": "no_data", "genomes": genomes, "params": params,
            "counts": {"pdb_files": 0, "rows": 0},
            "genomes_detail": per_genome,
            "benchmark": _BENCHMARK, "limits": list(_LIMITS),
            "warnings": warnings, "errors": [f"No hay PDB en {pdb_base}."],
            "outputs": {key: str(value) for key, value in outputs.items()},
        }
        _write_json(out_dir / "summary.json", root_summary)
        outputs["summary"] = out_dir / "summary.json"
        return ModuleResult(MODULE_ID, False,
                            elapsed=time.time() - started,
                            error=f"No se encontraron PDB en {pdb_base}.",
                            outputs=outputs, metrics=root_summary)

    # --- Cadenas proteicas de PDB.
    chains, parse_stats = parse_pdb_files(
        pdb_files, workers=int(params["workers"]), log=log)
    errors.extend(parse_stats.get("errors", []))
    chains = [chain for chain in chains
              if len(chain.sequence) >= int(params["min_chain_length"])]
    if log:
        log(f"[{MODULE_ID}] {len(chains)} cadenas proteicas "
            f"(>={params['min_chain_length']} aa) de "
            f"{parse_stats.get('parsed', 0)} PDB")
    if not chains:
        return ModuleResult(
            MODULE_ID, False, elapsed=time.time() - started,
            error="No se extrajo ninguna cadena proteica de los PDB.",
            metrics={"parse": parse_stats})

    # --- Alineamiento y compuerta TF por genoma.
    genome_paths: dict[str, dict[str, Path]] = {}
    genome_methods: dict[str, dict[str, Any]] = {}
    genome_records: dict[str, list[dict[str, Any]]] = {}
    genome_counts: dict[str, dict[str, int]] = {}
    genome_warnings: dict[str, list[str]] = {}
    wanted: set[tuple[str, str]] = set()

    for genome in genomes:
        paths = _genome_paths(ctx, genome)
        genome_paths[genome] = paths
        if not paths["proteome"].exists():
            errors.append(f"{genome}: falta {paths['proteome']}")
            genome_records[genome] = []
            genome_counts[genome] = {}
            genome_warnings[genome] = []
            continue
        proteome = load_proteome(paths["proteome"])
        if log:
            log(f"[{MODULE_ID}] alineando {len(chains)} cadenas contra "
                f"{len(proteome)} proteínas de {genome}")
        hits, method = align_chains(
            chains, proteome, paths["proteome"],
            method=params["alignment"], kmer=int(params["kmer"]),
            threads=min(8, os.cpu_count() or 1),
            diamond_bin=params["diamond_bin"], log=log,
        )
        genome_methods[genome] = method
        if method.get("diamond_error"):
            warnings.append(f"{genome}: DIAMOND falló; fallback k-mer exacto "
                            f"({method['diamond_error'][:200]}).")
        records, counts, gen_warnings = _map_genome_hits(
            genome, chains, paths, params, hits, log=log)
        genome_records[genome] = records
        genome_counts[genome] = counts
        genome_warnings[genome] = gen_warnings
        warnings.extend(gen_warnings)
        for record in records:
            chain: ChainSequence = record["chain"]
            for alias in chain.aliases:
                wanted.add((alias, chain.chain))
        if log:
            log(f"[{MODULE_ID}] {genome}: {counts.get('chains_passing', 0)} "
                f"cadenas pasan umbral; {counts.get('tf_candidates', 0)} TF; "
                f"{counts.get('not_checked', 0)} sin comprobar")

    # --- Contactos del diccionario, una sola pasada para todos los genomas.
    aggregates, contact_meta = aggregate_contacts(contacts_path, wanted,
                                                  log=log)
    if contact_meta.get("error"):
        errors.append(f"contacts.tsv: {contact_meta['error']}")
        warnings.append("Sin contacts.tsv no se puede unir firma/k-mer: "
                        "las filas quedan fuera.")
    known_kmers, dictionary_meta = read_interface_kmer_dictionary(
        dictionary_path)

    # --- Salidas por genoma.
    outputs: dict[str, Path] = {}
    per_genome: dict[str, Any] = {}
    total_rows = 0
    for genome in genomes:
        genome_dir = out_dir / genome
        tsv = genome_dir / "tf_interface_map.tsv"
        summary_path = genome_dir / "summary.json"
        records = genome_records.get(genome, [])
        rows, row_counts, row_warnings = _rows_for_genome(
            genome, records, aggregates, known_kmers)
        counts = dict(genome_counts.get(genome, {}))
        counts.update(row_counts)
        counts["rows"] = len(rows)
        counts["chains_total"] = counts.get("chains_total", len(chains))
        total_rows += len(rows)
        write_tsv(tsv, FIELDS, rows)
        status = "candidate" if rows else "no_data"
        summary = _summarize_genome(
            genome, params, counts, method=genome_methods.get(genome, {}),
            paths=genome_paths[genome], output=tsv, summary_path=summary_path,
            warnings=genome_warnings.get(genome, []) + row_warnings,
            errors=[], status=status,
        )
        summary["method"] = genome_methods.get(genome, {})
        _write_json(summary_path, summary)
        outputs[f"{genome}/tf_interface_map"] = tsv
        outputs[f"{genome}/summary"] = summary_path
        per_genome[genome] = summary

    root_summary = {
        "module": MODULE_ID,
        "version": VERSION,
        "generated": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "status": "candidate" if total_rows else "no_data",
        "genomes": genomes,
        "params": params,
        "counts": {
            "pdb_files_discovered": len(pdb_files),
            "pdb_files_parsed": parse_stats.get("parsed", 0),
            "pdb_files_failed": parse_stats.get("failed", 0),
            "chains": len(chains),
            "rows": total_rows,
            "genomes": len(genomes),
        },
        "parse": parse_stats,
        "contacts": contact_meta,
        "interface_kmer_dictionary": dictionary_meta,
        "genomes_detail": per_genome,
        "benchmark": _BENCHMARK,
        "limits": list(_LIMITS),
        "warnings": warnings[:50],
        "errors": errors[:50],
        "outputs": {key: str(value) for key, value in outputs.items()},
    }
    root_summary["outputs"]["summary"] = str(out_dir / "summary.json")
    _write_json(out_dir / "summary.json", root_summary)
    outputs["summary"] = out_dir / "summary.json"

    ok = total_rows > 0
    return ModuleResult(
        MODULE_ID, ok, elapsed=time.time() - started,
        outputs=outputs, metrics=root_summary, warnings=warnings[:50],
        error="" if ok else "No se generó ninguna fila TF–interfaz.",
    )


# ---------------------------------------------------------------------------
# Estado, autoprueba y contrato
# ---------------------------------------------------------------------------


def status_fn(data_root: Path) -> ModuleStatus:
    """Disponible si hay PDB y al menos un proteoma de genoma."""
    root = Path(data_root)
    pdb_dir = root / "structures" / "pdb_contacts_expanded"
    regulation = root / "regulation"
    detail: dict[str, Any] = {
        "data_root": str(root),
        "pdb_dir": str(pdb_dir),
        "pdb_files": 0,
        "genomes_with_proteome": 0,
    }
    if not root.exists():
        return ModuleStatus(False, ("No existe el directorio de datos.",), detail)
    try:
        detail["pdb_files"] = sum(1 for _ in pdb_dir.glob("*.pdb")) \
            if pdb_dir.is_dir() else 0
        if regulation.is_dir():
            detail["genomes_with_proteome"] = sum(
                1 for path in regulation.iterdir()
                if path.is_dir() and (path / "proteins.faa").exists()
            )
    except OSError as exc:
        return ModuleStatus(False, (f"No se pudo recorrer data/: {exc}",), detail)
    reasons: list[str] = []
    if detail["pdb_files"] == 0:
        reasons.append("No hay PDB en structures/pdb_contacts_expanded.")
    if detail["genomes_with_proteome"] == 0:
        reasons.append("No hay regulation/<genoma>/proteins.faa.")
    return ModuleStatus(not reasons, tuple(reasons), detail)


def selftest_fn() -> str:
    """Autoprueba rápida y sintética, sin red ni datos reales."""
    assert classify_tf({"tf_candidate": "yes", "tf_family": "other"})[0] is True
    assert classify_tf({"tf_candidate": "no", "tf_family": "sigma"})[0] is True
    assert classify_tf({"tf_candidate": "no", "tf_family": "other"})[0] is False
    assert classify_tf(None)[0] is None

    proteome = {"P1": "MKRISTTITTTITITTGNGAG", "P2": "WWWWWWWWWWWWWWWWWWWW"}
    hit = align_sequence_kmer("MKRISTTITTTI", proteome, k=3)
    assert hit is not None and hit.protein_id == "P1", hit
    assert hit.identity == 100.0 and hit.coverage >= 0.99, hit
    low = align_sequence_kmer("MKRISTAAAAAV", proteome, k=3)
    assert low is None or not passes_thresholds(low, 80.0, 0.6), low

    aggregate = ContactAggregate(n_contacts=3)
    aggregate.signatures["ARG:1|LYS:1"] += 3
    aggregate.kmers.update({"ACG", "CGT"})
    assert aggregate.signature() == "ARG:1|LYS:1"
    assert aggregate.signature_conflict() is False
    return "compuerta TF, k-mer exacto y agregado de interfaz OK"


MODULE = Module(
    id=MODULE_ID,
    name="Mapeo interfaz PDB → gen/TF",
    summary="Alinea cadenas proteicas de PDB con contactos de ADN contra el "
            "proteoma y las une al diccionario por firma/k-mer; solo publica "
            "TF cuando la tabla de candidatos lo respalda.",
    order=60,
    category="regulación",
    scope="catalog_species",
    modes=("species",),
    version=VERSION,
    # DIAMOND es opcional: hay fallback k-mer exacto.
    requires=(),
    experimental=True,
    consumes=("structures", "dna_interface_contacts", "proteins", "genes",
             "tf_candidates",),
    produces=("dna_interface_tf_map",),
    options=_OPTIONS,
    docs="modules/dna_interface_mapping/README.md",
    run_label="Mapear interfaces PDB a TF del genoma",
    deliverable="dna_interface_tf_map",
    input_kind="genome",
    run_fn=run_fn,
    selftest_fn=selftest_fn,
    status_fn=status_fn,
    estimate_fn=lambda cfg: (
        "~2–5 min para ~3.4k PDB; DIAMOND o índice k-mer en CPU, sin red"
    ),
)


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Mapea cadenas proteicas de PDB con contactos de ADN a "
                    "genes/TF del genoma.")
    parser.add_argument("--data-root", type=Path,
                        default=Path(__file__).resolve().parents[2] / "data")
    parser.add_argument("--out-root", type=Path,
                        default=Path(__file__).resolve().parents[2] / "out")
    parser.add_argument("--genomes", default="ecoli_k12,subtilis",
                        help="Lista separada por comas.")
    parser.add_argument("--min-identity", type=float, default=80.0)
    parser.add_argument("--min-coverage", type=float, default=0.6)
    parser.add_argument("--alignment", choices=("auto", "diamond", "kmer"),
                        default="auto")
    parser.add_argument("--kmer", type=int, default=5)
    parser.add_argument("--workers", type=int, default=0)
    parser.add_argument("--max-pdbs", type=int, default=0)
    parser.add_argument("--pdb-dir", default="structures/pdb_contacts_expanded")
    parser.add_argument("--contacts-tsv", default=(
        "dna_interface_dictionary_expanded/contacts.tsv"))
    parser.add_argument("--selftest", action="store_true")
    parser.add_argument("--json", action="store_true",
                        help="Imprime el summary raíz como JSON.")
    args = parser.parse_args(argv)

    if args.selftest:
        print(selftest_fn())
        return 0

    ctx = RunContext(
        data_root=args.data_root,
        out_root=args.out_root,
        config={
            "genomes": args.genomes,
            "min_identity": args.min_identity,
            "min_coverage": args.min_coverage,
            "alignment": args.alignment,
            "kmer": args.kmer,
            "workers": args.workers,
            "max_pdbs": args.max_pdbs,
            "pdb_dir": args.pdb_dir,
            "contacts_tsv": args.contacts_tsv,
        },
        # stderr para que --json sea JSON puro en stdout.
        log=lambda message: print(message, file=sys.stderr),
    )
    result = run_fn(ctx, None)
    if args.json:
        print(json.dumps(result.metrics, ensure_ascii=False, indent=2,
                         sort_keys=True))
    else:
        print(f"ok={result.ok} elapsed={result.elapsed:.1f}s "
              f"error={result.error or '—'}")
        for key, path in result.outputs.items():
            print(f"  {key}: {path}")
    return 0 if result.ok else 1


if __name__ == "__main__":
    sys.exit(main())
