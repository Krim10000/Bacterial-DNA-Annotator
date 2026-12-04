"""Elementos de ADN regulados por metal: Fur, Zur, NikR, MerR, CueR, ArsR,
DtxR/IdeR y FNR (redox/O2).

El módulo separa explícitamente dos cosas que no son equivalentes::

    bolsillo metálico en una proteína  ≠  sitio de ADN regulado por metal

``pocket_metals`` clasifica bolsillos de proteína. Este módulo busca
**candidatos de elementos de ADN** en ventanas aguas arriba de operones, con
PWMs que ya existen (RegulonDB GT o una tabla ``de_novo`` declarada). Nunca
inventa un motivo, un PWM ni un nombre de TF.

Contrato de evidencia
---------------------
- Todas las filas de sitio son ``claim_level=predicted_occupancy``.
- Nunca se emite ``ChIP``, ``unión demostrada`` ni ``metal unido demostrado``.
- ``metal`` solo se llena si una fuente lo declara: ``effector_consensus``,
  un ``effector`` metálico del regulón local o la referencia de familia
  (``profiles.py``). La referencia de familia no es una medición de este
  genoma.
- FNR se marca ``signal_type=redox`` y ``metal_required=no``; el centro Fe-S
  no convierte a FNR en un sensor metálico obligatorio.
- ``pocket_metals`` solo se usa como apoyo de efector; no cambia el estado de
  un sitio de ADN.

Estados
-------
``curated_motif``, ``de_novo_motif``, ``predicted_occupancy``, ``no_pwm``,
``no_evidence``, ``not_checked``.
"""
from __future__ import annotations

import csv
import gzip
import json
import math
import random
import re
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Iterable, Mapping, Sequence

from modules.base import Module, ModuleResult, ModuleStatus, Option, RunContext

from .profiles import (
    FAMILIES,
    FAMILY_BY_ID,
    FAMILY_ORDER,
    FamilyProfile,
    family_for_alias,
    family_for_product,
)
from modules.credits import credit

try:  # numpy es dependencia del núcleo; el módulo degrada a Python puro.
    import numpy as _np
except Exception:  # pragma: no cover - entorno mínimo
    _np = None

MODULE_ID = "metal_regulatory_elements"
VERSION = "1.0.0"

#: Estados posibles.
STATUSES: tuple[str, ...] = (
    "curated_motif", "de_novo_motif", "predicted_occupancy",
    "no_pwm", "no_evidence", "not_checked",
)
CANDIDATE_STATUSES = frozenset(
    {"curated_motif", "de_novo_motif", "predicted_occupancy"})

TFBS_COLUMNS: tuple[str, ...] = (
    "genome", "family", "tf", "tf_gene", "tf_protein_id", "tf_source",
    "motif_tf", "motif_source", "motif_status", "motif_consensus",
    "motif_width", "motif_n_sites", "motif_info_bits",
    "operon_id", "operon_label", "operon_genes", "contig", "operon_strand",
    "operon_start", "operon_end", "site_start", "site_end", "site_sequence",
    "site_strand", "orientation", "dist_to_tss", "score", "pvalue", "fdr",
    "rank", "promoter_box_overlap", "promoter_box", "promoter_box_distance",
    "signal", "signal_type", "metal", "metal_family", "metal_claimed_by",
    "metal_required", "status", "claim_level", "evidence",
)

EFFECTOR_COLUMNS: tuple[str, ...] = (
    "genome", "family", "tf", "tf_gene", "tf_protein_id", "tf_source",
    "tf_confidence", "present", "pwm_available", "motif_status",
    "motif_source", "motif_consensus", "motif_width", "n_sites",
    "n_operons_scanned", "best_pvalue", "best_fdr", "best_operon_id",
    "best_site", "best_site_strand", "best_site_start", "best_site_end",
    "signal", "signal_type", "metal", "metal_family", "metal_required",
    "metal_claimed_by", "metal_declared", "metal_conflict", "metal_reference",
    "effector_source", "effector_pmid", "effector_evidence", "regulon_targets",
    "pocket_metal_support", "pocket_metal_ions", "status", "claim_level",
    "evidence", "warnings",
)

#: Límites que se repiten en ``summary.json``.
LIMITS: tuple[str, ...] = (
    "Un hit de PWM es un candidato de ocupación: no es ChIP, no es footprint "
    "experimental y no demuestra unión de la proteína.",
    "No se descubre ningún motivo de novo. La única vía de_novo es una tabla "
    "externa declarada en la opción motif_table; si no existe, no_pwm.",
    "La señal metálica de familia (fe2+, zn2+, etc.) es una referencia "
    "bibliográfica de profiles.py; no es una medición de este genoma.",
    "FNR se trata como redox/O2 con centro Fe-S; metal_required=no y no se "
    "exige un ion metálico.",
    "pocket_metals solo apoya la existencia de un bolsillo metálico en la "
    "proteína; no es evidencia de un sitio de ADN.",
    "No hay gold universal de sitios de ADN regulados por metal: el benchmark "
    "es partial/no_gold y no se reporta F1 universal.",
)

_METAL_RE = re.compile(
    r"(?i)(?:\b(?:fe|zn|ni|hg|cu|ag|as|mn|co|cd|pb|au|mo|w|se)\b|"
    r"iron|ferric|ferrous|zinc|nickel|mercur|copper|silver|arsen|"
    r"manganese|cobalt|cadmium|lead)"
)
_METAL_KEY = {
    "fe": "fe", "fe2": "fe", "fe3": "fe", "feii": "fe", "feiii": "fe",
    "iron": "fe", "ferric": "fe", "ferrous": "fe",
    "zn": "zn", "zn2": "zn", "zinc": "zn",
    "ni": "ni", "ni2": "ni", "nickel": "ni",
    "hg": "hg", "hg2": "hg", "mercury": "hg", "mercuric": "hg",
    "cu": "cu", "cu1": "cu", "cu2": "cu", "cu(i)": "cu", "cu(ii)": "cu",
    "copper": "cu", "cuprous": "cu", "cupric": "cu",
    "ag": "ag", "ag1": "ag", "silver": "ag",
    "as": "as", "as3": "as", "as(iii)": "as", "asv": "as", "arsenic": "as",
    "arsenite": "as", "arsenate": "as",
    "mn": "mn", "mn2": "mn", "manganese": "mn",
    "co": "co", "co2": "co", "cobalt": "co",
    "cd": "cd", "cd2": "cd", "cadmium": "cd",
    "pb": "pb", "pb2": "pb", "lead": "pb",
}
_SIGMA_CHOICES = ("sigma70", "sigma54", "sigma28", "sigma32", "sigma38",
                  "sigma24", "none")
_COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


# ---------------------------------------------------------------------------
# Utilidades
# ---------------------------------------------------------------------------
def _text(value: Any) -> str:
    return str(value or "").strip()


def _norm(value: Any) -> str:
    return "".join(ch for ch in str(value or "").casefold() if ch.isalnum())


def _int(value: Any, default: int = 0) -> int:
    try:
        return int(float(str(value).strip()))
    except (TypeError, ValueError):
        return default


def _float(value: Any, default: float = 0.0) -> float:
    try:
        number = float(str(value).strip())
        return number if math.isfinite(number) else default
    except (TypeError, ValueError):
        return default


def _revcomp(seq: str) -> str:
    return str(seq or "").translate(_COMP)[::-1].upper()


def _read_tsv(path: Path) -> list[dict[str, str]]:
    if not path.exists() or not path.is_file():
        return []
    with path.open(encoding="utf-8-sig", errors="replace", newline="") as fh:
        return [row for row in csv.DictReader(fh, delimiter="\t")
                if any(_text(v) for v in row.values())]


def _write_tsv(path: Path, columns: Sequence[str],
               rows: Iterable[Mapping[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(columns), delimiter="\t",
                                lineterminator="\n", extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            clean = {}
            for column in columns:
                value = row.get(column, "")
                if isinstance(value, bool):
                    value = "yes" if value else "no"
                elif isinstance(value, (list, tuple, set)):
                    value = ";".join(str(v) for v in value)
                elif isinstance(value, dict):
                    value = json.dumps(value, ensure_ascii=False, sort_keys=True)
                elif isinstance(value, float):
                    value = f"{value:.6g}"
                text = str(value if value is not None else "")
                clean[column] = text.replace("\t", " ").replace("\n", " ")
            writer.writerow(clean)


def _bh_fdr(pvalues: Sequence[float]) -> list[float]:
    """Benjamini-Hochberg; q-valores en el orden de entrada."""
    m = len(pvalues)
    if m == 0:
        return []
    p = [min(1.0, max(0.0, float(x))) for x in pvalues]
    order = sorted(range(m), key=lambda i: (p[i], i))
    q = [1.0] * m
    prev = 1.0
    for rank in range(m - 1, -1, -1):
        index = order[rank]
        value = p[index] * m / (rank + 1)
        prev = min(prev, value)
        q[index] = min(1.0, prev)
    return q


def _empirical_p(score: float, sorted_null: Sequence[float]) -> float:
    n = len(sorted_null)
    if n == 0:
        return 1.0
    # Bisección: nº de nulos con score >= observado.
    lo, hi = 0, n
    while lo < hi:
        mid = (lo + hi) // 2
        if sorted_null[mid] < score:
            lo = mid + 1
        else:
            hi = mid
    return (1.0 + (n - lo)) / (n + 1.0)


def _metal_key(value: Any) -> str:
    text = _norm(value)
    if not text:
        return ""
    return _METAL_KEY.get(text, text)


def _metal_like(value: Any) -> bool:
    return bool(_METAL_RE.search(_text(value)))


def _interval_distance(a0: float, a1: float, b0: float, b1: float) -> float:
    """Distancia entre dos intervalos semiabiertos; 0 si se solapan."""
    if a1 <= b0:
        return b0 - a1
    if b1 <= a0:
        return a0 - b1
    return 0.0


# ---------------------------------------------------------------------------
# Secuencia del genoma
# ---------------------------------------------------------------------------
def _read_fasta(path: Path) -> dict[str, str]:
    opener = gzip.open if str(path).lower().endswith(".gz") else open
    out: dict[str, str] = {}
    name: str | None = None
    chunks: list[str] = []
    with opener(path, "rt", encoding="utf-8", errors="replace") as fh:
        for raw in fh:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name:
                    out[name] = "".join(chunks).upper()
                name = line[1:].split()[0] if line[1:].strip() else ""
                chunks = []
            elif name is not None:
                chunks.append("".join(ch for ch in line if ch.isalpha()))
    if name:
        out[name] = "".join(chunks).upper()
    return out


def _read_genbank(path: Path) -> dict[str, str]:
    opener = gzip.open if str(path).lower().endswith(".gz") else open
    out: dict[str, str] = {}
    name: str | None = None
    chunks: list[str] = []
    in_origin = False

    def flush() -> None:
        nonlocal name, chunks
        if name and chunks:
            out[name] = "".join(chunks).upper()
        name = None
        chunks = []

    with opener(path, "rt", encoding="utf-8", errors="replace") as fh:
        for raw in fh:
            line = raw.rstrip("\n")
            if line.startswith("LOCUS"):
                flush()
                parts = line.split()
                name = parts[1] if len(parts) > 1 else ""
                in_origin = False
            elif line.startswith("ORIGIN"):
                in_origin = True
            elif line.startswith("//"):
                flush()
                in_origin = False
            elif in_origin:
                chunks.append("".join(ch for ch in line if ch.isalpha()))
    flush()
    return out


def _load_sequence_file(path: Path) -> dict[str, str]:
    lower = path.name.lower()
    if lower.endswith((".gbff", ".gbff.gz", ".gbk", ".gbk.gz", ".gb")):
        return _read_genbank(path)
    return _read_fasta(path)


def _resolve_path(data_root: Path, raw: str) -> Path:
    path = Path(raw)
    if path.is_absolute():
        return path
    project_root = Path(__file__).resolve().parents[2]
    for base in (data_root, project_root, Path.cwd()):
        candidate = base / path
        if candidate.exists():
            return candidate
    return data_root / path


def _sequence_candidates(data_root: Path, genome: str) -> list[Path]:
    base = data_root / "regulation" / genome
    candidates: list[Path] = []

    for meta_name in ("genes_meta.json", "meta.json"):
        meta_path = base / meta_name
        if not meta_path.exists():
            continue
        try:
            meta = json.loads(meta_path.read_text(encoding="utf-8"))
        except (OSError, ValueError):
            meta = {}
        source = meta.get("seq_source") if isinstance(meta, dict) else None
        if isinstance(source, dict) and source.get("path"):
            candidates.append(_resolve_path(data_root,
                                            str(source["path"])))
        break

    groups: tuple[tuple[Path, tuple[str, ...]], ...] = (
        (data_root / "reference_genomes" / genome,
         (f"{genome}_genomic.fna.gz", f"{genome}_genomic.fna",
          "*.fna.gz", "*.fna", "*.gbff.gz", "*.gbff", "*.gbk.gz", "*.gbk")),
        (data_root / "annotations",
         (f"{genome}_genomic.fna.gz", f"{genome}_genomic.fna",
          f"{genome}_genomic.gbff.gz", f"{genome}_genomic.gbff",
          f"{genome}.gbff")),
        (base,
         ("genome.fna.gz", "genome.fna", "genome.fasta", "contigs.fna",
          "sequence.fna", "*.fna.gz", "*.fna")),
        (data_root / "raw",
         (f"{genome}_genomic.fna.gz", f"{genome}_genomic.fna")),
        (data_root / "genomes",
         (f"{genome}.fna.gz", f"{genome}.fna", f"{genome}.fasta")),
        (data_root,
         (f"{genome}.fna.gz", f"{genome}.fna", f"{genome}.fasta",
          f"{genome}.gbff", f"{genome}.gbk")),
    )
    for directory, patterns in groups:
        for pattern in patterns:
            if "*" in pattern:
                candidates.extend(sorted(directory.glob(pattern)))
            else:
                candidates.append(directory / pattern)
    seen: set[str] = set()
    unique: list[Path] = []
    for path in candidates:
        key = str(path)
        if key not in seen:
            seen.add(key)
            unique.append(path)
    return unique


def _load_genome_sequence(data_root: Path, genome: str) -> tuple[
        dict[str, str], dict[str, Any]]:
    tried: list[str] = []
    for path in _sequence_candidates(data_root, genome):
        tried.append(str(path))
        if not path.exists() or not path.is_file():
            continue
        try:
            seqs = _load_sequence_file(path)
        except OSError as exc:
            tried.append(f"error:{exc}")
            continue
        if seqs:
            kind = ("genbank" if path.name.lower().endswith(
                (".gbff", ".gbff.gz", ".gbk", ".gbk.gz", ".gb")) else "fasta")
            return seqs, {"present": True, "path": str(path), "kind": kind,
                          "contigs": len(seqs), "tried": tried}
    return {}, {"present": False, "path": "", "kind": "",
                "contigs": 0, "tried": tried}


# ---------------------------------------------------------------------------
# Operones y ventanas
# ---------------------------------------------------------------------------
def _strand(value: Any) -> int:
    text = _text(value)
    return -1 if text in {"-1", "-", "rev", "reverse", "- strand"} else 1


def _load_operons(data_root: Path, genome: str, max_operons: int,
                  warnings: list[str]) -> tuple[list[dict[str, Any]], dict]:
    base = data_root / "regulation" / genome

    def parse(rows: Sequence[dict[str, str]], source: str) -> list[dict[str, Any]]:
        parsed: list[dict[str, Any]] = []
        for index, row in enumerate(rows):
            contig = _text(row.get("contig"))
            start = _int(row.get("start"))
            end = _int(row.get("end"))
            if not contig or start <= 0 or end < start:
                continue
            if source == "genes.tsv":
                gene = (_text(row.get("gene_name"))
                        or _text(row.get("locus_tag")))
                operon_id = (f"{genome}:{contig}:{start}:"
                             f"{'+' if _strand(row.get('strand')) > 0 else '-'}")
                label = gene or _text(row.get("gene_id"))
                genes = _text(row.get("gene_id"))
                gene_names = gene
                n_genes = 1
            else:
                operon_id = _text(row.get("operon_id")) or (
                    f"{genome}:{contig}:{start}:"
                    f"{'+' if _strand(row.get('strand')) > 0 else '-'}")
                label = _text(row.get("label")) or _text(row.get("gene_names"))
                genes = _text(row.get("genes"))
                gene_names = _text(row.get("gene_names"))
                n_genes = _int(row.get("n_genes"), 1)
            parsed.append({
                "operon_id": operon_id,
                "label": label,
                "contig": contig,
                "start": start,
                "end": end,
                "strand": _strand(row.get("strand")),
                "genes": genes,
                "gene_names": gene_names,
                "n_genes": max(1, n_genes),
                "index": index,
            })
        return parsed

    rows = _read_tsv(base / "operons.tsv")
    source = "operons.tsv"
    operons = parse(rows, source)
    if not operons:
        gene_rows = _read_tsv(base / "genes.tsv")
        if gene_rows:
            if rows:
                warnings.append(
                    "operons.tsv no tiene filas válidas; se usan genes.tsv "
                    "como pseudo-operones de un gen.")
            else:
                warnings.append(
                    "Falta o está vacío operons.tsv; se usan genes.tsv como "
                    "pseudo-operones de un gen.")
            rows = gene_rows
            source = "genes.tsv"
            operons = parse(rows, source)
    if max_operons > 0:
        operons = operons[:max_operons]
    info = {"path": str(base / source), "source": source,
            "present": (base / source).exists(), "n_rows": len(rows),
            "n_used": len(operons)}
    return operons, info


def _load_operon_genes(data_root: Path, genome: str,
                       operons: Sequence[dict[str, Any]]) -> dict[str, str]:
    path = data_root / "regulation" / genome / "operon_genes.tsv"
    rows = _read_tsv(path)
    grouped: dict[str, list[tuple[int, str]]] = defaultdict(list)
    for row in rows:
        operon_id = _text(row.get("operon_id"))
        if not operon_id:
            continue
        name = (_text(row.get("gene_name")) or _text(row.get("gene_id")))
        if not name:
            continue
        grouped[operon_id].append((_int(row.get("position"), 0), name))
    mapping: dict[str, str] = {}
    for operon_id, items in grouped.items():
        ordered = [name for _pos, name in sorted(items, key=lambda x: x[0])]
        mapping[operon_id] = ",".join(dict.fromkeys(ordered))
    for operon in operons:
        operon_id = operon["operon_id"]
        if operon_id not in mapping:
            mapping[operon_id] = operon.get("gene_names", "")
    return mapping


def _build_windows(operons: Sequence[dict[str, Any]],
                   seqs: dict[str, str], upstream: int, downstream: int,
                   warnings: list[str]) -> list[dict[str, Any]]:
    if not seqs:
        return []
    single = next(iter(seqs)) if len(seqs) == 1 else ""
    windows: list[dict[str, Any]] = []
    missing = 0
    fallback = 0
    for operon in operons:
        contig = operon["contig"]
        seq = seqs.get(contig)
        if not seq and single:
            contig = single
            seq = seqs[single]
            operon = dict(operon, contig=contig)
            fallback += 1
        if not seq:
            missing += 1
            continue
        length = len(seq)
        if operon["strand"] > 0:
            anchor = operon["start"] - 1
            start0 = max(0, anchor - upstream)
            end0 = min(length, anchor + downstream)
        else:
            anchor = operon["end"]
            start0 = max(0, anchor - downstream)
            end0 = min(length, anchor + upstream)
        if end0 <= start0:
            missing += 1
            continue
        windows.append({
            "operon": dict(operon, contig=contig),
            "contig": contig,
            "seq": seq[start0:end0].upper(),
            "ws": start0,
            "we": end0,
            "tss": anchor,
        })
    if fallback:
        warnings.append(
            f"{fallback} operón(es) se mapearon al único contig {single!r} "
            "porque el nombre de contig no coincidía.")
    if missing:
        warnings.append(
            f"{missing} operón(es) sin contig/ventana; no se escanearon.")
    return windows


# ---------------------------------------------------------------------------
# PWMs
# ---------------------------------------------------------------------------
def _parse_pwm(row: Mapping[str, Any]) -> dict[str, Any] | None:
    tf = _text(row.get("tf") or row.get("name") or row.get("motif"))
    raw = row.get("pwm") or row.get("matrix")
    if not tf or not raw:
        return None
    try:
        matrix = json.loads(raw) if isinstance(raw, str) else raw
    except (TypeError, ValueError):
        return None
    if not isinstance(matrix, list) or not matrix:
        return None
    clean: list[list[float]] = []
    for values in matrix:
        if isinstance(values, dict):
            values = [values.get(base, 0.0) for base in "ACGT"]
        if not isinstance(values, (list, tuple)) or len(values) != 4:
            return None
        try:
            row_values = [float(v) for v in values]
        except (TypeError, ValueError):
            return None
        if not all(math.isfinite(v) for v in row_values):
            return None
        clean.append(row_values)
    width = _int(row.get("width"), len(clean))
    if width != len(clean):
        return None
    return {
        "tf": tf,
        "width": len(clean),
        "consensus": _text(row.get("consensus")),
        "n_sites": _int(row.get("n_sites"), 0),
        "info_bits": _float(row.get("info_bits"), 0.0),
        "matrix": clean,
        "matrix_rc": _rc_matrix(clean),
    }


def _rc_matrix(matrix: Sequence[Sequence[float]]) -> list[list[float]]:
    """Matriz para la hebra reversa: filas invertidas y bases complementadas.

    Con el orden A,C,G,T, complementar y reordenar equivale a invertir cada
    fila; las filas también se invierten.
    """
    return [list(reversed(row)) for row in reversed(matrix)]


def _load_pwms(path: Path, source: str,
               warnings: list[str]) -> tuple[dict[str, dict[str, Any]], dict]:
    pwms: dict[str, dict[str, Any]] = {}
    rows = _read_tsv(path)
    bad = 0
    for row in rows:
        record = _parse_pwm(row)
        if record is None:
            bad += 1
            continue
        record["source"] = source
        record["path"] = str(path)
        record["matrix_rc"] = _rc_matrix(record["matrix"])
        pwms[_norm(record["tf"])] = record
    if bad:
        warnings.append(f"{bad} PWM(s) inválidos en {path}; se ignoran.")
    info = {"path": str(path), "present": path.exists(), "n_rows": len(rows),
            "n_pwms": len(pwms), "n_invalid": bad, "source": source}
    return pwms, info


def _load_promoter_pwms(path: Path, warnings: list[str]) -> tuple[
        dict[tuple[str, str], dict[str, Any]], dict]:
    pwms: dict[tuple[str, str], dict[str, Any]] = {}
    rows = _read_tsv(path)
    bad = 0
    for row in rows:
        sigma = _text(row.get("sigma"))
        box = _text(row.get("box"))
        if not sigma or not box:
            bad += 1
            continue
        record = _parse_pwm({"tf": f"{sigma}:{box}",
                             "pwm": row.get("pwm"),
                             "width": row.get("width"),
                             "consensus": row.get("consensus")})
        if record is None:
            bad += 1
            continue
        record["sigma"] = sigma
        record["box"] = box
        pwms[(sigma, box)] = record
    if bad:
        warnings.append(f"{bad} PWM(s) de promotor inválidos en {path}.")
    info = {"path": str(path), "present": path.exists(), "n_rows": len(rows),
            "n_pwms": len(pwms), "n_invalid": bad}
    return pwms, info


def _pwm_np(pwm: Mapping[str, Any], reverse: bool = False):
    if _np is None:  # pragma: no cover
        return None
    key = "_np_rc" if reverse else "_np_fwd"
    cached = pwm.get(key)
    if cached is not None:
        return cached
    matrix = _np.asarray(pwm["matrix_rc"] if reverse else pwm["matrix"],
                         dtype=_np.float32)
    padded = _np.full((matrix.shape[0], 5), -1e9, dtype=_np.float32)
    padded[:, :4] = matrix
    pwm[key] = padded  # type: ignore[index]
    return padded


def _encode_windows_np(sequences: Sequence[str]):
    length = max((len(s) for s in sequences), default=0)
    codes = _np.full((len(sequences), length), 4, dtype=_np.int8)
    table = {base: index for index, base in enumerate("ACGT")}
    for row, seq in enumerate(sequences):
        for column, base in enumerate(seq):
            codes[row, column] = table.get(base, 4)
    return codes


def _score_positions_np(codes, padded):
    width = padded.shape[0]
    if codes.shape[1] < width:
        return _np.zeros((codes.shape[0], 0), dtype=_np.float32)
    view = _np.lib.stride_tricks.sliding_window_view(codes, width, axis=1)
    out = _np.empty((codes.shape[0], codes.shape[1] - width + 1),
                    dtype=_np.float32)
    index = _np.arange(width, dtype=_np.int64)
    for start in range(0, codes.shape[0], 256):
        block = view[start:start + 256]
        out[start:start + block.shape[0]] = padded[index, block].sum(axis=2)
    return out


def _best_sites_np(codes, pwm: Mapping[str, Any]):
    forward = _score_positions_np(codes, _pwm_np(pwm, False))
    reverse = _score_positions_np(codes, _pwm_np(pwm, True))
    n = codes.shape[0]
    if forward.size == 0:
        return (_np.full(n, -_np.inf, dtype=_np.float32),
                _np.zeros(n, dtype=int), _np.array([""] * n, dtype=object))
    rows = _np.arange(n)
    jf = forward.argmax(axis=1)
    jr = reverse.argmax(axis=1)
    sf = forward[rows, jf]
    sr = reverse[rows, jr]
    use_rev = sr > sf
    scores = _np.where(use_rev, sr, sf)
    positions = _np.where(use_rev, jr, jf).astype(int)
    strands = _np.where(use_rev, "-", "+")
    return scores, positions, strands


def _score_at(seq: str, position: int,
              matrix: Sequence[Sequence[float]]) -> float | None:
    score = 0.0
    for offset, row in enumerate(matrix):
        base = seq[position + offset]
        index = "ACGT".find(base)
        if index < 0:
            return None
        score += row[index]
    return score


def _best_sites_py(sequences: Sequence[str], pwm: Mapping[str, Any]):
    out: list[tuple[float, int, str]] = []
    width = int(pwm["width"])
    forward = pwm["matrix"]
    reverse = pwm["matrix_rc"]
    for seq in sequences:
        best = (-math.inf, 0, "")
        if len(seq) >= width:
            for strand, matrix in (("+", forward), ("-", reverse)):
                for position in range(0, len(seq) - width + 1):
                    score = _score_at(seq, position, matrix)
                    if score is not None and score > best[0]:
                        best = (score, position, strand)
        out.append(best)
    return out


def _shuffle(seq: str, rng: random.Random) -> str:
    chars = list(seq)
    rng.shuffle(chars)
    return "".join(chars)


def _null_scores(pool: Sequence[str], pwm: Mapping[str, Any],
                 null_windows: int, rng: random.Random) -> list[float]:
    width = int(pwm["width"])
    usable = [seq for seq in pool if len(seq) >= width]
    if not usable or null_windows <= 0:
        return []
    shuffled = [_shuffle(usable[rng.randrange(len(usable))], rng)
                for _ in range(null_windows)]
    if _np is not None:
        codes = _encode_windows_np(shuffled)
        scores, _positions, _strands = _best_sites_np(codes, pwm)
        values = [float(x) for x in scores if math.isfinite(float(x))]
    else:  # pragma: no cover - entorno sin numpy
        values = [score for score, _pos, _strand
                  in _best_sites_py(shuffled, pwm)
                  if math.isfinite(score)]
    values.sort()
    return values


# ---------------------------------------------------------------------------
# Inventario de TF
# ---------------------------------------------------------------------------
def _candidate_flag(row: Mapping[str, Any]) -> bool:
    flag = _text(row.get("tf_candidate")).casefold()
    status = _text(row.get("status")).casefold()
    return flag in {"yes", "true", "1", "si", "sí"} or status == "candidate"


def _add_tf(entries: dict[str, dict[str, Any]], gene: str, *,
            source: str, protein_id: str = "", product: str = "",
            confidence: str = "", candidate: bool = False) -> None:
    gene = _text(gene)
    if not gene:
        return
    key = _norm(gene)
    if not key:
        return
    record = entries.setdefault(key, {
        "key": key, "gene": gene, "protein_id": "", "product": "",
        "sources": set(), "confidence": "", "candidate": False,
        "families": set(),
    })
    record["sources"].add(source)
    if protein_id and not record["protein_id"]:
        record["protein_id"] = protein_id
    if product and not record["product"]:
        record["product"] = product
    if confidence and not record["confidence"]:
        record["confidence"] = confidence
    record["candidate"] = record["candidate"] or candidate
    family = family_for_alias(gene)
    if family is None and candidate and product:
        family = family_for_product(product)
    if family is not None:
        record["families"].add(family.id)


def _load_inventory(data_root: Path, genome: str,
                    warnings: list[str]) -> tuple[
                        dict[str, dict[str, Any]], dict[str, list[dict]],
                        dict]:
    entries: dict[str, dict[str, Any]] = {}
    tf_path = data_root / "tf_candidates" / genome / "tf_candidates.tsv"
    tf_rows = _read_tsv(tf_path)
    for row in tf_rows:
        gene = _text(row.get("gene")) or _text(row.get("locus_tag"))
        product = _text(row.get("diamond_target")) or _text(row.get("product"))
        _add_tf(
            entries, gene, source="tf_candidates",
            protein_id=_text(row.get("protein_id")),
            product=product, confidence=_text(row.get("confidence")),
            candidate=_candidate_flag(row),
        )

    regulon_path = data_root / "regulation" / genome / "regulon.json"
    regulon: dict[str, Any] = {}
    if regulon_path.exists():
        try:
            regulon = json.loads(regulon_path.read_text(encoding="utf-8"))
        except (OSError, ValueError):
            warnings.append(f"No se pudo leer {regulon_path}; se ignora.")
            regulon = {}
    if isinstance(regulon, dict):
        for key in ("tfs_modeled", "tfs_present"):
            for name in regulon.get(key) or []:
                _add_tf(entries, _text(name), source="regulon")
        for edge in regulon.get("edges") or []:
            if isinstance(edge, dict):
                _add_tf(entries, _text(edge.get("tf")), source="regulon",
                        confidence=_text(edge.get("confidence")))
    elif isinstance(regulon, list):
        for edge in regulon:
            if isinstance(edge, dict):
                _add_tf(entries, _text(edge.get("tf")), source="regulon",
                        confidence=_text(edge.get("confidence")))

    genes_path = data_root / "regulation" / genome / "genes.tsv"
    for row in _read_tsv(genes_path):
        gene = _text(row.get("gene_name")) or _text(row.get("locus_tag"))
        product = _text(row.get("product"))
        candidate = bool(_text(product))
        _add_tf(entries, gene, source="genes",
                protein_id=_text(row.get("gene_id")), product=product,
                confidence=_text(row.get("confidence")), candidate=candidate)

    regulators_path = (data_root / "regulation" / genome /
                       "regulators_inventory.tsv")
    for row in _read_tsv(regulators_path):
        gene = _text(row.get("gene_name"))
        product = _text(row.get("product"))
        _add_tf(entries, gene, source="regulators_inventory",
                protein_id=_text(row.get("gene_id")), product=product,
                confidence=_text(row.get("confidence")), candidate=True)

    # Solo se conservan entradas que pertenezcan a una familia de interés.
    family_records: dict[str, list[dict[str, Any]]] = {
        family.id: [] for family in FAMILIES
    }
    for record in entries.values():
        if not record["families"]:
            continue
        if len(record["families"]) > 1:
            warnings.append(
                f"{record['gene']} coincide con varias familias "
                f"({', '.join(sorted(record['families']))}); se usa la primera.")
        family_id = next((fid for fid in FAMILY_ORDER
                          if fid in record["families"]), "")
        if not family_id:
            continue
        record["family"] = family_id
        record["sources"] = sorted(record["sources"])
        family_records[family_id].append(record)
    for records in family_records.values():
        records.sort(key=lambda row: _norm(row["gene"]))

    available = bool(tf_rows or regulon or genes_path.exists()
                     or regulators_path.exists())
    info = {
        "tf_candidates": {
            "path": str(tf_path), "present": tf_path.exists(),
            "n_rows": len(tf_rows),
        },
        "regulon": {
            "path": str(regulon_path), "present": regulon_path.exists(),
            "n_edges": len(regulon.get("edges") or [])
            if isinstance(regulon, dict) else len(regulon or []),
        },
        "genes": {
            "path": str(genes_path), "present": genes_path.exists(),
            "n_rows": len(_read_tsv(genes_path)),
        },
        "regulators_inventory": {
            "path": str(regulators_path),
            "present": regulators_path.exists(),
        },
        "available": available,
        "n_family_records": sum(len(v) for v in family_records.values()),
    }
    return entries, family_records, info


# ---------------------------------------------------------------------------
# Fuentes opcionales: efector, regulón, pocket_metals
# ---------------------------------------------------------------------------
def _load_effector_consensus(out_root: Path, genome: str,
                             warnings: list[str]) -> tuple[
                                 dict[str, list[dict[str, str]]], dict]:
    path = (out_root / "effector_consensus" / genome /
            "tf_effector_edges.tsv")
    rows = _read_tsv(path)
    by_tf: dict[str, list[dict[str, str]]] = defaultdict(list)
    for row in rows:
        tf = _text(row.get("tf")) or _text(row.get("regulator"))
        if tf:
            by_tf[_norm(tf)].append(row)
    info = {"path": str(path), "present": path.exists(), "n_rows": len(rows),
            "n_tfs": len(by_tf)}
    if not path.exists():
        warnings.append(
            "Sin out/effector_consensus/<genoma>/tf_effector_edges.tsv: el "
            "ion específico no se toma de esa fuente.")
    return by_tf, info


def _effector_rows_for(record: Mapping[str, Any], family: FamilyProfile,
                       by_tf: Mapping[str, list[dict[str, str]]]
                       ) -> list[dict[str, str]]:
    keys = [record["key"], _norm(record["gene"]), _norm(family.id)]
    keys += [_norm(alias) for alias in family.aliases]
    seen: set[int] = set()
    out: list[dict[str, str]] = []
    for key in keys:
        for row in by_tf.get(key, []):
            if id(row) not in seen:
                seen.add(id(row))
                out.append(row)
    return out


def _ions_from_effector_rows(rows: Sequence[Mapping[str, Any]]) -> list[str]:
    ions: list[str] = []
    for row in rows:
        ion = _text(row.get("ion")) or _text(row.get("metal"))
        if not ion:
            effector = _text(row.get("effector"))
            kind = _text(row.get("effector_type")).casefold()
            if effector and (kind in {"metal", "ion", "metalloregulator"}
                             or _metal_like(effector)):
                ion = effector
        if ion:
            ions.append(ion)
    return sorted({ion for ion in ions if ion})


def _load_pocket_metals(out_root: Path, genome: str,
                        warnings: list[str]) -> tuple[
                            dict[str, list[dict[str, str]]], dict]:
    directory = out_root / "pocket_metals"
    specific = directory / f"{genome}_pocket_metal_labels.tsv"
    catalog = directory / "pocket_metal_labels.tsv"
    paths: list[Path] = []
    if specific.exists() or catalog.exists():
        paths = [path for path in (specific, catalog) if path.exists()]
    elif directory.exists():
        # Sin archivo del genoma ni catálogo, se leen las tablas disponibles;
        # el filtro por columna genome se aplica abajo.
        for path in sorted(directory.glob("*.tsv")):
            paths.append(path)
    unique: list[Path] = []
    seen_paths: set[str] = set()
    for path in paths:
        key = str(path)
        if key not in seen_paths:
            seen_paths.add(key)
            unique.append(path)
    by_protein: dict[str, list[dict[str, str]]] = defaultdict(list)
    n_rows = 0
    used_paths: list[str] = []
    for path in unique:
        if not path.exists() or not path.is_file():
            continue
        rows = _read_tsv(path)
        if not rows:
            continue
        used_paths.append(str(path))
        for row in rows:
            row_genome = _text(row.get("genome"))
            if row_genome and row_genome != genome:
                continue
            n_rows += 1
            for key in (_text(row.get("protein_id")),
                        _text(row.get("accession")),
                        _text(row.get("gene"))):
                if key:
                    by_protein[_norm(key)].append(row)
    info = {"paths": used_paths, "present": bool(used_paths),
            "n_rows": n_rows, "n_proteins": len(by_protein),
            "role": "efector_support_only"}
    if used_paths:
        warnings.append(
            "pocket_metals se usa solo como apoyo de efector; no es evidencia "
            "de un sitio de ADN y no cambia el estado de los sitios.")
    return by_protein, info


def _pocket_support(record: Mapping[str, Any],
                    by_protein: Mapping[str, list[dict[str, str]]]) -> tuple[
                        str, str]:
    keys = [record.get("protein_id", ""), record.get("gene", "")]
    for key in keys:
        rows = by_protein.get(_norm(key), [])
        if not rows:
            continue
        labels = [_text(row.get("metal_label")) for row in rows]
        ions = sorted({_text(row.get("ions")) for row in rows
                       if _text(row.get("ions"))})
        if "metal" in labels:
            return "metal", ";".join(ions)
        if "metal_weak" in labels:
            return "metal_weak", ";".join(ions)
        return "no_metal", ";".join(ions)
    return "", ""


def _regulon_targets(record: Mapping[str, Any], regulon: Mapping[str, Any]
                     ) -> tuple[list[str], list[str]]:
    targets: list[str] = []
    effectors: list[str] = []
    if not isinstance(regulon, dict):
        return targets, effectors
    keys = {record["key"], _norm(record["gene"])}
    for edge in regulon.get("edges") or []:
        if not isinstance(edge, dict):
            continue
        tf = _norm(edge.get("tf"))
        if tf not in keys:
            continue
        target = _text(edge.get("target_operon"))
        if target:
            targets.append(target)
        effector = _text(edge.get("effector"))
        if effector and _metal_like(effector):
            effectors.append(effector)
    return sorted(set(targets)), sorted(set(effectors))


def _metal_info(family: FamilyProfile, record: Mapping[str, Any],
                effector_rows: Sequence[Mapping[str, Any]],
                regulon_effectors: Sequence[str]) -> dict[str, str]:
    family_metal = family.metal
    declared: list[str] = []
    claimed_by: list[str] = []
    sources: list[str] = []
    pmids: list[str] = []
    evidence: list[str] = []

    relevant = [
        row for row in effector_rows
        if _text(row.get("ion")) or _text(row.get("metal"))
        or _text(row.get("effector_type")).casefold() in {
            "metal", "ion", "metalloregulator", "redox"}
        or _metal_like(row.get("effector"))
    ]
    for row in relevant:
        if _text(row.get("source")):
            sources.append(_text(row.get("source")))
        if _text(row.get("pmid")):
            pmids.append(_text(row.get("pmid")))
        if _text(row.get("evidence")):
            evidence.append(_text(row.get("evidence")))
    ions = _ions_from_effector_rows(relevant)
    if ions:
        declared.extend(ions)
        claimed_by.append("effector_consensus")
    if regulon_effectors:
        declared.extend(regulon_effectors)
        claimed_by.append("regulon_effector")

    declared = sorted({value for value in declared if value})
    metal = ";".join(declared) if declared else family_metal
    claimed = ";".join(sorted(set(claimed_by)))
    if not claimed and family_metal:
        claimed = "family_reference"

    conflict = ""
    if declared and family_metal:
        allowed = set(family.allowed_metals)
        bad = [value for value in declared if _metal_key(value) not in allowed]
        conflict = "yes" if bad else "no"

    signal_type = family.signal_type
    if signal_type == "redox":
        signal = family.signal
    else:
        signal = metal or family.signal

    return {
        "signal": signal,
        "signal_type": signal_type,
        "metal": metal,
        "metal_family": family_metal,
        "metal_required": family.metal_required,
        "metal_claimed_by": claimed,
        "metal_declared": ";".join(declared),
        "metal_conflict": conflict,
        "metal_reference": family.reference,
        "effector_source": ";".join(sorted(set(sources))),
        "effector_pmid": ";".join(sorted(set(pmids))),
        "effector_evidence": ";".join(sorted(set(evidence))),
    }


# ---------------------------------------------------------------------------
# Escaneo
# ---------------------------------------------------------------------------
def _find_pwm(record: Mapping[str, Any], family: FamilyProfile,
              curated: Mapping[str, dict[str, Any]],
              de_novo: Mapping[str, dict[str, Any]]) -> tuple[
                  dict[str, Any] | None, str, str]:
    keys: list[str] = [record["key"], _norm(record["gene"]),
                       _norm(family.id)]
    keys += [_norm(alias) for alias in family.aliases]
    for key in keys:
        if key in curated:
            return curated[key], "curated_motif", "regulondb_gt_tf_pwms"
    for key in keys:
        if key in de_novo:
            return de_novo[key], "de_novo_motif", "de_novo_table"
    return None, "", ""


def _scan_sites(family_records: Mapping[str, list[dict[str, Any]]],
                windows: Sequence[dict[str, Any]],
                curated: Mapping[str, dict[str, Any]],
                de_novo: Mapping[str, dict[str, Any]],
                *, null_windows: int, seed: int) -> tuple[
                    list[dict[str, Any]], dict[tuple[str, str], dict]]:
    rng = random.Random(int(seed))
    pool = [window["seq"] for window in windows if window.get("seq")]
    candidates: list[dict[str, Any]] = []
    stats: dict[tuple[str, str], dict[str, Any]] = {}

    for family in FAMILIES:
        for record in family_records.get(family.id, []):
            key = (family.id, record["key"])
            pwm, motif_status, motif_source = _find_pwm(
                record, family, curated, de_novo)
            if pwm is None:
                stats[key] = {
                    "pwm": None, "motif_status": "", "motif_source": "",
                    "checked": False, "reason": "no_pwm", "n_windows": 0,
                    "n_positions": 0, "n_pass": 0, "best_p": None,
                    "best_q": None,
                }
                continue
            width = int(pwm["width"])
            usable = [window for window in windows
                      if len(window.get("seq", "")) >= width]
            if not windows:
                stats[key] = {
                    "pwm": pwm, "motif_status": motif_status,
                    "motif_source": motif_source, "checked": False,
                    "reason": "sin_ventanas", "n_windows": 0,
                    "n_positions": 0, "n_pass": 0, "best_p": None,
                    "best_q": None,
                }
                continue
            if not usable:
                stats[key] = {
                    "pwm": pwm, "motif_status": motif_status,
                    "motif_source": motif_source, "checked": False,
                    "reason": "ventanas_mas_cortas_que_pwm", "n_windows": 0,
                    "n_positions": 0, "n_pass": 0, "best_p": None,
                    "best_q": None,
                }
                continue
            sequences = [window["seq"] for window in usable]
            if _np is not None:
                codes = _encode_windows_np(sequences)
                scores, positions, strands = _best_sites_np(codes, pwm)
                score_values = [float(value) for value in scores]
                position_values = [int(value) for value in positions]
                strand_values = [str(value) for value in strands]
            else:  # pragma: no cover - entorno sin numpy
                best = _best_sites_py(sequences, pwm)
                score_values = [value[0] for value in best]
                position_values = [value[1] for value in best]
                strand_values = [value[2] for value in best]
            null_sorted = _null_scores(pool, pwm, null_windows, rng)
            n_positions = sum(max(0, len(seq) - width + 1) * 2
                              for seq in sequences)
            for index, window in enumerate(usable):
                score = score_values[index]
                if not math.isfinite(score):
                    continue
                pvalue = _empirical_p(score, null_sorted)
                candidates.append({
                    "family": family,
                    "record": record,
                    "pwm": pwm,
                    "motif_status": motif_status,
                    "motif_source": motif_source,
                    "window": window,
                    "score": score,
                    "position": position_values[index],
                    "strand": strand_values[index],
                    "pvalue": pvalue,
                })
            stats[key] = {
                "pwm": pwm, "motif_status": motif_status,
                "motif_source": motif_source, "checked": True, "reason": "",
                "n_windows": len(usable), "n_positions": n_positions,
                "n_pass": 0, "best_p": None, "best_q": None,
            }

    qvalues = _bh_fdr([candidate["pvalue"] for candidate in candidates])
    for candidate, qvalue in zip(candidates, qvalues):
        candidate["fdr"] = qvalue
    return candidates, stats


def _promoter_context(window: Mapping[str, Any],
                      promoter_pwms: Mapping[tuple[str, str],
                                             dict[str, Any]],
                      sigma: str, min_score: float) -> list[dict[str, Any]]:
    if sigma == "none" or not promoter_pwms:
        return []
    operon = window["operon"]
    transcription = (window["seq"] if operon["strand"] > 0
                     else _revcomp(window["seq"]))
    boxes: list[dict[str, Any]] = []
    for (box_sigma, box), pwm in promoter_pwms.items():
        if box_sigma != sigma:
            continue
        width = int(pwm["width"])
        if len(transcription) < width:
            continue
        best_score = -math.inf
        best_position = -1
        for position in range(0, len(transcription) - width + 1):
            score = _score_at(transcription, position, pwm["matrix"])
            if score is not None and score > best_score:
                best_score = score
                best_position = position
        if best_position < 0 or best_score < min_score:
            continue
        local_start = best_position
        local_end = best_position + width
        if operon["strand"] > 0:
            start0 = window["ws"] + local_start
            end0 = window["ws"] + local_end
        else:
            start0 = window["we"] - local_end
            end0 = window["we"] - local_start
        boxes.append({
            "box": box, "start": start0, "end": end0,
            "score": best_score, "consensus": pwm.get("consensus", ""),
        })
    boxes.sort(key=lambda item: (item["start"], item["box"]))
    return boxes


def _promoter_for_site(site_start0: int, site_end0: int,
                       boxes: Sequence[Mapping[str, Any]]) -> dict[str, str]:
    if not boxes:
        return {"promoter_box_overlap": "", "promoter_box": "",
                "promoter_box_distance": ""}
    overlapping: list[str] = []
    distances: list[float] = []
    for box in boxes:
        distance = _interval_distance(site_start0, site_end0,
                                      box["start"], box["end"])
        distances.append(distance)
        if distance == 0:
            overlapping.append(f"{box['box']}:{box['consensus']}")
    return {
        "promoter_box_overlap": "yes" if overlapping else "no",
        "promoter_box": ";".join(overlapping) if overlapping else "",
        "promoter_box_distance": f"{min(distances):.0f}" if distances else "",
    }


def _tfbs_rows(genome: str, candidates: Sequence[dict[str, Any]],
               operon_genes: Mapping[str, str],
               promoter_pwms: Mapping[tuple[str, str], dict[str, Any]],
               sigma: str, promoter_min_score: float,
               effector_by_tf: Mapping[str, list[dict[str, str]]],
               regulon: Mapping[str, Any], use_regulon: bool
               ) -> list[dict[str, Any]]:
    rows: list[dict[str, Any]] = []
    promoter_cache: dict[int, list[dict[str, Any]]] = {}
    metal_cache: dict[tuple[str, str], dict[str, str]] = {}
    for candidate in candidates:
        family: FamilyProfile = candidate["family"]
        record = candidate["record"]
        pwm = candidate["pwm"]
        window = candidate["window"]
        operon = window["operon"]
        width = int(pwm["width"])
        position = int(candidate["position"])
        strand = str(candidate["strand"])
        # El escaneo recorre la ventana en coordenadas forward y usa la matriz
        # reversa para la otra hebra. Por eso ``position`` es siempre una
        # coordenada de la ventana forward, también para sitios "-".
        site_start0 = window["ws"] + position
        site_end0 = site_start0 + width
        if strand == "+":
            site_sequence = window["seq"][position:position + width]
        else:
            site_sequence = _revcomp(window["seq"][position:position + width])
        center = (site_start0 + site_end0) / 2.0
        if operon["strand"] > 0:
            distance = window["tss"] - center
        else:
            distance = center - window["tss"]
        same = ((strand == "+" and operon["strand"] > 0)
                or (strand == "-" and operon["strand"] < 0))
        if window["operon"]["operon_id"] not in promoter_cache:
            promoter_cache[window["operon"]["operon_id"]] = _promoter_context(
                window, promoter_pwms, sigma, promoter_min_score)
        promoter = _promoter_for_site(
            site_start0, site_end0,
            promoter_cache[window["operon"]["operon_id"]])
        metal_key = (family.id, record["key"])
        if metal_key not in metal_cache:
            effector_rows = _effector_rows_for(record, family, effector_by_tf)
            _targets, regulon_effectors = (
                _regulon_targets(record, regulon) if use_regulon
                else ([], []))
            metal_cache[metal_key] = _metal_info(
                family, record, effector_rows, regulon_effectors)
        metal = metal_cache[metal_key]
        rows.append({
            "genome": genome,
            "family": family.id,
            "tf": record["gene"],
            "tf_gene": record["gene"],
            "tf_protein_id": record.get("protein_id", ""),
            "tf_source": ";".join(record.get("sources", [])),
            "motif_tf": pwm["tf"],
            "motif_source": candidate["motif_source"],
            "motif_status": candidate["motif_status"],
            "motif_consensus": pwm.get("consensus", ""),
            "motif_width": width,
            "motif_n_sites": pwm.get("n_sites", ""),
            "motif_info_bits": pwm.get("info_bits", ""),
            "operon_id": operon["operon_id"],
            "operon_label": operon["label"],
            "operon_genes": operon_genes.get(operon["operon_id"],
                                             operon.get("gene_names", "")),
            "contig": operon["contig"],
            "operon_strand": "+" if operon["strand"] > 0 else "-",
            "operon_start": operon["start"],
            "operon_end": operon["end"],
            "site_start": site_start0 + 1,
            "site_end": site_end0,
            "site_sequence": site_sequence,
            "site_strand": strand,
            "orientation": "same" if same else "opposite",
            "dist_to_tss": f"{distance:.1f}",
            "score": candidate["score"],
            "pvalue": candidate["pvalue"],
            "fdr": candidate["fdr"],
            "rank": "",
            "signal": metal["signal"],
            "signal_type": metal["signal_type"],
            "metal": metal["metal"],
            "metal_family": metal["metal_family"],
            "metal_claimed_by": metal["metal_claimed_by"],
            "metal_required": metal["metal_required"],
            "status": candidate["motif_status"],
            "claim_level": "predicted_occupancy",
            "evidence": (
                f"PWM {pwm['tf']} ({candidate['motif_source']}); "
                f"p={candidate['pvalue']:.4g}; FDR={candidate['fdr']:.4g}; "
                f"dist_TSS={distance:.0f} pb; orientación={strand}; "
                "ocupación predicha, no ChIP."),
            **promoter,
        })
    rows.sort(key=lambda row: (FAMILY_ORDER.index(row["family"]),
                               _float(row["fdr"], 1.0),
                               _float(row["pvalue"], 1.0),
                               -_float(row["score"], 0.0),
                               row["operon_id"], row["site_start"]))
    for rank, row in enumerate(rows, start=1):
        row["rank"] = rank
    return rows


# ---------------------------------------------------------------------------
# Filas de efector
# ---------------------------------------------------------------------------
def _best_site(sites: Sequence[Mapping[str, Any]]) -> Mapping[str, Any] | None:
    if not sites:
        return None
    return min(sites, key=lambda row: (_float(row.get("fdr"), 1.0),
                                       _float(row.get("pvalue"), 1.0),
                                       -_float(row.get("score"), 0.0)))


def _effector_rows(genome: str, family_records: Mapping[str, list[dict]],
                   scan_stats: Mapping[tuple[str, str], dict],
                   sites: Sequence[Mapping[str, Any]],
                   *, inventory_available: bool, n_operons_scanned: int,
                   effector_by_tf: Mapping[str, list[dict[str, str]]],
                   regulon: Mapping[str, Any], use_regulon: bool,
                   pocket_by_protein: Mapping[str, list[dict[str, str]]],
                   p_max: float, fdr_max: float,
                   include_no_evidence: bool) -> list[dict[str, Any]]:
    sites_by_key: dict[tuple[str, str], list[Mapping[str, Any]]] = defaultdict(list)
    for site in sites:
        sites_by_key[(_norm(site["family"]), _norm(site["tf"]))].append(site)

    rows: list[dict[str, Any]] = []
    for family in FAMILIES:
        records = family_records.get(family.id, [])
        if not records:
            if not inventory_available:
                status = "not_checked"
                evidence = ("Sin inventario de TF (tf_candidates/regulón/genes): "
                            "no se evaluó la familia.")
                motif_status = "not_checked"
            else:
                status = "no_evidence"
                evidence = (
                    "No se detectó un TF de esta familia en el inventario "
                    "local; el inventario puede ser incompleto.")
                motif_status = ""
            pocket = ""
            pocket_ions = ""
            metal = _metal_info(family, {"key": ""}, [], [])
            row = {
                "genome": genome, "family": family.id, "tf": "",
                "tf_gene": "", "tf_protein_id": "", "tf_source": "",
                "tf_confidence": "", "present": (
                    "unknown" if not inventory_available else "no"),
                "pwm_available": "no", "motif_status": motif_status,
                "motif_source": "", "motif_consensus": "", "motif_width": "",
                "n_sites": 0, "n_operons_scanned": n_operons_scanned,
                "best_pvalue": "", "best_fdr": "", "best_operon_id": "",
                "best_site": "", "best_site_strand": "", "best_site_start": "",
                "best_site_end": "",
                "signal": metal["signal"], "signal_type": metal["signal_type"],
                "metal": metal["metal"], "metal_family": metal["metal_family"],
                "metal_required": metal["metal_required"],
                "metal_claimed_by": metal["metal_claimed_by"],
                "metal_declared": metal["metal_declared"],
                "metal_conflict": metal["metal_conflict"],
                "metal_reference": metal["metal_reference"],
                "effector_source": "", "effector_pmid": "",
                "effector_evidence": "", "regulon_targets": "",
                "pocket_metal_support": pocket, "pocket_metal_ions": pocket_ions,
                "status": status, "claim_level": "",
                "evidence": evidence, "warnings": "",
            }
            if include_no_evidence or status in CANDIDATE_STATUSES:
                rows.append(row)
            continue

        for record in records:
            key = (family.id, record["key"])
            info = scan_stats.get(key, {})
            pwm = info.get("pwm")
            family_sites = sites_by_key.get(
                (family.id, record["key"]), [])
            # ``tf`` en las filas de sitio es el nombre de gen; el PWM puede
            # llamarse distinto (Fur vs fur).
            if not family_sites:
                family_sites = [
                    site for site in sites
                    if site["family"] == family.id
                    and _norm(site["tf"]) == record["key"]
                ]
            best = _best_site(family_sites)
            targets, regulon_effectors = (
                _regulon_targets(record, regulon) if use_regulon
                else ([], []))
            eff_rows = _effector_rows_for(record, family, effector_by_tf)
            metal = _metal_info(family, record, eff_rows, regulon_effectors)
            pocket, pocket_ions = _pocket_support(record, pocket_by_protein)

            checked = bool(info.get("checked"))
            reason = str(info.get("reason", ""))
            n_sites = len(family_sites)
            n_pass = int(info.get("n_pass", 0) or 0)
            if pwm is None:
                motif_status = "no_pwm"
                pwm_available = "no"
                if targets:
                    status = "predicted_occupancy"
                    claim_level = "predicted_occupancy"
                    evidence = (
                        f"TF presente sin PWM; el regulón local documenta "
                        f"{len(targets)} destino(s). Ocupación predicha, no ChIP.")
                else:
                    status = "no_pwm"
                    claim_level = ""
                    evidence = (
                        "TF presente; no hay PWM en tf_pwms ni en la tabla "
                        "de_novo. No se inventa un sitio ni un motivo.")
            elif not checked:
                motif_status = "not_checked"
                pwm_available = "yes"
                status = "not_checked"
                claim_level = ""
                if reason == "sin_ventanas":
                    evidence = ("PWM disponible, pero no hay operones/ventanas "
                                "para escanear; no se evaluó.")
                elif reason == "ventanas_mas_cortas_que_pwm":
                    evidence = ("PWM disponible, pero las ventanas son más "
                                "cortas que el motivo; no se evaluó.")
                else:
                    evidence = (f"PWM disponible, pero no se pudo escanear "
                                f"({reason or 'sin secuencia/ventanas'}).")
            elif n_sites or n_pass:
                motif_status = str(info.get("motif_status", "curated_motif"))
                pwm_available = "yes"
                status = motif_status
                claim_level = "predicted_occupancy"
                if n_sites:
                    evidence = (
                        f"{n_sites} sitio(s) pasaron p<={p_max:g} y "
                        f"FDR<={fdr_max:g}; motivo "
                        f"{info.get('motif_source', '')}. Ocupación predicha, "
                        "no ChIP.")
                else:
                    evidence = (
                        f"{n_pass} sitio(s) pasaron umbral, pero no se "
                        "escribieron por max_tfbs; el FDR se calculó antes de "
                        "truncar. Ocupación predicha, no ChIP.")
            elif targets:
                # Hay un PWM, pero ningún sitio pasó umbral. El estado de
                # ocupación viene del regulón documentado, no de un hit.
                motif_status = ""
                pwm_available = "yes"
                status = "predicted_occupancy"
                claim_level = "predicted_occupancy"
                evidence = (
                    f"PWM disponible sin hit que pase umbral; el regulón local "
                    f"documenta {len(targets)} destino(s). Ocupación predicha, "
                    "no ChIP.")
            else:
                motif_status = ""
                pwm_available = "yes"
                status = "no_evidence"
                claim_level = ""
                evidence = (
                    f"PWM disponible; ningún sitio pasó p<={p_max:g} y "
                    f"FDR<={fdr_max:g}. No hay evidencia de sitio en esta "
                    "ventana.")

            warnings_text: list[str] = []
            if family.signal_type == "redox":
                warnings_text.append("FNR redox/O2: metal no obligatorio.")
            if metal["metal_conflict"] == "yes":
                warnings_text.append(
                    f"Conflicto de ion: familia {metal['metal_family']} vs "
                    f"fuente {metal['metal_declared']}.")
            if metal["metal_claimed_by"] == "family_reference":
                warnings_text.append(
                    "Ion de referencia de familia; no medido en este genoma.")
            if pocket:
                warnings_text.append(
                    "pocket_metals solo apoya el efector; no es un sitio de ADN.")
            if not include_no_evidence and status not in CANDIDATE_STATUSES:
                continue

            rows.append({
                "genome": genome, "family": family.id,
                "tf": record["gene"], "tf_gene": record["gene"],
                "tf_protein_id": record.get("protein_id", ""),
                "tf_source": ";".join(record.get("sources", [])),
                "tf_confidence": record.get("confidence", ""),
                "present": "yes",
                "pwm_available": pwm_available,
                "motif_status": motif_status,
                "motif_source": info.get("motif_source", ""),
                "motif_consensus": (pwm or {}).get("consensus", ""),
                "motif_width": (pwm or {}).get("width", ""),
                "n_sites": n_sites,
                "n_operons_scanned": info.get("n_windows", n_operons_scanned),
                "best_pvalue": (best or {}).get(
                    "pvalue", info.get("best_p", "")),
                "best_fdr": (best or {}).get(
                    "fdr", info.get("best_q", "")),
                "best_operon_id": (best or {}).get("operon_id", ""),
                "best_site": (best or {}).get("site_sequence", ""),
                "best_site_strand": (best or {}).get("site_strand", ""),
                "best_site_start": (best or {}).get("site_start", ""),
                "best_site_end": (best or {}).get("site_end", ""),
                "signal": metal["signal"],
                "signal_type": metal["signal_type"],
                "metal": metal["metal"],
                "metal_family": metal["metal_family"],
                "metal_required": metal["metal_required"],
                "metal_claimed_by": metal["metal_claimed_by"],
                "metal_declared": metal["metal_declared"],
                "metal_conflict": metal["metal_conflict"],
                "metal_reference": metal["metal_reference"],
                "effector_source": metal["effector_source"],
                "effector_pmid": metal["effector_pmid"],
                "effector_evidence": metal["effector_evidence"],
                "regulon_targets": ";".join(targets),
                "pocket_metal_support": pocket,
                "pocket_metal_ions": pocket_ions,
                "status": status, "claim_level": claim_level,
                "evidence": evidence,
                "warnings": "; ".join(warnings_text),
            })
    return rows


# ---------------------------------------------------------------------------
# Summary
# ---------------------------------------------------------------------------
def _summary(genome: str, rows: Sequence[Mapping[str, Any]],
             sites: Sequence[Mapping[str, Any]], *,
             inputs: Mapping[str, Any], config: Mapping[str, Any],
             scan_stats: Mapping[tuple[str, str], dict],
             warnings: Sequence[str]) -> dict[str, Any]:
    by_status = Counter(str(row.get("status", "")) for row in rows)
    by_motif = Counter(str(row.get("motif_status", "")) for row in rows
                       if row.get("motif_status"))
    by_family: dict[str, dict[str, Any]] = {}
    for family in FAMILIES:
        family_sites = [site for site in sites if site["family"] == family.id]
        family_rows = [row for row in rows if row["family"] == family.id]
        by_family[family.id] = {
            "signal": family.signal,
            "signal_type": family.signal_type,
            "metal_family": family.metal,
            "metal_required": family.metal_required,
            "n_tf": sum(1 for row in family_rows if row.get("present") == "yes"),
            "n_sites": len(family_sites),
            "statuses": sorted({str(row.get("status", ""))
                                for row in family_rows}),
            "motif_statuses": sorted({str(row.get("motif_status", ""))
                                      for row in family_rows
                                      if row.get("motif_status")}),
        }
    n_curated = sum(1 for info in scan_stats.values()
                    if info.get("motif_status") == "curated_motif")
    n_denovo = sum(1 for info in scan_stats.values()
                   if info.get("motif_status") == "de_novo_motif")
    n_no_pwm = sum(1 for info in scan_stats.values()
                   if info.get("pwm") is None)
    families_present = sorted({row["family"] for row in rows
                               if row.get("present") == "yes"})
    return {
        "module": MODULE_ID,
        "version": VERSION,
        "genome": genome,
        "generated_at": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "coordinate_system": "1-based inclusive",
        "claim_level": "predicted_occupancy",
        "not_chip": True,
        "never_claims": ["ChIP", "unión demostrada",
                         "metal unido demostrado", "footprint experimental"],
        "params": {key: config.get(key) for key in sorted(config)},
        "inputs": dict(inputs),
        "counts": {
            "n_families": len(FAMILIES),
            "n_families_present": len(families_present),
            "n_families_absent": len(FAMILIES) - len(families_present),
            "n_tf_records": sum(1 for info in scan_stats.values()
                                if info.get("pwm") is not None),
            "n_pwm_curated": n_curated,
            "n_pwm_de_novo": n_denovo,
            "n_no_pwm": n_no_pwm,
            "n_sites": len(sites),
            "n_effector_rows": len(rows),
            "n_predicted_occupancy_sites": sum(
                1 for site in sites
                if site.get("claim_level") == "predicted_occupancy"),
            "n_predicted_occupancy_effectors": sum(
                1 for row in rows
                if row.get("claim_level") == "predicted_occupancy"),
            "n_predicted_occupancy": (
                sum(1 for site in sites
                    if site.get("claim_level") == "predicted_occupancy")
                + sum(1 for row in rows
                      if row.get("claim_level") == "predicted_occupancy")),
        },
        "by_status": dict(sorted(by_status.items())),
        "by_motif_status": dict(sorted(by_motif.items())),
        "by_family": by_family,
        "warnings": list(dict.fromkeys(warnings)),
        "limits": list(LIMITS),
    }


# ---------------------------------------------------------------------------
# Estado, ejecución y contrato
# ---------------------------------------------------------------------------
def _status(data_root: Path) -> ModuleStatus:
    regulation = data_root / "regulation"
    tf_pwms = data_root / "regulondb" / "gt" / "tf_pwms.tsv"
    promoter_pwms = data_root / "regulondb" / "gt" / "promoter_pwms.tsv"
    detail = {
        "regulation": str(regulation),
        "tf_pwms": str(tf_pwms),
        "promoter_pwms": str(promoter_pwms),
        "tf_pwms_present": tf_pwms.exists(),
        "promoter_pwms_present": promoter_pwms.exists(),
    }
    if not regulation.exists():
        return ModuleStatus(False, (
            "Falta data/regulation: no hay operones/genes para escanear.",),
            detail=detail)
    if not any(regulation.iterdir()):
        return ModuleStatus(False, (
            "data/regulation está vacío: no hay genomas.",), detail=detail)
    reasons: list[str] = []
    if not tf_pwms.exists():
        reasons.append(
            "Sin data/regulondb/gt/tf_pwms.tsv: las familias quedarán no_pwm; "
            "no se inventan motivos.")
    if not promoter_pwms.exists():
        reasons.append(
            "Sin data/regulondb/gt/promoter_pwms.tsv: no se anotan cajas "
            "promotoras (opcional).")
    return ModuleStatus(True, tuple(reasons), detail=detail)


def _status_mode(data_root: Path, mode: str) -> ModuleStatus:
    if mode != "species":
        return ModuleStatus(False, (f"Modo no soportado: {mode}",))
    return _status(data_root)


@credit("SRC:regulondb", "SRC:prodoric", role="curaduría regulatoria")
@credit("SRC:metalpdb", "SRC:biolip3", "SRC:uniprot", role="sitios metálicos")
def _run(ctx: RunContext, genome: str = "") -> ModuleResult:
    genome = _text(genome)
    if not genome:
        return ModuleResult(MODULE_ID, False,
                            error="Selecciona un genoma para el modo especie.")
    data_root = Path(ctx.data_root)
    out_root = Path(ctx.out_root)
    defaults = MODULE.defaults()
    config = {**defaults, **{key: value for key, value in ctx.config.items()
                             if key in defaults}}
    upstream = max(1, _int(config.get("upstream_bp"), 300))
    downstream = max(0, _int(config.get("downstream_bp"), 50))
    p_max = min(1.0, max(1e-6, _float(config.get("p_max"), 0.05)))
    fdr_max = min(1.0, max(1e-6, _float(config.get("fdr_max"), 0.10)))
    null_windows = max(0, _int(config.get("null_windows"), 2000))
    seed = _int(config.get("seed"), 13)
    max_operons = max(0, _int(config.get("max_operons"), 0))
    max_tfbs = max(1, _int(config.get("max_tfbs"), 5000))
    sigma = _text(config.get("promoter_sigma")) or "sigma70"
    promoter_min_score = _float(config.get("promoter_min_score"), 0.0)
    motif_table_raw = _text(config.get("motif_table"))
    use_regulon = bool(config.get("use_regulon", True))
    use_effector = bool(config.get("use_effector_consensus", True))
    use_pocket = bool(config.get("use_pocket_metals", True))
    include_no_evidence = bool(config.get("include_no_evidence", True))

    warnings: list[str] = []
    operons, operons_info = _load_operons(
        data_root, genome, max_operons, warnings)
    operon_genes = _load_operon_genes(data_root, genome, operons)
    seqs, sequence_info = _load_genome_sequence(data_root, genome)
    if not sequence_info.get("present"):
        warnings.append(
            "Sin secuencia del genoma: no se escanean ventanas; los TF con PWM "
            "quedan not_checked.")
    if not operons:
        warnings.append(
            "Sin operones/genes válidos: no se escanean ventanas; los TF con "
            "PWM quedan not_checked.")
    windows = _build_windows(operons, seqs, upstream, downstream, warnings)

    _entries, family_records, inventory_info = _load_inventory(
        data_root, genome, warnings)
    if not inventory_info.get("available"):
        warnings.append(
            "Sin inventario de TF (tf_candidates/regulón/genes): no se puede "
            "asignar familia; estados not_checked.")

    curated_pwms, tf_pwms_info = _load_pwms(
        data_root / "regulondb" / "gt" / "tf_pwms.tsv", "curated_motif",
        warnings)
    if not tf_pwms_info["present"]:
        warnings.append(
            "Sin data/regulondb/gt/tf_pwms.tsv: las familias con TF local "
            "quedan no_pwm; no se inventan motivos.")
    promoter_pwms, promoter_info = _load_promoter_pwms(
        data_root / "regulondb" / "gt" / "promoter_pwms.tsv", warnings)

    de_novo_pwms: dict[str, dict[str, Any]] = {}
    de_novo_info: dict[str, Any] = {
        "path": "", "present": False, "n_rows": 0, "n_pwms": 0,
        "source": "de_novo_table",
    }
    if motif_table_raw:
        motif_table = _resolve_path(data_root, motif_table_raw)
    else:
        motif_table = (data_root / "metal_regulatory_elements" / genome /
                       "de_novo_motifs.tsv")
    if motif_table.exists():
        de_novo_pwms, de_novo_info = _load_pwms(
            motif_table, "de_novo_motif", warnings)
        if de_novo_pwms:
            warnings.append(
                f"Motivos de_novo declarados en {motif_table}: se usan solo "
                "esos; el módulo no descubre motivos.")
    elif motif_table_raw:
        warnings.append(
            f"No existe la tabla de motivos indicada ({motif_table}); no se "
            "usan motivos de_novo.")

    effector_by_tf, effector_info = (
        _load_effector_consensus(out_root, genome, warnings)
        if use_effector else ({}, {"path": "", "present": False, "n_rows": 0,
                                   "n_tfs": 0}))
    if not use_effector:
        warnings.append("use_effector_consensus=False: no se leen efectores.")
    pocket_by_protein, pocket_info = (
        _load_pocket_metals(out_root, genome, warnings)
        if use_pocket else ({}, {"paths": [], "present": False, "n_rows": 0,
                                 "n_proteins": 0,
                                 "role": "efector_support_only"}))
    if not use_pocket:
        warnings.append("use_pocket_metals=False: no se usa apoyo de bolsillos.")
    regulon: dict[str, Any] = {}
    regulon_path = data_root / "regulation" / genome / "regulon.json"
    if use_regulon and regulon_path.exists():
        try:
            payload = json.loads(regulon_path.read_text(encoding="utf-8"))
            if isinstance(payload, dict):
                regulon = payload
            elif isinstance(payload, list):
                regulon = {"edges": payload}
        except (OSError, ValueError):
            warnings.append(f"No se pudo leer {regulon_path}; se ignora.")
            regulon = {}
    elif not use_regulon:
        warnings.append("use_regulon=False: no se usa el regulón local.")

    candidates: list[dict[str, Any]] = []
    scan_stats: dict[tuple[str, str], dict] = {}
    if inventory_info.get("available"):
        # Se llama incluso sin ventanas: así cada TF con PWM queda
        # not_checked (no se confunde con no_pwm).
        candidates, scan_stats = _scan_sites(
            family_records, windows, curated_pwms, de_novo_pwms,
            null_windows=null_windows, seed=seed)

    # FDR y umbrales. El BH se calcula sobre todos los pares
    # (TF, operón) evaluados, no solo sobre los que ya pasaron p.
    passed = [candidate for candidate in candidates
              if candidate["pvalue"] <= p_max
              and candidate["fdr"] <= fdr_max]
    passed.sort(key=lambda candidate: (
        FAMILY_ORDER.index(candidate["family"].id),
        candidate["fdr"], candidate["pvalue"], -candidate["score"],
        candidate["window"]["operon"]["operon_id"]))
    for candidate in passed:
        key = (candidate["family"].id, candidate["record"]["key"])
        info = scan_stats.setdefault(key, {})
        info["n_pass"] = int(info.get("n_pass", 0)) + 1
        if (info.get("best_p") is None
                or candidate["pvalue"] < info["best_p"]):
            info["best_p"] = candidate["pvalue"]
            info["best_q"] = candidate["fdr"]
    truncated = len(passed) > max_tfbs
    if truncated:
        warnings.append(
            f"Se truncaron {len(passed) - max_tfbs} sitios por max_tfbs="
            f"{max_tfbs}; el FDR se calculó antes de truncar.")
        passed = passed[:max_tfbs]

    tfbs = _tfbs_rows(
        genome, passed, operon_genes, promoter_pwms, sigma,
        promoter_min_score, effector_by_tf, regulon, use_regulon)
    effectors = _effector_rows(
        genome, family_records, scan_stats, tfbs,
        inventory_available=bool(inventory_info.get("available")),
        n_operons_scanned=len(windows), effector_by_tf=effector_by_tf,
        regulon=regulon, use_regulon=use_regulon,
        pocket_by_protein=pocket_by_protein, p_max=p_max, fdr_max=fdr_max,
        include_no_evidence=include_no_evidence)

    inputs = {
        "regulation": operons_info,
        "operon_genes": {
            "path": str(data_root / "regulation" / genome /
                        "operon_genes.tsv"),
            "present": (data_root / "regulation" / genome /
                        "operon_genes.tsv").exists(),
        },
        "sequence": sequence_info,
        "inventory": inventory_info,
        "tf_pwms": tf_pwms_info,
        "promoter_pwms": promoter_info,
        "de_novo_motifs": de_novo_info,
        "effector_consensus": effector_info,
        "pocket_metals": pocket_info,
        "windows": {"n": len(windows), "upstream_bp": upstream,
                    "downstream_bp": downstream},
    }
    summary_payload = _summary(
        genome, effectors, tfbs, inputs=inputs,
        config={key: config.get(key) for key in defaults},
        scan_stats=scan_stats, warnings=warnings)
    summary_payload["truncated_tfbs"] = truncated
    summary_payload["n_tests"] = len(candidates)

    outdir = out_root / "metal_regulatory_elements" / genome
    outdir.mkdir(parents=True, exist_ok=True)
    tfbs_path = outdir / "metal_tfbs_candidates.tsv"
    effectors_path = outdir / "metal_effector_candidates.tsv"
    summary_path = outdir / "summary.json"
    _write_tsv(tfbs_path, TFBS_COLUMNS, tfbs)
    _write_tsv(effectors_path, EFFECTOR_COLUMNS, effectors)
    summary_path.write_text(
        json.dumps(summary_payload, ensure_ascii=False, indent=2),
        encoding="utf-8")
    ctx.results[MODULE_ID] = [tfbs_path, effectors_path, summary_path]

    counts = summary_payload["counts"]
    return ModuleResult(
        MODULE_ID, True,
        outputs={"tfbs": tfbs_path, "effectors": effectors_path,
                 "summary": summary_path},
        metrics={
            "rows": len(tfbs),
            "n_effectors": len(effectors),
            "n_sites": len(tfbs),
            "n_pwm_curated": counts["n_pwm_curated"],
            "n_pwm_de_novo": counts["n_pwm_de_novo"],
            "n_no_pwm": counts["n_no_pwm"],
            "n_predicted_occupancy": counts["n_predicted_occupancy"],
        },
        warnings=list(dict.fromkeys(warnings + [
            "Todas las filas de sitio son predicted_occupancy; no son ChIP.",
            "FNR se marca redox/O2, no metal obligatorio.",
        ])),
    )


def _selftest() -> str:
    assert len(FAMILIES) == 8
    assert FAMILY_BY_ID["FNR"].signal_type == "redox"
    assert FAMILY_BY_ID["FNR"].metal == ""
    assert FAMILY_BY_ID["FNR"].metal_required == "no"
    assert FAMILY_BY_ID["Fur"].metal == "Fe2+"
    assert family_for_alias("fur") is FAMILY_BY_ID["Fur"]
    assert family_for_alias("cuer") is FAMILY_BY_ID["CueR"]
    assert family_for_product("Fumarate and nitrate reduction regulator") \
        is FAMILY_BY_ID["FNR"]
    assert family_for_product("MerR family transcriptional regulator") is None
    assert _revcomp("AAGC") == "GCTT"
    assert _metal_key("iron") == _metal_key("Fe2+") == "fe"
    assert _metal_key("Zn2+") == "zn"
    qvalues = _bh_fdr([0.01, 0.02, 0.03, 0.04])
    assert all(abs(value - 0.04) < 1e-12 for value in qvalues)
    assert _empirical_p(10.0, [1.0, 2.0, 3.0]) == (1.0 + 0.0) / 4.0
    assert _empirical_p(2.0, [1.0, 2.0, 3.0]) == (1.0 + 2.0) / 4.0
    assert _interval_distance(0, 5, 10, 20) == 5
    assert _interval_distance(0, 10, 5, 15) == 0
    return "8 familias, FNR redox y reglas de FDR/estado OK"


MODULE = Module(
    id=MODULE_ID,
    name="Elementos reguladores de metal",
    summary="Busca candidatos de Fur box, Zur, NikR, MerR, CueR, ArsR, "
            "DtxR/IdeR y FNR en ventanas upstream, separados de los bolsillos "
            "metálicos de proteína.",
    order=44,
    category="regulación",
    scope="species",
    modes=("species",),
    version=VERSION,
    experimental=True,
    options=(
        Option("upstream_bp", "Ventana aguas arriba (pb)", "int", 300,
               min=20, max=2000, step=10,
               help="Tamaño de la ventana antes del TSS/start del operón."),
        Option("downstream_bp", "Ventana aguas abajo (pb)", "int", 50,
               min=0, max=500, step=10,
               help="Bases después del start que también se escanean."),
        Option("p_max", "p-valor empírico máximo", "float", 0.05,
               min=0.0001, max=1.0, step=0.01, advanced=True,
               help="p empírico contra ventanas shuffled; no es un p de unión."),
        Option("fdr_max", "FDR (BH) máximo", "float", 0.10,
               min=0.0001, max=1.0, step=0.01, advanced=True,
               help="Benjamini-Hochberg sobre todos los pares TF×operón."),
        Option("null_windows", "Ventanas nulas", "int", 2000,
               min=100, max=20000, step=100, advanced=True,
               help="Shuffles mononucleotídicos para el p-valor empírico."),
        Option("seed", "Semilla", "int", 13, min=0, max=2147483647, step=1,
               advanced=True, help="Semilla del shuffle; reproducible."),
        Option("max_operons", "Máximo de operones", "int", 0, min=0,
               max=100000, step=1, advanced=True,
               help="0 = todos los operones del genoma."),
        Option("max_tfbs", "Máximo de sitios escritos", "int", 5000,
               min=1, max=100000, step=1, advanced=True,
               help="Corta la salida; el FDR se calcula antes de truncar."),
        Option("promoter_sigma", "Sigma para cajas promotoras", "select",
               "sigma70", choices=_SIGMA_CHOICES,
               help="Anota solapamiento con -10/-35; no afecta el escaneo TF."),
        Option("promoter_min_score", "Score mínimo de caja promotora",
               "float", 0.0, min=-100.0, max=100.0, step=0.5, advanced=True,
               help="Umbral de anotación de cajas; no es un p-valor."),
        Option("motif_table", "Tabla de motivos de novo (opcional)", "text",
               "", advanced=True,
               help="TSV con tf,width,consensus,pwm. Si falta, no se inventa "
                    "ningún motivo."),
        Option("use_regulon", "Usar regulón local", "bool", True,
               help="Aporta destinos documentados y efector si existe."),
        Option("use_effector_consensus", "Usar consenso de efectores", "bool",
               True, help="Aporta ion/efector declarado por effector_consensus."),
        Option("use_pocket_metals", "Usar pocket_metals como apoyo", "bool",
               True, help="Solo apoyo de efector; nunca evidencia de sitio."),
        Option("include_no_evidence", "Incluir familias sin evidencia", "bool",
               True, help="Emite no_pwm/no_evidence/not_checked además de "
                          "candidatos."),
    ),
    docs="modules/metal_regulatory_elements/README.md",
    input_kind="genome",
    run_label="Escanear elementos de metal",
    consumes=("operons", "genes", "operon_genes", "regulon", "tf_candidates"),
    produces=("metal_tfbs_candidates", "metal_effector_candidates"),
    deliverable="metal_tfbs_candidates",
    run_fn=_run,
    selftest_fn=_selftest,
    status_fn=_status,
    mode_status_fn=_status_mode,
    estimate_fn=lambda cfg: "~5–30 s por genoma (CPU, PWMs disponibles)",
)
