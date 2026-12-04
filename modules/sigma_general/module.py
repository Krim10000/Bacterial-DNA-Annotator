"""Sigma general: promotor-primero + TF-primero para 400+ especies.

Pipeline **nueva y separada** del módulo ``sigma``. No modifica sus archivos,
sus salidas ni sus créditos.

Qué hace
--------
1. **Rama A (promotor):** ventana aguas arriba del primer gen del operón
   (~300 nt) y enriquecimiento explícito de 6-mers contra un fondo de ventanas
   shuffled + regiones codificantes. El inventario de sigmas de la especie
   (``data/sigma/<genoma>/sigma_factors.tsv``) decide qué ``sigma_type``
   existen. Las 6 PWMs de referencia de RegulonDB (reutilizadas vía
   ``scripts.sigma.sigma_annotator``, sin tocarlo) actúan como **prior y
   discriminador**: nunca convierten un sigma ausente en un sigma de la
   especie. Cada fila declara ``sigma_source`` y ``sigma_species_present``.
   ``sigma_promoters.tsv``, si existe, se registra como
   ``species_sigma_prior``; **no es gold**.
2. **Rama B (TFBS):** inventario de TF desde ``tf_candidates`` o ``regulon.json``,
   PWMs de TF cuando existan, escaneo de la misma ventana en ambas
   orientaciones, mejor sitio, p-valor empírico contra shuffles y FDR. Un TF sin
   PWM produce ``no_pwm`` y **no** un sitio inventado.
3. **Rama C (PWMs aprendidas):** si existe
   ``out/sigma_pwm_learning/<genoma>/learned_pwms.tsv``, carga sus PWMs
   ``status=learned``, escanea las mismas ventanas y, si el hit pasa el FDR
   por promotor, marca ``motif_type=novel_learned``,
   ``motif_id=learned:<motif_class>`` y ``pwm_source=learned``. Esta rama es
   **adicional**: no reemplaza ``known_sigma`` y **nunca** asigna
   ``sigma_type`` (un motivo aprendido no es un sigma).
4. **Convergencia:** TFBS a <= 200 pb del TSS/promotor candidato, con
   orientación registrada, y categorías A/B/C/D/E (ver README).

Lo que **no** hace
------------------
- No demuestra unión TF-ADN: todas las filas son ``candidate``.
- El enriquecimiento de 6-mers no usa MEME/STREME/TREEMM y **no es
  equivalente** a MEME/STREME/TREEMM; es una prueba explícita y conservadora de
  k-mers. TREEMM/FIMO se usan solo como herramientas opcionales de la rama de
  motivo/TFBS, no para nombrar sigma.
- No inventa nombres de sigma, TF ni motivos. Un sigma solo se nombra si su
  ``sigma_type`` está en el inventario de la especie (o se marca explícitamente
  ``sigma_source=reference_only`` cuando no hay inventario). ``kmer`` es una
  secuencia observada.
- ``novel_learned`` **no** es un ``sigma_type``: la PWM aprendida se reutiliza
  como motivo descubierto y la fila queda con ``sigma`` vacío. Además, las
  PWMs aprendidas provienen de los mismos promotores de ``sigma_general``
  (``sigma_pwm_learning`` las deriva de esa salida), así que un hit
  ``novel_learned`` no es una validación independiente.
- No trata ``sigma_promoters.tsv`` como verdad: es un prior de especie que
  puede estar incompleto o desactualizado.

API pública
-----------
``status_fn(data_root)``, ``run_fn(ctx, genome)``, ``selftest_fn()`` y
``run_pipeline(data_root, genome, out_dir, **params)``. La opción
``use_species_inventory`` (True por defecto) controla si solo se asignan
sigma_types presentes en la especie. ``use_learned_pwms`` (True por defecto) y
``learned_pwm_path`` (vacío por defecto) controlan la rama ``novel_learned``.
"""
from __future__ import annotations

import csv
import gzip
import json
import math
import re
import shutil
import subprocess
import time
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Callable, Iterable, Sequence

import numpy as np

from modules.base import Module, ModuleResult, ModuleStatus, Option, RunContext
from modules.credits import credit

MODULE_ID = "sigma_general"
VERSION = "1.3.0"

#: Tamaño del k-mer explícito (no es un motivo MEME).
KMER = 6
#: Ventanas nulas para el p-valor empírico de promotores (PWM sigma).
SIGMA_NULL_WINDOWS = 400
#: Ventanas shuffled para el p-valor empírico de TFBS.
TF_NULL_WINDOWS = 2000
#: Distancia máxima (pb) al TSS para considerar convergencia.
CONVERGENCE_MAX_DIST = 200
#: Fold mínimo de un 6-mer para llamarlo novel_kmer (evita composición).
KMER_MIN_FOLD = 2.0
#: Tamaño de bloque para no materializar todas las ventanas a la vez.
TF_CHUNK = 256
#: Ventanas shuffled para el p-valor empírico de PWMs aprendidas.
LEARNED_NULL_WINDOWS = 1000
#: Offset de semilla del fondo de PWMs aprendidas. Usar un generador propio
#: evita que activar ``use_learned_pwms`` altere los shuffles de otras ramas.
LEARNED_SEED_OFFSET = 101
#: Único estado de ``learned_pwms.tsv`` que se puede escanear.
LEARNED_STATUS = "learned"
#: Nivel de evidencia que declara ``sigma_pwm_learning`` para sus PWMs.
LEARNED_CLAIM_LEVEL = "de_novo_pwm"

#: Nombres normalizados que no representan un sigma_type asignable.
_SIGMA_UNRESOLVED_NORMS = {"", "unresolved", "sigmaunresolved", "unknown",
                           "sigmaunknown", "none", "na", "nan"}
#: Prioridad de estados del prior de especie (nunca es gold).
_SIGMA_PRIOR_STATUS_PRIORITY = {
    "consensus": 0, "validated": 0, "curated": 0,
    "novel": 1, "anomalous": 2, "ambiguous": 3,
}

_COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")
_TABLE = np.full(256, 4, dtype=np.int8)
for _i, _b in enumerate(b"ACGT"):
    _TABLE[_b] = _i
    _TABLE[_b + 32] = _i  # minúsculas
_RC_CODES = np.array([3, 2, 1, 0, 4], dtype=np.int64)


# ---------------------------------------------------------------------------
# Utilidades de E/S
# ---------------------------------------------------------------------------
def _read_tsv(path: Path) -> list[dict[str, str]]:
    if not path.exists():
        return []
    with path.open(encoding="utf-8", errors="replace", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _write_tsv(path: Path, cols: Sequence[str], rows: Iterable[dict[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        fh.write("\t".join(cols) + "\n")
        for row in rows:
            vals = []
            for col in cols:
                value = row.get(col, "")
                if isinstance(value, bool):
                    value = "yes" if value else "no"
                if isinstance(value, (list, dict)):
                    value = json.dumps(value, ensure_ascii=False, sort_keys=True)
                text = str(value).replace("\t", " ").replace("\n", " ")
                vals.append(text)
            fh.write("\t".join(vals) + "\n")


def _to_int(value: Any, default: int = 0) -> int:
    try:
        return int(str(value).strip())
    except (TypeError, ValueError):
        return default


def _to_float(value: Any, default: float = 0.0) -> float:
    try:
        return float(str(value).strip())
    except (TypeError, ValueError):
        return default


def _norm_name(text: Any) -> str:
    return re.sub(r"\s+", "", str(text or "")).casefold()


def sigma_type_norm(text: Any) -> str:
    """Normaliza un ``sigma_type`` (sigma70, σ70, sigma_70, Sigma 70)."""
    raw = str(text or "").strip()
    if not raw:
        return ""
    raw = raw.replace("σ", "sigma").replace("Σ", "sigma")
    raw = re.sub(r"[\s_\-]+", "", raw).casefold()
    return "" if raw in {"sigma", "sigmas"} else raw


def load_sigma_inventory(data_root: Path, genome: str) -> dict[str, Any]:
    """Carga el inventario de sigmas de la especie.

    ``data/sigma/<genoma>/sigma_factors.tsv`` es la fuente de verdad de qué
    ``sigma_type`` existen en la especie. ``sigma_unresolved``/vacíos no
    cuentan como tipos asignables. Un archivo ausente o vacío no afirma nada:
    se devuelve ``available=False``/``types={}`` y el llamador debe marcar la
    evidencia de las PWMs de referencia como ``reference_only``.
    """
    path = Path(data_root) / "sigma" / genome / "sigma_factors.tsv"
    rows = _read_tsv(path)
    types: dict[str, str] = {}
    counts: Counter[str] = Counter()
    classes: dict[str, str] = {}
    status_counts: Counter[str] = Counter()
    for row in rows:
        raw = str(row.get("sigma_type") or "").strip()
        norm = sigma_type_norm(raw)
        status = str(row.get("status") or "").strip().casefold()
        if status:
            status_counts[status] += 1
        if not norm or norm in _SIGMA_UNRESOLVED_NORMS:
            continue
        types.setdefault(norm, raw)
        counts[norm] += 1
        cls = str(row.get("sigma_class") or "").strip()
        if cls and norm not in classes:
            classes[norm] = cls
    return {
        "available": path.exists(),
        "source": str(path),
        "genome": genome,
        "types": types,
        "types_display": sorted(types.values()),
        "counts": dict(sorted(counts.items())),
        "classes": classes,
        "n_rows": len(rows),
        "n_types": len(types),
        "status_counts": dict(sorted(status_counts.items())),
    }


def load_species_sigma_prior(data_root: Path, genome: str
                             ) -> tuple[dict[str, dict[str, Any]], dict[str, Any]]:
    """Carga ``sigma_promoters.tsv`` como prior de especie, nunca como gold.

    Solo se conserva una fila por operón: prioriza ``status=consensus`` y luego
    ``novel``/``anomalous``; las filas ``unresolved`` o sin sigma no son prior.
    El resultado se escribe en ``species_sigma_prior`` y se usa solo para
    desempatar hits que ya pasan FDR.
    """
    path = Path(data_root) / "sigma" / genome / "sigma_promoters.tsv"
    rows = _read_tsv(path)
    candidates: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for row in rows:
        oid = str(row.get("operon_id") or "").strip()
        raw = str(row.get("sigma") or "").strip()
        norm = sigma_type_norm(raw)
        status = str(row.get("status") or "").strip().casefold()
        if not oid or not norm or norm in _SIGMA_UNRESOLVED_NORMS:
            continue
        if status in {"unresolved", "empty"}:
            continue
        candidates[oid].append({
            "operon_id": oid, "sigma": raw, "sigma_norm": norm,
            "sigma_class": row.get("sigma_class", ""),
            "status": status,
            "confidence_label": row.get("confidence_label", ""),
            "confidence_score": _to_float(row.get("confidence_score")),
            "sigma_status": row.get("sigma_status", ""),
            "source": str(path),
        })
    prior: dict[str, dict[str, Any]] = {}
    for oid, recs in candidates.items():
        recs.sort(key=lambda r: (
            _SIGMA_PRIOR_STATUS_PRIORITY.get(r["status"], 4),
            -float(r["confidence_score"]),
            r["sigma_norm"],
        ))
        prior[oid] = recs[0]
    status_counts = Counter(r["status"] for r in prior.values())
    return prior, {
        "available": path.exists(),
        "source": str(path),
        "genome": genome,
        "n_rows": len(rows),
        "n_operons": len(candidates),
        "n_prior_operons": len(prior),
        "status_counts": dict(sorted(status_counts.items())),
        "sigma_types": sorted({r["sigma"] for r in prior.values()}),
        "is_gold": False,
    }


def revcomp(seq: str) -> str:
    return seq.translate(_COMP)[::-1]


def _shuffle(seq: str, rng: np.random.Generator) -> str:
    """Baraja las bases conservando la composición mononucleotídica."""
    if not seq:
        return seq
    arr = np.frombuffer(seq.encode("ascii", "replace"), dtype=np.uint8).copy()
    rng.shuffle(arr)
    return arr.tobytes().decode("ascii", "replace")


def _strand_int(value: Any) -> int:
    text = str(value or "").strip()
    if text in {"-1", "-", "rev", "reverse"}:
        return -1
    return 1


# ---------------------------------------------------------------------------
# Estadística simple
# ---------------------------------------------------------------------------
def _bh_fdr(pvalues: Sequence[float]) -> list[float]:
    """Benjamini-Hochberg. Devuelve q-valores en el orden de entrada."""
    m = len(pvalues)
    if m == 0:
        return []
    p = [min(1.0, max(0.0, float(x))) for x in pvalues]
    order = sorted(range(m), key=lambda i: (p[i], i))
    q = [1.0] * m
    prev = 1.0
    for k in range(m - 1, -1, -1):
        i = order[k]
        value = p[i] * m / (k + 1)
        prev = min(prev, value)
        q[i] = min(1.0, prev)
    return q


def _poisson_sf(k: int, mu: float) -> float:
    """P(X >= k) para X ~ Poisson(mu); aproximación normal si mu es grande."""
    if k <= 0:
        return 1.0
    if mu <= 0:
        return 0.0
    if mu > 500.0 or k > 500:
        z = (k - 0.5 - mu) / math.sqrt(mu)
        return min(1.0, 0.5 * math.erfc(z / math.sqrt(2.0)))
    log_term = -mu + k * math.log(mu) - math.lgamma(k + 1.0)
    term = math.exp(log_term)
    total = term
    i = k
    while i < k + 100000:
        i += 1
        term *= mu / i
        total += term
        if term <= total * 1e-14:
            break
    return min(1.0, max(0.0, total))


def _empirical_p(score: float, sorted_null: np.ndarray) -> float:
    n = int(sorted_null.size)
    if n == 0:
        return 1.0
    n_ge = n - int(np.searchsorted(sorted_null, score, side="left"))
    return (1.0 + n_ge) / (n + 1.0)


def _null_stats(values: Sequence[float] | np.ndarray) -> dict[str, Any]:
    arr = np.sort(np.asarray(values, dtype=float))
    if arr.size == 0:
        return {"n": 0, "sorted": arr, "mean": 0.0, "sd": 0.0}
    sd = float(arr.std(ddof=1)) if arr.size > 1 else 0.0
    return {"n": int(arr.size), "sorted": arr,
            "mean": float(arr.mean()), "sd": sd}


# ---------------------------------------------------------------------------
# Secuencia: FASTA y GBFF propios (sin depender de Biopython)
# ---------------------------------------------------------------------------
def _read_fasta(path: Path) -> dict[str, str]:
    opener = gzip.open if str(path).endswith(".gz") else open
    out: dict[str, str] = {}
    name: str | None = None
    buf: list[str] = []
    with opener(path, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith(">"):
                if name:
                    out[name] = "".join(buf).upper()
                name = line[1:].strip().split()[0]
                buf = []
            elif name is not None:
                buf.append(line.strip())
    if name:
        out[name] = "".join(buf).upper()
    return {k: v for k, v in out.items() if v}


def _read_gbff(path: Path) -> dict[str, str]:
    """Lector mínimo de GenBank/GBFF: LOCUS + ORIGIN. Sin BioPython."""
    opener = gzip.open if str(path).endswith(".gz") else open
    out: dict[str, str] = {}
    name: str | None = None
    buf: list[str] = []
    in_origin = False
    with opener(path, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("LOCUS"):
                if name and buf:
                    out[name] = "".join(buf).upper()
                parts = line.split()
                name = parts[1] if len(parts) > 1 else None
                buf = []
                in_origin = False
            elif line.startswith("ORIGIN"):
                in_origin = True
            elif line.startswith("//"):
                if name and buf:
                    out[name] = "".join(buf).upper()
                name, buf, in_origin = None, [], False
            elif in_origin:
                buf.append("".join(ch for ch in line if ch in "ACGTNacgtn").upper())
    if name and buf:
        out[name] = "".join(buf).upper()
    return {k: v for k, v in out.items() if v}


def _load_sequence_file(path: Path) -> dict[str, str]:
    lower = path.name.lower()
    if lower.endswith((".gbff", ".gbff.gz", ".gbk", ".gbk.gz", ".gb")):
        return _read_gbff(path)
    if lower.endswith((".fna", ".fna.gz", ".fa", ".fa.gz", ".fasta", ".fasta.gz")):
        return _read_fasta(path)
    seqs = _read_fasta(path)
    if seqs:
        return seqs
    return _read_gbff(path)


def _resolve_path(data_root: Path, raw: str) -> Path:
    p = Path(raw)
    if p.is_absolute():
        return p
    for base in (data_root, data_root.parent, Path.cwd()):
        cand = base / p
        if cand.exists():
            return cand
    return data_root / p


def _sequence_candidates(data_root: Path, genome: str) -> list[Path]:
    base = data_root / "regulation" / genome
    candidates: list[Path] = []
    meta: dict[str, Any] = {}
    for name in ("genes_meta.json", "meta.json"):
        path = base / name
        if path.exists():
            try:
                meta = json.loads(path.read_text(encoding="utf-8"))
            except (OSError, ValueError):
                meta = {}
            break
    src = meta.get("seq_source") or {}
    if src.get("kind") not in (None, "", "none") and src.get("path"):
        candidates.append(_resolve_path(data_root, str(src["path"])))
    for root, patterns in (
        (data_root / "reference_genomes" / genome,
         (f"{genome}_genomic.fna.gz", f"{genome}_genomic.fna",
          "*.fna.gz", "*.fna", "*.gbff.gz", "*.gbff")),
        (data_root / "annotations",
         (f"{genome}_genomic.fna.gz", f"{genome}_genomic.fna",
          f"{genome}_genomic.gbff.gz", f"{genome}_genomic.gbff",
          f"{genome}.gbff")),
        (data_root / "raw",
         (f"{genome}_genomic.fna.gz", f"{genome}_genomic.fna")),
    ):
        for pattern in patterns:
            candidates.extend(sorted(root.glob(pattern)) if "*" in pattern else [root / pattern])
    # Deduplicar conservando orden.
    seen: set[str] = set()
    out: list[Path] = []
    for p in candidates:
        key = str(p)
        if key not in seen:
            seen.add(key)
            out.append(p)
    return out


def load_genome_sequence(data_root: Path, genome: str) -> tuple[dict[str, str], dict[str, Any]]:
    """Carga la secuencia del genoma con metadatos de procedencia."""
    errors: list[str] = []
    for path in _sequence_candidates(data_root, genome):
        if not path.exists():
            continue
        try:
            seqs = _load_sequence_file(path)
        except Exception as exc:  # noqa: BLE001 - se prueba el siguiente
            errors.append(f"{path}: {exc}")
            continue
        if seqs:
            total = sum(len(s) for s in seqs.values())
            return seqs, {
                "available": True, "source": str(path), "kind": path.name,
                "n_contigs": len(seqs), "n_bases": total,
                "errors": errors,
            }
        errors.append(f"{path}: sin secuencias")
    return {}, {"available": False, "source": "", "kind": "",
                "n_contigs": 0, "n_bases": 0, "errors": errors}


def _find_contig(seqs: dict[str, str], contig: str) -> str | None:
    if not contig:
        return None
    if contig in seqs:
        return contig
    wanted = [contig, contig.split(".")[0], contig.casefold(),
              contig.split(".")[0].casefold()]
    for key in seqs:
        for w in wanted:
            if w and (key == w or key.casefold() == w
                      or key.split(".")[0] == w):
                return key
    for key in seqs:
        if contig and (key.startswith(contig) or contig.startswith(key)):
            return key
    return None


def _upstream_window(seq: str, start: int, end: int, strand: int,
                     n: int) -> tuple[str, int, int, int]:
    """Ventana aguas arriba en orientación de transcripción.

    Devuelve (secuencia, inicio_genómico_1based, fin_genómico_1based, tss).
    No envuelve el origen: si no hay suficientes pb, usa lo disponible.
    """
    if not seq:
        return "", 0, 0, 0
    if strand == 1:
        a = max(0, start - 1 - n)
        b = min(len(seq), max(0, start - 1))
        window = seq[a:b]
        return window, a + 1, b, start
    a = max(0, min(len(seq), end))
    b = min(len(seq), end + n)
    window = revcomp(seq[a:b])
    return window, a + 1, b, end


# ---------------------------------------------------------------------------
# Entradas de regulación
# ---------------------------------------------------------------------------
def load_operons(base: Path) -> list[dict[str, str]]:
    rows = _read_tsv(base / "operons.tsv")
    if not rows:
        # Fallback: sintetizar desde operon_genes.tsv (sin inventar nada).
        seen: dict[str, dict[str, str]] = {}
        for row in _read_tsv(base / "operon_genes.tsv"):
            oid = (row.get("operon_id") or "").strip()
            if oid and oid not in seen:
                seen[oid] = {"operon_id": oid, "label": "",
                             "contig": row.get("contig", ""),
                             "start": row.get("start", ""),
                             "end": row.get("end", ""),
                             "strand": row.get("strand", "")}
        rows = list(seen.values())
    return [r for r in rows if (r.get("operon_id") or "").strip()]


def load_first_genes(base: Path, operons: Sequence[dict[str, str]]) -> dict[str, dict[str, str]]:
    """Primer gen de cada operón, con coordenadas y nombre."""
    genes = _read_tsv(base / "genes.tsv")
    by_id: dict[str, dict[str, str]] = {}
    for row in genes:
        for key in (row.get("gene_id"), row.get("locus_tag"), row.get("gene_name")):
            if key:
                by_id.setdefault(str(key), row)
    out: dict[str, dict[str, str]] = {}
    for row in _read_tsv(base / "operon_genes.tsv"):
        oid = (row.get("operon_id") or "").strip()
        if not oid:
            continue
        try:
            pos = int(str(row.get("position") or "0").strip())
        except ValueError:
            pos = 10**9
        old = out.get(oid)
        old_pos = old.get("_position") if old else None
        if old is None or pos < int(old_pos or 10**9):
            gene = by_id.get(str(row.get("gene_id") or ""), {})
            rec = dict(row)
            for key in ("contig", "start", "end", "strand"):
                if not rec.get(key) and gene.get(key):
                    rec[key] = gene[key]
            if not rec.get("gene_name") and gene.get("gene_name"):
                rec["gene_name"] = gene["gene_name"]
            rec["_position"] = str(pos)
            out[oid] = rec
    for op in operons:
        oid = op["operon_id"]
        if oid in out:
            continue
        names = (op.get("gene_ids") or op.get("genes") or "").replace(";", ",")
        first_name = names.split(",")[0].strip() if names else ""
        gene = by_id.get(first_name, {}) if first_name else {}
        rec = {
            "operon_id": oid, "gene_id": gene.get("gene_id", first_name),
            "gene_name": gene.get("gene_name", ""),
            "contig": gene.get("contig") or op.get("contig", ""),
            "start": gene.get("start") or op.get("start", ""),
            "end": gene.get("end") or op.get("end", ""),
            "strand": gene.get("strand") or op.get("strand", ""),
        }
        if rec["start"] and rec["end"]:
            out[oid] = rec
    return out


def _build_promoters(operons: Sequence[dict[str, str]],
                     first: dict[str, dict[str, str]],
                     seqs: dict[str, str], window: int,
                     genome: str) -> list[dict[str, Any]]:
    promoters: list[dict[str, Any]] = []
    for op in operons:
        oid = op["operon_id"]
        fg = first.get(oid) or {}
        contig = str(fg.get("contig") or op.get("contig") or "")
        real = _find_contig(seqs, contig) if seqs else None
        seq = seqs.get(real, "") if real else ""
        start = _to_int(fg.get("start") or op.get("start"))
        end = _to_int(fg.get("end") or op.get("end"))
        strand = _strand_int(fg.get("strand") or op.get("strand"))
        wseq, wstart, wend, tss = _upstream_window(seq, start, end, strand, window)
        promoters.append({
            "genome": genome,
            "operon_id": oid,
            "operon_label": op.get("label", ""),
            "contig": real or contig,
            "strand": "1" if strand == 1 else "-1",
            "first_gene": fg.get("gene_id", ""),
            "first_gene_name": fg.get("gene_name", ""),
            "tss": tss,
            "window_seq": wseq,
            "window_start": wstart,
            "window_end": wend,
            "window_len": len(wseq),
            "unresolved": ("" if wseq else
                           ("sin primer gen" if not fg else
                            ("sin secuencia del contig" if not seq else
                             "ventana demasiado corta"))),
        })
    return promoters


def _coding_sequences(genes: Sequence[dict[str, str]],
                      seqs: dict[str, str], n: int, length: int,
                      rng: np.random.Generator) -> list[str]:
    """Fondo de regiones codificantes tomadas del genoma.

    Usa coordenadas de ``genes.tsv``; no exige una columna ``sequence``.
    Los CDS se leen en orientación de transcripción y se recortan a ``length``.
    """
    coding = [g for g in genes
              if (g.get("gene_type") or "CDS").upper() in {"CDS", "TRNA", "RRNA"}
              or not g.get("gene_type")]
    if not coding or not seqs:
        return []
    idx = rng.integers(0, len(coding), size=max(1, n))
    out: list[str] = []
    for i in idx:
        row = coding[int(i)]
        contig = _find_contig(seqs, str(row.get("contig") or ""))
        if not contig:
            continue
        seq = seqs[contig]
        start = _to_int(row.get("start"))
        end = _to_int(row.get("end"))
        if start <= 0 or end <= start:
            continue
        fragment = seq[max(0, start - 1):min(len(seq), end)]
        if not fragment:
            continue
        if _strand_int(row.get("strand")) < 0:
            fragment = revcomp(fragment)
        out.append(fragment[:length])
    return [s for s in out if len(s) >= KMER]


# ---------------------------------------------------------------------------
# PWM de sigma (reutiliza sigma_annotator sin modificarlo)
# ---------------------------------------------------------------------------
def _sigma_api() -> tuple[Any, Any]:
    try:
        from scripts.sigma.sigma_annotator import load_pwm_library, score_sigma
        return load_pwm_library, score_sigma
    except Exception:  # noqa: BLE001 - el módulo debe poder importarse igual
        return None, None


def _build_sigma_null(promoters: Sequence[dict[str, Any]],
                      coding: Sequence[str], pwms: dict[str, dict[str, Any]],
                      score_sigma: Any, rng: np.random.Generator) -> dict[str, dict[str, Any]]:
    pool = [p["window_seq"] for p in promoters if p.get("window_seq")]
    pool += [s for s in coding if s]
    if not pool or not pwms or score_sigma is None:
        return {}
    raw: dict[str, list[float]] = defaultdict(list)
    for _ in range(SIGMA_NULL_WINDOWS):
        seq = _shuffle(pool[int(rng.integers(0, len(pool)))], rng)
        for sigma, rec in pwms.items():
            hit = score_sigma(seq, rec, len(seq))
            if hit is not None:
                raw[sigma].append(float(hit["score"]))
    return {sigma: _null_stats(vals) for sigma, vals in raw.items()}


def _sigma_hit_sort_key(hit: dict[str, Any]) -> tuple[Any, ...]:
    return (float(hit["qvalue"]), float(hit["pvalue"]),
            -float(hit["z"]), -float(hit["score"]), hit["sigma"])


def _pick_sigma_hit(hits: Sequence[dict[str, Any]], prior_norm: str,
                    max_fdr: float) -> tuple[dict[str, Any] | None, bool]:
    """Mejor hit; el prior de especie solo desempata hits que ya pasan FDR.

    No puede convertir un hit no significativo en un sigma llamado: si ninguno
    pasa FDR, devuelve el mejor nominal y el llamador no asigna sigma.
    """
    if not hits:
        return None, False
    passing = [h for h in hits if float(h["qvalue"]) <= float(max_fdr)]
    pool = passing or list(hits)
    best = min(pool, key=_sigma_hit_sort_key)
    used_prior = False
    if passing and prior_norm:
        prior_hit = next((h for h in passing
                          if h.get("sigma_norm") == prior_norm), None)
        if (prior_hit is not None and prior_hit is not best
                and float(prior_hit["qvalue"])
                <= float(best["qvalue"]) * 1.20 + 1e-12):
            best = prior_hit
            used_prior = True
    return best, used_prior


def _scan_sigma(promoters: Sequence[dict[str, Any]],
                pwms: dict[str, dict[str, Any]],
                null: dict[str, dict[str, Any]],
                score_sigma: Any, max_fdr: float, *,
                sigma_inventory: dict[str, Any] | None = None,
                prior: dict[str, dict[str, Any]] | None = None,
                use_species_inventory: bool = True) -> list[dict[str, Any]]:
    """Escanea las PWMs de referencia como prior/discriminador.

    El inventario de la especie decide qué ``sigma_type`` puede nombrarse. Las
    PWMs de referencia se puntúan siempre (son evidencia), pero con
    ``use_species_inventory=True`` solo un sigma presente en el inventario
    puede producir ``known_sigma``. Si no hay inventario, el llamado se marca
    ``sigma_source=reference_only``.
    """
    inventory = sigma_inventory or {}
    present = set((inventory.get("types") or {}).keys())
    inventory_available = bool(inventory.get("available")) and bool(present)
    prior = prior or {}
    rows: list[dict[str, Any]] = []
    for p in promoters:
        prior_rec = prior.get(p["operon_id"]) or {}
        prior_sigma = str(prior_rec.get("sigma") or "")
        prior_norm = sigma_type_norm(prior_sigma)
        prior_supported = ""
        if prior_sigma and inventory_available:
            prior_supported = "yes" if prior_norm in present else "no"
        base = {
            "genome": p["genome"], "operon_id": p["operon_id"],
            "operon_label": p["operon_label"], "contig": p["contig"],
            "strand": p["strand"], "first_gene": p["first_gene"],
            "first_gene_name": p["first_gene_name"], "tss": p["tss"],
            "window_start": p["window_start"], "window_end": p["window_end"],
            "window_len": p["window_len"],
            "motif_type": "unresolved", "motif_id": "", "pwm_source": "",
            "sigma": "", "kmer": "",
            "treemm_motif": "",
            "motif_orientation": "", "pwm_sigma_best": "", "pwm_score": "",
            "pwm_z": "", "pwm_pvalue": "", "pwm_qvalue": "",
            "pwm_sigma_species_present": "",
            "sigma_species_present": "no", "sigma_source": "",
            "sigma_evidence": "",
            "learned_pwm_best": "", "learned_pwm_width": "",
            "learned_pwm_n_sites": "", "learned_pwm_score": "",
            "learned_pwm_z": "", "learned_pwm_pvalue": "",
            "learned_pwm_qvalue": "", "learned_claim_level": "",
            "species_sigma_prior": prior_sigma,
            "species_sigma_prior_status": str(prior_rec.get("status") or ""),
            "species_sigma_prior_supported": prior_supported,
            "kmer_count": "", "kmer_background_count": "", "kmer_expected": "",
            "kmer_fold": "", "kmer_pvalue": "", "kmer_qvalue": "",
            "site_seq": "", "site_offset": "", "dist_to_tss": "",
            "status": "unresolved", "evidence": "",
        }
        if not p.get("window_seq") or p.get("unresolved"):
            base["evidence"] = p.get("unresolved") or "sin ventana"
            rows.append(base)
            continue
        hits: list[dict[str, Any]] = []
        if pwms and score_sigma is not None:
            for sigma, rec in pwms.items():
                hit = score_sigma(p["window_seq"], rec, len(p["window_seq"]))
                if hit is None:
                    continue
                pval = _empirical_p(float(hit["score"]), null.get(sigma, {}).get("sorted", np.array([])))
                stats = null.get(sigma) or {}
                sd = float(stats.get("sd") or 0.0)
                z = ((float(hit["score"]) - float(stats.get("mean") or 0.0)) / sd
                     if sd > 0 else 0.0)
                norm = sigma_type_norm(sigma)
                hits.append({
                    "sigma": sigma, "sigma_norm": norm,
                    "species_present": norm in present,
                    "score": float(hit["score"]),
                    "z": float(z), "pvalue": float(pval), "hit": hit,
                })
        if not hits:
            base["evidence"] = "sin PWMs de sigma evaluables"
            rows.append(base)
            continue

        qs = _bh_fdr([h["pvalue"] for h in hits])
        for h, q in zip(hits, qs):
            h["qvalue"] = float(q)
        best_all = min(hits, key=_sigma_hit_sort_key)
        base.update({
            "pwm_sigma_best": best_all["sigma"],
            "pwm_score": round(best_all["score"], 4),
            "pwm_z": round(best_all["z"], 4),
            "pwm_pvalue": round(best_all["pvalue"], 6),
            "pwm_qvalue": round(best_all["qvalue"], 6),
            "pwm_sigma_species_present": ("yes" if best_all["species_present"]
                                          else "no"),
        })

        if use_species_inventory and inventory_available:
            eligible = [h for h in hits if h["species_present"]]
        else:
            eligible = list(hits)
        best, _used_prior = _pick_sigma_hit(eligible, prior_norm, max_fdr)

        if best is not None and float(best["qvalue"]) <= float(max_fdr):
            hit = best["hit"]
            dist = int(abs(hit.get("dist_to_start") or 0))
            site = hit.get("downstream_box") or hit.get("upstream_box") or ""
            source = ("species_inventory" if best["species_present"]
                      else "reference_only")
            evidence = (f"PWM {best['sigma']} q={best['qvalue']:.4g} "
                        f"p={best['pvalue']:.4g} z={best['z']:.2f}; "
                        f"arquitectura={hit.get('arch', '')}; "
                        f"espaciador={hit.get('spacer', '')}; "
                        f"sigma_source={source}")
            if best_all is not best:
                evidence += (f"; mejor referencia bruta={best_all['sigma']} "
                             f"q={best_all['qvalue']:.4g}")
            if prior_sigma:
                same = prior_norm == best["sigma_norm"]
                evidence += (f"; prior_especie={prior_sigma} "
                             f"({'coincide' if same else 'no gold'})")
            base.update({
                "motif_type": "known_sigma", "sigma": best["sigma"],
                "motif_id": f"sigma:{best['sigma']}",
                "pwm_source": "reference_sigma",
                "motif_orientation": "+", "site_seq": site,
                "site_offset": -dist, "dist_to_tss": dist,
                "status": "candidate",
                "sigma_species_present": ("yes" if best["species_present"]
                                          else "no"),
                "sigma_source": source, "sigma_evidence": source,
                "evidence": evidence,
            })
        elif best_all["species_present"]:
            base["sigma_species_present"] = "yes"
            base["evidence"] = (
                f"sin sigma de la especie con q<={max_fdr}; mejor sigma "
                f"presente {best_all['sigma']} q={best_all['qvalue']:.4g}; "
                "no se asigna un sigma no significativo")
        else:
            base["sigma_source"] = "reference_only"
            base["sigma_evidence"] = "reference_only"
            base["sigma_species_present"] = "no"
            inv_text = ", ".join(inventory.get("types_display") or []) or (
                "sin inventario" if inventory_available
                else "inventario ausente/vacío")
            base["evidence"] = (
                f"sin PWM de un sigma presente en el inventario ({inv_text}) "
                f"con q<={max_fdr}; mejor referencia={best_all['sigma']} "
                f"q={best_all['qvalue']:.4g}; no se nombra un sigma de la "
                "especie (reference_only)")
        rows.append(base)
    return rows


# ---------------------------------------------------------------------------
# Enriquecimiento explícito de 6-mers
# ---------------------------------------------------------------------------
def _count_kmers(seqs: Sequence[str], k: int = KMER) -> Counter[str]:
    counts: Counter[str] = Counter()
    for seq in seqs:
        if not seq:
            continue
        for i in range(0, len(seq) - k + 1):
            kmer = seq[i:i + k]
            if all(ch in "ACGT" for ch in kmer):
                counts[kmer] += 1
    return counts


def _kmer_enrichment(promoters: Sequence[dict[str, Any]],
                     coding: Sequence[str], rng: np.random.Generator,
                     min_count: int) -> tuple[dict[str, dict[str, Any]], dict[str, Any]]:
    target = [p["window_seq"] for p in promoters if p.get("window_seq")]
    if not target:
        return {}, {"n_target_positions": 0, "n_background_positions": 0,
                    "n_kmers_tested": 0, "n_significant": 0}
    background = [_shuffle(seq, rng) for seq in target]
    if coding:
        n_coding = max(len(target), 100)
        idx = rng.integers(0, len(coding), size=n_coding)
        background += [coding[int(i)] for i in idx]
    target_counts = _count_kmers(target)
    bg_counts = _count_kmers(background)
    target_total = sum(target_counts.values())
    bg_total = sum(bg_counts.values())
    if target_total == 0:
        return {}, {"n_target_positions": 0, "n_background_positions": bg_total,
                    "n_kmers_tested": 0, "n_significant": 0}
    tested = [(kmer, c) for kmer, c in target_counts.items() if c >= max(1, min_count)]
    pvals: list[float] = []
    info: dict[str, dict[str, Any]] = {}
    for kmer, count in tested:
        bg_count = int(bg_counts.get(kmer, 0))
        # Suavizado mínimo: el denominador debe ser el total observado,
        # no total + 4^k (eso inventaría una masa enorme de kmers ausentes).
        alpha = 1e-6
        p_bg = (bg_count + alpha) / (bg_total + alpha * 4 ** KMER)
        expected = p_bg * target_total
        pval = _poisson_sf(int(count), expected)
        pvals.append(pval)
        info[kmer] = {
            "kmer": kmer, "count": int(count), "background_count": bg_count,
            "expected": expected, "fold": (count / expected if expected > 0 else 0.0),
            "pvalue": pval,
        }
    qs = _bh_fdr(pvals)
    for (kmer, _), q in zip(tested, qs):
        info[kmer]["qvalue"] = float(q)
    significant = sum(1 for rec in info.values()
                      if rec.get("qvalue", 1.0) < 0.05)
    return info, {
        "n_target_positions": target_total,
        "n_background_positions": bg_total,
        "n_kmers_tested": len(tested),
        "n_significant": significant,
    }


def _kmer_entropy(kmer: str) -> float:
    """Entropía de Shannon (bits) del k-mer; filtra baja complejidad."""
    counts = Counter(kmer)
    n = float(len(kmer))
    return -sum((c / n) * math.log2(c / n) for c in counts.values())


def _best_kmer(seq: str, table: dict[str, dict[str, Any]],
               max_fdr: float) -> dict[str, Any] | None:
    best: tuple[Any, ...] | None = None
    best_rec: dict[str, Any] | None = None
    for pos in range(0, len(seq) - KMER + 1):
        kmer = seq[pos:pos + KMER]
        rec = table.get(kmer)
        if not rec or float(rec.get("qvalue", 1.0)) > max_fdr:
            continue
        # Un homopolímero o un 6-mer de baja complejidad no es un motivo
        # descubierto: se excluye de la llamada novel_kmer.
        if _kmer_entropy(kmer) < 1.5:
            continue
        # Un enriquecimiento de composición (AT-rico) sin efecto de tamaño
        # suficiente tampoco se llama motivo novel.
        if float(rec.get("fold", 0.0)) < KMER_MIN_FOLD:
            continue
        dist = int(round(abs(pos + KMER / 2.0 - len(seq))))
        key = (float(rec["qvalue"]), -float(rec["fold"]),
               -int(rec["count"]), dist, pos, kmer)
        if best is None or key < best:
            best = key
            best_rec = {**rec, "pos": pos, "dist_to_tss": dist, "site_seq": kmer}
    return best_rec


def _attach_kmers(rows: list[dict[str, Any]],
                  promoters: Sequence[dict[str, Any]],
                  table: dict[str, dict[str, Any]], max_fdr: float) -> None:
    by_oid = {p["operon_id"]: p for p in promoters}
    for row in rows:
        p = by_oid.get(row["operon_id"])
        if not p or not p.get("window_seq"):
            continue
        best = _best_kmer(p["window_seq"], table, max_fdr)
        if not best:
            continue
        row.update({
            "kmer": best["kmer"],
            "kmer_count": best["count"],
            "kmer_background_count": best["background_count"],
            "kmer_expected": round(float(best["expected"]), 4),
            "kmer_fold": round(float(best["fold"]), 4),
            "kmer_pvalue": round(float(best["pvalue"]), 6),
            "kmer_qvalue": round(float(best["qvalue"]), 6),
        })
        if row["motif_type"] == "unresolved":
            dist = int(best["dist_to_tss"])
            row.update({
                "motif_type": "novel_kmer", "sigma": "novel_kmer",
                "motif_id": f"novel_kmer:{best['kmer']}",
                "motif_orientation": "+", "site_seq": best["site_seq"],
                "site_offset": -dist, "dist_to_tss": dist,
                "status": "candidate",
                # Un 6-mer no es un sigma_type: no herede la procedencia de la
                # PWM de referencia que no llegó a asignar sigma.
                "sigma_species_present": "no",
                "sigma_source": "", "sigma_evidence": "",
                "evidence": (f"sin PWM sigma con q<={max_fdr}; "
                             f"6-mer enriquecido {best['kmer']} "
                             f"count={best['count']} fold={best['fold']:.2f} "
                             f"q={best['qvalue']:.4g}; "
                             "NO es un motivo MEME/TREEMM"),
            })


# ---------------------------------------------------------------------------
# TF: inventario y PWMs
# ---------------------------------------------------------------------------
def load_tf_pwms(path: Path) -> dict[str, dict[str, Any]]:
    out: dict[str, dict[str, Any]] = {}
    for row in _read_tsv(path):
        tf = (row.get("tf") or "").strip()
        if not tf:
            continue
        try:
            matrix = np.asarray(json.loads(row.get("pwm") or "[]"), dtype=float)
        except (ValueError, TypeError, json.JSONDecodeError):
            continue
        width = _to_int(row.get("width"), matrix.shape[0] if matrix.ndim == 2 else 0)
        if matrix.ndim != 2 or matrix.shape[0] != width or matrix.shape[1] != 4:
            continue
        if not np.isfinite(matrix).all():
            continue
        padded = np.full((width, 5), -6.0, dtype=np.float32)
        padded[:, :4] = matrix.astype(np.float32)
        rev = padded[::-1][:, _RC_CODES].copy()
        out[_norm_name(tf)] = {
            "tf": tf, "width": width, "consensus": row.get("consensus", ""),
            "n_sites": _to_int(row.get("n_sites")),
            "info_bits": _to_float(row.get("info_bits")),
            "matrix": padded, "matrix_rc": rev,
        }
    return out


def _learned_pwm_candidates(data_root: Path, genome: str,
                            out_dir: Path) -> list[Path]:
    """Rutas candidatas de ``learned_pwms.tsv`` cuando no se da una explícita."""
    out_dir = Path(out_dir)
    genome = str(genome)
    names = ("sigma_pwm_learning", genome, "learned_pwms.tsv")
    candidates: list[Path] = []
    if out_dir.parent.name == MODULE_ID:
        candidates.append(out_dir.parent.parent.joinpath(*names))
    candidates.append(out_dir.parent.joinpath(*names))
    candidates.append(Path(data_root).parent.joinpath("out", *names))
    # Deduplicar conservando el orden.
    seen: set[str] = set()
    unique: list[Path] = []
    for path in candidates:
        key = str(path)
        if key not in seen:
            seen.add(key)
            unique.append(path)
    return unique


def resolve_learned_pwm_path(data_root: Path, genome: str, out_dir: Path,
                             raw: str = "") -> Path:
    """Resuelve ``learned_pwm_path`` o, si está vacío, la ruta convencional.

    La convención es ``out/sigma_pwm_learning/<genoma>/learned_pwms.tsv``.
    ``out_dir`` suele ser ``out/sigma_general/<genoma>``, de donde se deriva la
    raíz ``out/``. Un archivo ausente no es un error: el llamador solo advierte.
    """
    text = str(raw or "").strip()
    if text:
        path = Path(text)
        return path if path.is_absolute() else _resolve_path(data_root, text)
    candidates = _learned_pwm_candidates(data_root, genome, out_dir)
    for path in candidates:
        if path.exists():
            return path
    return candidates[0]


def load_learned_pwms(path: Path) -> dict[str, dict[str, Any]]:
    """Carga las PWMs ``status=learned`` de ``sigma_pwm_learning``.

    El formato de ``pwm`` es el mismo que ``tf_pwms.tsv``: lista de ``width``
    filas × 4 bases en log-odds (``log2(p/0.25)``). Las filas
    ``not_checked``/sin PWM válida se descartan: no se inventan matrices. La
    clave es ``motif_class``; no se usa el nombre de ninguna PWM de referencia.
    """
    out: dict[str, dict[str, Any]] = {}
    path = Path(path)
    for row in _read_tsv(path):
        status = str(row.get("status") or "").strip().casefold()
        if status != LEARNED_STATUS:
            continue
        motif_class = str(row.get("motif_class") or "").strip()
        if not motif_class:
            continue
        try:
            matrix = np.asarray(json.loads(row.get("pwm") or "[]"), dtype=float)
        except (ValueError, TypeError, json.JSONDecodeError):
            continue
        if matrix.ndim != 2 or matrix.shape[1] != 4:
            continue
        width = _to_int(row.get("width"), int(matrix.shape[0]))
        if width < 1 or matrix.shape[0] != width:
            continue
        if not np.isfinite(matrix).all():
            continue
        padded = np.full((width, 5), -6.0, dtype=np.float32)
        padded[:, :4] = matrix.astype(np.float32)
        rev = padded[::-1][:, _RC_CODES].copy()
        out[motif_class] = {
            "motif_class": motif_class,
            "width": width,
            "consensus": row.get("consensus", ""),
            "n_sites": _to_int(row.get("n_sites")),
            "info_bits": _to_float(row.get("info_bits")),
            "source": row.get("source", ""),
            "evidence": row.get("evidence", ""),
            "claim_level": row.get("claim_level", "") or LEARNED_CLAIM_LEVEL,
            "status": LEARNED_STATUS,
            "matrix": padded,
            "matrix_rc": rev,
        }
    return out


def _load_regulon(path: Path) -> dict[str, Any]:
    if not path.exists():
        return {}
    try:
        return json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return {}


def load_tf_inventory(data_root: Path, genome: str,
                      pwms: dict[str, dict[str, Any]]) -> list[dict[str, Any]]:
    """Inventario TF desde candidates y/o regulon; nunca desde PWMs solas."""
    base = data_root / "regulation" / genome
    entries: dict[str, dict[str, Any]] = {}

    def add(name: Any, source: str, confidence: str = "") -> None:
        text = str(name or "").strip()
        if not text:
            return
        key = _norm_name(text)
        rec = entries.setdefault(key, {"name": text, "sources": set(),
                                       "confidence": ""})
        rec["sources"].add(source)
        if confidence and not rec["confidence"]:
            rec["confidence"] = confidence

    for row in _read_tsv(data_root / "tf_candidates" / genome / "tf_candidates.tsv"):
        flag = (row.get("tf_candidate") or "").strip().lower()
        status = (row.get("status") or "").strip().lower()
        if flag in {"yes", "true", "1", "si", "sí"} or status == "candidate":
            add(row.get("gene") or row.get("protein_id"), "candidates",
                row.get("confidence", ""))
    regulon = _load_regulon(base / "regulon.json")
    for key in ("tfs_modeled", "tfs_present"):
        for name in regulon.get(key) or []:
            add(name, "regulon")
    for edge in regulon.get("edges") or []:
        if isinstance(edge, dict):
            add(edge.get("tf"), "regulon")

    out: list[dict[str, Any]] = []
    for key, rec in entries.items():
        pwm = pwms.get(key)
        if pwm is None:
            # También aceptar coincidencia por nombre exacto normalizado.
            pwm = next((p for k, p in pwms.items() if k == key), None)
        tf = pwm["tf"] if pwm else rec["name"]
        out.append({
            "tf": tf, "pwm": pwm, "sources": sorted(rec["sources"]),
            "confidence": rec["confidence"],
        })
    # Fusionar duplicados que colapsan al mismo PWM.
    merged: dict[str, dict[str, Any]] = {}
    for rec in out:
        key = _norm_name(rec["tf"])
        if key in merged:
            merged[key]["sources"] = sorted(set(merged[key]["sources"])
                                            | set(rec["sources"]))
        else:
            merged[key] = rec
    return sorted(merged.values(), key=lambda r: _norm_name(r["tf"]))


# ---------------------------------------------------------------------------
# Escaneo de TFBS con NumPy
# ---------------------------------------------------------------------------
def _encode(seq: str) -> np.ndarray:
    raw = np.frombuffer(seq.encode("ascii", "replace"), dtype=np.uint8)
    return _TABLE[raw]


def _encode_windows(seqs: Sequence[str], length: int | None = None) -> np.ndarray:
    if not seqs:
        return np.zeros((0, 0), dtype=np.int8)
    L = int(length) if length else max(len(s) for s in seqs)
    codes = np.full((len(seqs), L), 4, dtype=np.int8)
    for i, seq in enumerate(seqs):
        if seq:
            codes[i, L - len(seq):] = _encode(seq)
    return codes


def _score_positions(codes: np.ndarray, matrix: np.ndarray) -> np.ndarray:
    """Score de una PWM en cada posición; maneja N como penalización."""
    if codes.ndim == 1:
        codes = codes[None, :]
    n, L = codes.shape
    width = matrix.shape[0]
    if L < width:
        return np.zeros((n, 0), dtype=np.float32)
    view = np.lib.stride_tricks.sliding_window_view(codes, width, axis=1)
    out = np.empty((n, L - width + 1), dtype=np.float32)
    k = np.arange(width, dtype=np.int64)
    for start in range(0, n, TF_CHUNK):
        block = view[start:start + TF_CHUNK]
        out[start:start + block.shape[0]] = matrix[k, block].sum(axis=2)
    return out


def _best_sites(codes: np.ndarray, pwm: dict[str, Any]) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    fwd = _score_positions(codes, pwm["matrix"])
    rev = _score_positions(codes, pwm["matrix_rc"])
    if fwd.size == 0:
        n = codes.shape[0]
        return (np.full(n, -np.inf), np.zeros(n, dtype=int),
                np.array(["+"] * n, dtype=object))
    jf = fwd.argmax(axis=1)
    jr = rev.argmax(axis=1)
    sf = fwd[np.arange(fwd.shape[0]), jf]
    sr = rev[np.arange(rev.shape[0]), jr]
    use_rev = sr > sf
    scores = np.where(use_rev, sr, sf)
    pos = np.where(use_rev, jr, jf)
    ori = np.where(use_rev, "-", "+")
    return scores, pos.astype(int), ori


def _scan_tfbs(promoters: Sequence[dict[str, Any]],
               inventory: Sequence[dict[str, Any]],
               rng: np.random.Generator, max_fdr: float,
               max_tfbs: int, genome: str) -> tuple[list[dict[str, Any]],
                                                    list[dict[str, Any]], dict[str, Any]]:
    no_pwm: list[dict[str, Any]] = []
    for entry in inventory:
        if entry.get("pwm") is None:
            no_pwm.append({
                "genome": genome, "tf": entry["tf"],
                "tf_source": "+".join(entry["sources"]), "pwm_status": "no_pwm",
                "pwm_width": "", "pwm_consensus": "", "pwm_n_sites": "",
                "operon_id": "", "operon_label": "", "contig": "", "strand": "",
                "site_seq": "", "site_offset": "", "dist_to_tss": "",
                "orientation": "", "score": "", "z": "", "pvalue": "",
                "qvalue": "", "fdr_scope": "tf_per_promoter",
                "pass_fdr": "no", "status": "no_pwm",
                "evidence": ("sin PWM en data/regulondb/gt/tf_pwms.tsv: "
                             "no se inventa sitio"),
            })
    pwm_entries = [e for e in inventory if e.get("pwm") is not None]
    valid = [p for p in promoters if p.get("window_seq") and len(p["window_seq"]) >= KMER]
    if not pwm_entries or not valid:
        return [], no_pwm, {"n_tf_inventory": len(inventory),
                            "n_tf_with_pwm": len(pwm_entries),
                            "n_tf_no_pwm": len(no_pwm),
                            "n_tfbs_tested": 0, "n_tfbs_written": 0,
                            "n_tfbs_pass_fdr": 0}

    length = max(len(p["window_seq"]) for p in valid)
    codes = _encode_windows([p["window_seq"] for p in valid], length)
    null_seqs = []
    for _ in range(TF_NULL_WINDOWS):
        seq = valid[int(rng.integers(0, len(valid)))]["window_seq"]
        null_seqs.append(_shuffle(seq, rng))
    null_codes = _encode_windows(null_seqs, length)

    by_operon: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for entry in pwm_entries:
        pwm = entry["pwm"]
        if pwm["width"] > length:
            continue
        scores, positions, orientations = _best_sites(codes, pwm)
        null_scores, _, _ = _best_sites(null_codes, pwm)
        null_sorted = np.sort(np.asarray(null_scores, dtype=float))
        stats = _null_stats(null_sorted)
        for i, prom in enumerate(valid):
            score = float(scores[i])
            pval = _empirical_p(score, null_sorted)
            sd = float(stats["sd"])
            z = ((score - float(stats["mean"])) / sd) if sd > 0 else 0.0
            pos = int(positions[i])
            width = int(pwm["width"])
            ori = str(orientations[i])
            dist = int(round(abs(pos + width / 2.0 - length)))
            raw_site = prom["window_seq"][pos:pos + width] if pos >= 0 else ""
            site = revcomp(raw_site) if ori == "-" else raw_site
            by_operon[prom["operon_id"]].append({
                "genome": genome, "tf": entry["tf"],
                "tf_source": "+".join(entry["sources"]), "pwm_status": "pwm",
                "pwm_width": width, "pwm_consensus": pwm.get("consensus", ""),
                "pwm_n_sites": pwm.get("n_sites", ""),
                "operon_id": prom["operon_id"],
                "operon_label": prom["operon_label"], "contig": prom["contig"],
                "strand": prom["strand"], "site_seq": site,
                "site_offset": int(pos - length), "dist_to_tss": dist,
                "orientation": ori, "score": round(score, 4),
                "z": round(z, 4), "pvalue": round(pval, 6),
                "qvalue": "", "fdr_scope": "tf_per_promoter",
                "pass_fdr": "no", "status": "candidate", "evidence": "",
                "_pvalue": pval,
            })

    rows: list[dict[str, Any]] = []
    m_by_operon = {oid: len(v) for oid, v in by_operon.items()}
    for oid, hits in by_operon.items():
        qs = _bh_fdr([h["_pvalue"] for h in hits])
        for h, q in zip(hits, qs):
            h["qvalue"] = round(float(q), 6)
            h["pass_fdr"] = "yes" if q <= max_fdr else "no"
            h["evidence"] = (
                f"PWM {h['tf']} q={q:.4g} p={h['_pvalue']:.4g} "
                f"(BH por promotor, m={m_by_operon[oid]}); "
                f"dist_TSS={h['dist_to_tss']} pb; orientación={h['orientation']}; "
                "candidato de sitio, no unión demostrada")
            rows.append(h)
    rows.sort(key=lambda r: (float(r["qvalue"]), float(r["pvalue"]),
                             -float(r["score"]), r["tf"]))
    for rank, row in enumerate(rows, start=1):
        row["rank"] = rank
        row.pop("_pvalue", None)
    n_all = len(rows)
    n_pass = sum(1 for r in rows if r["pass_fdr"] == "yes")
    rows = rows[:max(1, int(max_tfbs))]
    return rows, no_pwm, {
        "n_tf_inventory": len(inventory), "n_tf_with_pwm": len(pwm_entries),
        "n_tf_no_pwm": len(no_pwm), "n_tfbs_tested": n_all,
        "n_tfbs_written": len(rows), "n_tfbs_pass_fdr": n_pass,
    }


# ---------------------------------------------------------------------------
# Rama C: PWMs aprendidas (novel_learned, sin nombre de sigma)
# ---------------------------------------------------------------------------
def _scan_learned_pwms(promoters: Sequence[dict[str, Any]],
                       pwms: dict[str, dict[str, Any]],
                       seed: int, max_fdr: float
                       ) -> tuple[dict[str, dict[str, Any]], dict[str, Any]]:
    """Escanea cada promotor con las PWMs aprendidas y devuelve el mejor hit.

    Para cada promotor se calcula un p-valor empírico contra
    ``LEARNED_NULL_WINDOWS`` shuffles de las ventanas de promotor y se aplica
    BH **por promotor** entre las PWMs aprendidas evaluables. Devuelve el mejor
    hit por operón (pase o no FDR) para poder registrar su evidencia, pero la
    asignación de ``novel_learned`` la decide el llamador con ``max_fdr``.
    Usa un generador propio para no alterar los shuffles de otras ramas.
    """
    valid = [p for p in promoters if p.get("window_seq")]
    metrics: dict[str, Any] = {
        "n_learned_pwms": len(pwms),
        "n_learned_pwms_evaluated": 0,
        "n_promoters_scanned": len(valid),
        "n_promoters_learned_evaluated": 0,
        "n_promoters_learned_pass_fdr": 0,
        "n_learned_null_windows": 0,
    }
    if not valid or not pwms:
        return {}, metrics
    length = max(len(p["window_seq"]) for p in valid)
    codes = _encode_windows([p["window_seq"] for p in valid], length)
    rng = np.random.default_rng(int(seed) + LEARNED_SEED_OFFSET)
    null_seqs = [_shuffle(valid[int(rng.integers(0, len(valid)))]["window_seq"],
                          rng)
                 for _ in range(LEARNED_NULL_WINDOWS)]
    null_codes = _encode_windows(null_seqs, length)
    metrics["n_learned_null_windows"] = len(null_seqs)

    by_operon: dict[str, list[dict[str, Any]]] = defaultdict(list)
    n_evaluated = 0
    for motif_class in sorted(pwms):
        pwm = pwms[motif_class]
        width = int(pwm["width"])
        if width > length:
            continue
        n_evaluated += 1
        scores, positions, orientations = _best_sites(codes, pwm)
        null_scores, _, _ = _best_sites(null_codes, pwm)
        null_sorted = np.sort(np.asarray(null_scores, dtype=float))
        stats = _null_stats(null_sorted)
        sd = float(stats["sd"])
        for i, prom in enumerate(valid):
            score = float(scores[i])
            if not np.isfinite(score):
                continue
            pval = _empirical_p(score, null_sorted)
            z = ((score - float(stats["mean"])) / sd) if sd > 0 else 0.0
            pos = int(positions[i])
            ori = str(orientations[i])
            # ``_encode_windows`` rellena a la izquierda las ventanas cortas:
            # el índice del sitio se corrige antes de cortar la secuencia real.
            pad = length - len(prom["window_seq"])
            pos_seq = pos - pad
            if pos_seq < 0:
                continue
            raw_site = prom["window_seq"][pos_seq:pos_seq + width]
            if len(raw_site) != width:
                continue
            site = revcomp(raw_site) if ori == "-" else raw_site
            dist = int(round(abs(pos_seq + width / 2.0
                                 - len(prom["window_seq"]))))
            by_operon[prom["operon_id"]].append({
                "motif_class": motif_class,
                "width": width,
                "n_sites": pwm.get("n_sites", ""),
                "consensus": pwm.get("consensus", ""),
                "claim_level": pwm.get("claim_level", "") or LEARNED_CLAIM_LEVEL,
                "score": score, "z": float(z),
                "pvalue": float(pval), "qvalue": 1.0,
                "orientation": ori, "site_seq": site,
                "site_offset": int(pos_seq - len(prom["window_seq"])),
                "dist_to_tss": dist,
            })

    best_by_operon: dict[str, dict[str, Any]] = {}
    n_pass = 0
    for oid, hits in by_operon.items():
        qs = _bh_fdr([h["pvalue"] for h in hits])
        for hit, q in zip(hits, qs):
            hit["qvalue"] = float(q)
        best = min(hits, key=lambda h: (
            float(h["qvalue"]), float(h["pvalue"]), -float(h["z"]),
            -float(h["score"]), h["motif_class"]))
        best_by_operon[oid] = best
        if float(best["qvalue"]) <= float(max_fdr):
            n_pass += 1
    metrics.update({
        "n_learned_pwms_evaluated": n_evaluated,
        "n_promoters_learned_evaluated": len(best_by_operon),
        "n_promoters_learned_pass_fdr": n_pass,
    })
    return best_by_operon, metrics


def _apply_learned_hits(rows: list[dict[str, Any]],
                        hits: dict[str, dict[str, Any]],
                        max_fdr: float) -> None:
    """Marca ``novel_learned`` solo donde no hay un sigma conocido.

    La rama es adicional: una fila ``known_sigma`` conserva su
    ``motif_type``/``sigma`` y solo registra la evidencia aprendida en las
    columnas ``learned_*``. Nunca escribe ``sigma`` ni ``sigma_source``.
    """
    for row in rows:
        hit = hits.get(row.get("operon_id", ""))
        if not hit:
            continue
        row.update({
            "learned_pwm_best": hit["motif_class"],
            "learned_pwm_width": int(hit["width"]),
            "learned_pwm_n_sites": hit.get("n_sites", ""),
            "learned_pwm_score": round(float(hit["score"]), 4),
            "learned_pwm_z": round(float(hit["z"]), 4),
            "learned_pwm_pvalue": round(float(hit["pvalue"]), 6),
            "learned_pwm_qvalue": round(float(hit["qvalue"]), 6),
            "learned_claim_level": hit.get("claim_level", ""),
        })
        if row.get("motif_type") != "unresolved":
            continue
        if float(hit["qvalue"]) > float(max_fdr):
            continue
        row.update({
            "motif_type": "novel_learned",
            "motif_id": f"learned:{hit['motif_class']}",
            "pwm_source": "learned",
            "sigma": "",
            "sigma_species_present": "no",
            "sigma_source": "",
            "sigma_evidence": "",
            "motif_orientation": str(hit["orientation"]),
            "site_seq": str(hit["site_seq"]),
            "site_offset": int(hit["site_offset"]),
            "dist_to_tss": int(hit["dist_to_tss"]),
            "status": "candidate",
            "evidence": (
                f"PWM aprendida {hit['motif_class']} "
                f"(claim={hit.get('claim_level') or LEARNED_CLAIM_LEVEL}, "
                f"n_sites={hit.get('n_sites', '')}) q={float(hit['qvalue']):.4g} "
                f"p={float(hit['pvalue']):.4g} z={float(hit['z']):.2f}; "
                f"dist_TSS={int(hit['dist_to_tss'])} pb; "
                f"orientación={hit['orientation']}; pwm_source=learned; "
                "motivo de novo, NO es un sigma_type; sin validación "
                "independiente (la PWM se aprendió de los promotores de "
                "sigma_general)"),
        })


def _meme_from_tfs(pwms: dict[str, dict[str, Any]], path: Path) -> int:
    """Escribe un archivo MEME mínimo desde las PWMs de TF (log-odds)."""
    lines = ["MEME version 4", "", "ALPHABET= ACGT", "",
             "strands: + -", "", "Background letter frequencies",
             "A 0.25 C 0.25 G 0.25 T 0.25", ""]
    n = 0
    for tf, rec in pwms.items():
        matrix = rec.get("matrix")
        if matrix is None or getattr(matrix, "ndim", 0) != 2:
            continue
        if int(matrix.shape[1]) < 4:
            continue
        matrix = matrix[:, :4]
        width = int(matrix.shape[0])
        name = re.sub(r"\s+", "_", str(tf))
        lines += [f"MOTIF {name} {width}", "",
                  f"letter-probability matrix: alength= 4 w= {width} "
                  f"nsites= 10 E= 1e-9"]
        for col in matrix:
            vals = np.asarray(col, dtype=float)
            vals = np.exp(vals - float(np.max(vals)))
            vals = vals / max(1e-12, float(vals.sum()))
            lines.append(" ".join(f"{float(v):.6f}" for v in vals))
        lines.append("")
        n += 1
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return n


def _fimo_scan(promoters: Sequence[dict[str, Any]],
               inventory: Sequence[dict[str, Any]],
               pwms: dict[str, dict[str, Any]], out_dir: Path,
               max_fdr: float, max_tfbs: int, genome: str
               ) -> tuple[list[dict[str, Any]], list[dict[str, Any]],
                          dict[str, Any]]:
    """Escanea TFBS con FIMO si el wrapper local está disponible."""
    root = Path(__file__).resolve().parents[2]
    binary = root / "tools" / "bin" / "fimo"
    if not binary.is_file():
        return [], [], {"ok": False, "reason": "tools/bin/fimo no existe",
                        "source": "fimo"}
    valid = [p for p in promoters if p.get("window_seq")]
    no_pwm = [{"genome": genome, "tf": e["tf"],
               "tf_source": "+".join(e["sources"]), "pwm_status": "no_pwm",
               "pwm_width": "", "pwm_consensus": "", "pwm_n_sites": "",
               "operon_id": "", "operon_label": "", "contig": "", "strand": "",
               "site_seq": "", "site_offset": "", "dist_to_tss": "",
               "orientation": "", "score": "", "z": "", "pvalue": "",
               "qvalue": "", "fdr_scope": "tf_per_promoter",
               "pass_fdr": "no", "status": "no_pwm",
               "evidence": "sin PWM: FIMO no puede inventar un sitio"}
              for e in inventory if e.get("pwm") is None]
    if not valid or not pwms:
        return [], no_pwm, {"ok": False, "reason": "sin ventanas/PWMs",
                            "source": "fimo"}
    fimo_dir = out_dir / "fimo"
    fimo_dir.mkdir(parents=True, exist_ok=True)
    motif_path = fimo_dir / "motifs.meme"
    n_motifs = _meme_from_tfs(pwms, motif_path)
    if not n_motifs:
        return [], no_pwm, {"ok": False, "reason": "sin motivos MEME",
                            "source": "fimo"}
    fa_path = fimo_dir / "promoters.fa"
    by_id: dict[str, dict[str, Any]] = {}
    with fa_path.open("w", encoding="utf-8") as fh:
        for i, p in enumerate(valid):
            # FIMO trunca IDs con ':' al primer token; usa alias estable.
            alias = f"p{i}"
            by_id[alias] = p
            fh.write(f">{alias}\n{p['window_seq']}\n")
    cmd = [str(binary), "--thresh", "1e-3", "--text",
           motif_path.name, fa_path.name]
    try:
        proc = subprocess.run(cmd, cwd=str(fimo_dir), capture_output=True,
                              text=True, timeout=1800)
    except Exception as exc:  # noqa: BLE001
        return [], no_pwm, {"ok": False, "reason": str(exc), "source": "fimo"}
    if proc.returncode != 0:
        return [], no_pwm, {"ok": False, "source": "fimo",
                            "reason": (proc.stderr or proc.stdout)[-500:]}
    text = proc.stdout
    reader = csv.DictReader(
        [ln for ln in text.splitlines() if ln and not ln.startswith("#")],
        delimiter="\t")
    by_operon: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for row in reader:
        alias = row.get("sequence_name", "")
        prom = by_id.get(alias)
        if prom is None:
            continue
        oid = prom["operon_id"]
        tf = row.get("motif_id", "")
        if not tf:
            continue
        try:
            start = int(row.get("start", "0"))
            stop = int(row.get("stop", "0"))
            pval = float(row.get("p-value", "1"))
            score = float(row.get("score", "0") or 0)
        except ValueError:
            continue
        width = max(1, stop - start + 1)
        dist = abs(start - 1 - len(prom["window_seq"]))
        rec = pwms.get(tf, {})
        by_operon[oid].append({
            "genome": genome, "tf": tf, "tf_source": "FIMO 5.5.9",
            "pwm_status": "fimo", "pwm_width": width,
            "pwm_consensus": rec.get("consensus", ""),
            "pwm_n_sites": rec.get("n_sites", ""),
            "operon_id": oid, "operon_label": prom.get("operon_label", ""),
            "contig": prom.get("contig", ""), "strand": prom.get("strand", ""),
            "site_seq": row.get("matched_sequence", ""),
            "site_offset": start - 1 - len(prom["window_seq"]),
            "dist_to_tss": dist, "orientation": row.get("strand", ""),
            "score": round(score, 4), "z": "", "pvalue": round(pval, 8),
            "qvalue": "", "fdr_scope": "fimo_per_promoter",
            "pass_fdr": "no", "status": "candidate", "evidence": "",
            "_pvalue": pval,
        })
    rows: list[dict[str, Any]] = []
    for oid, hits in by_operon.items():
        qs = _bh_fdr([h["_pvalue"] for h in hits])
        for h, q in zip(hits, qs):
            h["qvalue"] = round(float(q), 8)
            h["pass_fdr"] = "yes" if q <= max_fdr else "no"
            h["evidence"] = (f"FIMO p={h['_pvalue']:.3g} q={q:.3g} "
                             f"(BH por promotor, m={len(hits)}); "
                             "candidato de sitio, no unión demostrada")
            rows.append(h)
    rows.sort(key=lambda r: (float(r["qvalue"]), float(r["pvalue"]),
                             -float(r["score"]), r["tf"]))
    for rank, row in enumerate(rows, start=1):
        row["rank"] = rank
        row.pop("_pvalue", None)
    n_pass = sum(1 for r in rows if r["pass_fdr"] == "yes")
    n_all = len(rows)
    return rows[:max(1, int(max_tfbs))], no_pwm, {
        "ok": True, "source": "fimo", "n_motifs": n_motifs,
        "n_tf_inventory": len(inventory), "n_tf_with_pwm": len(pwms),
        "n_tf_no_pwm": len(no_pwm), "n_tfbs_tested": n_all,
        "n_tfbs_written": min(n_all, max(1, int(max_tfbs))),
        "n_tfbs_pass_fdr": n_pass,
    }


# ---------------------------------------------------------------------------
# Convergencia A/B/C/D/E
# ---------------------------------------------------------------------------
_CATEGORY_LABEL = {
    "A": "promotor fuerte + TFBS cercano misma orientación",
    "B": "promotor fuerte sin TFBS cercano",
    "C": "promotor débil o TFBS en orientación opuesta",
    "D": "sin evidencia suficiente de convergencia",
    "E": "TFBS huérfano sin promotor candidato",
}


def _promoter_qvalue(prom: dict[str, Any]) -> Any:
    """q-valor de la evidencia que hizo fuerte al promotor."""
    motif_type = prom.get("motif_type")
    if motif_type == "known_sigma":
        return prom.get("pwm_qvalue")
    if motif_type == "novel_kmer":
        return prom.get("kmer_qvalue")
    if motif_type == "novel_learned":
        return prom.get("learned_pwm_qvalue")
    return ""


def _convergence(promoter_rows: Sequence[dict[str, Any]],
                 tf_rows: Sequence[dict[str, Any]],
                 no_pwm_rows: Sequence[dict[str, Any]],
                 max_fdr: float) -> tuple[list[dict[str, Any]], dict[str, int]]:
    by_oid: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for row in tf_rows:
        by_oid[row["operon_id"]].append(row)
    has_no_pwm = bool(no_pwm_rows)
    counts: Counter[str] = Counter()
    out: list[dict[str, Any]] = []
    for prom in promoter_rows:
        oid = prom["operon_id"]
        strong_prom = prom["motif_type"] in {"known_sigma", "novel_kmer",
                                             "novel_treemm", "novel_learned"}
        prom_ori = prom.get("motif_orientation") or ""
        hits = by_oid.get(oid, [])
        passing = [r for r in hits if r["pass_fdr"] == "yes"]
        near = [r for r in passing
                if r["dist_to_tss"] != "" and int(r["dist_to_tss"]) <= CONVERGENCE_MAX_DIST]
        same = [r for r in near if prom_ori and r["orientation"] == prom_ori]
        best = None
        if same:
            best = min(same, key=lambda r: (float(r["qvalue"]), float(r["pvalue"])))
        elif near:
            best = min(near, key=lambda r: (float(r["qvalue"]), float(r["pvalue"])))
        elif passing:
            best = min(passing, key=lambda r: (float(r["qvalue"]), float(r["pvalue"])))
        # Para D, mostrar el mejor sitio nominal si no hay uno que pase FDR.
        nominal = None
        if best is None and hits:
            nominal = min(hits, key=lambda r: (float(r["qvalue"]), float(r["pvalue"])))

        category = "D"
        evidence = ""
        tf_name = best["tf"] if best else ""
        tf_q = best["qvalue"] if best else ""
        tf_site = best["site_seq"] if best else ""
        tf_ori = best["orientation"] if best else ""
        tf_dist = best["dist_to_tss"] if best else ""
        tf_status = "pwm" if best else ""
        same_ori = ""
        if best and prom_ori:
            same_ori = "yes" if tf_ori == prom_ori else "no"

        if strong_prom and best and tf_dist != "" and int(tf_dist) <= CONVERGENCE_MAX_DIST:
            if same_ori == "yes":
                category = "A"
                promoter_q = _promoter_qvalue(prom)
                evidence = (f"promotor {prom['motif_type']} q="
                            f"{promoter_q} + "
                            f"TF {tf_name} q={tf_q} a {tf_dist} pb, misma orientación")
            else:
                category = "C"
                evidence = (f"promotor {prom['motif_type']} + TF {tf_name} "
                            f"q={tf_q} a {tf_dist} pb, orientación opuesta")
        elif strong_prom and not best:
            category = "B"
            if has_no_pwm:
                evidence = "promotor fuerte; inventario TF sin PWM (no se inventa sitio)"
                tf_status = "no_pwm"
            elif nominal is not None:
                tf_name = nominal["tf"]
                tf_q = nominal["qvalue"]
                tf_site = nominal["site_seq"]
                tf_ori = nominal["orientation"]
                tf_dist = nominal["dist_to_tss"]
                tf_status = "pwm"
                evidence = (f"promotor fuerte; TFBS {tf_name} q={tf_q} "
                            f"no pasa FDR")
            else:
                evidence = "promotor fuerte; sin TFBS evaluable"
        elif best and not strong_prom:
            category = "E"
            evidence = (f"sin promotor candidato; TFBS {tf_name} q={tf_q} "
                        f"a {tf_dist} pb")
        elif strong_prom and best:
            # TFBS pasa FDR pero está a más de 200 pb.
            category = "D"
            evidence = (f"promotor fuerte; TFBS {tf_name} q={tf_q} a "
                        f"{tf_dist} pb (> {CONVERGENCE_MAX_DIST})")
        elif has_no_pwm:
            category = "D"
            tf_status = "no_pwm"
            evidence = "sin promotor fuerte; inventario TF sin PWM"
        else:
            category = "D"
            evidence = "sin promotor fuerte ni TFBS cercano"
        if prom["motif_type"] == "unresolved" and not best:
            category = "D"
            if not strong_prom:
                evidence = evidence or "sin promotor candidato"
        counts[category] += 1
        out.append({
            "genome": prom["genome"], "operon_id": oid,
            "operon_label": prom["operon_label"],
            "promoter_motif_type": prom["motif_type"],
            "promoter_sigma": prom.get("sigma", ""),
            "promoter_kmer": prom.get("kmer", ""),
            "promoter_qvalue": _promoter_qvalue(prom),
            "tf": tf_name, "tf_pwm_status": tf_status, "tf_qvalue": tf_q,
            "tf_site_seq": tf_site, "tf_orientation": tf_ori,
            "dist_to_tss": tf_dist, "same_orientation": same_ori,
            "category": category, "category_label": _CATEGORY_LABEL[category],
            "status": "candidate" if category != "E" else "no_convergence",
            "evidence": f"categoría {category}: {evidence}",
        })
    return out, {k: counts.get(k, 0) for k in "ABCDE"}


# ---------------------------------------------------------------------------
# Manifiesto y herramientas
# ---------------------------------------------------------------------------
def _tool_availability() -> dict[str, Any]:
    out: dict[str, Any] = {}
    root = Path(__file__).resolve().parents[2]
    for name in ("meme", "fimo", "treemm", "streme", "meme-chip", "homer",
                 "btssfinder"):
        path = shutil.which(name) or ""
        if not path:
            local = root / "tools" / "bin" / name
            if local.is_file():
                path = str(local)
        out[name] = {"available": bool(path), "path": path or "",
                     "checked_with": "shutil.which"}
    return out


def _treemm_probe(promoters: Sequence[dict[str, Any]], out_dir: Path,
                   seed: int) -> dict[str, Any]:
    """Ejecuta TREEMM sobre las ventanas y registra motivos descubiertos.

    TREEMM no asigna nombres de sigma: descubre clases de motivos bipartitos.
    El resultado se guarda como evidencia de descubrimiento, no como nombre.
    """
    root = Path(__file__).resolve().parents[2]
    binary = root / "tools" / "bin" / "treemm"
    if not binary.is_file():
        return {"available": False, "reason": "tools/bin/treemm no existe"}
    valid = [p for p in promoters if p.get("window_seq")]
    if len(valid) < 6:
        return {"available": True, "reason": "menos de 6 ventanas", "n": len(valid)}
    length = min(100, min(len(p["window_seq"]) for p in valid))
    run_dir = out_dir / "treemm"
    run_dir.mkdir(parents=True, exist_ok=True)
    seq_path = run_dir / "promoters.seq"
    with seq_path.open("w", encoding="utf-8") as fh:
        fh.write(f"{len(valid)} {length}\n")
        for i, p in enumerate(valid):
            fh.write(f"p{i}\t{p['window_seq'][-length:]}\n")
    cmd = [str(binary), "-seq", str(seq_path.resolve()), "-nmotifs", "4",
           "-niter", "80", "-nheur", "20", "-rseed", str(seed)]
    try:
        proc = subprocess.run(cmd, cwd=str(run_dir), capture_output=True,
                              text=True, timeout=300)
    except Exception as exc:  # noqa: BLE001
        return {"available": True, "ok": False, "reason": str(exc)}
    params = run_dir / "oparams.txt"
    alloc = run_dir / "oalloc.txt"
    motifs = 0
    if params.exists():
        motifs = sum(1 for line in params.read_text(errors="replace").splitlines()
                     if line.startswith(" motif "))
    assignments: list[int] = []
    if alloc.exists():
        lines = [ln for ln in alloc.read_text(errors="replace").splitlines()
                 if ln.startswith("alloc")]
        if lines:
            toks = lines[-1].split()[1:]
            for i in range(0, len(toks), 6):
                try:
                    assignments.append(int(float(toks[i + 1])))
                except (IndexError, ValueError):
                    break
    return {"available": True, "ok": proc.returncode == 0 or motifs > 0,
            "returncode": proc.returncode, "n_windows": len(valid),
            "window_len": length, "n_motif_classes": motifs,
            "assignments": assignments, "params": str(params),
            "reason": (proc.stderr or "")[-300:]}


def _manifest(data_root: Path, genome: str, out_dir: Path, params: dict[str, Any],
              inputs: dict[str, Any], counts: dict[str, Any],
              seq_info: dict[str, Any], warnings: Sequence[str],
              elapsed: float) -> dict[str, Any]:
    return {
        "module": MODULE_ID, "version": VERSION, "genome": genome,
        "generated_at": datetime.now(timezone.utc).isoformat(),
        "elapsed_s": round(elapsed, 3),
        "parameters": params,
        "inputs": inputs,
        "sequence": seq_info,
        "counts": counts,
        "fdr_scopes": {
            "promoter_sigma": "BH entre sigma evaluados por promotor",
            "promoter_kmer": "BH entre 6-mers con count>=min_kmer_count",
            "promoter_learned": "BH entre PWMs aprendidas por promotor",
            "tfbs": "BH entre TF con PWM por promotor",
        },
        "tools": _tool_availability(),
        "limitations": [
            "Las filas son candidatos; no demuestran unión TF-ADN ni función.",
            "El enriquecimiento de 6-mers NO equivale a MEME/STREME/TREEMM.",
            "El FDR es por promotor para TF/sigma/PWMs aprendidas y global "
            "para 6-mers; no controla todo el espacio genómico.",
            "Sin PWM de TF se emite no_pwm y no se inventa un sitio.",
            "Las ventanas no envuelven el origen del contig.",
            "Las 6 PWMs de referencia de RegulonDB no son el inventario de "
            "sigmas de la especie: solo discriminan. Un sigma ausente del "
            "inventario no se nombra (sigma_source=reference_only).",
            "novel_learned NO es un sigma_type: pwm_source=learned y la fila "
            "queda con sigma vacío. Un motivo aprendido no demuestra unión.",
            "Las PWMs aprendidas vienen de los mismos promotores de "
            "sigma_general (sigma_pwm_learning): el hit novel_learned reutiliza "
            "la clase y no es una validación independiente.",
            "sigma_promoters.tsv es un prior de especie, no gold: puede "
            "provenir de una corrida previa con PWMs de referencia.",
        ],
        "warnings": list(dict.fromkeys(warnings)),
        "outputs": {name: str(path) for name, path in {
            "promoter_candidates": out_dir / "promoter_candidates.tsv",
            "tfbs_candidates": out_dir / "tfbs_candidates.tsv",
            "convergence": out_dir / "convergence.tsv",
            "run": out_dir / "run.json",
        }.items()},
    }


# ---------------------------------------------------------------------------
# Pipeline
# ---------------------------------------------------------------------------
PROMOTER_COLS = [
    "genome", "operon_id", "operon_label", "contig", "strand",
    "first_gene", "first_gene_name", "tss", "window_start", "window_end",
    "window_len", "motif_type", "motif_id", "pwm_source", "sigma", "kmer",
    "sigma_species_present", "sigma_source", "sigma_evidence",
    "species_sigma_prior", "species_sigma_prior_status",
    "species_sigma_prior_supported",
    "treemm_motif", "motif_orientation",
    "pwm_sigma_best", "pwm_sigma_species_present", "pwm_score", "pwm_z",
    "pwm_pvalue", "pwm_qvalue",
    "learned_pwm_best", "learned_pwm_width", "learned_pwm_n_sites",
    "learned_pwm_score", "learned_pwm_z", "learned_pwm_pvalue",
    "learned_pwm_qvalue", "learned_claim_level",
    "kmer_count", "kmer_background_count", "kmer_expected", "kmer_fold",
    "kmer_pvalue", "kmer_qvalue", "site_seq", "site_offset", "dist_to_tss",
    "status", "evidence",
]
TFBS_COLS = [
    "genome", "tf", "tf_source", "pwm_status", "pwm_width", "pwm_consensus",
    "pwm_n_sites", "operon_id", "operon_label", "contig", "strand",
    "site_seq", "site_offset", "dist_to_tss", "orientation", "score", "z",
    "pvalue", "qvalue", "fdr_scope", "pass_fdr", "status", "evidence", "rank",
]
CONVERGENCE_COLS = [
    "genome", "operon_id", "operon_label", "promoter_motif_type",
    "promoter_sigma", "promoter_kmer", "promoter_qvalue", "tf",
    "tf_pwm_status", "tf_qvalue", "tf_site_seq", "tf_orientation",
    "dist_to_tss", "same_orientation", "category", "category_label",
    "status", "evidence",
]


def _validate_params(window: int, max_fdr: float, seed: int,
                     max_tfbs: int, min_kmer_count: int) -> None:
    if int(window) < 30:
        raise ValueError("window debe ser >= 30 nt")
    if not (0.0 < float(max_fdr) <= 1.0):
        raise ValueError("max_fdr debe estar en (0, 1]")
    if int(seed) < 0:
        raise ValueError("seed debe ser >= 0")
    if int(max_tfbs) < 1:
        raise ValueError("max_tfbs debe ser >= 1")
    if int(min_kmer_count) < 1:
        raise ValueError("min_kmer_count debe ser >= 1")


def run_pipeline(data_root: Path, genome: str, out_dir: Path, *,
                 window: int = 300, max_fdr: float = 0.05, seed: int = 17,
                 max_tfbs: int = 5000, min_kmer_count: int = 3,
                 use_fimo: bool = True, use_treemm: bool = True,
                 use_species_inventory: bool = True,
                 sigma_pwm_path: str = "",
                 use_learned_pwms: bool = True,
                 learned_pwm_path: str = "",
                 log: Callable[[str], None] = print) -> dict[str, Any]:
    """Ejecuta la pipeline completa y escribe las cuatro salidas.

    ``use_species_inventory=True`` (por defecto) restringe los ``known_sigma``
    a los ``sigma_type`` del inventario de la especie. Las PWMs de referencia
    se siguen puntuando como prior/discriminador.

    ``use_learned_pwms=True`` (por defecto) añade la rama ``novel_learned``:
    carga las PWMs de ``out/sigma_pwm_learning/<genoma>/learned_pwms.tsv``
    (o ``learned_pwm_path``), las escanea y marca hits significativos sin
    asignar ``sigma_type``. Si el archivo no existe, solo se advierte.
    """
    start = time.time()
    data_root = Path(data_root)
    out_dir = Path(out_dir)
    _validate_params(window, max_fdr, seed, max_tfbs, min_kmer_count)
    base = data_root / "regulation" / genome
    if not base.exists():
        raise FileNotFoundError(f"no existe data/regulation/{genome}")
    if not (base / "operons.tsv").exists():
        raise FileNotFoundError(f"falta regulation/{genome}/operons.tsv")
    out_dir.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(int(seed))
    params = {"window": int(window), "max_fdr": float(max_fdr),
              "seed": int(seed), "max_tfbs": int(max_tfbs),
              "min_kmer_count": int(min_kmer_count),
              "use_fimo": bool(use_fimo),
              "use_treemm": bool(use_treemm),
              "use_species_inventory": bool(use_species_inventory),
              "sigma_pwm_path": str(sigma_pwm_path or ""),
              "use_learned_pwms": bool(use_learned_pwms),
              "learned_pwm_path": str(learned_pwm_path or "")}
    warnings: list[str] = []

    operons = load_operons(base)
    if not operons:
        raise ValueError(f"sin operones para {genome}")
    genes = _read_tsv(base / "genes.tsv")
    first = load_first_genes(base, operons)
    seqs, seq_info = load_genome_sequence(data_root, genome)
    if not seqs:
        warnings.append("Sin secuencia del genoma: las ramas A/B quedan sin "
                        "ventanas; no se inventan sitios.")
    promoters = _build_promoters(operons, first, seqs, int(window), genome)
    n_windows = sum(1 for p in promoters if p.get("window_seq"))
    log(f"[{MODULE_ID}] {genome}: {len(operons)} operones, {n_windows} ventanas")

    coding = _coding_sequences(genes, seqs, max(len(promoters), 100), int(window), rng)
    if not coding:
        warnings.append("Sin secuencias codificantes en genes.tsv: el fondo "
                        "de 6-mers usa solo shuffles de promotores.")

    # Inventario de sigmas de la especie: manda sobre las PWMs de referencia.
    sigma_inventory = load_sigma_inventory(data_root, genome)
    prior_map, prior_meta = load_species_sigma_prior(data_root, genome)
    if not sigma_inventory.get("available"):
        warnings.append(
            "Sin data/sigma/<genoma>/sigma_factors.tsv: no hay inventario de "
            "sigmas de la especie. Las PWMs de referencia solo discriminan y "
            "todo sigma llamado se marca sigma_source=reference_only.")
    elif not sigma_inventory.get("types"):
        warnings.append(
            "sigma_factors.tsv sin sigma_type asignables: inventario de la "
            "especie vacío; las PWMs de referencia se usan solo como prior "
            "(sigma_source=reference_only).")
    if prior_map:
        supported_types = set(sigma_inventory.get("types") or {})
        unsupported = sum(1 for rec in prior_map.values()
                          if rec["sigma_norm"] not in supported_types)
        if unsupported and supported_types:
            warnings.append(
                f"{unsupported} prior(es) de sigma_promoters.tsv usan un "
                "sigma_type no presente en sigma_factors.tsv; se conservan "
                "como species_sigma_prior (no gold), no como sigma llamado.")
        log(f"[{MODULE_ID}] {genome}: inventario sigma="
            f"{sigma_inventory.get('types_display') or []}; prior de especie="
            f"{prior_meta.get('n_prior_operons', 0)} operones")

    load_pwm_library, score_sigma = _sigma_api()
    sigma_pwms: dict[str, dict[str, Any]] = {}
    if load_pwm_library is None:
        warnings.append("No se pudo importar scripts.sigma.sigma_annotator: "
                        "rama A sin PWM conocido.")
    else:
        try:
            pwm_path = Path(sigma_pwm_path) if sigma_pwm_path else None
            sigma_pwms = load_pwm_library(data_root, pwm_path)
        except Exception as exc:  # noqa: BLE001
            warnings.append(f"No se pudieron cargar PWMs sigma: {exc}")
    if not sigma_pwms:
        warnings.append("Sin PWMs de sigma: los promotores solo pueden ser "
                        "novel_kmer o unresolved.")
    present_types = set(sigma_inventory.get("types") or {})
    sigma_pwm_present = {s for s in sigma_pwms
                         if sigma_type_norm(s) in present_types}
    sigma_pwm_reference_only = set(sigma_pwms) - sigma_pwm_present
    sigma_null = _build_sigma_null(promoters, coding, sigma_pwms, score_sigma, rng)
    promoter_rows = _scan_sigma(
        promoters, sigma_pwms, sigma_null, score_sigma, float(max_fdr),
        sigma_inventory=sigma_inventory, prior=prior_map,
        use_species_inventory=bool(use_species_inventory))

    # Rama C (adicional): PWMs aprendidas por sigma_pwm_learning. Se aplica
    # antes del 6-mer para que un hit con PWM no se degrade a novel_kmer, pero
    # solo sobre filas sin sigma conocido.
    learned_path = resolve_learned_pwm_path(
        data_root, genome, out_dir, learned_pwm_path)
    learned_pwms = (load_learned_pwms(learned_path)
                    if use_learned_pwms else {})
    if use_learned_pwms and not learned_path.exists():
        warnings.append(
            f"Sin PWMs aprendidas en {learned_path}: rama novel_learned "
            "desactivada; no se inventan motivos.")
    elif use_learned_pwms and not learned_pwms:
        warnings.append(
            f"{learned_path} no tiene filas con status={LEARNED_STATUS} y PWM "
            "válida: rama novel_learned vacía.")
    learned_hits, learned_metrics = _scan_learned_pwms(
        promoters, learned_pwms, int(seed), float(max_fdr))
    _apply_learned_hits(promoter_rows, learned_hits, float(max_fdr))
    if learned_pwms:
        log(f"[{MODULE_ID}] {genome}: {len(learned_pwms)} PWM(s) aprendida(s), "
            f"{learned_metrics['n_promoters_learned_pass_fdr']} promotor(es) "
            "novel_learned")

    kmer_table, kmer_metrics = _kmer_enrichment(promoters, coding, rng,
                                                int(min_kmer_count))
    _attach_kmers(promoter_rows, promoters, kmer_table, float(max_fdr))
    if not kmer_table:
        warnings.append("Sin 6-mers evaluables (faltan ventanas o secuencia).")

    tf_pwms = load_tf_pwms(data_root / "regulondb" / "gt" / "tf_pwms.tsv")
    if not tf_pwms:
        warnings.append("Sin data/regulondb/gt/tf_pwms.tsv: rama B solo no_pwm.")
    inventory = load_tf_inventory(data_root, genome, tf_pwms)
    if not inventory:
        warnings.append("Sin inventario TF (tf_candidates ni regulon.json).")
    tf_rows, no_pwm_rows, tf_metrics = _scan_tfbs(
        promoters, inventory, rng, float(max_fdr), int(max_tfbs), genome)
    tfbs_source = "pwm_internal"
    fimo_rows, fimo_no_pwm, fimo_metrics = ([], [], {"ok": False})
    if use_fimo:
        fimo_rows, fimo_no_pwm, fimo_metrics = _fimo_scan(
            promoters, inventory, tf_pwms, out_dir, float(max_fdr),
            int(max_tfbs), genome)
    if fimo_metrics.get("ok"):
        tf_rows = fimo_rows
        no_pwm_rows = fimo_no_pwm
        tf_metrics = fimo_metrics
        tfbs_source = "fimo"
    elif use_fimo:
        warnings.append(f"FIMO no disponible/failed: {fimo_metrics.get('reason', '')}")
    convergence_rows, conv_counts = _convergence(
        promoter_rows, tf_rows, no_pwm_rows, float(max_fdr))
    if use_treemm:
        treemm_info = _treemm_probe(promoters, out_dir, int(seed))
    else:
        treemm_info = {"available": False, "ok": False,
                       "reason": "desactivado por use_treemm=false"}
    if treemm_info.get("available") and not treemm_info.get("ok"):
        warnings.append(f"TREEMM no completó: {treemm_info.get('reason', '')}")
    assignments = treemm_info.get("assignments") or []
    for i, row in enumerate(promoter_rows):
        if i < len(assignments):
            row["treemm_motif"] = f"treemm:{assignments[i]}" if assignments[i] >= 0 else ""
            if row.get("treemm_motif") and row.get("motif_type") == "novel_kmer":
                row["motif_type"] = "novel_treemm"
                row["motif_id"] = row["treemm_motif"]
                row["sigma"] = ""
                row["sigma_species_present"] = "no"
                row["sigma_source"] = ""
                row["sigma_evidence"] = ""
                row["status"] = "candidate"
                row["evidence"] = (
                    f"{row.get('evidence', '')}; TREEMM clase {row['treemm_motif']} "
                    "(motivo descubierto, sin nombre de sigma)")

    promoter_path = out_dir / "promoter_candidates.tsv"
    tfbs_path = out_dir / "tfbs_candidates.tsv"
    conv_path = out_dir / "convergence.tsv"
    run_path = out_dir / "run.json"
    _write_tsv(promoter_path, PROMOTER_COLS, promoter_rows)
    _write_tsv(tfbs_path, TFBS_COLS, tf_rows + no_pwm_rows)
    _write_tsv(conv_path, CONVERGENCE_COLS, convergence_rows)

    motif_counts = Counter(r["motif_type"] for r in promoter_rows)
    known_rows = [r for r in promoter_rows if r.get("motif_type") == "known_sigma"]
    prior_rows = [r for r in promoter_rows if r.get("species_sigma_prior")]
    counts = {
        "n_operons": len(operons),
        "n_windows": n_windows,
        "n_sequence_contigs": seq_info.get("n_contigs", 0),
        "n_sigma_pwms": len(sigma_pwms),
        "n_sigma_inventory_types": sigma_inventory.get("n_types", 0),
        "sigma_inventory_types": sigma_inventory.get("types_display", []),
        "n_sigma_species_present_pwms": len(sigma_pwm_present),
        "n_sigma_reference_only_pwms": len(sigma_pwm_reference_only),
        "sigma_pwms_reference_only": sorted(sigma_pwm_reference_only),
        "use_species_inventory": bool(use_species_inventory),
        "n_sigma_prior_operons": prior_meta.get("n_prior_operons", 0),
        "n_promoter_with_species_prior": len(prior_rows),
        "n_sigma_prior_agrees": sum(
            1 for r in known_rows
            if r.get("species_sigma_prior")
            and sigma_type_norm(r.get("sigma")) == sigma_type_norm(
                r.get("species_sigma_prior"))),
        "n_tf_inventory": tf_metrics["n_tf_inventory"],
        "n_tf_with_pwm": tf_metrics["n_tf_with_pwm"],
        "n_tf_no_pwm": tf_metrics["n_tf_no_pwm"],
        "n_promoter_known": motif_counts.get("known_sigma", 0),
        "n_promoter_known_species_inventory": sum(
            1 for r in known_rows if r.get("sigma_source") == "species_inventory"),
        "n_promoter_known_reference_only": sum(
            1 for r in known_rows if r.get("sigma_source") == "reference_only"),
        "n_promoter_novel": motif_counts.get("novel_kmer", 0),
        "n_promoter_novel_treemm": motif_counts.get("novel_treemm", 0),
        "n_promoter_novel_learned": motif_counts.get("novel_learned", 0),
        "n_promoter_unresolved": motif_counts.get("unresolved", 0),
        "n_novel_kmer_classes": len({r.get("motif_id") for r in promoter_rows
                                      if r.get("motif_type") == "novel_kmer"}),
        "n_novel_learned_classes": len({r.get("motif_id") for r in promoter_rows
                                         if r.get("motif_type") == "novel_learned"}),
        "use_learned_pwms": bool(use_learned_pwms),
        "n_learned_pwms": len(learned_pwms),
        "n_learned_pwm_classes": sorted(learned_pwms),
        "n_learned_pwms_evaluated": learned_metrics.get(
            "n_learned_pwms_evaluated", 0),
        "n_promoters_learned_evaluated": learned_metrics.get(
            "n_promoters_learned_evaluated", 0),
        "n_promoters_learned_pass_fdr": learned_metrics.get(
            "n_promoters_learned_pass_fdr", 0),
        "n_tfbs_tested": tf_metrics["n_tfbs_tested"],
        "n_tfbs_written": tf_metrics["n_tfbs_written"],
        "n_tfbs_pass_fdr": tf_metrics["n_tfbs_pass_fdr"],
        "tfbs_source": tfbs_source,
        "n_fimo_motifs": fimo_metrics.get("n_motifs", 0),
        "n_kmer_tested": kmer_metrics["n_kmers_tested"],
        "n_kmer_significant": kmer_metrics["n_significant"],
        "n_treemm_motifs": treemm_info.get("n_motif_classes", 0),
        "treemm_windows": treemm_info.get("n_windows", 0),
        "n_convergence_A": conv_counts["A"],
        "n_convergence_B": conv_counts["B"],
        "n_convergence_C": conv_counts["C"],
        "n_convergence_D": conv_counts["D"],
        "n_convergence_E": conv_counts["E"],
    }
    inputs = {
        "genes": str(base / "genes.tsv"),
        "operons": str(base / "operons.tsv"),
        "operon_genes": str(base / "operon_genes.tsv"),
        "promoter_pwms": str(data_root / "regulondb" / "gt" / "promoter_pwms.tsv"),
        "sigma_factors": str(data_root / "sigma" / genome / "sigma_factors.tsv"),
        "sigma_promoters_prior": str(
            data_root / "sigma" / genome / "sigma_promoters.tsv"),
        "sigma_inventory": sigma_inventory,
        "sigma_prior": prior_meta,
        "tf_pwms": str(data_root / "regulondb" / "gt" / "tf_pwms.tsv"),
        "tf_candidates": str(data_root / "tf_candidates" / genome / "tf_candidates.tsv"),
        "regulon": str(base / "regulon.json"),
        "sequence": seq_info.get("source", ""),
        "treemm": treemm_info,
        "learned_pwms": {
            "available": learned_path.exists(),
            "source": str(learned_path),
            "n_pwms": len(learned_pwms),
            "motif_classes": sorted(learned_pwms),
            "claim_level": LEARNED_CLAIM_LEVEL,
            "used_for_naming": False,
            "note": ("PWMs de novo de sigma_pwm_learning; se usan como motivo "
                     "novel_learned y nunca como sigma_type."),
        },
    }
    manifest = _manifest(data_root, genome, out_dir, params, inputs, counts,
                         seq_info, warnings, time.time() - start)
    run_path.write_text(json.dumps(manifest, ensure_ascii=False, indent=2) + "\n",
                        encoding="utf-8")
    log(f"[{MODULE_ID}] {genome}: A={conv_counts['A']} B={conv_counts['B']} "
        f"C={conv_counts['C']} D={conv_counts['D']} E={conv_counts['E']}")
    return {
        "out_dir": out_dir,
        "outputs": {"promoters": promoter_path, "tfbs": tfbs_path,
                    "convergence": conv_path, "run": run_path},
        "metrics": counts, "warnings": list(dict.fromkeys(warnings)),
        "manifest": manifest,
    }


# ---------------------------------------------------------------------------
# Contrato del módulo
# ---------------------------------------------------------------------------
def _status(data_root: Path) -> ModuleStatus:
    pwm = data_root / "regulondb" / "gt" / "promoter_pwms.tsv"
    tf_pwm = data_root / "regulondb" / "gt" / "tf_pwms.tsv"
    reg = data_root / "regulation"
    if not pwm.exists():
        return ModuleStatus(False, (
            "Falta data/regulondb/gt/promoter_pwms.tsv.",
            "Genera las PWMs con `bash run_pipeline.sh pwms`.",
        ))
    if not reg.exists():
        return ModuleStatus(False, ("Falta data/regulation/.",))
    genomes = [p.parent.name for p in reg.glob("*/operons.tsv")]
    if not genomes:
        return ModuleStatus(False, ("Faltan genomas con operons.tsv.",))
    return ModuleStatus(True, detail={
        "promoter_pwms": str(pwm),
        "tf_pwms": str(tf_pwm) if tf_pwm.exists() else "",
        "tf_pwms_available": tf_pwm.exists(),
        "genomes": len(genomes),
        "sigma_inventories": len(list(
            (data_root / "sigma").glob("*/sigma_factors.tsv"))),
        "sigma_priors": len(list(
            (data_root / "sigma").glob("*/sigma_promoters.tsv"))),
        "tools": _tool_availability(),
    })


@credit("SRC:treemm", "SRC:meme_suite", role="motivos de promotor")
@credit("SRC:regulondb", role="PWMs curadas")
def _run(ctx: RunContext, genome: str) -> ModuleResult:
    if not genome:
        return ModuleResult(MODULE_ID, False, error="Selecciona un genoma.")
    cfg = ctx.config or {}
    out_dir = Path(ctx.out_root) / MODULE_ID / genome
    try:
        payload = run_pipeline(
            Path(ctx.data_root), genome, out_dir,
            window=int(cfg.get("window", 300)),
            max_fdr=float(cfg.get("max_fdr", 0.05)),
            seed=int(cfg.get("seed", 17)),
            max_tfbs=int(cfg.get("max_tfbs", 5000)),
            use_fimo=bool(cfg.get("use_fimo", True)),
            use_treemm=bool(cfg.get("use_treemm", True)),
            use_species_inventory=bool(cfg.get("use_species_inventory", True)),
            sigma_pwm_path=str(cfg.get("sigma_pwm_path", "") or ""),
            use_learned_pwms=bool(cfg.get("use_learned_pwms", True)),
            learned_pwm_path=str(cfg.get("learned_pwm_path", "") or ""),
            min_kmer_count=int(cfg.get("min_kmer_count", 3)),
            log=getattr(ctx, "log", print),
        )
    except Exception as exc:  # noqa: BLE001 - se reporta al usuario
        return ModuleResult(MODULE_ID, False, error=str(exc))
    warnings = list(payload["warnings"]) + [
        "Las filas son candidatos: no se declara unión TF-ADN demostrada.",
        "El enriquecimiento de 6-mers no equivale a MEME/FIMO/TREEMM.",
        "FDR por promotor (sigma/TF/PWMs aprendidas) y global (6-mers); no es "
        "un FDR genómico total.",
        "Las PWMs de referencia no son el inventario de sigmas de la especie.",
        "novel_learned no es un sigma_type ni una validación independiente: "
        "la PWM se aprendió de los mismos promotores.",
    ]
    return ModuleResult(
        MODULE_ID, True,
        outputs={"promoters": payload["outputs"]["promoters"],
                 "tfbs": payload["outputs"]["tfbs"],
                 "convergence": payload["outputs"]["convergence"],
                 "run": payload["outputs"]["run"],
                 "preview": payload["outputs"]["promoters"]},
        metrics=payload["metrics"], warnings=list(dict.fromkeys(warnings)),
    )


def _selftest() -> str:
    import tempfile
    try:
        with tempfile.TemporaryDirectory(prefix="sigma_general_selftest_") as tmp:
            root = Path(tmp)
            _write_demo_dataset(root)
            # Rama novel_learned: PWM de demo que coincide con el 6-mer de op3.
            learned_dir = root / "out" / "sigma_pwm_learning" / "demogen"
            learned_dir.mkdir(parents=True, exist_ok=True)
            learned_pwm = json.dumps(_demo_pwm("GACGTC"),
                                     separators=(",", ":"))
            (learned_dir / "learned_pwms.tsv").write_text(
                "genome\tmotif_class\twidth\tconsensus\tpwm\tn_sites\t"
                "info_bits\tsource\tevidence\tclaim_level\tstatus\n"
                f"demogen\ttreemm:0\t6\tGACGTC\t{learned_pwm}\t6\t12.0\t"
                "treemm:oalloc\tdemo\tde_novo_pwm\tlearned\n",
                encoding="utf-8")
            payload = run_pipeline(
                root / "data", "demogen", root / "out", window=180,
                max_fdr=0.05, seed=7, max_tfbs=100, min_kmer_count=3,
                log=lambda _msg: None)
            conv = _read_tsv(payload["outputs"]["convergence"])
            cats = {r["category"] for r in conv}
            if not {"A", "B", "C", "D", "E"}.issubset(cats):
                return f"sigma_general FALLO: categorías={sorted(cats)}"
            promoters = _read_tsv(payload["outputs"]["promoters"])
            learned_rows = [r for r in promoters
                            if r.get("motif_type") == "novel_learned"]
            if not learned_rows:
                return ("sigma_general FALLO: la PWM aprendida no produjo "
                        "ninguna fila novel_learned")
            if any(r.get("sigma") for r in learned_rows):
                return ("sigma_general FALLO: novel_learned asignó un "
                        "sigma_type")
            if any(not r.get("motif_id", "").startswith("learned:")
                   for r in learned_rows):
                return ("sigma_general FALLO: motif_id de novel_learned sin "
                        "el prefijo learned:")
            absent_sigma = [r for r in promoters
                            if r.get("pwm_sigma_best") == "sigma32"]
            if not absent_sigma:
                return "sigma_general FALLO: falta la evidencia sigma32 de referencia"
            if any(r.get("sigma") == "sigma32" for r in promoters):
                return ("sigma_general FALLO: sigma32 ausente del inventario "
                        "fue asignado como sigma de la especie")
            tools = _tool_availability()
            absent = [n for n in ("meme", "fimo", "treemm")
                      if not tools[n]["available"]]
            metrics = payload["metrics"]
            return (f"sigma_general OK: {metrics['n_operons']} operones, "
                    f"categorías A-E presentes; inventario="
                    f"{metrics['sigma_inventory_types']}; "
                    f"known_species={metrics['n_promoter_known_species_inventory']}, "
                    f"known_reference_only={metrics['n_promoter_known_reference_only']}; "
                    f"novel_learned={metrics['n_promoter_novel_learned']}; "
                    f"herramientas no detectadas={','.join(absent) or 'ninguna'}")
    except Exception as exc:  # noqa: BLE001
        return f"sigma_general FALLO: {exc}"


def _estimate(_cfg: dict[str, Any] | None = None) -> str:
    return "1–5 min por genoma (CPU, 300 nt, PWMs disponibles)"


# Alias públicos exigidos por el contrato del pipeline.
status_fn = _status
run_fn = _run
selftest_fn = _selftest


MODULE = Module(
    id=MODULE_ID,
    name="Promotores sigma y sitios TF",
    summary="Promotor-primero + TF-primero: inventario de sigmas de la "
            "especie, PWMs de referencia como prior, TREEMM, FIMO opcional, "
            "6-mers, PWMs aprendidas (novel_learned) y convergencia A-E. No "
            "nombra sigmas ausentes ni convierte un motivo aprendido en sigma.",
    order=36,
    category="regulación",
    scope="catalog_species",
    modes=('species',),
    version=VERSION,
    experimental=True,
    consumes=("genes", "operons", "regulondb_pwms", "tf_panel"),
    produces=("promoter_candidates", "tfbs_candidates", "convergence"),
    options=(
        Option("window", "Ventana aguas arriba (nt)", "int", 300,
               help="Región escaneada antes del primer gen del operón.",
               min=30, max=1000, step=10, unit="nt"),
        Option("max_fdr", "FDR máximo", "float", 0.05,
               help="Umbral de q-valor para llamar candidatos.",
               min=0.001, max=1.0, step=0.005, advanced=True),
        Option("seed", "Semilla", "int", 17,
               help="Semilla de shuffles y fondos.", min=0, max=10**9,
               advanced=True),
        Option("max_tfbs", "Máximo de TFBS PWM", "int", 5000,
               help="Máximo de sitios PWM escritos; los no_pwm no cuentan.",
               min=1, max=10**7, step=100, advanced=True),
        Option("min_kmer_count", "Conteo mínimo de 6-mer", "int", 3,
               help="Conteo mínimo en promotores para probar enriquecimiento.",
               min=1, max=1000, step=1, advanced=True, unit="veces"),
        Option("use_fimo", "Usar FIMO para TFBS", "bool", True,
               help="Si FIMO está disponible, sustituye el escáner PWM interno."),
        Option("use_treemm", "Usar TREEMM para motivos", "bool", True,
               help="Descubre clases de motivo en promotores; no las nombra."),
        Option("use_species_inventory", "Usar inventario de sigmas de la especie",
               "bool", True,
               help="Carga data/sigma/<genoma>/sigma_factors.tsv y solo asigna "
                    "sigma_type presentes. Las PWMs de referencia quedan como "
                    "prior/discriminador (reference_only si falta el inventario)."),
        Option("sigma_pwm_path", "PWMs sigma (ruta)", "text", "",
               help="Opcional: promoter_pwms.tsv específico del genoma."),
        Option("use_learned_pwms", "Usar PWMs aprendidas (novel_learned)",
               "bool", True,
               help="Carga out/sigma_pwm_learning/<genoma>/learned_pwms.tsv y "
                    "marca hits como novel_learned. No asigna sigma_type y no "
                    "reemplaza known_sigma."),
        Option("learned_pwm_path", "PWMs aprendidas (ruta)", "text", "",
               help="Opcional: learned_pwms.tsv. Vacío = "
                    "out/sigma_pwm_learning/<genoma>/learned_pwms.tsv."),
    ),
    docs="modules/sigma_general/README.md",
    input_kind="genome",
    run_label="Anotar sigma general",
    deliverable="convergence",
    run_fn=run_fn,
    selftest_fn=selftest_fn,
    status_fn=status_fn,
    estimate_fn=_estimate,
)


# ---------------------------------------------------------------------------
# Conjunto sintético para autoprueba y tests (sin datos reales, sin red)
# ---------------------------------------------------------------------------
def _demo_pwm(consensus: str) -> list[list[float]]:
    """PWM log-odds didáctica: 2.0 para la base del consenso y -1.5 al resto."""
    return [[2.0 if base == expected else -1.5 for base in "ACGT"]
            for expected in consensus]


def _write_demo_dataset(root: Path) -> None:
    """Crea un genoma/TSV sintéticos mínimos para la autoprueba.

    Incluye un inventario con ``sigma70``/``sigma54`` (sin ``sigma32``), un
    prior de especie y una PWM de referencia ``sigma32`` con un sitio fuerte:
    el pipeline debe puntuarla pero **no** asignarla como sigma de la especie.
    """
    data = root / "data"
    base = data / "regulation" / "demogen"
    (data / "regulondb" / "gt").mkdir(parents=True, exist_ok=True)
    (data / "tf_candidates" / "demogen").mkdir(parents=True, exist_ok=True)
    sigma_dir = data / "sigma" / "demogen"
    sigma_dir.mkdir(parents=True, exist_ok=True)
    base.mkdir(parents=True, exist_ok=True)

    seq = ["A"] * 1700

    def put(pos: int, text: str) -> None:
        seq[pos:pos + len(text)] = list(text)

    # op1: sigma70 + TF forward -> A
    put(149, "TTGACA")
    put(172, "TATAAT")
    put(269, "CGTAAA")
    # op2: sigma70 + TF reverse -> C (orientación opuesta)
    put(369, "TTGACA")
    put(392, "TATAAT")
    put(469, "TTTACG")
    # op3: sin sigma; 6-mer enriquecido + TF -> C (promotor novel)
    for pos in (570, 600, 630, 660):
        put(pos, "GACGTC")
    put(669, "CGTAAA")
    # op4: solo PWM de referencia sigma32 (ausente del inventario) -> D.
    # Fondo C en la ventana para que los flancos A no creen una arquitectura
    # sigma70 accidental (TATAAT-like) junto al motivo sigma32.
    for pos in range(720, 900):
        seq[pos] = "C"
    put(769, "GCGAAA")
    put(789, "GGCGCT")
    # op5: sigma70 sin TF -> B
    put(1049, "TTGACA")
    put(1072, "TATAAT")
    # op6: TF sin promotor -> E (sitio único, no enriquecido como 6-mer).
    # Fondo T para no generar por yuxtaposición un 6-mer enriquecido de otro
    # promotor (p. ej. CGTAAA) y mantener la fila sin promotor.
    for pos in range(1320, 1500):
        seq[pos] = "T"
    put(1369, "GTACGT")
    genome_seq = "".join(seq)
    fasta = data / "demo.fna"
    fasta.write_text(">chr1\n" + "\n".join(genome_seq[i:i + 60]
                                          for i in range(0, len(genome_seq), 60))
                     + "\n", encoding="utf-8")

    genes = [
        ("g1", 301, 360), ("g2", 501, 560), ("g3", 701, 760),
        ("g4", 901, 960), ("g5", 1201, 1260), ("g6", 1501, 1560),
    ]
    with (base / "genes.tsv").open("w", encoding="utf-8", newline="") as fh:
        fh.write("genome\tcontig\tstart\tend\tstrand\tgene_id\tlocus_tag\tgene_name\tproduct\tgene_type\n")
        for gid, start, end in genes:
            fh.write(f"demogen\tchr1\t{start}\t{end}\t1\t{gid}\t{gid}\t{gid}\tprotein\tCDS\n")
    with (base / "operons.tsv").open("w", encoding="utf-8", newline="") as fh:
        fh.write("operon_id\tlabel\tcontig\tstart\tend\tstrand\tn_genes\tgenes\tgene_ids\n")
        for i, (gid, start, end) in enumerate(genes, start=1):
            fh.write(f"demogen:chr1:{start}:+\top{i}\tchr1\t{start}\t{end}\t1\t1\t{gid}\t{gid}\n")
    with (base / "operon_genes.tsv").open("w", encoding="utf-8", newline="") as fh:
        fh.write("operon_id\tposition\tgene_id\tgene_name\tcontig\tstart\tend\tstrand\n")
        for i, (gid, start, end) in enumerate(genes, start=1):
            fh.write(f"demogen:chr1:{start}:+\t1\t{gid}\t{gid}\tchr1\t{start}\t{end}\t1\n")
    (base / "genes_meta.json").write_text(json.dumps({
        "genome": "demogen", "has_sequence": True,
        "seq_source": {"kind": "fasta", "path": str(fasta)},
    }), encoding="utf-8")

    # Inventario de sigmas de la especie: sigma70 y sigma54; NO sigma32.
    with (sigma_dir / "sigma_factors.tsv").open(
            "w", encoding="utf-8", newline="") as fh:
        fh.write("genome\tgene_id\tlocus_tag\tgene_name\tproduct\t"
                 "sigma_type\tsigma_class\tstatus\tconfidence\n")
        fh.write("demogen\tG1\tb0001\trpoD\tRNA polymerase sigma factor RpoD\t"
                 "sigma70\thousekeeping\tvalidated\thigh\n")
        fh.write("demogen\tG2\tb3201\trpoN\tRNA polymerase sigma factor RpoN\t"
                 "sigma54\talternative\tconsensus\thigh\n")
        fh.write("demogen\tG3\tb9999\tsigX\tsigma factor no resuelto\t"
                 "sigma_unresolved\tunknown\tunresolved\tlow\n")
    # Prior de especie (no gold): op1 sigma70; op5 sigma54 (discrepa de la PWM).
    with (sigma_dir / "sigma_promoters.tsv").open(
            "w", encoding="utf-8", newline="") as fh:
        fh.write("genome\toperon_id\toperon_label\tsigma\tsigma_class\tstatus\t"
                 "confidence_label\tconfidence_score\tevidence\n")
        fh.write("demogen\tdemogen:chr1:301:+\top1\tsigma70\thousekeeping\t"
                 "consensus\tsospecha_fuerte\t0.9\tprior sintetico\n")
        fh.write("demogen\tdemogen:chr1:1201:+\top5\tsigma54\talternative\t"
                 "consensus\tsospecha_fuerte\t0.9\tprior sintetico discrepante\n")
        fh.write("demogen\tdemogen:chr1:901:+\top4\t\t\tunresolved\t"
                 "sin_sospecha\t0.0\tsin asignacion\n")

    # PWM de sigma70 y sigma32: ambas se puntúan, pero sigma32 no está en el
    # inventario de la especie y no debe producir known_sigma por defecto.
    def pwm(consensus: str) -> str:
        return json.dumps(_demo_pwm(consensus))
    with (data / "regulondb" / "gt" / "promoter_pwms.tsv").open(
            "w", encoding="utf-8", newline="") as fh:
        fh.write("sigma\tbox\tn_sites\twidth\tconsensus\tinfo_bits\tpwm\n")
        fh.write(f"sigma70\t-35\t10\t6\tTTGACA\t12.0\t{pwm('TTGACA')}\n")
        fh.write(f"sigma70\t-10\t10\t6\tTATAAT\t12.0\t{pwm('TATAAT')}\n")
        fh.write(f"sigma32\t-35\t10\t6\tGCGAAA\t12.0\t{pwm('GCGAAA')}\n")
        fh.write(f"sigma32\t-10\t10\t6\tGGCGCT\t12.0\t{pwm('GGCGCT')}\n")
    with (data / "regulondb" / "gt" / "tf_pwms.tsv").open(
            "w", encoding="utf-8", newline="") as fh:
        fh.write("tf\tn_sites\twidth\tconsensus\tinfo_bits\tpwm\n")
        fh.write(f"TestTF\t10\t6\tCGTAAA\t12.0\t{pwm('CGTAAA')}\n")
        fh.write(f"OrphanTF\t10\t6\tGTACGT\t12.0\t{pwm('GTACGT')}\n")
    with (data / "tf_candidates" / "demogen" / "tf_candidates.tsv").open(
            "w", encoding="utf-8", newline="") as fh:
        fh.write("genome\tprotein_id\tgene\ttf_candidate\tstatus\tconfidence\n")
        fh.write("demogen\tP1\tTestTF\tyes\tcandidate\thigh\n")
        fh.write("demogen\tP2\tNoPwmTF\tyes\tcandidate\tmedium\n")
        fh.write("demogen\tP3\tOrphanTF\tyes\tcandidate\thigh\n")
