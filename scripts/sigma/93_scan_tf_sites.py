#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Escanea PWMs de factores de transcripción contra promotores de operones.

Para cada TF con PWM en ``data/regulondb/gt/tf_pwms.tsv`` y cada operón de
``data/regulation/<genoma>/operons.tsv`` se puntúa la ventana ``-up/+down``
respecto del inicio de transcripción del operón (TSS = ``start`` en hebra +,
``end`` en hebra -). El score es el máximo log-odds del PWM sobre la ventana.

El fondo es genómico: ``--null`` ventanas aleatorias del mismo largo que la
ventana de promotor. Con ese fondo se calculan z, p-valor empírico y percentil
por TF. El percentil permite un umbral comparable entre PWMs de distinto ancho.

Este script **no infiere signo**: la unión de candidatos (TF, operón) es solo
una hipótesis de unión. El signo se toma de RegulonDB (columna ``function``)
cuando la arista está curada, y si no queda ``unknown``.

Uso:
    python scripts/sigma/93_scan_tf_sites.py --genome ecoli_k12
    python scripts/sigma/93_scan_tf_sites.py --genome ecoli_k12 --null 100 \
        --threshold 0.95 --top-k 1,3
    python scripts/sigma/93_scan_tf_sites.py --selftest

Salidas (por defecto ``data/sigma/tf_scan/``):
    tf_sites.tsv   todos los pares (TF, operón) con score, estadística y rank
    metrics.json   cobertura y métricas contra RegulonDB
    report.md      informe legible con los números de la corrida
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import sys
from collections import Counter, defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Iterable, Sequence

import numpy as np

try:  # scipy está en requirements; el fallback mantiene el script usable.
    from scipy.signal import fftconvolve as _fftconvolve
except Exception:  # pragma: no cover - solo si falta scipy
    _fftconvolve = None

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

VERSION = "1.0.0"

#: Ruta del FASTA por genoma. K-12 es el único genoma con operones curados.
GENOME_FASTA = {
    "ecoli_k12": ROOT / "data" / "allostery" / "work" / "ecoli_k12.fna",
}

SITE_COLS = [
    "genome", "tf", "operon_id", "operon_label", "score", "z", "pvalue",
    "percentile", "rank", "threshold_pass", "site_seq", "site_offset",
]

_TABLE = np.full(256, 4, dtype=np.int8)  # 4 = base desconocida (N)
for _i, _b in enumerate(b"ACGT"):
    _TABLE[_b] = _i
    _TABLE[_b + 32] = _i  # minúsculas

_COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


# ---------------------------------------------------------------------------
# Lectura de datos
# ---------------------------------------------------------------------------


def read_tsv(path: Path) -> list[dict[str, str]]:
    """Lee un TSV con encabezado; devuelve [] si no existe."""
    if not path.exists():
        return []
    with path.open(encoding="utf-8", errors="replace", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _to_float(value: Any, default: float = 0.0) -> float:
    try:
        return float(value)
    except (TypeError, ValueError):
        return default


def load_genome(path: Path) -> dict[str, str]:
    """Carga un FASTA en memoria como ``{contig: secuencia}``."""
    if not path.exists():
        raise FileNotFoundError(f"no existe el genoma: {path}")
    seqs: dict[str, list[str]] = {}
    name: str | None = None
    with path.open(encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith(">"):
                name = line[1:].strip().split()[0]
                seqs.setdefault(name, [])
            elif name is not None:
                seqs[name].append(line.strip())
    return {k: "".join(v).upper() for k, v in seqs.items() if v}


@dataclass(frozen=True)
class PWM:
    """PWM log-odds A,C,G,T con una columna extra nula para N."""

    tf: str
    width: int
    matrix: np.ndarray  # (width, 5), float32
    consensus: str
    info_bits: float
    n_sites: int


def load_pwms(path: Path) -> list[PWM]:
    """Carga ``tf_pwms.tsv`` y valida forma y ancho de cada PWM."""
    rows = read_tsv(path)
    if not rows:
        raise FileNotFoundError(f"no hay PWMs en: {path}")
    pwms: list[PWM] = []
    for row in rows:
        matrix = np.asarray(json.loads(row["pwm"]), dtype=np.float32)
        width = int(row.get("width") or matrix.shape[0])
        if matrix.ndim != 2 or matrix.shape != (width, 4):
            raise ValueError(
                f"PWM inválido para {row.get('tf')}: {matrix.shape} != ({width}, 4)")
        if not np.isfinite(matrix).all():
            raise ValueError(f"PWM con valores no finitos: {row.get('tf')}")
        padded = np.zeros((width, 5), dtype=np.float32)
        padded[:, :4] = matrix
        pwms.append(PWM(
            tf=row.get("tf", ""),
            width=width,
            matrix=padded,
            consensus=row.get("consensus", ""),
            info_bits=_to_float(row.get("info_bits")),
            n_sites=int(row.get("n_sites") or 0),
        ))
    return sorted(pwms, key=lambda p: p.tf)


# ---------------------------------------------------------------------------
# Ventanas de promotor
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class Region:
    """Ventana orientada 5'->3' respecto del TSS del operón."""

    operon_id: str
    label: str
    contig: str
    strand: int
    tss: int  # 1-based, base transcripta +1
    seq: str  # orientada, largo up+down
    wrapped: bool  # usa el origen circular


def revcomp(seq: str) -> str:
    return seq.translate(_COMP)[::-1]


def tss_of(operon: dict[str, str]) -> int:
    """TSS 1-based: ``start`` en +, ``end`` en - (inicio 5' del primer gen)."""
    return int(operon["start"]) if str(operon["strand"]) == "1" else int(operon["end"])


def build_regions(
    operons: Sequence[dict[str, str]],
    genome: dict[str, str],
    up: int,
    down: int,
    circular: bool = True,
) -> list[Region]:
    """Extrae la ventana -up/+down de cada operón, orientada a transcripción.

    En hebra - la ventana genómica es ``[tss0-down+1, tss0+up]`` y se
    reverse-complementa. Con ``circular=True`` las coordenadas fuera del
    contorno se envuelven (K-12 es circular); el único operón afectado es el
    primero, que empieza en 190.
    """
    if up < 0 or down < 0:
        raise ValueError("--up y --down deben ser >= 0")
    regions: list[Region] = []
    for operon in operons:
        contig = operon["contig"]
        if contig not in genome:
            raise KeyError(f"contig {contig!r} del operón {operon.get('operon_id')} "
                           f"no está en el FASTA")
        gseq = genome[contig]
        length = len(gseq)
        strand = int(operon["strand"])
        tss = tss_of(operon)
        tss0 = tss - 1
        if strand == 1:
            idx = tss0 + np.arange(-up, down, dtype=np.int64)
            bases = "".join(
                (gseq[int(i) % length] if circular else
                 (gseq[int(i)] if 0 <= int(i) < length else "N"))
                for i in idx
            )
            seq = bases
        else:
            # Segmento genómico ascendente [tss0-down+1, tss0+up] y luego
            # reverse-complement: el índice 0 de la ventana es r = -up.
            idx = tss0 + np.arange(-down + 1, up + 1, dtype=np.int64)
            bases = "".join(
                (gseq[int(i) % length] if circular else
                 (gseq[int(i)] if 0 <= int(i) < length else "N"))
                for i in idx
            )
            seq = revcomp(bases)
        wrapped = bool(np.any((idx < 0) | (idx >= length)))
        regions.append(Region(
            operon_id=operon["operon_id"],
            label=operon.get("label", ""),
            contig=contig,
            strand=strand,
            tss=tss,
            seq=seq,
            wrapped=wrapped,
        ))
    return regions


def encode_windows(seqs: Sequence[str]) -> np.ndarray:
    """Codifica secuencias a int8 (A,C,G,T,N -> 0..4)."""
    if not seqs:
        return np.zeros((0, 0), dtype=np.int8)
    lengths = {len(s) for s in seqs}
    if len(lengths) != 1:
        raise ValueError(f"las ventanas tienen largos distintos: {sorted(lengths)}")
    raw = np.frombuffer("".join(seqs).encode("ascii", "replace"), dtype=np.uint8)
    return _TABLE[raw].reshape(len(seqs), -1)


def sample_null_codes(
    genome_seq: str, n_windows: int, length: int, rng: np.random.Generator
) -> np.ndarray:
    """Ventanas genómicas aleatorias de ``length`` pb (envolventes)."""
    if n_windows <= 0:
        raise ValueError("--null debe ser > 0")
    L = len(genome_seq)
    starts = rng.integers(0, L, size=n_windows, dtype=np.int64)
    idx = (starts[:, None] + np.arange(length, dtype=np.int64)[None, :]) % L
    raw = np.frombuffer(genome_seq.encode("ascii", "replace"), dtype=np.uint8)
    return _TABLE[raw[idx]]


# ---------------------------------------------------------------------------
# Scorer
# ---------------------------------------------------------------------------


def score_windows(codes: np.ndarray, matrix: np.ndarray) -> np.ndarray:
    """Score PWM en todas las posiciones de cada ventana.

    Devuelve ``(n_ventanas, n_posiciones)`` con
    ``score[i, j] = sum_k matrix[k, codes[i, j+k]]``.
    Usa FFT (scipy) y cae a un gather vectorizado si scipy no está.
    """
    if codes.ndim != 2:
        raise ValueError("codes debe ser 2D (ventanas, largo)")
    width = matrix.shape[0]
    if codes.shape[1] < width:
        raise ValueError(f"ventana de {codes.shape[1]} pb < PWM de {width} pb")
    if codes.shape[0] == 0:
        return np.zeros((0, codes.shape[1] - width + 1), dtype=np.float32)

    if _fftconvolve is not None:
        onehot = (codes[..., None] == np.arange(5, dtype=np.int8)).astype(np.float32)
        conv = _fftconvolve(onehot, matrix[::-1][None, :, :], mode="valid", axes=1)
        return np.asarray(conv.sum(axis=2), dtype=np.float32)

    # Fallback sin scipy: gather de la matriz por código de base.
    n, L = codes.shape
    out = np.empty((n, L - width + 1), dtype=np.float32)
    k = np.arange(width, dtype=np.int64)[None, :]
    for i in range(n):
        win = np.lib.stride_tricks.sliding_window_view(codes[i], width)
        out[i] = matrix[k, win].sum(axis=1)
    return out


def naive_best_score(seq: str, matrix: np.ndarray, up: int) -> tuple[float, int]:
    """Implementación de referencia (Python puro) para validar el scorer."""
    width = matrix.shape[0]
    best_score = -math.inf
    best_offset = 0
    for i in range(len(seq) - width + 1):
        score = 0.0
        for k, ch in enumerate(seq[i:i + width]):
            code = _TABLE[ord(ch)]
            score += float(matrix[k, code])
        if score > best_score:
            best_score = score
            best_offset = i - up
    return best_score, best_offset


def null_stats(
    scores: np.ndarray, null_scores: np.ndarray
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """z, p-valor empírico y percentil contra el máximo de ventanas null."""
    scores = np.asarray(scores, dtype=np.float64)
    null = np.sort(np.asarray(null_scores, dtype=np.float64))
    n = int(null.size)
    if n == 0:
        raise ValueError("se necesita al menos una ventana null")
    mean = float(null.mean())
    sd = float(null.std(ddof=1)) if n > 1 else 0.0
    z = (scores - mean) / sd if sd > 0 else np.zeros_like(scores)
    n_less = np.searchsorted(null, scores, side="left")
    n_ge = n - n_less
    percentile = n_less / n
    pvalue = (1.0 + n_ge) / (n + 1.0)
    # float64: los percentiles son k/n y el umbral debe coincidir con el
    # valor escrito en tf_sites.tsv (float32 redondeaba 0.95 a 0.9499999).
    return z, pvalue, percentile


def scan_tf(
    pwm: PWM,
    codes: np.ndarray,
    null_codes: np.ndarray,
    up: int,
) -> dict[str, np.ndarray | float]:
    """Escanea un PWM contra todas las ventanas y devuelve arrays por operón."""
    positions = score_windows(codes, pwm.matrix)
    best_idx = positions.argmax(axis=1)
    best_score = positions[np.arange(positions.shape[0]), best_idx]
    null_best = score_windows(null_codes, pwm.matrix).max(axis=1)
    z, pvalue, percentile = null_stats(best_score, null_best)
    return {
        "score": best_score.astype(np.float32),
        "offset": (best_idx.astype(np.int64) - int(up)),
        "z": z,
        "pvalue": pvalue,
        "percentile": percentile,
        "null_mean": float(np.mean(null_best)),
        "null_sd": float(np.std(null_best, ddof=1)) if null_best.size > 1 else 0.0,
        "null_max": float(np.max(null_best)),
    }


# ---------------------------------------------------------------------------
# Verdad curada y métricas
# ---------------------------------------------------------------------------


def aggregate_sign(functions: Iterable[str]) -> str:
    """Signo curado: +, -, dual o unknown (nunca se infiere del scan)."""
    signs: set[str] = set()
    for raw in functions:
        f = (raw or "").strip()
        if f in {"+", "-"}:
            signs.add(f)
        elif f in {"-+", "+-", "dual"}:
            signs.update({"+", "-"})
    if signs == {"+"}:
        return "+"
    if signs == {"-"}:
        return "-"
    if signs == {"+", "-"}:
        return "dual"
    return "unknown"


def gene_to_operons(operon_genes: Sequence[dict[str, str]]) -> dict[str, set[str]]:
    mapping: dict[str, set[str]] = defaultdict(set)
    for row in operon_genes:
        gene = (row.get("gene_name") or "").strip().lower()
        op = (row.get("operon_id") or "").strip()
        if gene and op:
            mapping[gene].add(op)
    return dict(mapping)


def build_truth(
    network_rows: Sequence[dict[str, str]],
    pwm_tfs: set[str],
    gene_map: dict[str, set[str]],
) -> dict[str, Any]:
    """Agrega aristas curadas TF->gen en pares TF->operón y mide cobertura."""
    tf_truth: dict[str, set[str]] = defaultdict(set)
    pair_signs: dict[tuple[str, str], set[str]] = defaultdict(set)
    edges_total = edges_tf_pwm = edges_target_mapped = edges_covered = 0
    mapped_targets: set[str] = set()
    unmapped_targets: set[str] = set()
    for row in network_rows:
        edges_total += 1
        tf = (row.get("2)regulatorName") or "").strip()
        target = (row.get("5)regulatedGeneName") or "").strip().lower()
        ops = gene_map.get(target, set())
        if target:
            (mapped_targets if ops else unmapped_targets).add(target)
        if tf in pwm_tfs:
            edges_tf_pwm += 1
        if ops:
            edges_target_mapped += 1
        if tf in pwm_tfs and ops:
            edges_covered += 1
            for op in ops:
                tf_truth[tf].add(op)
                pair_signs[(tf, op)].add((row.get("6)function") or "").strip())

    sign_by_pair = {k: aggregate_sign(v) for k, v in pair_signs.items()}
    tfs_with_truth = {tf for tf in pwm_tfs if tf_truth.get(tf)}
    return {
        "tf_truth": dict(tf_truth),
        "pair_signs": sign_by_pair,
        "coverage": {
            "n_edges_total": edges_total,
            "n_edges_tf_with_pwm": edges_tf_pwm,
            "n_edges_target_mapped_to_operon": edges_target_mapped,
            "n_edges_covered": edges_covered,
            "frac_edges_total_covered": _safe_div(edges_covered, edges_total),
            "frac_edges_tf_pwm_covered": _safe_div(edges_covered, edges_tf_pwm),
            "n_tfs_with_pwm": len(pwm_tfs),
            "n_tfs_with_mapped_truth": len(tfs_with_truth),
            "tfs_without_mapped_truth": sorted(pwm_tfs - tfs_with_truth),
            "n_pairs_covered": len(sign_by_pair),
            "n_target_genes_total": len(mapped_targets | unmapped_targets),
            "n_target_genes_mapped": len(mapped_targets),
            "n_target_genes_unmapped": len(unmapped_targets),
        },
    }


def rank_indices(scores: np.ndarray, labels: np.ndarray) -> np.ndarray:
    """Ranking descendente por score; empate por etiqueta ascendente."""
    return np.lexsort((np.asarray(labels), -np.asarray(scores, dtype=np.float64)))


def _safe_div(a: float, b: float) -> float | None:
    return float(a) / float(b) if b else None


def _prf(tp: int, n_pred: int, n_truth: int) -> tuple[float | None, float | None, float | None]:
    p = _safe_div(tp, n_pred)
    r = _safe_div(tp, n_truth)
    if p is None or r is None or (p + r) == 0:
        return p, r, None
    return p, r, 2.0 * p * r / (p + r)


def _mean(values: Iterable[float | None]) -> float | None:
    vals = [float(v) for v in values if v is not None]
    return float(np.mean(vals)) if vals else None


def evaluate_topk_per_tf(
    tf_names: Sequence[str],
    operon_ids: Sequence[str],
    scores: np.ndarray,
    truth: dict[str, set[str]],
    ks: Sequence[int],
) -> dict[str, dict[str, Any]]:
    """Top-k operones por TF contra las dianas curadas (micro y macro)."""
    labels = np.asarray(operon_ids)
    eval_tfs = [i for i, tf in enumerate(tf_names) if truth.get(tf)]
    out: dict[str, dict[str, Any]] = {}
    for k in ks:
        tp = n_pred = 0
        per_tf_p: list[float | None] = []
        per_tf_r: list[float | None] = []
        per_tf_f: list[float | None] = []
        for i in eval_tfs:
            tf = tf_names[i]
            top = rank_indices(scores[i], labels)[:k]
            hits = sum(1 for j in top if operon_ids[j] in truth[tf])
            tp += hits
            n_pred += len(top)
            p, r, f = _prf(hits, len(top), len(truth[tf]))
            per_tf_p.append(p)
            per_tf_r.append(r)
            per_tf_f.append(f)
        n_truth = sum(len(truth[tf_names[i]]) for i in eval_tfs)
        p, r, f = _prf(tp, n_pred, n_truth)
        # Baseline: k operones al azar por TF. E[aciertos] = k*n_truth/N.
        expected = sum(k * len(truth[tf_names[i]]) / len(operon_ids)
                       for i in eval_tfs)
        out[str(k)] = {
            "n_eval_tfs": len(eval_tfs),
            "n_predictions": n_pred,
            "n_truth": n_truth,
            "tp": tp,
            "precision": p,
            "recall": r,
            "f1": f,
            "macro_precision": _mean(per_tf_p),
            "macro_recall": _mean(per_tf_r),
            "macro_f1": _mean(per_tf_f),
            "baseline_precision_random": _safe_div(expected, n_pred),
        }
    return out


def evaluate_threshold(
    tf_names: Sequence[str],
    operon_ids: Sequence[str],
    percentiles: np.ndarray,
    truth: dict[str, set[str]],
    threshold: float,
) -> dict[str, Any]:
    """Candidatos con percentil >= umbral; precisión/recall micro y macro."""
    labels = np.asarray(operon_ids)
    eval_tfs = [i for i, tf in enumerate(tf_names) if truth.get(tf)]
    tp = n_pred = 0
    per_tf_p: list[float | None] = []
    per_tf_r: list[float | None] = []
    per_tf_f: list[float | None] = []
    per_tf: dict[str, dict[str, Any]] = {}
    for i in eval_tfs:
        tf = tf_names[i]
        pred = labels[percentiles[i] >= threshold]
        tp_tf = sum(1 for op in pred if op in truth[tf])
        tp += tp_tf
        n_pred += int(pred.size)
        p, r, f = _prf(tp_tf, int(pred.size), len(truth[tf]))
        per_tf_p.append(p)
        per_tf_r.append(r)
        per_tf_f.append(f)
        per_tf[tf] = {
            "n_predictions": int(pred.size),
            "tp": tp_tf,
            "precision": p,
            "recall": r,
            "f1": f,
        }
    n_truth = sum(len(truth[tf_names[i]]) for i in eval_tfs)
    p, r, f = _prf(tp, n_pred, n_truth)
    return {
        "threshold": float(threshold),
        "n_eval_tfs": len(eval_tfs),
        "n_predictions": n_pred,
        "n_truth": n_truth,
        "tp": tp,
        "precision": p,
        "recall": r,
        "f1": f,
        "macro_precision": _mean(per_tf_p),
        "macro_recall": _mean(per_tf_r),
        "macro_f1": _mean(per_tf_f),
        "per_tf": per_tf,
    }


def evaluate_topk_per_operon(
    tf_names: Sequence[str],
    operon_ids: Sequence[str],
    scores: np.ndarray,
    truth: dict[str, set[str]],
    ks: Sequence[int],
) -> dict[str, dict[str, Any]]:
    """Top-k TF por operón (diagnóstico complementario, no tarea principal)."""
    truth_by_op: dict[str, set[str]] = defaultdict(set)
    for tf, ops in truth.items():
        for op in ops:
            truth_by_op[op].add(tf)
    tf_labels = np.asarray(tf_names)
    eval_ops = [j for j, op in enumerate(operon_ids) if truth_by_op.get(op)]
    n_truth = sum(len(truth_by_op[operon_ids[j]]) for j in eval_ops)
    out: dict[str, dict[str, Any]] = {}
    for k in ks:
        tp = n_pred = 0
        tf_pred: Counter[str] = Counter()
        tf_tp: Counter[str] = Counter()
        for j in eval_ops:
            order = rank_indices(scores[:, j], tf_labels)[:k]
            targets = truth_by_op[operon_ids[j]]
            for i in order:
                tf = tf_names[i]
                tf_pred[tf] += 1
                if tf in targets:
                    tp += 1
                    tf_tp[tf] += 1
            n_pred += len(order)
        p, r, f = _prf(tp, n_pred, n_truth)
        # Baseline: k TF al azar por operón. E[aciertos] = k*n_truth_tf/n_tf.
        expected = sum(k * len(truth_by_op[operon_ids[j]]) / len(tf_names)
                       for j in eval_ops)
        per_tf = {}
        for tf in tf_names:
            if not tf_pred[tf] and not truth.get(tf):
                continue
            pp, rr, ff = _prf(tf_tp[tf], tf_pred[tf], len(truth.get(tf, set())))
            per_tf[tf] = {
                "n_predictions": tf_pred[tf],
                "n_truth": len(truth.get(tf, set())),
                "tp": tf_tp[tf],
                "precision": pp,
                "recall": rr,
                "f1": ff,
            }
        out[str(k)] = {
            "n_eval_operons": len(eval_ops),
            "n_predictions": n_pred,
            "n_truth": n_truth,
            "tp": tp,
            "precision": p,
            "recall": r,
            "f1": f,
            "baseline_precision_random": _safe_div(expected, n_pred),
            "per_tf": per_tf,
        }
    return out


def _sign_counts(sign_by_pair: dict[tuple[str, str], str], tf: str | None = None) -> dict[str, int]:
    counts: Counter[str] = Counter()
    for (pair_tf, _op), sign in sign_by_pair.items():
        if tf is None or pair_tf == tf:
            counts[sign] += 1
    return {k: counts.get(k, 0) for k in ("+", "-", "dual", "unknown")}


def build_metrics(
    tf_names: Sequence[str],
    operon_ids: Sequence[str],
    scores: np.ndarray,
    percentiles: np.ndarray,
    truth_bundle: dict[str, Any],
    threshold: float,
    ks: Sequence[int],
) -> dict[str, Any]:
    """Métricas globales y por TF contra las aristas curadas."""
    truth = truth_bundle["tf_truth"]
    sign_by_pair = truth_bundle["pair_signs"]
    topk = evaluate_topk_per_tf(tf_names, operon_ids, scores, truth, ks)
    thr = evaluate_threshold(tf_names, operon_ids, percentiles, truth, threshold)
    per_op = evaluate_topk_per_operon(tf_names, operon_ids, scores, truth, ks)

    # Sensibilidad: con 100 null el percentil se resuelve en pasos de 0,01.
    sensitivity: dict[str, dict[str, Any]] = {}
    for t in sorted({float(threshold), 0.95, 0.98, 0.99, 1.0}):
        block = evaluate_threshold(tf_names, operon_ids, percentiles, truth, t)
        sensitivity[f"{t:g}"] = {
            key: block[key] for key in
            ("n_predictions", "n_truth", "tp", "precision", "recall", "f1")
        }

    # Aciertos del umbral por signo curado (el scan no predice signo).
    tp_signs: Counter[str] = Counter()
    for tf, block in thr["per_tf"].items():
        if not block["tp"]:
            continue
        pred_ops = np.asarray(operon_ids)[percentiles[tf_names.index(tf)] >= threshold]
        for op in pred_ops:
            if op in truth.get(tf, set()):
                tp_signs[sign_by_pair.get((tf, op), "unknown")] += 1

    per_tf: list[dict[str, Any]] = []
    for i, tf in enumerate(tf_names):
        if not truth.get(tf):
            continue
        order = rank_indices(scores[i], np.asarray(operon_ids))
        top1 = int(operon_ids[order[0]] in truth[tf])
        top3 = sum(1 for j in order[:3] if operon_ids[j] in truth[tf])
        p1 = _prf(top1, 1, len(truth[tf]))
        p3 = _prf(top3, min(3, len(order)), len(truth[tf]))
        block = thr["per_tf"][tf]
        per_tf.append({
            "tf": tf,
            "n_truth": len(truth[tf]),
            "signs_curated": _sign_counts(sign_by_pair, tf),
            "top1": {"tp": top1, "precision": p1[0], "recall": p1[1], "f1": p1[2]},
            "top3": {"tp": top3, "precision": p3[0], "recall": p3[1], "f1": p3[2]},
            "threshold": block,
        })
    per_tf.sort(key=lambda r: (-r["n_truth"], r["tf"]))

    return {
        "topk_per_tf": topk,
        "threshold": {k: v for k, v in thr.items() if k != "per_tf"},
        "threshold_per_tf": thr["per_tf"],
        "threshold_sensitivity": sensitivity,
        "topk_per_operon": per_op,
        "per_tf": per_tf,
        "sign": {
            "policy": (
                "El scan no infiere signo. El signo de cada par (TF, operón) "
                "proviene de RegulonDB NetworkRegulatorGene columna 6; "
                "si no hay arista curada queda unknown."
            ),
            "truth_pair_counts": _sign_counts(sign_by_pair),
            "threshold_true_positive_counts": {
                k: tp_signs.get(k, 0) for k in ("+", "-", "dual", "unknown")
            },
        },
    }


# ---------------------------------------------------------------------------
# Salidas
# ---------------------------------------------------------------------------


def _fmt(value: float | None, digits: int = 4) -> str:
    if value is None:
        return ""
    return f"{float(value):.{digits}f}"


def write_sites(
    path: Path,
    genome: str,
    pwms: Sequence[PWM],
    results: Sequence[dict[str, Any]],
    regions: Sequence[Region],
    threshold: float,
    up: int,
) -> None:
    """Escribe todos los pares (TF, operón), ordenados por TF y rank."""
    path.parent.mkdir(parents=True, exist_ok=True)
    operon_ids = np.asarray([r.operon_id for r in regions])
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t", lineterminator="\n")
        writer.writerow(SITE_COLS)
        for pwm, res in zip(pwms, results):
            order = rank_indices(res["score"], operon_ids)
            for rank, j in enumerate(order, 1):
                region = regions[int(j)]
                width = pwm.width
                offset = int(res["offset"][j])
                # El índice en la ventana orientada es offset + up.
                site_start = offset + up
                writer.writerow([
                    genome,
                    pwm.tf,
                    region.operon_id,
                    region.label,
                    _fmt(float(res["score"][j]), 4),
                    _fmt(float(res["z"][j]), 3),
                    f"{float(res['pvalue'][j]):.6g}",
                    _fmt(float(res["percentile"][j]), 4),
                    rank,
                    "1" if float(res["percentile"][j]) >= threshold else "0",
                    region.seq[site_start:site_start + width],
                    offset,
                ])


def write_metrics(path: Path, payload: dict[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, ensure_ascii=False, indent=2,
                               default=_json_default) + "\n", encoding="utf-8")


def _json_default(obj: Any) -> Any:
    if isinstance(obj, (np.integer,)):
        return int(obj)
    if isinstance(obj, (np.floating,)):
        return float(obj)
    if isinstance(obj, np.ndarray):
        return obj.tolist()
    raise TypeError(f"no serializable: {type(obj)}")


def _metric_row(label: str, block: dict[str, Any]) -> str:
    return (f"| {label} | {block.get('n_predictions', '')} | "
            f"{block.get('n_truth', '')} | {block.get('tp', '')} | "
            f"{_fmt(block.get('precision'), 3)} | {_fmt(block.get('recall'), 3)} | "
            f"{_fmt(block.get('f1'), 3)} | "
            f"{_fmt(block.get('baseline_precision_random'), 4)} |")


def _pct(part: float, total: float) -> str:
    return f"{100.0 * part / total:.1f} %" if total else "n/d"


def build_report(payload: dict[str, Any]) -> str:
    """Informe Markdown generado a partir de los números de la corrida."""
    scan = payload["scan"]
    cov = payload["coverage"]
    met = payload["metrics"]
    params = payload["params"]
    thr = met["threshold"]
    topk = met["topk_per_tf"]
    per_op = met["topk_per_operon"]
    per_tf = met["per_tf"]
    signs = payload["metrics"]["sign"]
    sens = met["threshold_sensitivity"]

    lines = [
        f"# Escaneo de sitios TF con PWM — {payload['genome']}",
        "",
        f"Generado por `scripts/sigma/93_scan_tf_sites.py` v{payload['version']}.",
        "",
        "## Resumen",
        "",
        f"- PWMs: **{scan['n_tfs']}** · operones: **{scan['n_operons']}** · "
        f"pares escaneados: **{scan['n_pairs']:,}**.",
        f"- Ventana: **-{params['up']}/+{params['down']}** respecto del TSS "
        f"({scan['window_bp']} pb); fondo: **{params['null_windows']}** ventanas "
        f"genómicas aleatorias por TF.",
        f"- Umbral: percentil >= **{params['threshold']:.2f}** → "
        f"**{scan['n_threshold_pass']:,}** candidatos "
        f"({_pct(scan['n_threshold_pass'], scan['n_pairs'])} de los pares).",
        f"- Cobertura curada: **{cov['n_edges_covered']:,} / "
        f"{cov['n_edges_total']:,}** aristas de RegulonDB "
        f"({_pct(cov['n_edges_covered'], cov['n_edges_total'])}) caen en TF con "
        f"PWM y gen mapeado a operón; son **{cov['n_pairs_covered']:,}** pares "
        f"TF→operón únicos.",
        "",
        "## Métricas globales contra RegulonDB",
        "",
        "| tarea | predicciones | verdad | TP | precision | recall | F1 | P azar |",
        "|---|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for k in sorted(topk, key=int):
        lines.append(_metric_row(f"top-{k} operones por TF", topk[k]))
    lines.append(_metric_row(
        f"umbral percentil >= {params['threshold']:.2f}", thr))
    for k in sorted(per_op, key=int):
        lines.append(_metric_row(f"top-{k} TF por operón", per_op[k]))
    lines += [
        "",
        "`top-k por TF` ordena operones para cada TF; `top-k por operón` ordena "
        "TF para cada operón y es un diagnóstico complementario. El umbral es "
        "el generador de candidatos: no está limitado a k por TF.",
        "",
        "## Sensibilidad al umbral",
        "",
        "| percentil | candidatos | TP | precision | recall | F1 |",
        "|---:|---:|---:|---:|---:|---:|",
    ]
    for key in sorted(sens, key=float):
        b = sens[key]
        lines.append(f"| {key} | {b['n_predictions']:,} | {b['tp']:,} | "
                     f"{_fmt(b['precision'], 3)} | {_fmt(b['recall'], 3)} | "
                     f"{_fmt(b['f1'], 3)} |")
    lines += [
        "",
        f"El umbral nominal {params['threshold']:.2f} no implica el 5 % de los "
        f"pares: de hecho pasan {_pct(scan['n_threshold_pass'], scan['n_pairs'])}. "
        "La explicación más plausible es que el null son ventanas de genoma "
        "completo y las ventanas "
        "de promotor están enriquecidas en AT; el fondo genómico no está "
        "pareado por composición. Un null de promotores barajados daría una "
        "calibración más dura y es la mejora pendiente más importante.",
        "",
        "## Cobertura",
        "",
        f"- Aristas totales: {cov['n_edges_total']:,}.",
        f"- Aristas cuyo regulador tiene PWM: {cov['n_edges_tf_with_pwm']:,}.",
        f"- Aristas cuyo gen diana mapea a un operón: "
        f"{cov['n_edges_target_mapped_to_operon']:,}.",
        f"- Aristas evaluables (ambas condiciones): {cov['n_edges_covered']:,} "
        f"({_pct(cov['n_edges_covered'], cov['n_edges_tf_with_pwm'])} de las "
        f"aristas con PWM).",
        f"- TF con PWM y al menos una diana mapeada: "
        f"{cov['n_tfs_with_mapped_truth']}/{cov['n_tfs_with_pwm']}.",
        f"- Genes diana mapeados: {cov['n_target_genes_mapped']:,}/"
        f"{cov['n_target_genes_total']:,} "
        f"({_pct(cov['n_target_genes_mapped'], cov['n_target_genes_total'])}); "
        f"los no mapeados son sobre todo ARNt/ARNr y genes ausentes del TSV de "
        f"operones.",
        "",
        "## Por TF (ordenado por dianas curadas)",
        "",
        "| TF | dianas | signo (+, -, dual, unk) | umbral pred | umbral TP | "
        "P | R | F1 | top-1 acierta | top-3 aciertan |",
        "|---|---:|---|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for row in per_tf:
        s = row["signs_curated"]
        b = row["threshold"]
        lines.append(
            f"| {row['tf']} | {row['n_truth']} | "
            f"{s['+']}, {s['-']}, {s['dual']}, {s['unknown']} | "
            f"{b['n_predictions']} | {b['tp']} | {_fmt(b['precision'], 3)} | "
            f"{_fmt(b['recall'], 3)} | {_fmt(b['f1'], 3)} | "
            f"{'sí' if row['top1']['tp'] else 'no'} | {row['top3']['tp']}/3 |")
    lines += [
        "",
        "## Signo",
        "",
        f"- Pares curados por signo: `+` {signs['truth_pair_counts']['+']:,} · "
        f"`-` {signs['truth_pair_counts']['-']:,} · dual "
        f"{signs['truth_pair_counts']['dual']:,} · unknown "
        f"{signs['truth_pair_counts']['unknown']:,}.",
        f"- Aciertos del umbral por signo curado: `+` "
        f"{signs['threshold_true_positive_counts']['+']:,} · `-` "
        f"{signs['threshold_true_positive_counts']['-']:,} · dual "
        f"{signs['threshold_true_positive_counts']['dual']:,} · unknown "
        f"{signs['threshold_true_positive_counts']['unknown']:,}.",
        "- El scan **no predice signo**: la columna de signo no existe en "
        "`tf_sites.tsv`. El signo de un par sale de RegulonDB si la arista está "
        "curada; si no, es `unknown`.",
        "",
        "## Límites",
        "",
        "- Un score alto es compatibilidad de secuencia con el PWM, no afinidad, "
        "ocupación ni función. No hay estructura, huella experimental ni "
        "competencia entre TF.",
        "- La ventana es "
        f"-{params['up']}/+{params['down']} respecto del inicio del operón. "
        "Sitios en promotores internos, dentro de genes o fuera de esa ventana "
        "no se evalúan. "
        "La definición de TSS es la del TSV de operones (inicio 5' del primer "
        "gen), no un TSS medido.",
        "- El fondo son ventanas genómicas aleatorias: puede contener sitios "
        "reales, lo que hace el p-valor conservador. Con "
        f"{params['null_windows']} ventanas el p-valor mínimo es "
        f"1/{params['null_windows'] + 1} ≈ "
        f"{1.0 / (params['null_windows'] + 1):.4f} y el percentil se resuelve "
        f"en pasos de {1.0 / params['null_windows']:.2f}.",
        "- Top-k por TF tiene techo estructural: 1 predicción por TF no puede "
        f"cubrir las {cov['n_pairs_covered']:,} dianas curadas; su recall máximo "
        f"es {scan['n_tfs']}/{cov['n_pairs_covered']} ≈ "
        f"{scan['n_tfs'] / cov['n_pairs_covered']:.3f} para top-1 y "
        f"{3 * scan['n_tfs']}/{cov['n_pairs_covered']} ≈ "
        f"{3 * scan['n_tfs'] / cov['n_pairs_covered']:.3f} para top-3. Sirve "
        "para ranking, no como predictor completo.",
        "- Varias entradas de `tf_pwms.tsv` no son factores proteicos clásicos "
        "(p. ej. ARN reguladores como RyhB, Spot 42/Spf, GcvB); se escanean "
        "igual porque RegulonDB les asigna PWM, pero la interpretación "
        "mecanicista difiere.",
        "- Las aristas curadas son incompletas y heterogéneas en confianza "
        "(S/W/C/?); no se usó la columna de confianza para ponderar.",
        "",
        "## Recomendación",
        "",
        "1. Para una lista corta de alta precisión, usar el ranking top-1/top-3 "
        "por TF: "
        f"P = {_fmt(topk['1']['precision'], 3)} / "
        f"{_fmt(topk.get('3', {}).get('precision'), 3)} "
        f"(azar ~{_fmt(topk['1']['baseline_precision_random'], 4)} / "
        f"~{_fmt(topk.get('3', {}).get('baseline_precision_random'), 4)}). "
        "El recall es bajo por diseño: k predicciones por TF no cubren todas "
        "las dianas.",
        "2. Para la unión de candidatos, el percentil 1,0 da la mejor "
        f"precision del barrido "
        f"(P = {_fmt(sens.get('1', {}).get('precision'), 3)}, "
        f"R = {_fmt(sens.get('1', {}).get('recall'), 3)}, "
        f"F1 = {_fmt(sens.get('1', {}).get('f1'), 3)}); el 0,95 maximiza "
        f"recall (R = {_fmt(thr['recall'], 3)}) a costa de "
        f"P = {_fmt(thr['precision'], 3)}. No interpretar 0,95 como 5 % de "
        "pares.",
        "3. Reportar siempre el score crudo, el z y el percentil juntos: el "
        "percentil compara PWMs de distinto ancho, el score crudo no.",
        "4. Mantener el signo fuera del scan: el signo solo debe venir de "
        "RegulonDB o de un experimento; un candidato sin arista curada queda "
        "`unknown`.",
        "5. Antes de agregar más PWMs, recalibrar contra un null de promotores "
        "barajados y extender la ventana a promotores internos/TSS "
        "alternativos: son las dos fuentes principales de falsos negativos.",
        "",
    ]
    return "\n".join(lines)


# ---------------------------------------------------------------------------
# Orquestación
# ---------------------------------------------------------------------------


def run(
    genome: str,
    out: Path,
    up: int = 250,
    down: int = 20,
    null_windows: int = 100,
    threshold: float = 0.95,
    top_ks: Sequence[int] = (1, 3),
    seed: int = 42,
    circular: bool = True,
) -> dict[str, Any]:
    """Ejecuta el scan completo y escribe las tres salidas."""
    if genome not in GENOME_FASTA:
        raise SystemExit(f"genoma no soportado: {genome}; "
                         f"opciones: {', '.join(sorted(GENOME_FASTA))}")
    if not (0.0 <= threshold <= 1.0):
        raise SystemExit("--threshold debe estar en [0, 1]")
    if null_windows < 2:
        raise SystemExit("--null debe ser >= 2 para estimar z")
    if not top_ks or any(k < 1 for k in top_ks):
        raise SystemExit("--top-k debe ser una lista de enteros >= 1")

    data = ROOT / "data"
    genome_map = load_genome(GENOME_FASTA[genome])
    genome_seq = next(iter(genome_map.values()))
    if len(genome_map) != 1:
        raise SystemExit("el FASTA debe tener un solo contig para este scan")
    operons = read_tsv(data / "regulation" / genome / "operons.tsv")
    operon_genes = read_tsv(data / "regulation" / genome / "operon_genes.tsv")
    pwms = load_pwms(data / "regulondb" / "gt" / "tf_pwms.tsv")
    if not operons:
        raise SystemExit(f"no hay operones para {genome}")
    max_width = max(p.width for p in pwms)
    if up + down < max_width:
        raise SystemExit(f"--up + --down debe ser >= {max_width} pb (PWM más ancho)")

    regions = build_regions(operons, genome_map, up, down, circular=circular)
    codes = encode_windows([r.seq for r in regions])
    rng = np.random.default_rng(seed)
    null_codes = sample_null_codes(genome_seq, null_windows, up + down, rng)

    results: list[dict[str, Any]] = []
    scores = np.empty((len(pwms), len(regions)), dtype=np.float32)
    percentiles = np.empty((len(pwms), len(regions)), dtype=np.float64)
    for i, pwm in enumerate(pwms):
        res = scan_tf(pwm, codes, null_codes, up)
        results.append(res)
        scores[i] = res["score"]
        percentiles[i] = res["percentile"]

    tf_names = [p.tf for p in pwms]
    operon_ids = [r.operon_id for r in regions]
    network = read_tsv(data / "regulondb" / "NetworkRegulatorGene.tsv")
    truth_bundle = build_truth(network, set(tf_names),
                               gene_to_operons(operon_genes))
    metrics = build_metrics(tf_names, operon_ids, scores, percentiles,
                            truth_bundle, threshold, top_ks)

    n_pass = int((percentiles >= threshold).sum())
    payload: dict[str, Any] = {
        "version": VERSION,
        "genome": genome,
        "params": {
            "up": up,
            "down": down,
            "null_windows": null_windows,
            "threshold": threshold,
            "top_k": list(top_ks),
            "seed": seed,
            "circular": circular,
            "tss_rule": "start si hebra +, end si hebra -; TSS 1-based",
            "score": "máximo log-odds del PWM sobre la ventana orientada",
            "null_model": "máximo score en ventanas genómicas aleatorias",
            "percentile": "# null con score menor / n_null",
            "pvalue": "(1 + # null con score >= score) / (n_null + 1)",
        },
        "scan": {
            "n_tfs": len(pwms),
            "n_operons": len(regions),
            "n_pairs": len(pwms) * len(regions),
            "window_bp": up + down,
            "n_threshold_pass": n_pass,
            "n_wrapped_regions": sum(1 for r in regions if r.wrapped),
            "pwm_width_min": min(p.width for p in pwms),
            "pwm_width_max": max(p.width for p in pwms),
        },
        "coverage": truth_bundle["coverage"],
        "metrics": metrics,
    }

    write_sites(out / "tf_sites.tsv", genome, pwms, results, regions, threshold, up)
    write_metrics(out / "metrics.json", payload)
    (out / "report.md").write_text(build_report(payload), encoding="utf-8")
    return payload


# ---------------------------------------------------------------------------
# CLI y selftest
# ---------------------------------------------------------------------------


def selftest() -> str:
    """Chequeos mínimos: scorer vs referencia, orientación y estadística."""
    rng = np.random.default_rng(0)
    genome_seq = "".join(rng.choice(list("ACGT"), size=1200))
    matrix = rng.normal(size=(28, 5)).astype(np.float32)
    matrix[:, 4] = 0.0

    # 1) scorer vectorizado == implementación simple.
    seqs = [genome_seq[i:i + 270] for i in range(0, 270 * 4, 270)]
    codes = encode_windows(seqs)
    fast = score_windows(codes, matrix)
    for i, seq in enumerate(seqs):
        for pos in (0, 10, 50, 200):
            naive = sum(float(matrix[k, _TABLE[ord(c)]])
                        for k, c in enumerate(seq[pos:pos + matrix.shape[0]]))
            assert abs(float(fast[i, pos]) - naive) < 1e-3, (i, pos)

    # 2) orientación de regiones.
    ops = [
        {"operon_id": "plus", "label": "p", "contig": "chr", "strand": "1",
         "start": "400", "end": "500"},
        {"operon_id": "minus", "label": "m", "contig": "chr", "strand": "-1",
         "start": "600", "end": "700"},
    ]
    regions = build_regions(ops, {"chr": genome_seq}, 50, 10)
    plus, minus = regions
    assert plus.seq == genome_seq[399 - 50:399 + 10]
    assert minus.seq == revcomp(genome_seq[699 - 9:699 + 51])
    assert len(plus.seq) == len(minus.seq) == 60

    # 3) estadística contra null.
    z, p, pc = null_stats(np.array([5.0, 0.0]), np.array([0.0, 1.0, 2.0, 3.0, 4.0]))
    assert pc[0] == 1.0 and pc[1] == 0.0
    assert p[0] < p[1] and z[0] > z[1]

    # 4) signo.
    assert aggregate_sign({"-"}) == "-"
    assert aggregate_sign({"+", "-"}) == "dual"
    assert aggregate_sign({"-+"}) == "dual"
    assert aggregate_sign(set()) == "unknown"
    return "TF scan OK"


def _parse_top_k(value: str) -> list[int]:
    try:
        ks = sorted({int(x) for x in value.split(",") if x.strip()})
    except ValueError as exc:
        raise argparse.ArgumentTypeError("--top-k debe ser '1,3'") from exc
    if not ks or any(k < 1 for k in ks):
        raise argparse.ArgumentTypeError("--top-k debe ser enteros >= 1")
    return ks


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--genome", default="ecoli_k12")
    ap.add_argument("--up", type=int, default=250)
    ap.add_argument("--down", type=int, default=20)
    ap.add_argument("--null", dest="null_windows", type=int, default=100)
    ap.add_argument("--threshold", type=float, default=0.95)
    ap.add_argument("--top-k", dest="top_ks", type=_parse_top_k, default=[1, 3])
    ap.add_argument("--selftest", action="store_true")
    ap.add_argument("--out", type=Path, default=ROOT / "data" / "sigma" / "tf_scan")
    ap.add_argument("--seed", type=int, default=42)
    args = ap.parse_args(argv)
    if args.selftest:
        print(selftest())
        return 0
    payload = run(
        genome=args.genome,
        out=args.out,
        up=args.up,
        down=args.down,
        null_windows=args.null_windows,
        threshold=args.threshold,
        top_ks=args.top_ks,
        seed=args.seed,
    )
    thr = payload["metrics"]["threshold"]
    print(f"{args.genome}: {payload['scan']['n_pairs']:,} pares, "
          f"{payload['scan']['n_threshold_pass']:,} pasan umbral "
          f"{args.threshold:.2f}; "
          f"P={thr['precision']:.3f} R={thr['recall']:.3f} F1={thr['f1']:.3f}")
    print(f"salida: {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
