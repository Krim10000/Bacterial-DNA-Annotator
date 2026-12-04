"""Ruta half-site: repeticiones locales de k-mers, sin PWM global.

Busca pares de k-mers parecidos (Hamming <= 1) dentro de 40–1000 pb. Es una
capa independiente de TREEMM y del PWM de novo; sirve para motivos bipartitos
o repeticiones directas que no aparecen como motivo global.
"""
from __future__ import annotations

import math
from collections import defaultdict
from typing import Any

from .io import GenomeData
from modules.dna_loop.geometry import helical_phase

from .pipeline import (
    AbInitioParams,
    _phase_ensemble,
    _scan_bounds,
    _tf_map,
    _tss,
    _overlap,
)

BASES = "ACGT"
DEFAULT_KS = (7, 8)


def _revcomp(seq: str) -> str:
    return seq.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def _hamming(a: str, b: str) -> int:
    return sum(x != y for x, y in zip(a, b))


def _occurrences(seq: str, region_start: int, k: int) -> dict[str, list[tuple[int, int, str]]]:
    """k-mer -> [(start, end, strand)] en coordenadas genómicas."""
    out: dict[str, list[tuple[int, int, str]]] = defaultdict(list)
    for strand, target in (("+", seq), ("-", _revcomp(seq))):
        for pos in range(len(target) - k + 1):
            kmer = target[pos:pos + k]
            if "N" in kmer or kmer.count("G") + kmer.count("C") == 0:
                continue
            if strand == "+":
                start = region_start + pos
                end = start + k - 1
            else:
                start = region_start + (len(seq) - (pos + k))
                end = region_start + (len(seq) - pos - 1)
            out[kmer].append((start, end, strand))
    return out


def _variants(kmer: str) -> list[tuple[str, int]]:
    out = [(kmer, 0)]
    for i in range(len(kmer)):
        for base in BASES:
            if base != kmer[i]:
                out.append((kmer[:i] + base + kmer[i + 1:], 1))
    return out


def halfsite_pairs(data: GenomeData, params: AbInitioParams,
                   *, max_total: int = 300) -> list[dict[str, Any]]:
    tf_by_operon = _tf_map(data)
    max_ops = len(data.operons) if params.max_operons <= 0 else params.max_operons
    rows: list[dict[str, Any]] = []
    for operon in data.operons[:max_ops]:
        if params.operon_labels and operon.get("label") not in params.operon_labels:
            continue
        bounds = _scan_bounds(operon, data.seqs, params.scan_radius)
        if bounds is None:
            continue
        contig, start, end = bounds
        seq = data.seqs[contig][start - 1:end]
        if len(seq) < 20:
            continue
        op_id = operon.get("operon_id", "")
        tf = tf_by_operon.get(op_id, {})
        local: list[dict[str, Any]] = []
        seen: set[tuple] = set()
        for k in DEFAULT_KS:
            occ = _occurrences(seq, start, k)
            keys = list(occ)
            for key in keys:
                for variant, ham in _variants(key):
                    if variant == key:
                        continue
                    for a in occ[key]:
                        for b in occ.get(variant, []):
                            if (a[0] == b[0] and a[1] == b[1]
                                    and a[2] == b[2]):
                                continue
                            dist = abs((a[0] + a[1]) // 2 - (b[0] + b[1]) // 2)
                            if dist < params.min_loop_distance or dist > params.max_loop_distance:
                                continue
                            if _overlap(a[0], a[1], b[0], b[1]):
                                continue
                            key_pair = (min(a[0], b[0]), max(a[1], b[1]),
                                        min(a[2], b[2]), max(a[2], b[2]), k)
                            if key_pair in seen:
                                continue
                            seen.add(key_pair)
                            phase = _phase_ensemble(dist)
                            phase10 = helical_phase(float(dist))
                            tss = _tss(operon)
                            promoter_bonus = max(
                                0.0, 500.0 - min(abs((a[0] + a[1]) // 2 - tss),
                                                 abs((b[0] + b[1]) // 2 - tss))
                            ) / 500.0
                            tf_bonus = 1.0 if tf else 0.0
                            similarity = 1.0 - ham / k
                            score = (8.0 * similarity
                                     + 0.6 * phase["phase_score_ensemble"]
                                     + 0.4 * promoter_bonus
                                     + 0.5 * tf_bonus)
                            local.append({
                                "operon_id": op_id,
                                "operon_label": operon.get("label", ""),
                                "candidate_tf": tf.get("gene", ""),
                                "tf_family": tf.get("family", ""),
                                "tf_source": tf.get("source", ""),
                                "tf_distance": tf.get("distance", ""),
                                "motif_a": f"half:{key}",
                                "motif_b": f"half:{variant}",
                                "start_a": a[0], "end_a": a[1],
                                "strand_a": a[2], "score_a": round(8.0 * similarity, 2),
                                "start_b": b[0], "end_b": b[1],
                                "strand_b": b[2], "score_b": round(8.0 * similarity, 2),
                                "distance_bp": dist,
                                "orientation": "same" if a[2] == b[2] else "inverted",
                                "phase_class": phase10["phase_class"],
                                "phase_deg": round(phase10["phase_deg"], 1),
                                "phase_score": phase["phase_score"],
                                "phase_score_ensemble": phase["phase_score_ensemble"],
                                "phase_classes": phase["phase_classes"],
                                "best_period": phase["best_period"],
                                "promoter_bonus": round(promoter_bonus, 3),
                                "tf_bonus": tf_bonus,
                                "score": round(score, 3),
                                "tier": "A_tf_context" if tf else "B_halfsite",
                                "status": "candidate",
                                "claim_level": "halfsite_pair_hypothesis",
                                "loop_demonstrated": "no",
                                "reason": "dos k-mers parecidos (Hamming <=1) dentro de distancia; hipótesis, no unión",
                            })
        local.sort(key=lambda r: r["score"], reverse=True)
        rows.extend(local[:params.max_pairs_per_operon])
    rows.sort(key=lambda r: r["score"], reverse=True)
    for rank, row in enumerate(rows[:max_total], 1):
        row["rank"] = rank
    return rows[:max_total]
