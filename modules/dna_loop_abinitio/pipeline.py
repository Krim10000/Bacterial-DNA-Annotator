"""Pipeline ab initio por especie: motivos de novo -> sitios -> pares candidatos."""
from __future__ import annotations

import csv
import json
import math
from collections import Counter
from dataclasses import dataclass, asdict, replace
from pathlib import Path
from typing import Any, Iterable

from modules.dna_loop.geometry import helical_phase

from .io import GenomeData, load_genome_data

BASES = "ACGT"
DEFAULT_PERIODS = (10.3, 10.4, 10.5, 10.6, 11.1)


@dataclass(frozen=True)
class AbInitioParams:
    max_operons: int = 250
    kmers: tuple[int, ...] = (6, 7, 8)
    flank: int = 3
    top_motifs: int = 4
    min_seed_count: int = 4
    min_enrichment: float = 3.0
    min_pwm_score: float = 8.0
    min_pwm_information: float = 6.0
    min_motif_sites: int = 4
    scan_radius: int = 1000
    min_loop_distance: int = 40
    max_loop_distance: int = 1000
    max_sites_per_region: int = 3
    max_pairs_per_operon: int = 2
    max_total_pairs: int = 100
    operon_labels: tuple[str, ...] = ()
    phase_weight: float = 0.6
    tf_weight: float = 0.5
    promoter_weight: float = 0.4


def _revcomp(seq: str) -> str:
    return seq.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def _tss(operon: dict[str, str]) -> int:
    start = int(operon.get("start") or 0)
    end = int(operon.get("end") or 0)
    return start if int(operon.get("strand") or 1) >= 0 else end


def _window(seq: str, start: int, end: int) -> str:
    start = max(1, int(start))
    end = min(len(seq), int(end))
    return seq[start - 1:end] if end >= start else ""


def _promoter(operon: dict[str, str], seqs: dict[str, str],
              upstream: int = 250, downstream: int = 0) -> tuple[str, str]:
    contig = operon.get("contig", "")
    seq = seqs.get(contig, "")
    if not seq:
        return "", contig
    tss = _tss(operon)
    if int(operon.get("strand") or 1) >= 0:
        return _window(seq, tss - upstream, tss + downstream), contig
    return _window(seq, tss - downstream, tss + upstream), contig


def _scan_bounds(operon: dict[str, str], seqs: dict[str, str],
                 radius: int) -> tuple[str, int, int] | None:
    contig = operon.get("contig", "")
    seq = seqs.get(contig, "")
    if not seq:
        return None
    tss = _tss(operon)
    return contig, max(1, tss - radius), min(len(seq), tss + radius)


def _low_complexity(kmer: str) -> bool:
    return (len(set(kmer)) < 3 or kmer.count(kmer[0]) > len(kmer) - 2
            or "N" in kmer)


def _kmer_counts(seqs: Iterable[str], k: int) -> tuple[Counter, int]:
    counts: Counter = Counter()
    total = 0
    for seq in seqs:
        seq = "".join(ch for ch in seq.upper() if ch in BASES)
        for pos in range(len(seq) - k + 1):
            kmer = seq[pos:pos + k]
            counts[kmer] += 1
            rc = _revcomp(kmer)
            if rc != kmer:
                counts[rc] += 1
            total += 1
    return counts, max(1, total)


def _coding_background(data: GenomeData, k: int, max_genes: int = 200) -> tuple[Counter, int]:
    seqs: list[str] = []
    for gene in data.genes[:max_genes]:
        contig = gene.get("contig", "")
        seq = data.seqs.get(contig, "")
        if not seq:
            continue
        start = int(gene.get("start") or 0)
        end = int(gene.get("end") or 0)
        if end <= start:
            continue
        mid = (start + end) // 2
        seqs.append(_window(seq, mid - 100, mid + 100))
    if not seqs:
        # Sin genes: usar ventanas de promotores barajadas de forma determinista.
        for operon in data.operons[:max_genes]:
            prom, _ = _promoter(operon, data.seqs)
            if prom:
                seqs.append(prom[::2] + prom[1::2])
    return _kmer_counts(seqs, k)


def _shuffled_background(promoter_seqs: list[str], k: int) -> tuple[Counter, int]:
    """Fondo con la misma composición de bases que los promotores.

    Evita que motivos A/T genéricos parezcan enriquecidos solo porque el fondo
    codificante es más GC-rico.
    """
    import random

    rng = random.Random(12345)
    shuffled: list[str] = []
    for seq in promoter_seqs:
        chars = list(seq)
        rng.shuffle(chars)
        shuffled.append("".join(chars))
    return _kmer_counts(shuffled, k)


def _seed_motifs(data: GenomeData, params: AbInitioParams) -> list[dict[str, Any]]:
    promoter_seqs: list[str] = []
    for operon in data.operons[:params.max_operons]:
        prom, _ = _promoter(operon, data.seqs)
        if len(prom) >= max(params.kmers):
            promoter_seqs.append(prom)
    if not promoter_seqs:
        return []
    max_windows = max(3, int(0.20 * len(promoter_seqs)))
    rows: list[dict[str, Any]] = []
    for k in params.kmers:
        obs, obs_total = _kmer_counts(promoter_seqs, k)
        bg, bg_total = _shuffled_background(promoter_seqs, k)
        window_counts: Counter = Counter()
        for seq in promoter_seqs:
            for i in range(len(seq) - k + 1):
                kmer = seq[i:i + k]
                if set(kmer) <= set(BASES):
                    window_counts[kmer] += 1
        for kmer, count in obs.items():
            if count < params.min_seed_count or _low_complexity(kmer):
                continue
            # Evitar motivos sin G/C: suelen ser señales de composición, no TF.
            if kmer.count("G") + kmer.count("C") == 0:
                continue
            n_windows = window_counts.get(kmer, 0)
            if n_windows < 3 or n_windows > max_windows:
                continue
            expected = bg.get(kmer, 0) * (obs_total / bg_total)
            enrichment = (count + 0.5) / (expected + 0.5)
            if enrichment < params.min_enrichment:
                continue
            rows.append({"seed": kmer, "k": k, "count": count,
                         "n_windows": n_windows,
                         "expected": round(expected, 2),
                         "enrichment": round(enrichment, 2)})
    rows.sort(key=lambda row: (row["enrichment"], row["count"]), reverse=True)
    chosen: list[dict[str, Any]] = []
    for row in rows:
        if any(_hamming(row["seed"], other["seed"]) <= 1 for other in chosen):
            continue
        chosen.append(row)
        if len(chosen) >= params.top_motifs:
            break
    return chosen

def _hamming(a: str, b: str) -> int:
    return sum(x != y for x, y in zip(a, b)) + abs(len(a) - len(b))


def _build_pwm(seed: str, promoters: list[str], *, k: int,
               flank: int) -> dict[str, Any] | None:
    width = k + 2 * flank
    counts = [{base: 0 for base in BASES} for _ in range(width)]
    n = 0
    for seq in promoters:
        if len(seq) < k:
            continue
        for pos in range(len(seq) - k + 1):
            if _hamming(seed, seq[pos:pos + k]) > 1:
                continue
            lo = pos - flank
            hi = pos + k + flank
            if lo < 0 or hi > len(seq):
                continue
            context = seq[lo:hi]
            if len(context) != width or any(ch not in BASES for ch in context):
                continue
            for i, base in enumerate(context):
                counts[i][base] += 1
            n += 1
    if n < 2:
        return None
    matrix = []
    consensus = []
    information = 0.0
    for row in counts:
        total = sum(row.values())
        probs = {base: (row[base] + 0.5) / (total + 2.0) for base in BASES}
        matrix.append(probs)
        best = max(probs.values())
        consensus.append(max(probs, key=probs.get))
        information += math.log2(best * 4.0)
    return {
        "seed": seed,
        "width": width,
        "n_sites": n,
        "matrix": matrix,
        "consensus": "".join(consensus),
        "information": round(information, 2),
    }


def _score(matrix: list[dict[str, float]], seq: str, pos: int) -> float | None:
    score = 0.0
    for offset, row in enumerate(matrix):
        base = seq[pos + offset]
        if base not in BASES:
            return None
        score += math.log2(max(row[base], 1e-9) / 0.25)
    return score


def _scan_pwm(pwm: dict[str, Any], seq: str, contig: str, *,
              start: int, end: int, min_score: float,
              max_sites: int) -> list[dict[str, Any]]:
    start = max(1, int(start))
    end = min(len(seq), int(end))
    chunk = seq[start - 1:end]
    matrix = pwm["matrix"]
    width = len(matrix)
    if len(chunk) < width:
        return []
    raw: list[dict[str, Any]] = []
    for strand, target in (("+", chunk), ("-", _revcomp(chunk))):
        for pos in range(len(target) - width + 1):
            score = _score(matrix, target, pos)
            if score is None or score < min_score:
                continue
            if strand == "+":
                gstart = start + pos
                gend = start + pos + width - 1
            else:
                gstart = start + (len(chunk) - (pos + width))
                gend = start + (len(chunk) - pos - 1)
            raw.append({"contig": contig, "start": gstart, "end": gend,
                        "strand": strand, "score": round(score, 3)})
    raw.sort(key=lambda hit: hit["score"], reverse=True)
    accepted: list[dict[str, Any]] = []
    for hit in raw:
        if any(max(hit["start"], other["start"]) <= min(hit["end"], other["end"])
               for other in accepted):
            continue
        accepted.append(hit)
        if len(accepted) >= max_sites:
            break
    return sorted(accepted, key=lambda hit: (hit["start"], hit["strand"]))


def _phase_score(phase: dict[str, Any], sigma_bp: float = 2.5) -> float:
    same = float(phase.get("same_face_dev_bp") or 0.0)
    opp = float(phase.get("opposite_face_dev_bp") or 0.0)
    return max(math.exp(-0.5 * (same / sigma_bp) ** 2),
               math.exp(-0.5 * (opp / sigma_bp) ** 2))


def _phase_ensemble(distance: float) -> dict[str, Any]:
    scores = []
    classes = set()
    best = (-1.0, 10.5, "intermediate")
    for period in DEFAULT_PERIODS:
        phase = helical_phase(distance, period=period)
        score = _phase_score(phase)
        scores.append(score)
        classes.add(phase["phase_class"])
        if score > best[0]:
            best = (score, period, phase["phase_class"])
    return {
        "phase_score": round(_phase_score(helical_phase(distance)), 3),
        "phase_score_ensemble": round(sum(scores) / len(scores), 3),
        "phase_classes": "/".join(sorted(classes)),
        "best_period": best[1],
    }


def _tf_map(data: GenomeData, max_distance_bp: int = 10000) -> dict[str, dict[str, str]]:
    """TF candidato en el mismo operón o en un gen vecino (<=10 kb)."""
    # TF candidatos con coordenadas de gen.
    gene_by_name: dict[str, dict[str, str]] = {}
    for gene in data.genes:
        name = (gene.get("gene_name") or "").strip()
        if name:
            gene_by_name.setdefault(name, gene)
    tf_genes: list[dict[str, Any]] = []
    for row in data.tf_candidates:
        if (row.get("tf_candidate") or "").strip() != "yes":
            continue
        name = (row.get("gene") or "").strip()
        gene = gene_by_name.get(name)
        if not gene:
            continue
        try:
            start = int(gene.get("start") or 0)
            end = int(gene.get("end") or 0)
        except ValueError:
            continue
        tf_genes.append({
            "gene": name,
            "family": (row.get("tf_family") or "").strip(),
            "contig": gene.get("contig", ""),
            "start": start, "end": end,
        })
    same: dict[str, dict[str, str]] = {}
    for row in data.tf_candidates:
        if (row.get("tf_candidate") or "").strip() != "yes":
            continue
        operon = (row.get("context_operon") or "").strip()
        if operon:
            same.setdefault(operon, {
                "gene": (row.get("gene") or "").strip(),
                "family": (row.get("tf_family") or "").strip(),
                "source": "same_operon",
                "distance": "0",
            })
    out = dict(same)
    for operon in data.operons:
        op_id = operon.get("operon_id", "")
        if op_id in out:
            continue
        contig = operon.get("contig", "")
        try:
            start = int(operon.get("start") or 0)
            end = int(operon.get("end") or 0)
        except ValueError:
            continue
        best: tuple[int, dict[str, str]] | None = None
        for tf in tf_genes:
            if tf["contig"] != contig:
                continue
            dist = min(abs(tf["start"] - start), abs(tf["end"] - end),
                       abs(tf["start"] - end), abs(tf["end"] - start))
            if dist > max_distance_bp:
                continue
            if best is None or dist < best[0]:
                best = (dist, tf)
        if best:
            dist, tf = best
            out[op_id] = {"gene": tf["gene"], "family": tf["family"],
                          "source": "neighbor", "distance": str(dist)}
    return out


def _overlap(a_start: int, a_end: int, b_start: int, b_end: int) -> bool:
    return max(a_start, b_start) <= min(a_end, b_end)


def _curated_overlap(site: dict[str, Any], curated: list[dict[str, str]]) -> bool:
    for row in curated:
        if row.get("contig") and row["contig"] != site["contig"]:
            continue
        try:
            start = int(row.get("start") or 0)
            end = int(row.get("end") or 0)
        except ValueError:
            continue
        if _overlap(site["start"], site["end"], start, end):
            return True
    return False


def _previous_overlap(pair: dict[str, Any], previous: list[dict[str, str]]) -> bool:
    for row in previous:
        try:
            sa = int(row.get("start_a") or 0)
            ea = int(row.get("end_a") or 0)
            sb = int(row.get("start_b") or 0)
            eb = int(row.get("end_b") or 0)
        except ValueError:
            continue
        a = _overlap(pair["start_a"], pair["end_a"], sa, ea)
        b = _overlap(pair["start_b"], pair["end_b"], sb, eb)
        if a and b:
            return True
    return False


def run_species(data_root: Path, genome: str,
                params: AbInitioParams | None = None,
                motifs_override: list[dict[str, Any]] | None = None,
                motifs_extra: list[dict[str, Any]] | None = None) -> dict[str, Any]:
    params = params or AbInitioParams()
    data = load_genome_data(Path(data_root), genome)
    if params.max_operons <= 0:
        params = replace(params, max_operons=len(data.operons))
    motifs: list[dict[str, Any]] = []
    if motifs_override is not None:
        motifs = list(motifs_override)
        if motifs_extra:
            motifs.extend(motifs_extra)
    else:
        seeds = _seed_motifs(data, params)
        promoter_seqs = [p for p in
                         (_promoter(op, data.seqs)[0] for op in data.operons[:params.max_operons])
                         if p]
        for index, seed in enumerate(seeds, 1):
            pwm = _build_pwm(seed["seed"], promoter_seqs, k=seed["k"],
                             flank=params.flank)
            if pwm is None:
                continue
            if (pwm["n_sites"] < params.min_motif_sites
                    or pwm["information"] < params.min_pwm_information):
                continue
            pwm.update({"motif_id": f"abinitio:{len(motifs) + 1}",
                        "enrichment": seed["enrichment"],
                        "seed_count": seed["count"],
                        "n_windows": seed["n_windows"],
                        "source": "kmer"})
            motifs.append(pwm)
        if motifs_extra:
            motifs.extend(motifs_extra)
    scan_operons = [op for op in data.operons[:params.max_operons]
                    if not params.operon_labels
                    or op.get("label") in params.operon_labels]
    tf_by_operon = _tf_map(data)
    hits: list[dict[str, Any]] = []
    for operon in scan_operons:
        bounds = _scan_bounds(operon, data.seqs, params.scan_radius)
        if bounds is None:
            continue
        contig, start, end = bounds
        seq = data.seqs[contig]
        for motif in motifs:
            for hit in _scan_pwm(motif, seq, contig, start=start, end=end,
                                 min_score=params.min_pwm_score,
                                 max_sites=params.max_sites_per_region):
                hit.update({
                    "motif_id": motif["motif_id"],
                    "operon_id": operon.get("operon_id", ""),
                    "operon_label": operon.get("label", ""),
                    "dist_tss": abs((hit["start"] + hit["end"]) // 2 - _tss(operon)),
                    "enrichment": motif.get("enrichment", 0.0),
                    "information": motif.get("information", 0.0),
                    "source": motif.get("source", "kmer"),
                    "curated_overlap": _curated_overlap(hit, data.curated_sites),
                })
                hits.append(hit)
    # Un sitio puede caer en la ventana de dos operones: asignarlo al TSS más
    # cercano y deduplicar por coordenada/motivo/hebra.
    operon_by_id = {op.get("operon_id", ""): op for op in data.operons}
    nearest: list[dict[str, Any]] = []
    seen_sites: set[tuple] = set()
    for hit in hits:
        same_contig = [op for op in scan_operons
                       if op.get("contig") == hit["contig"]]
        if not same_contig:
            continue
        best = min(same_contig, key=lambda op: abs(
            (hit["start"] + hit["end"]) // 2 - _tss(op)))
        hit = dict(hit)
        hit["operon_id"] = best.get("operon_id", "")
        hit["operon_label"] = best.get("label", "")
        hit["dist_tss"] = abs((hit["start"] + hit["end"]) // 2 - _tss(best))
        key = (hit["motif_id"], hit["contig"], hit["start"], hit["end"],
               hit["strand"])
        if key in seen_sites:
            continue
        seen_sites.add(key)
        nearest.append(hit)
    hits = nearest
    pairs: list[dict[str, Any]] = []
    by_operon: dict[str, list[dict[str, Any]]] = {}
    for hit in hits:
        by_operon.setdefault(hit["operon_id"], []).append(hit)
    for operon_id, group in by_operon.items():
        group = sorted(group, key=lambda hit: (hit["start"], hit["end"]))
        local: list[dict[str, Any]] = []
        for i, a in enumerate(group):
            for b in group[i + 1:]:
                if a["motif_id"] == b["motif_id"] and _overlap(
                        a["start"], a["end"], b["start"], b["end"]):
                    continue
                ca = (a["start"] + a["end"]) // 2
                cb = (b["start"] + b["end"]) // 2
                distance = abs(ca - cb)
                if distance < params.min_loop_distance or distance > params.max_loop_distance:
                    continue
                if min(abs(ca - _tss(operon_by_id[operon_id])),
                       abs(cb - _tss(operon_by_id[operon_id]))) > 500:
                    continue
                phase = _phase_ensemble(distance)
                tss = _tss(operon_by_id[operon_id])
                promoter_bonus = max(0.0, 500.0 - min(abs(ca - tss), abs(cb - tss))) / 500.0
                tf = tf_by_operon.get(operon_id, {})
                tf_bonus = 1.0 if tf else 0.0
                score = (min(a["score"], b["score"])
                         + 0.4 * min(5.0, max(a.get("enrichment", 0.0), 0.0))
                         + params.phase_weight * phase["phase_score_ensemble"]
                         + params.promoter_weight * promoter_bonus
                         + params.tf_weight * tf_bonus)
                pair = {
                    "operon_id": operon_id,
                    "operon_label": operon_by_id[operon_id].get("label", ""),
                    "candidate_tf": tf.get("gene", ""),
                    "tf_family": tf.get("family", ""),
                    "tf_source": tf.get("source", ""),
                    "tf_distance": tf.get("distance", ""),
                    "motif_a": a["motif_id"], "motif_b": b["motif_id"],
                    "start_a": a["start"], "end_a": a["end"],
                    "strand_a": a["strand"], "score_a": a["score"],
                    "start_b": b["start"], "end_b": b["end"],
                    "strand_b": b["strand"], "score_b": b["score"],
                    "distance_bp": distance,
                    "orientation": "same" if a["strand"] == b["strand"] else "inverted",
                    "phase_class": helical_phase(distance)["phase_class"],
                    "phase_deg": round(helical_phase(distance)["phase_deg"], 1),
                    "phase_score": phase["phase_score"],
                    "phase_score_ensemble": phase["phase_score_ensemble"],
                    "phase_classes": phase["phase_classes"],
                    "best_period": phase["best_period"],
                    "promoter_bonus": round(promoter_bonus, 3),
                    "tf_bonus": tf_bonus,
                    "score": round(score, 3),
                    "curated_site_overlap": bool(a.get("curated_overlap") or b.get("curated_overlap")),
                    "previous_loop_overlap": _previous_overlap({
                        "start_a": a["start"], "end_a": a["end"],
                        "start_b": b["start"], "end_b": b["end"],
                    }, data.previous_pairs),
                    "tier": ("A_tf_context" if tf else "B_motif_pair"),
                    "status": "candidate",
                    "claim_level": "abinitio_motif_pair_hypothesis",
                    "loop_demonstrated": "no",
                    "reason": "motivo de novo + par dentro de distancia; hipótesis, no unión ni loop demostrado",
                }
                local.append(pair)
        local.sort(key=lambda row: row["score"], reverse=True)
        pairs.extend(local[:params.max_pairs_per_operon])
    # Deduplicar pares por coordenadas/motivos y limitar el total.
    unique: list[dict[str, Any]] = []
    seen_pairs: set[tuple] = set()
    for row in sorted(pairs, key=lambda r: r["score"], reverse=True):
        key = (row["motif_a"], row["motif_b"], row["start_a"], row["end_a"],
               row["start_b"], row["end_b"], row["strand_a"], row["strand_b"])
        if key in seen_pairs:
            continue
        seen_pairs.add(key)
        unique.append(row)
    all_unique = unique
    pairs = all_unique[:params.max_total_pairs]
    for rank, row in enumerate(pairs, 1):
        row["rank"] = rank
    # Ranking dentro de cada operón: no depender solo del top global.
    by_operon_rank: dict[str, int] = {}
    for row in sorted(all_unique, key=lambda r: r["score"], reverse=True):
        op = row["operon_id"]
        by_operon_rank[op] = by_operon_rank.get(op, 0) + 1
        row["rank_in_operon"] = by_operon_rank[op]
    operon_top: list[dict[str, Any]] = []
    seen_ops: set[str] = set()
    for row in sorted(all_unique, key=lambda r: r["score"], reverse=True):
        if row["operon_id"] in seen_ops:
            continue
        seen_ops.add(row["operon_id"])
        operon_top.append(row)
    for rank, row in enumerate(operon_top, 1):
        row["rank_operon"] = rank
    summary = {
        "genome": genome,
        "source": str(data.source),
        "n_contigs": len(data.seqs),
        "n_operons_total": len(data.operons),
        "n_operons_scanned": len(scan_operons),
        "n_motifs": len(motifs),
        "motif_source": sorted({m.get("source", "kmer") for m in motifs}),
        "n_sites": len(hits),
        "n_pairs": len(pairs),
        "n_pairs_all": len(all_unique),
        "n_operon_top": len(operon_top),
        "n_tier_a_tf_context": sum(1 for row in pairs
                                   if row.get("tier") == "A_tf_context"),
        "n_tier_b_motif_pair": sum(1 for row in pairs
                                   if row.get("tier") == "B_motif_pair"),
        "params": asdict(params),
        "status": "candidate",
        "claim_level": "abinitio_motif_pair_hypothesis",
        "loop_demonstrated": "no",
        "comparison": {
            "curated_sites_available": len(data.curated_sites),
            "previous_loop_pairs_available": len(data.previous_pairs),
            "pairs_with_curated_site_overlap": sum(
                1 for row in pairs if row.get("curated_site_overlap")),
            "pairs_with_previous_loop_overlap": sum(
                1 for row in pairs if row.get("previous_loop_overlap")),
        },
        "warnings": data.warnings + [
            "Los motivos son de novo, no PWM curadas.",
            "Un par de motivos no es un loop demostrado.",
            "La fase se reporta como capa blanda; intermediate no se filtra.",
        ],
    }
    return {"motifs": motifs, "sites": hits, "pairs": pairs,
            "operon_top": operon_top, "summary": summary, "data": data}


def _write_tsv(path: Path, rows: list[dict[str, Any]], fields: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, delimiter="\t", fieldnames=fields,
                                extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def write_outputs(outdir: Path, result: dict[str, Any]) -> dict[str, Path]:
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    paths = {
        "motifs": outdir / "motifs.tsv",
        "sites": outdir / "sites.tsv",
        "pairs": outdir / "loop_candidates.tsv",
        "operon_top": outdir / "loop_candidates_by_operon.tsv",
        "summary": outdir / "summary.json",
    }
    _write_tsv(paths["motifs"], result["motifs"], [
        "motif_id", "seed", "consensus", "width", "n_sites", "information",
        "enrichment", "seed_count", "n_windows", "source"])
    _write_tsv(paths["sites"], result["sites"], [
        "motif_id", "contig", "start", "end", "strand", "score", "operon_id",
        "operon_label", "dist_tss", "curated_overlap"])
    _write_tsv(paths["pairs"], result["pairs"], [
        "rank", "operon_id", "operon_label", "candidate_tf", "tf_family",
        "tf_source", "tf_distance",
        "motif_a", "motif_b", "start_a", "end_a", "strand_a", "score_a",
        "start_b", "end_b", "strand_b", "score_b", "distance_bp",
        "orientation", "phase_class", "phase_deg", "phase_score",
        "phase_score_ensemble", "phase_classes", "best_period",
        "promoter_bonus", "tf_bonus", "score", "tier", "curated_site_overlap",
        "previous_loop_overlap", "status", "claim_level",
        "loop_demonstrated", "reason"])
    _write_tsv(paths["operon_top"], result.get("operon_top", []), [
        "rank_operon", "operon_id", "operon_label", "candidate_tf",
        "tf_family", "tf_source", "tf_distance", "motif_a", "motif_b",
        "distance_bp", "orientation", "phase_class", "phase_deg",
        "phase_score", "phase_score_ensemble", "phase_classes",
        "best_period", "score", "tier", "status", "claim_level",
        "loop_demonstrated", "reason"])
    paths["summary"].write_text(
        json.dumps(result["summary"], ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8")
    return paths
