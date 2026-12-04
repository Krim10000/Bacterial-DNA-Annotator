"""Descubrimiento genérico de pares de sitios compatibles con un loop.

Entrada: genoma + anotación de operones + modelo de unión del TF (PWM de
PRODORIC/SELEX/ChIP). No recibe coordenadas del loop ni offsets de literatura.

Salida: sitios candidatos y pares rankeados. ``candidate`` es una hipótesis
motivo-par, no un loop demostrado.
"""
from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path
from typing import Any

from modules.dna_loop.geometry import helical_phase

from .motif import Hit, pwm_from_sequences, read_fasta, read_prodoric_sites, scan

#: Períodos reportados/plausibles en la literatura (AraC 11.1; GalR ~10.3).
#: Se usan como ensamble, no se elige el mejor período por caso.
DEFAULT_PERIODS = (10.3, 10.4, 10.5, 10.6, 11.1)


def load_operon(path: Path, label: str) -> dict[str, str]:
    with Path(path).open(encoding="utf-8", errors="replace", newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            if (row.get("label") or "").strip() == label:
                return row
    raise ValueError(f"No encontré el operón {label!r} en {path}")


def _region(operon: dict[str, str], seq_len: int, window: int) -> tuple[int, int]:
    start = int(operon["start"])
    end = int(operon["end"])
    return max(1, min(start, end) - window), min(seq_len, max(start, end) + window)


def phase_ensemble(distance_bp: float, *,
                   periods: tuple[float, ...] = DEFAULT_PERIODS,
                   sigma_bp: float = 2.5) -> dict[str, Any]:
    """Fase con incertidumbre de período; no elige el período por caso.

    Devuelve el score medio sobre los períodos, el rango y la clase a 10.5 pb.
    """
    rows = []
    for period in periods:
        phase = helical_phase(float(distance_bp), period=period)
        rows.append({
            "period_bp": period,
            "phase_class": phase["phase_class"],
            "phase_score": phase_score(phase, sigma_bp=sigma_bp),
        })
    scores = [row["phase_score"] for row in rows]
    best = max(rows, key=lambda row: row["phase_score"])
    classes = sorted({row["phase_class"] for row in rows})
    return {
        "phase_score_ensemble": sum(scores) / len(scores),
        "phase_score_min": min(scores),
        "phase_score_max": max(scores),
        "phase_best_period": best["period_bp"],
        "phase_best_class": best["phase_class"],
        "phase_classes": "/".join(classes),
    }


def _orientation(a: Hit, b: Hit) -> str:
    return "same" if a.strand == b.strand else "inverted"


def phase_score(phase: dict[str, Any], *, sigma_bp: float = 2.5) -> float:
    """Score continuo de fase: 1 en cara exacta, >0 en fase intermedia.

    No es una probabilidad ni un filtro. Es una capa blanda para rankear:
    ``intermediate`` no se descarta.
    """
    import math

    same = float(phase.get("same_face_dev_bp") or 0.0)
    opp = float(phase.get("opposite_face_dev_bp") or 0.0)
    return max(math.exp(-0.5 * (same / sigma_bp) ** 2),
               math.exp(-0.5 * (opp / sigma_bp) ** 2))


def pair_hits(hits: list[Hit], *, operon: dict[str, str],
              max_distance_bp: int = 1000,
              min_distance_bp: int = 30,
              phase_weight: float = 0.5,
              phase_sigma_bp: float = 2.5,
              periods: tuple[float, ...] = DEFAULT_PERIODS) -> list[dict[str, Any]]:
    anchor = int(operon["end"]) if str(operon.get("strand")) == "-1" else int(operon["start"])
    rows: list[dict[str, Any]] = []
    for i, a in enumerate(hits):
        for b in hits[i + 1:]:
            ca = (a.start + a.end) // 2
            cb = (b.start + b.end) // 2
            distance = abs(ca - cb)
            if distance < min_distance_bp or distance > max_distance_bp:
                continue
            phase = helical_phase(float(distance))
            pscore = phase_score(phase, sigma_bp=phase_sigma_bp)
            ensemble = phase_ensemble(float(distance), periods=periods,
                                      sigma_bp=phase_sigma_bp)
            anchor_dist = min(abs(a.start - anchor), abs(b.start - anchor))
            promoter_bonus = max(0.0, 300.0 - anchor_dist) / 300.0
            pair_score = (min(a.score, b.score)
                          + 0.15 * max(a.score, b.score)
                          + 0.8 * promoter_bonus
                          + phase_weight * ensemble["phase_score_ensemble"])
            rows.append({
                "site_a": f"{a.strand}:{a.start}-{a.end}",
                "site_b": f"{b.strand}:{b.start}-{b.end}",
                "start_a": a.start, "end_a": a.end, "strand_a": a.strand,
                "score_a": round(a.score, 3),
                "start_b": b.start, "end_b": b.end, "strand_b": b.strand,
                "score_b": round(b.score, 3),
                "distance_bp": distance,
                "orientation": _orientation(a, b),
                "turns": round(phase["turns"], 3),
                "phase_deg": round(phase["phase_deg"], 1),
                "phase_class": phase["phase_class"],
                "same_face": phase["same_face"],
                "opposite_face": phase["opposite_face"],
                "geometry_compatible": phase["geometry_compatible"],
                "phase_score": round(pscore, 3),
                "phase_score_ensemble": round(
                    ensemble["phase_score_ensemble"], 3),
                "phase_best_period": ensemble["phase_best_period"],
                "phase_best_class": ensemble["phase_best_class"],
                "phase_classes": ensemble["phase_classes"],
                "pair_score": round(pair_score, 3),
                "status": "candidate",
                "claim_level": "motif_pair_hypothesis",
                "loop_demonstrated": "no",
                "reason": "dos sitios PWM dentro de distancia; hipótesis, no unión demostrada",
            })
    rows.sort(key=lambda row: row["pair_score"], reverse=True)
    for rank, row in enumerate(rows, 1):
        row["rank"] = rank
    return rows


def discover(*, genome_path: Path, operons_path: Path, prodoric_path: Path,
             tf: str, operon_label: str, min_score: float = 10.0,
             window: int = 2000, max_distance_bp: int = 1000,
             min_distance_bp: int = 30, phase_weight: float = 0.5,
             phase_sigma_bp: float = 2.5,
             periods: tuple[float, ...] = DEFAULT_PERIODS) -> tuple[list[Hit], list[dict[str, Any]], dict[str, Any]]:
    contig, seq = read_fasta(genome_path)
    operon = load_operon(operons_path, operon_label)
    if (operon.get("contig") or "").strip() not in {"", contig}:
        raise ValueError(f"El operón está en {operon.get('contig')}, no en {contig}")
    sites = read_prodoric_sites(prodoric_path, tf)
    pwm = pwm_from_sequences(sites, name=f"{tf}_PRODORIC")
    lo, hi = _region(operon, len(seq), window)
    hits = scan(pwm, seq, contig, start=lo, end=hi, min_score=min_score)
    pairs = pair_hits(hits, operon=operon,
                      max_distance_bp=max_distance_bp,
                      min_distance_bp=min_distance_bp,
                      phase_weight=phase_weight,
                      phase_sigma_bp=phase_sigma_bp,
                      periods=periods)
    meta = {
        "genome": str(genome_path),
        "contig": contig,
        "operons": str(operons_path),
        "operon": operon_label,
        "motif_source": str(prodoric_path),
        "tf": tf,
        "n_motif_sites": len(sites),
        "min_score": min_score,
        "phase_weight": phase_weight,
        "phase_sigma_bp": phase_sigma_bp,
        "phase_periods": list(periods),
        "window_bp": window,
        "region_start": lo,
        "region_end": hi,
        "n_hits": len(hits),
        "n_pairs": len(pairs),
        "status": "candidate",
        "claim_level": "motif_pair_hypothesis",
        "loop_demonstrated": "no",
        "warning": ("Los sitios son candidatos PWM; la pareja es una hipótesis. "
                    "No se usaron coordenadas ni offsets del loop."),
    }
    return hits, pairs, meta


def write_outputs(outdir: Path, hits: list[Hit], pairs: list[dict[str, Any]],
                  meta: dict[str, Any]) -> dict[str, Path]:
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    sites_path = outdir / "discovery_sites.tsv"
    pairs_path = outdir / "discovery_pairs.tsv"
    summary_path = outdir / "summary.json"
    with sites_path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, delimiter="\t", fieldnames=[
            "contig", "start", "end", "strand", "score", "sequence"])
        writer.writeheader()
        for hit in hits:
            writer.writerow({
                "contig": hit.contig, "start": hit.start, "end": hit.end,
                "strand": hit.strand, "score": round(hit.score, 3),
                "sequence": hit.sequence,
            })
    fields = ["rank", "site_a", "site_b", "start_a", "end_a", "strand_a",
              "score_a", "start_b", "end_b", "strand_b", "score_b",
              "distance_bp", "orientation", "turns", "phase_deg",
              "phase_class", "same_face", "opposite_face",
              "geometry_compatible", "phase_score", "phase_score_ensemble",
              "phase_best_period", "phase_best_class", "phase_classes",
              "pair_score", "status", "claim_level",
              "loop_demonstrated", "reason"]
    with pairs_path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, delimiter="\t", fieldnames=fields)
        writer.writeheader()
        writer.writerows(pairs)
    summary_path.write_text(json.dumps(meta, ensure_ascii=False, indent=2) + "\n",
                            encoding="utf-8")
    return {"sites": sites_path, "pairs": pairs_path, "summary": summary_path}


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Descubre sitios y pares candidatos de loop a partir de un PWM.")
    parser.add_argument("--genome", type=Path,
                        default=Path("data/allostery/work/ecoli_k12.fna"))
    parser.add_argument("--operons", type=Path,
                        default=Path("data/regulation/ecoli_k12/operons.tsv"))
    parser.add_argument("--prodoric", type=Path,
                        default=Path("data/regulatory/external/prodoric/prodoric_binding_sites.tsv"))
    parser.add_argument("--tf", default="LacI")
    parser.add_argument("--operon", default="lacZYA")
    parser.add_argument("--min-score", type=float, default=10.0)
    parser.add_argument("--window", type=int, default=2000)
    parser.add_argument("--max-distance", type=int, default=1000)
    parser.add_argument("--phase-weight", type=float, default=0.5,
                        help="Peso de la capa de fase (0 = sin fase)")
    parser.add_argument("--phase-sigma", type=float, default=2.5,
                        help="Ancho gaussiano de la capa de fase, en pb")
    parser.add_argument("--periods", default="10.3,10.4,10.5,10.6,11.1",
                        help="Períodos separados por coma para el ensamble")
    parser.add_argument("--out", type=Path,
                        default=Path("out/dna_loop_discovery/lacZYA"))
    args = parser.parse_args(argv)
    hits, pairs, meta = discover(
        genome_path=args.genome, operons_path=args.operons,
        prodoric_path=args.prodoric, tf=args.tf,
        operon_label=args.operon, min_score=args.min_score,
        window=args.window, max_distance_bp=args.max_distance,
        phase_weight=args.phase_weight, phase_sigma_bp=args.phase_sigma,
        periods=tuple(float(x) for x in args.periods.split(",") if x.strip()))
    paths = write_outputs(args.out, hits, pairs, meta)
    print(f"hits: {len(hits)} · pares: {len(pairs)} · {args.out}")
    for row in pairs[:5]:
        print(f"  #{row['rank']} {row['site_a']} ↔ {row['site_b']} "
              f"{row['distance_bp']} pb · {row['phase_class']} · "
              f"score {row['pair_score']}")
    for name, path in paths.items():
        print(f"{name}: {path}")
    return 0


if __name__ == "__main__":  # pragma: no cover
    raise SystemExit(main())
