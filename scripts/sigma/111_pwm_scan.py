#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Escanea PWMs de RegulonDB (CRP/FNR/Fur) sobre promotores de operones.

No reemplaza RegulonDB GT. Genera una capa `motif_pwm` separada, con score,
umbral empírico por percentil y secuencia del sitio. El umbral es una elección
de sensibilidad, no una probabilidad calibrada.
"""
from __future__ import annotations

import argparse
import csv
import json
import statistics
from pathlib import Path

from Bio import SeqIO
from Bio.Seq import Seq

ROOT = Path(__file__).resolve().parents[2]
SIGNS = {"CRP": "+", "FNR": "+", "Fur": "-"}


def _read(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", errors="replace", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _sequence(data: Path, genome: str) -> tuple[str, str]:
    candidates = [
        data / "test_ecoli.gbff" if genome == "ecoli_k12" else None,
        data / "annotations_ab_initio" / genome / "annotation.gbk",
        data / "regulation" / genome / "genome.gbk",
    ]
    for p in candidates:
        if p and p.exists():
            rec = next(SeqIO.parse(str(p), "genbank"))
            return str(rec.seq).upper(), rec.id
    raise FileNotFoundError(f"Sin secuencia para {genome}")


def _upstream(seq: str, start: int, end: int, strand: int, n: int) -> str:
    if strand == 1:
        return seq[max(0, start - 1 - n):start - 1]
    return str(Seq(seq[end:end + n]).reverse_complement())


def _score(seq: str, pwm: list[list[float]]) -> tuple[float, int, str]:
    best, best_i = -1e9, -1
    w = len(pwm)
    for i in range(0, len(seq) - w + 1):
        total = 0.0
        for j, row in enumerate(pwm):
            idx = {"A": 0, "C": 1, "G": 2, "T": 3}.get(seq[i + j])
            if idx is None:
                total = -1e9
                break
            total += row[idx]
        if total > best:
            best, best_i = total, i
    site = seq[best_i:best_i + w] if best_i >= 0 else ""
    return best, best_i, site


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--genome", default="ecoli_k12")
    ap.add_argument("--tf", nargs="+", default=["CRP", "FNR", "Fur"])
    ap.add_argument("--upstream", type=int, default=200)
    ap.add_argument("--percentile", type=float, default=99.0)
    ap.add_argument("--min-score", type=float, default=None)
    ap.add_argument("--out", type=Path, default=None)
    args = ap.parse_args()
    data = ROOT / "data"
    seq, contig = _sequence(data, args.genome)
    pwm_rows = {r["tf"]: r for r in _read(data / "regulondb/gt/tf_pwms.tsv")}
    genes = {r["gene_id"]: r for r in
             _read(data / "regulation" / args.genome / "genes.tsv")}
    opg = {}
    for r in _read(data / "regulation" / args.genome / "operon_genes.tsv"):
        opg.setdefault(r["operon_id"], []).append(r)
    ops = _read(data / "regulation" / args.genome / "operons.tsv")
    out = []
    for tf in args.tf:
        if tf not in pwm_rows:
            continue
        pwm = json.loads(pwm_rows[tf]["pwm"])
        scored = []
        for o in ops:
            gs = opg.get(o["operon_id"], [])
            if not gs:
                continue
            g = genes.get(gs[0]["gene_id"])
            if not g:
                continue
            up = _upstream(seq, int(g["start"]), int(g["end"]),
                           int(g["strand"]), args.upstream)
            if len(up) < len(pwm):
                continue
            score, pos, site = _score(up, pwm)
            scored.append((score, o, g, pos, site, up))
        vals = sorted(x[0] for x in scored)
        threshold = (args.min_score if args.min_score is not None
                     else (vals[max(0, int(len(vals) * args.percentile / 100) - 1)]
                           if vals else 0))
        for score, o, g, pos, site, up in scored:
            if score < threshold:
                continue
            dist = args.upstream - pos if int(g["strand"]) == 1 else pos
            out.append({
                "genome": args.genome, "tf": tf,
                "operon_id": o["operon_id"], "operon_label": o.get("label", ""),
                "gene_id": g.get("gene_id", ""), "gene_name": g.get("gene_name", ""),
                "strand": g.get("strand", ""), "score": round(score, 4),
                "threshold": round(threshold, 4), "site": site,
                "dist_to_start": dist, "source": "RegulonDB PWM",
                "sign": SIGNS.get(tf, "unknown"), "status": "motif_pwm",
            })
    out.sort(key=lambda r: (r["tf"], -r["score"]))
    dest = args.out or data / "sigma" / args.genome / "pwm_edges.tsv"
    dest.parent.mkdir(parents=True, exist_ok=True)
    cols = ["genome", "tf", "operon_id", "operon_label", "gene_id", "gene_name",
            "strand", "score", "threshold", "site", "dist_to_start", "source",
            "sign", "status"]
    with dest.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t")
        w.writeheader()
        w.writerows(out)
    from collections import Counter
    print(f"{args.genome}: {len(out)} PWM edges "
          f"{dict(Counter(r['tf'] for r in out))} -> {dest}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
