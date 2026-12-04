#!/usr/bin/env python3
"""Escanea promotores con PWMs/exactas de TFs.

Salida: hits candidatos, no regulación confirmada.
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
COMP = str.maketrans("ACGT", "TGCA")
BASES = "ACGT"


def revcomp(s: str) -> str:
    return s.translate(COMP)[::-1]


def load_genome(path: Path) -> dict[str, str]:
    text = path.read_text(errors="replace")
    if ">" not in text[:10]:
        return {"NC_000913.3": text.replace("\n", "").upper()}
    out, name, buf = {}, None, []
    for line in text.splitlines():
        if line.startswith(">"):
            if name:
                out[name] = "".join(buf).upper()
            name = line[1:].split()[0]
            buf = []
        elif name:
            buf.append(line.strip())
    if name:
        out[name] = "".join(buf).upper()
    return out


def load_operon_anchors(path: Path) -> dict[str, int]:
    out = {}
    if not path or not path.exists():
        return out
    for r in csv.DictReader(open(path), delimiter="\t"):
        try:
            out[r["operon_id"]] = int(r["end"]) if str(r.get("strand")) in {"-1", "-"} else int(r["start"])
        except Exception:
            continue
    return out


def load_promoters(path: Path) -> list[dict]:
    out = []
    for r in csv.DictReader(open(path), delimiter="\t"):
        oid = r.get("operon_id", "")
        parts = oid.split(":")
        if len(parts) >= 4:
            genome, contig, pos, strand = parts[0], parts[1], parts[2], parts[3]
            try:
                pos = int(pos)
            except ValueError:
                continue
        else:
            continue
        out.append({**r, "genome": genome, "contig": contig, "pos": pos,
                    "strand": strand, "operon_id": oid})
    return out


def load_pwm(path: Path) -> dict[str, list[list[float]]]:
    out = {}
    for r in csv.DictReader(open(path), delimiter="\t"):
        try:
            out[r["tf"]] = json.loads(r["pwm"])
        except Exception:
            continue
    return out


def score_pwm(seq: str, pwm: list[list[float]]) -> float:
    if len(seq) != len(pwm):
        return -1e9
    return sum(pwm[i][BASES.index(seq[i])] for i in range(len(seq)))


def best_pwm(seq: str, pwm: list[list[float]]):
    width = len(pwm)
    best = (-1e9, "", 0, "+")
    for i in range(0, max(0, len(seq) - width + 1)):
        w = seq[i:i + width]
        for strand, s in [("+", w), ("-", revcomp(w))]:
            sc = score_pwm(s, pwm)
            if sc > best[0]:
                best = (sc, s, i, strand)
    return best


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--motifs", type=Path, required=True)
    ap.add_argument("--pwms", type=Path, required=True)
    ap.add_argument("--promoters", type=Path, required=True)
    ap.add_argument("--operons", type=Path, default=None)
    ap.add_argument("--genome", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--flank", type=int, default=250)
    ap.add_argument("--min-pwm-score", type=float, default=5.0)
    ap.add_argument("--limit", type=int, default=0)
    a = ap.parse_args()
    genomes = load_genome(a.genome)
    promoters = load_promoters(a.promoters)
    anchors = load_operon_anchors(a.operons) if a.operons else {}
    for p in promoters:
        if p["operon_id"] in anchors:
            p["pos"] = anchors[p["operon_id"]]
    if a.limit:
        promoters = promoters[:a.limit]
    motifs = list(csv.DictReader(open(a.motifs), delimiter="\t"))
    pwms = load_pwm(a.pwms)
    rows = []
    for p in promoters:
        seq_all = genomes.get(p["contig"]) or next(iter(genomes.values()), "")
        lo = max(0, p["pos"] - a.flank)
        hi = min(len(seq_all), p["pos"] + a.flank)
        seq = seq_all[lo:hi]
        for m in motifs:
            tf = m["tf"]
            if m["motif_type"] == "degenerate":
                pwm = pwms.get(tf)
                if not pwm:
                    continue
                sc, hit, start, strand = best_pwm(seq, pwm)
                if sc < a.min_pwm_score:
                    continue
                rows.append({
                    "genome": p["genome"], "operon_id": p["operon_id"],
                    "tf": tf, "motif_type": "PWM", "hit_sequence": hit,
                    "score": round(sc, 3), "start": lo + start,
                    "strand": strand, "source": "RegulonDB PWM",
                    "evidence": "PWM", "confidence": "low",
                    "notes": "candidato; no prueba regulación",
                })
            else:
                hitseq = m["sequence_or_consensus"].upper()
                for strand, s in [("+", hitseq), ("-", revcomp(hitseq))]:
                    idx = seq.find(s)
                    while idx >= 0:
                        rows.append({
                            "genome": p["genome"], "operon_id": p["operon_id"],
                            "tf": tf, "motif_type": "exact", "hit_sequence": s,
                            "score": len(s), "start": lo + idx,
                            "strand": strand, "source": "PDB exact",
                            "evidence": "contact", "confidence": "low",
                            "notes": "secuencia exacta de PDB; no prueba regulación",
                        })
                        idx = seq.find(s, idx + 1)
    a.out.parent.mkdir(parents=True, exist_ok=True)
    with a.out.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]) if rows else ["genome"], delimiter="\t")
        w.writeheader(); w.writerows(rows)
    print({"promoters": len(promoters), "hits": len(rows), "out": str(a.out)}, flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
