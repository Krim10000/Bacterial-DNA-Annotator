#!/usr/bin/env python3
"""Control de fondo: escanea ventanas genómicas aleatorias con las mismas PWMs."""
from __future__ import annotations

import argparse
import csv
import json
import random
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts/structure"))
from importlib import import_module  # noqa: E402

scan = import_module("33_scan_tf_motifs")


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--motifs", type=Path, required=True)
    ap.add_argument("--pwms", type=Path, required=True)
    ap.add_argument("--genome", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--windows", type=int, default=500)
    ap.add_argument("--length", type=int, default=500)
    ap.add_argument("--min-pwm-score", type=float, default=5.0)
    ap.add_argument("--seed", type=int, default=1)
    a = ap.parse_args()
    genomes = scan.load_genome(a.genome)
    seq_all = next(iter(genomes.values()))
    pwms = scan.load_pwm(a.pwms)
    motifs = [m for m in csv.DictReader(open(a.motifs), delimiter="\t")
              if m["motif_type"] == "degenerate" and m["tf"] in pwms]
    rng = random.Random(a.seed)
    rows = []
    for i in range(a.windows):
        start = rng.randint(0, max(0, len(seq_all) - a.length))
        seq = seq_all[start:start + a.length]
        for m in motifs:
            sc, hit, off, strand = scan.best_pwm(seq, pwms[m["tf"]])
            if sc < a.min_pwm_score:
                continue
            rows.append({"window": i, "start": start + off, "tf": m["tf"],
                         "score": round(sc, 3), "strand": strand,
                         "hit_sequence": hit})
    a.out.parent.mkdir(parents=True, exist_ok=True)
    with a.out.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["window", "start", "tf", "score", "strand", "hit_sequence"], delimiter="\t")
        w.writeheader(); w.writerows(rows)
    summary = {"windows": a.windows, "length": a.length, "hits": len(rows),
               "by_tf": {m["tf"]: sum(r["tf"] == m["tf"] for r in rows) for m in motifs}}
    (a.out.with_suffix(".json")).write_text(json.dumps(summary, indent=2))
    print(summary, flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
