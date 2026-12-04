#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Importa salidas de GapMind a un TSV canónico de evidencia externa.

No usa GapMind como gold. Solo convierte `aa.sum.steps` y `aa.sum.rules`
en candidatos con estado `external_candidate`.
"""
from __future__ import annotations

import argparse
import csv
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]


def read(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", errors="replace", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--genome", required=True)
    ap.add_argument("--gapmind-dir", type=Path, required=True)
    ap.add_argument("--out-dir", type=Path, default=None)
    args = ap.parse_args()
    outdir = args.out_dir or ROOT / "data" / "regulation" / args.genome
    outdir.mkdir(parents=True, exist_ok=True)
    rows = []
    steps = args.gapmind_dir / "aa.sum.steps"
    if steps.exists():
        for r in read(steps):
            score = int(float(r.get("score") or 0))
            rows.append({
                "genome": args.genome, "source": "GapMind",
                "kind": "gap_candidate", "pathway": r.get("pathway", ""),
                "step": r.get("step", ""), "locus_id": r.get("locusId", ""),
                "sys_name": r.get("sysName", ""), "score": score,
                "on_best_path": r.get("onBestPath", ""),
                "confidence": "high" if score >= 2 else "medium" if score == 1 else "low",
                "status": "external_candidate",
                "evidence": "GapMind aa.sum.steps",
            })
    out = outdir / "external_gaps_gapmind.tsv"
    cols = ["genome", "source", "kind", "pathway", "step", "locus_id",
            "sys_name", "score", "on_best_path", "confidence", "status",
            "evidence"]
    with out.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    # pathway-level summary
    rules = args.gapmind_dir / "aa.sum.rules"
    prows = []
    if rules.exists():
        for r in read(rules):
            if r.get("rule") != "all":
                continue
            prows.append({"genome": args.genome, "source": "GapMind",
                          "pathway": r.get("pathway", ""),
                          "n_high": r.get("nHi", ""), "n_medium": r.get("nMed", ""),
                          "n_low": r.get("nLo", ""), "score": r.get("score", ""),
                          "path": r.get("expandedPath", "")})
    pout = outdir / "external_gapmind_pathways.tsv"
    if prows:
        with pout.open("w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(prows[0]), delimiter="\t")
            w.writeheader(); w.writerows(prows)
    print(f"{len(rows)} steps, {len(prows)} pathways -> {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
