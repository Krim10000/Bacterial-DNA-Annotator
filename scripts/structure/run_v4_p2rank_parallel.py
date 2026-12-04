#!/usr/bin/env python3
"""Completa F3 de v4 en paralelo reutilizando F1/F2 ya calculados."""
from __future__ import annotations

import argparse
import csv
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "webapp"))
from structural_filters import p2rank  # noqa: E402

BASE = ROOT / "data/benchmark/structural_filters/v4"
OUT = BASE / "run"


def load_hits() -> set[str]:
    p = OUT / "foldseek/hits.m8"
    return {Path(x.split("\t")[0]).stem for x in p.read_text().splitlines() if x.split("\t")}


def load_f2() -> set[str]:
    p = OUT / "enzymm/enzymm.tsv"
    found = set()
    with open(p) as fh:
        next(fh, None); next(fh, None)
        for line in fh:
            c = line.split("\t")
            if c:
                found.add(Path(c[0]).stem)
    return found


def resolve(rec: dict) -> Path:
    s = rec.get("source", "")
    if ":" in s:
        s = s.split(":", 1)[1]
    p = Path(s)
    return p if p.is_absolute() else ROOT / p


def run_one(rec: dict) -> tuple[str, dict]:
    pdb = resolve(rec)
    r = p2rank(pdb, timeout=120)
    scores = []
    for x in r.get("pockets") or []:
        try:
            scores.append(float(str(x.get("score", "")).strip()))
        except ValueError:
            pass
    mx = max(scores) if scores else None
    return pdb.name, {"max": mx, "any": bool(r.get("pockets")),
                      "score": bool(mx is not None and mx >= 2.0),
                      "error": r.get("error", "")}


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=2)
    args = ap.parse_args()
    labels = list(csv.DictReader(open(BASE / "labels.tsv"), delimiter="\t"))
    f1, f2 = load_hits(), load_f2()
    results = {}
    with ThreadPoolExecutor(max_workers=max(1, args.workers)) as ex:
        futs = {ex.submit(run_one, r): r for r in labels}
        for n, f in enumerate(as_completed(futs), 1):
            name, r = f.result()
            results[name] = r
            print(f"[p2rank] {n}/{len(labels)} {name} max={r['max']} err={r['error']}", flush=True)
    filters = OUT / "filters.tsv"
    with filters.open("w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["pdb", "f1_foldseek", "f2_enzymm", "f3_pocket",
                    "f3_pocket_score", "p2rank_max_score"])
        for rec in labels:
            name = rec["pdb"]
            r = results.get(name, {})
            w.writerow([name, str(Path(name).stem in f1).lower(),
                        str(Path(name).stem in f2).lower(),
                        str(bool(r.get("any"))).lower(),
                        str(bool(r.get("score"))).lower(),
                        r.get("max") if r.get("max") is not None else ""])
    metrics = OUT / "metrics.tsv"
    subprocess.run([sys.executable, str(ROOT / "scripts/structure/benchmark_filters.py"),
                    "--labels", str(BASE / "labels.tsv"), "--filters", str(filters),
                    "--out", str(metrics), "--skip", "f4_alphafill,f5_active_site"],
                   check=True)
    print({"filters": str(filters), "metrics": str(metrics)}, flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
