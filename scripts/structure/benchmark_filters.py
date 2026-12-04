#!/usr/bin/env python3
"""Evalúa F1–F5 contra etiquetas enzima/no enzima.

No calcula filtros: usa una tabla ya producida (p. ej. FIVE_FILTERS_1000).
"""
from __future__ import annotations

import argparse
import csv
from pathlib import Path

FILTERS = ["f1_foldseek", "f2_enzymm", "f3_pocket", "f4_alphafill", "f5_active_site"]


def _bool(v) -> bool:
    return str(v).strip().lower() in {"1", "true", "yes", "si", "sí"}


def _key(p: str) -> str:
    return Path(str(p)).stem


def _metrics(tp: int, fp: int, tn: int, fn: int) -> dict[str, float]:
    precision = tp / (tp + fp) if tp + fp else 0.0
    recall = tp / (tp + fn) if tp + fn else 0.0
    f1 = 2 * precision * recall / (precision + recall) if precision + recall else 0.0
    return {"precision": round(precision, 4), "recall": round(recall, 4),
            "f1": round(f1, 4)}


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--labels", required=True, type=Path)
    ap.add_argument("--filters", required=True, type=Path)
    ap.add_argument("--out", required=True, type=Path)
    ap.add_argument("--skip", default="", help="filtros separados por coma, p.ej. f4_alphafill,f5_active_site")
    a = ap.parse_args()
    labels = {_key(r["pdb"]): int(r["label"]) for r in csv.DictReader(
        open(a.labels), delimiter="\t") if r.get("pdb")}
    filters = {_key(r["pdb"]): r for r in csv.DictReader(
        open(a.filters), delimiter="\t") if r.get("pdb")}
    common = sorted(set(labels) & set(filters))
    npos = sum(labels[k] for k in common)
    nneg = len(common) - npos
    skip = {x.strip() for x in a.skip.split(",") if x.strip()}
    evaluated = [f for f in FILTERS if f not in skip]
    rows = []
    for f in evaluated:
        tp = fp = tn = fn = 0
        for k in common:
            y = labels[k]
            p = _bool(filters[k].get(f))
            if y and p: tp += 1
            elif y and not p: fn += 1
            elif not y and p: fp += 1
            else: tn += 1
        rows.append({"predictor": f, "n": len(common), "pos": npos, "neg": nneg,
                     "tp": tp, "fp": fp, "tn": tn, "fn": fn, **_metrics(tp, fp, tn, fn)})
    # combinación: al menos 2 filtros
    tp = fp = tn = fn = 0
    for k in common:
        y = labels[k]
        p = sum(_bool(filters[k].get(f)) for f in evaluated) >= 2
        if y and p: tp += 1
        elif y and not p: fn += 1
        elif not y and p: fp += 1
        else: tn += 1
    rows.append({"predictor": f">=2_de_{len(evaluated)}", "n": len(common), "pos": npos, "neg": nneg,
                 "tp": tp, "fp": fp, "tn": tn, "fn": fn, **_metrics(tp, fp, tn, fn)})
    a.out.parent.mkdir(parents=True, exist_ok=True)
    with open(a.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t")
        w.writeheader(); w.writerows(rows)
    print({"n": len(common), "pos": npos, "neg": nneg,
           "warning": "insuficiente (<30 por clase)" if npos < 30 or nneg < 30 else "",
           "out": str(a.out)})
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
