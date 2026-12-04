#!/usr/bin/env python3
"""Métricas de filtros por fuente, bin de longitud y regla de 2 filtros."""
from __future__ import annotations

import argparse
import csv
from pathlib import Path


def _b(v) -> bool:
    return str(v).strip().lower() in {"true", "1", "yes", "si", "sí"}


def _metrics(rows: list[dict], pred) -> dict:
    tp = fp = tn = fn = 0
    for r in rows:
        y = int(r["label"]) == 1
        p = pred(r)
        if y and p:
            tp += 1
        elif y:
            fn += 1
        elif p:
            fp += 1
        else:
            tn += 1
    pr = tp / (tp + fp) if tp + fp else 0.0
    re = tp / (tp + fn) if tp + fn else 0.0
    f1 = 2 * pr * re / (pr + re) if pr + re else 0.0
    return {"n": len(rows), "pos": tp + fn, "neg": tn + fp, "tp": tp,
            "fp": fp, "tn": tn, "fn": fn, "precision": round(pr, 4),
            "recall": round(re, 4), "f1": round(f1, 4)}


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--labels", type=Path, required=True)
    ap.add_argument("--filters", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    a = ap.parse_args()
    labels = {r["pdb"]: r for r in csv.DictReader(open(a.labels), delimiter="\t")}
    rows = []
    for r in csv.DictReader(open(a.filters), delimiter="\t"):
        lab = labels.get(r["pdb"])
        if not lab:
            continue
        src = str(lab.get("source", "")).split(":", 1)[0] or "unknown"
        rows.append({**r, **lab, "source_group": src})
    preds = {
        "f1": lambda r: _b(r.get("f1_foldseek")),
        "f2": lambda r: _b(r.get("f2_enzymm")),
        "f3": lambda r: _b(r.get("f3_pocket")),
        ">=2": lambda r: sum(_b(r.get(k)) for k in ("f1_foldseek", "f2_enzymm", "f3_pocket")) >= 2,
    }
    out = []
    strata = [("all", rows)]
    for key in ("source_group", "length_bin"):
        for val in sorted({r.get(key, "") for r in rows if r.get(key, "")}):
            strata.append((f"{key}={val}", [r for r in rows if r.get(key) == val]))
    for name, rs in strata:
        for pname, pred in preds.items():
            out.append({"stratum": name, "predictor": pname, **_metrics(rs, pred)})
    a.out.parent.mkdir(parents=True, exist_ok=True)
    with a.out.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out[0]), delimiter="\t")
        w.writeheader(); w.writerows(out)
    print({"rows": len(rows), "out": str(a.out)}, flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
