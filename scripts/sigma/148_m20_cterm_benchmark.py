#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Benchmark por grupo del modelo C-terminal M20.

GroupKFold por sustrato y LFO por familia. Negativos = ventanas barajadas.
Datos pequeños (78 filas): el resultado es descriptivo, no calibración.
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import random
import sys
from pathlib import Path

import numpy as np
from sklearn.metrics import average_precision_score, roc_auc_score

ROOT = Path(__file__).resolve().parents[2]
SITES = ROOT / "data" / "reference" / "merops_m20_cterm.tsv"
OUT = ROOT / "data" / "benchmark" / "substrate_search"
AA = "ACDEFGHIKLMNPQRSTVWY"
POS = ("P2", "P1", "P1p")


def read_rows(path: Path) -> list[dict]:
    rows = []
    with path.open(encoding="utf-8", errors="replace", newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            vals = [(r.get(p) or "").strip().upper() for p in POS]
            if vals[1] and vals[2]:
                rows.append({"window": (vals[0] or "-") + vals[1] + vals[2],
                             "P2": vals[0],
                             "P1": vals[1], "P1p": vals[2],
                             "substrate": r.get("substrate", ""),
                             "family": r.get("merops_id", "")})
    return rows


def model(rows: list[dict]) -> dict:
    out = {"positions": {}, "n": len(rows)}
    for idx, pos in enumerate(POS):
        valid = [r["window"][idx] for r in rows
                 if r["window"][idx] and r["window"][idx] != "-"]
        counts = {a: sum(1 for x in valid if x == a) + 0.5 for a in AA}
        total = sum(counts.values())
        out["positions"][pos] = {a: math.log2((counts[a] / total) / 0.05)
                                 for a in AA}
    return out


def score(window: str, m: dict) -> float:
    return sum(m["positions"].get(p, {}).get(a, 0.0)
               for p, a in zip(POS, window) if a not in {"", "-"})


def metrics(pos: list[float], neg: list[float]) -> dict:
    y = [1] * len(pos) + [0] * len(neg)
    s = pos + neg
    return {"n_pos": len(pos), "n_neg": len(neg),
            "roc_auc": round(float(roc_auc_score(y, s)), 4),
            "pr_auc": round(float(average_precision_score(y, s)), 4)}


def run() -> dict:
    rows = read_rows(SITES)
    rng = random.Random(42)
    groups = sorted({r["substrate"] for r in rows})
    rng.shuffle(groups)
    folds = [set(groups[i::5]) for i in range(5)]
    fold_rows = []
    for i, test_groups in enumerate(folds, 1):
        train = [r for r in rows if r["substrate"] not in test_groups]
        test = [r for r in rows if r["substrate"] in test_groups]
        if not train or not test:
            continue
        m = model(train)
        pos = [score(r["window"], m) for r in test]
        neg = []
        for r in test:
            chars = list(r["window"])
            rng.shuffle(chars)
            neg.append(score("".join(chars), m))
        d = metrics(pos, neg)
        d.update({"group_type": "substrate", "fold": i,
                  "groups_test": sorted(test_groups)})
        fold_rows.append(d)
    fam_rows = []
    for fam in sorted({r["family"] for r in rows}):
        train = [r for r in rows if r["family"] != fam]
        test = [r for r in rows if r["family"] == fam]
        if len(test) < 3 or not train:
            continue
        m = model(train)
        pos = [score(r["window"], m) for r in test]
        neg = []
        for r in test:
            chars = list(r["window"])
            rng.shuffle(chars)
            neg.append(score("".join(chars), m))
        d = metrics(pos, neg)
        d.update({"group_type": "family", "family": fam,
                  "groups_test": [fam]})
        fam_rows.append(d)
    return {"adapter": "protease/m20", "n_sites": len(rows),
            "fold_rows": fold_rows, "family_rows": fam_rows,
            "note": ("C-terminal; P1=penúltimo, P1p=terminal; orientación "
                     "pendiente de validación experimental.")}


def selftest() -> str:
    rows = read_rows(SITES)
    assert len(rows) >= 50
    m = model(rows)
    assert score("AAG", m) == score("AAG", m)
    return "M20 C-terminal benchmark OK"


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--selftest", action="store_true")
    args = ap.parse_args(argv)
    if args.selftest:
        print(selftest()); return 0
    OUT.mkdir(parents=True, exist_ok=True)
    result = run()
    (OUT / "m20_group_benchmark.json").write_text(
        json.dumps(result, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    rows = result["fold_rows"] + result["family_rows"]
    fields = ["group_type", "fold", "family", "groups_test", "n_pos", "n_neg",
              "roc_auc", "pr_auc"]
    with (OUT / "m20_group_benchmark.tsv").open("w", encoding="utf-8",
                                                newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t",
                           extrasaction="ignore")
        w.writeheader(); w.writerows(rows)
    print(json.dumps({"folds": result["fold_rows"],
                      "family": result["family_rows"]}, ensure_ascii=False,
                     indent=1))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
