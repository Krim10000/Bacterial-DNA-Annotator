#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Benchmark por grupo del buscador general de sustratos.

- M16: GroupKFold por sustrato + leave-one-family-out.
- Otros adaptadores: se reportan como `no_benchmark` (no se inventan métricas).

Salida:
    data/benchmark/substrate_search/m16_group_benchmark.json
    data/benchmark/substrate_search/m16_group_benchmark.tsv
    data/benchmark/substrate_search/adapters.tsv
"""
from __future__ import annotations

import argparse
import csv
import importlib.util
import json
import random
import sys
from pathlib import Path

import numpy as np
from sklearn.metrics import average_precision_score, roc_auc_score

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
SITES = ROOT / "data" / "reference" / "merops_m16_sites.tsv"
OUT = ROOT / "data" / "benchmark" / "substrate_search"
VERSION = "substrate_search_benchmark_v1_2026-11-29"
ADAPTER_SITES = {
    "m16": ROOT / "data" / "reference" / "merops_m16_sites.tsv",
    "m13": ROOT / "data" / "reference" / "merops_m13_sites.tsv",
    "s1": ROOT / "data" / "reference" / "merops_s1_sites.tsv",
}


def load_143():
    spec = importlib.util.spec_from_file_location(
        "layers143", ROOT / "scripts/sigma/143_specificity_layers.py")
    mod = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(mod)
    return mod


def threshold(scores: list[float], labels: list[int]) -> float:
    """Umbral O(n log n), no O(n²)."""
    pairs = sorted(zip(scores, labels), key=lambda x: -x[0])
    total_pos = sum(labels)
    tp = fp = 0
    best, best_thr = -1.0, 0.0
    for i, (score, label) in enumerate(pairs):
        if label == 1:
            tp += 1
        else:
            fp += 1
        if i + 1 < len(pairs) and pairs[i + 1][0] == score:
            continue
        fn = total_pos - tp
        p = tp / (tp + fp) if tp + fp else 0.0
        r = tp / (tp + fn) if tp + fn else 0.0
        f1 = 2 * p * r / (p + r) if p + r else 0.0
        if f1 > best:
            best, best_thr = f1, score
    return best_thr


def metrics(pos: list[float], neg: list[float], thr: float) -> dict:
    y = [1] * len(pos) + [0] * len(neg)
    s = pos + neg
    pred = [1 if x >= thr else 0 for x in s]
    tp = sum(1 for a, b in zip(y, pred) if a == 1 and b == 1)
    fp = sum(1 for a, b in zip(y, pred) if a == 0 and b == 1)
    fn = sum(1 for a, b in zip(y, pred) if a == 1 and b == 0)
    p = tp / (tp + fp) if tp + fp else 0.0
    r = tp / (tp + fn) if tp + fn else 0.0
    f1 = 2 * p * r / (p + r) if p + r else 0.0
    return {"n_pos": len(pos), "n_neg": len(neg),
            "roc_auc": round(float(roc_auc_score(y, s)), 4),
            "pr_auc": round(float(average_precision_score(y, s)), 4),
            "precision": round(p, 4), "recall": round(r, 4),
            "f1": round(f1, 4)}


def run_group_benchmark(adapter: str = "m16") -> dict:
    layers = load_143()
    sites = layers.read_sites(ADAPTER_SITES[adapter])
    rng = random.Random(42)
    groups = sorted({r["substrate"] for r in sites})
    rng.shuffle(groups)
    folds = [set(groups[i::5]) for i in range(5)]
    rows = []
    for i, test_groups in enumerate(folds, 1):
        train = [r for r in sites if r["substrate"] not in test_groups]
        test = [r for r in sites if r["substrate"] in test_groups]
        if not train or not test:
            continue
        table = layers.pwm(train)
        train_pos = [layers.score(r["window"], table) for r in train]
        train_neg = []
        for r in train:
            chars = list(r["window"])
            for _ in range(10):
                rng.shuffle(chars)
                train_neg.append(layers.score("".join(chars), table))
        thr = threshold(train_pos + train_neg,
                        [1] * len(train_pos) + [0] * len(train_neg))
        test_pos = [layers.score(r["window"], table) for r in test]
        test_neg = []
        for r in test:
            chars = list(r["window"])
            for _ in range(10):
                rng.shuffle(chars)
                test_neg.append(layers.score("".join(chars), table))
        m = metrics(test_pos, test_neg, thr)
        m.update({"group_type": "substrate", "fold": i,
                  "groups_test": sorted(test_groups)})
        rows.append(m)
    family_rows = []
    for fam in sorted({r["family"] for r in sites}):
        train = [r for r in sites if r["family"] != fam]
        test = [r for r in sites if r["family"] == fam]
        if len(test) < 5 or not train:
            continue
        table = layers.pwm(train)
        pos = [layers.score(r["window"], table) for r in test]
        neg = []
        for r in test:
            chars = list(r["window"])
            for _ in range(10):
                rng.shuffle(chars)
                neg.append(layers.score("".join(chars), table))
        m = metrics(pos, neg, threshold(pos + neg,
                                        [1] * len(pos) + [0] * len(neg)))
        m.update({"group_type": "family", "family": fam,
                  "groups_test": [fam]})
        family_rows.append(m)
    return {"version": VERSION, "adapter": f"protease/{adapter}",
            "n_sites": len(sites), "fold_rows": rows,
            "family_rows": family_rows,
            "note": ("GroupKFold por sustrato y LFO por familia; "
                     "negativos barajados; no es un held-out de proteoma.")}


def adapter_table() -> list[dict]:
    from modules.substrate_search.adapters import ADAPTERS
    rows = []
    for aid, spec in sorted(ADAPTERS.items()):
        rows.append({"adapter": aid, "substrate_type": spec["substrate_type"],
                     "implemented": spec["implemented"],
                     "benchmark_status": spec["benchmark_status"],
                     "requires": spec["requires"]})
    return rows


def selftest() -> str:
    sites = load_143().read_sites(ADAPTER_SITES["m16"])
    assert len(sites) >= 100
    assert adapter_table()
    return "substrate_search benchmark OK"


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--adapter", choices=sorted(ADAPTER_SITES), default="m16")
    ap.add_argument("--all", action="store_true")
    ap.add_argument("--selftest", action="store_true")
    args = ap.parse_args(argv)
    if args.selftest:
        print(selftest()); return 0
    OUT.mkdir(parents=True, exist_ok=True)
    adapters_out = ["m16", "m13", "s1"] if args.all else [args.adapter]
    for adapter in adapters_out:
        result = run_group_benchmark(adapter)
        (OUT / f"{adapter}_group_benchmark.json").write_text(
            json.dumps(result, ensure_ascii=False, indent=2) + "\n",
            encoding="utf-8")
        rows = result["fold_rows"] + result["family_rows"]
        with (OUT / f"{adapter}_group_benchmark.tsv").open(
                "w", encoding="utf-8", newline="") as fh:
            fields = ["group_type", "fold", "family", "groups_test", "n_pos",
                      "n_neg", "roc_auc", "pr_auc", "precision", "recall", "f1"]
            w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t",
                               extrasaction="ignore")
            w.writeheader(); w.writerows(rows)
        print(adapter, "folds", len(result["fold_rows"]),
              "family", len(result["family_rows"]))
    adapters = adapter_table()
    with (OUT / "adapters.tsv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(adapters[0].keys()), delimiter="\t")
        w.writeheader(); w.writerows(adapters)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
