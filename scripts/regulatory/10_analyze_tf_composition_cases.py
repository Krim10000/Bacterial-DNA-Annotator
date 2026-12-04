#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Casos concretos donde longitud/composición rescatan o filtran un TF.

No entrena un modelo nuevo: usa el de `09_benchmark_tf_composition.py` y
responde tres preguntas:

  1. ¿qué falsos negativos del baseline tienen alta probabilidad por composición?
  2. ¿qué falsos positivos tienen baja probabilidad?
  3. ¿hay una regla selectiva que mejore el F1 sin perder precisión?
"""
from __future__ import annotations

import importlib.util
import json
from pathlib import Path

import numpy as np
from sklearn.linear_model import LogisticRegression
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

ROOT = Path(__file__).resolve().parents[2]
SPEC = importlib.util.spec_from_file_location(
    "tfcomp", ROOT / "scripts/regulatory/09_benchmark_tf_composition.py")
C = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
SPEC.loader.exec_module(C)


def _predict_transfer(X, y, Xb):
    model = make_pipeline(StandardScaler(),
                          LogisticRegression(max_iter=2000, class_weight="balanced"))
    model.fit(X, y)
    return model.predict_proba(Xb)[:, 1]


def main() -> int:
    X, y, rows, cols = C._xy("ecoli_k12")
    prob = C._cv_prob(X, y)
    base = np.array([1 if r["baseline"] else 0 for r in rows])
    for r, p in zip(rows, prob):
        r["prob"] = round(float(p), 4)
    fn = [r for r, p, b in zip(rows, prob, base)
          if r["label"] == "positive" and not b]
    fp = [r for r, p, b in zip(rows, prob, base)
          if r["label"] != "positive" and b]
    fn_high = sorted([r for r in fn if r["prob"] >= 0.8],
                     key=lambda r: -r["prob"])
    fp_low = sorted([r for r in fp if r["prob"] < 0.5],
                    key=lambda r: r["prob"])
    # Reglas selectivas: solo rescatar si el baseline dice no.
    rules = {}
    for th in (0.5, 0.7, 0.8, 0.9):
        pred = (base | ((prob >= th) & (base == 0))).astype(int)
        rules[f"rescue_{th}"] = C._metrics(y, pred, prob)
    for th in (0.1, 0.2, 0.3):
        pred = (base & ~((base == 1) & (prob < th))).astype(int)
        rules[f"filter_{th}"] = C._metrics(y, pred, prob)
    # Transferencia a B. subtilis.
    Xb, yb, rowsb, colsb = C._xy("subtilis")
    probs_b = _predict_transfer(X, y, Xb)
    base_b = np.array([1 if r["baseline"] else 0 for r in rowsb])
    for r, p in zip(rowsb, probs_b):
        r["prob"] = round(float(p), 4)
    fn_b = sorted([r for r, p, b in zip(rowsb, probs_b, base_b)
                   if r["label"] == "positive" and not b and p >= 0.8],
                  key=lambda r: -r["prob"])
    fp_b = sorted([r for r, p, b in zip(rowsb, probs_b, base_b)
                   if r["label"] != "positive" and p >= 0.8],
                  key=lambda r: -r["prob"])
    result = {
        "k12": {
            "baseline_fn": len(fn),
            "fn_with_prob_ge_0.8": len(fn_high),
            "fn_with_prob_ge_0.9": sum(1 for r in fn if r["prob"] >= 0.9),
            "baseline_fp": len(fp),
            "fp_with_prob_lt_0.5": len(fp_low),
            "examples_fn": fn_high[:15],
            "examples_fp": fp_low[:10],
            "rules": rules,
        },
        "bsu": {
            "baseline_fn": sum(1 for r, b in zip(rowsb, base_b)
                               if r["label"] == "positive" and not b),
            "fn_rescued_at_0.8": len(fn_b),
            "examples_fn_rescued": fn_b[:15],
            "new_fp_at_0.8": len(fp_b),
            "examples_new_fp": fp_b[:10],
        },
    }
    out = ROOT / "data/benchmark/tf_detection/composition/cases.json"
    out.write_text(json.dumps(result, ensure_ascii=False, indent=2), encoding="utf-8")
    print(json.dumps({k: v for k, v in result["k12"].items()
                      if k not in ("examples_fn", "examples_fp")},
                     ensure_ascii=False, indent=2))
    print("BSU", json.dumps({k: v for k, v in result["bsu"].items()
                             if "examples" not in k}, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
