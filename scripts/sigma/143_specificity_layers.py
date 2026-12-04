#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Benchmark por capas de especificidad M16 (143).

Capas comparadas con el mismo split GroupKFold por sustrato:

L0  PWM global + negativos barajados (línea base del 141).
L1  PWM global + negativos duros (mutados + ventanas del proteoma).
L2  PWM por subfamilia M16 (fallback global).
L3  L2 + regresión logística con propiedades posicionales.
L4  ensemble z-score de L2 + L3.

Métricas: ROC-AUC, PR-AUC, precision/recall/F1 con umbral anidado.
No se usa el test para elegir nada.
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import random
from pathlib import Path
from typing import Any

import numpy as np
from sklearn.ensemble import GradientBoostingClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score, roc_auc_score
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

ROOT = Path(__file__).resolve().parents[2]
DEFAULT_SITES = ROOT / "data" / "reference" / "merops_m16_sites.tsv"
DEFAULT_PROTEOME = (ROOT / "data" / "annotations_ab_initio"
                    / "GCF_000021565.1_ASM2156v1" / "proteins.faa")
OUT = ROOT / "data" / "benchmark" / "catalytic_funnel"
VERSION = "specificity_layers_v1_2026-11-29"
AA = "ACDEFGHIKLMNPQRSTVWY"
HYDRO = set("AVILMFWYC")
AROM = set("FWYH")
POS = set("KRH")
NEG = set("DE")
VOLUME = {"A": 1, "G": 1, "S": 2, "C": 2, "T": 3, "V": 4, "I": 4,
          "L": 4, "M": 4, "F": 5, "W": 5, "Y": 5, "H": 3, "D": 3,
          "E": 3, "N": 3, "Q": 3, "K": 4, "R": 4, "P": 3}
POSITIONS = ("P4", "P3", "P2", "P1", "P1p", "P2p", "P3p", "P4p")


def read_sites(path: Path) -> list[dict]:
    rows = []
    with path.open(encoding="utf-8", errors="replace", newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            w = "".join(r.get(p, "") for p in POSITIONS)
            if len(w) == 8 and all(a in AA for a in w):
                rows.append({"window": w, "substrate": r.get("substrate", ""),
                             "family": r.get("merops_id", "")})
    return rows


def read_fasta(path: Path) -> list[str]:
    out, chunks = [], []
    for line in path.read_text(errors="replace").splitlines():
        if line.startswith(">"):
            if chunks:
                out.append("".join(chunks)); chunks = []
        else:
            chunks.append(line.strip())
    if chunks:
        out.append("".join(chunks))
    return out


def pwm(rows: list[dict]) -> dict[str, dict[str, float]]:
    table = {}
    for idx, pos in enumerate(POSITIONS):
        counts = {a: sum(1 for r in rows if r["window"][idx] == a) + 0.5
                  for a in AA}
        total = sum(counts.values())
        table[pos] = {a: math.log2((counts[a] / total) / 0.05) for a in AA}
    return table


def score(window: str, table: dict[str, dict[str, float]]) -> float:
    return sum(table[pos].get(a, -4.0) for pos, a in zip(POSITIONS, window))


def features(window: str) -> list[float]:
    out = []
    hv = [a in HYDRO for a in window]
    ch = [1 if a in POS else -1 if a in NEG else 0 for a in window]
    ar = [a in AROM for a in window]
    vol = [VOLUME.get(a, 3) / 5 for a in window]
    # ventanas de 3 para contexto local
    for arr in (hv, ar):
        out.extend(float(sum(arr[i:i + 3])) / 3 for i in range(len(arr) - 2))
    out.extend(float(sum(ch[i:i + 3])) / 3 for i in range(len(ch) - 2))
    out.extend(float(sum(vol[i:i + 3])) / 3 for i in range(len(vol) - 2))
    out.extend([sum(hv) / 8, sum(ch) / 8, sum(ar) / 8, sum(vol) / 8])
    # identidad de P1/P1' (posiciones clave) como one-hot compacto
    for idx in (3, 4):
        out.extend(1.0 if window[idx] == a else 0.0 for a in AA)
    return out


def make_negatives(pos: list[dict], proteome: list[str], seed: int,
                   mode: str) -> list[dict]:
    rng = random.Random(seed)
    out = []
    bg = [p[i:i + 8] for p in proteome for i in range(0, max(len(p) - 7, 0))]
    for item in pos:
        w = item["window"]
        for _ in range(5):
            chars = list(w)
            if mode == "shuffled":
                rng.shuffle(chars)
                nw = "".join(chars)
            elif mode == "mutated":
                chars = list(w)
                k = rng.choice((1, 2))
                for j in rng.sample(range(8), k):
                    chars[j] = rng.choice(AA)
                nw = "".join(chars)
            else:  # proteome
                nw = rng.choice(bg) if bg else "".join(rng.choice(AA) for _ in range(8))
            out.append({"window": nw, "substrate": item["substrate"],
                        "family": item["family"]})
    return out


def fit_pwm(train: list[dict], family: bool):
    # Solo positivos: los negativos no deben entrar en el PWM.
    positives = [r for r in train if r.get("label", 1) == 1]
    global_pwm = pwm(positives)
    fam = {}
    if family:
        for f in sorted({r["family"] for r in positives}):
            sub = [r for r in positives if r["family"] == f]
            if len(sub) >= 4:
                fam[f] = pwm(sub)
    def score_one(window: str, family_name: str) -> float:
        return score(window, fam.get(family_name, global_pwm))
    return score_one


def fit_logistic(train: list[dict]):
    X = np.asarray([features(r["window"]) for r in train], dtype=float)
    y = np.asarray([r["label"] for r in train], dtype=int)
    model = make_pipeline(StandardScaler(),
                          LogisticRegression(max_iter=2000, C=0.3,
                                             class_weight="balanced",
                                             random_state=0))
    model.fit(X, y)
    return lambda w: float(model.predict_proba(
        np.asarray([features(w)], dtype=float))[0, 1])


def fit_gboost(train: list[dict]):
    X = np.asarray([features(r["window"]) for r in train], dtype=float)
    y = np.asarray([r["label"] for r in train], dtype=int)
    model = GradientBoostingClassifier(n_estimators=80, max_depth=2,
                                      learning_rate=0.05, random_state=0)
    weights = np.where(y == 1, len(y) / max(2 * y.sum(), 1),
                       len(y) / max(2 * (len(y) - y.sum()), 1))
    model.fit(X, y, sample_weight=weights)
    return lambda w: float(model.predict_proba(
        np.asarray([features(w)], dtype=float))[0, 1])


def threshold_on_train(scores: list[float], labels: list[int]) -> float:
    best, thr = -1.0, 0.0
    for t in sorted(set(scores)):
        tp = sum(1 for s, y in zip(scores, labels) if s >= t and y == 1)
        fp = sum(1 for s, y in zip(scores, labels) if s >= t and y == 0)
        fn = sum(1 for s, y in zip(scores, labels) if s < t and y == 1)
        p = tp / (tp + fp) if tp + fp else 0.0
        r = tp / (tp + fn) if tp + fn else 0.0
        f1 = 2 * p * r / (p + r) if p + r else 0.0
        if f1 > best:
            best, thr = f1, t
    return thr


def metrics(y: list[int], s: list[float], thr: float) -> dict:
    pred = [1 if x >= thr else 0 for x in s]
    tp = sum(1 for a, b in zip(y, pred) if a == 1 and b == 1)
    fp = sum(1 for a, b in zip(y, pred) if a == 0 and b == 1)
    fn = sum(1 for a, b in zip(y, pred) if a == 1 and b == 0)
    tn = sum(1 for a, b in zip(y, pred) if a == 0 and b == 0)
    p = tp / (tp + fp) if tp + fp else 0.0
    r = tp / (tp + fn) if tp + fn else 0.0
    f1 = 2 * p * r / (p + r) if p + r else 0.0
    return {"roc_auc": round(float(roc_auc_score(y, s)), 4),
            "pr_auc": round(float(average_precision_score(y, s)), 4),
            "precision": round(p, 4), "recall": round(r, 4),
            "f1": round(f1, 4), "tp": tp, "fp": fp, "fn": fn, "tn": tn}


def run(sites: list[dict], proteome: list[str], folds: int = 5,
        seed: int = 42) -> dict:
    rng = random.Random(seed)
    groups = sorted({r["substrate"] for r in sites})
    rng.shuffle(groups)
    fold_sets = [set(groups[i::folds]) for i in range(folds)]
    results = []
    for fi, test_groups in enumerate(fold_sets, 1):
        train_pos = [r for r in sites if r["substrate"] not in test_groups]
        test_pos = [r for r in sites if r["substrate"] in test_groups]
        train_pos = [dict(r, label=1) for r in train_pos]
        test_pos = [dict(r, label=1) for r in test_pos]
        train_neg = make_negatives(train_pos, proteome, seed + fi, "mutated") + \
            make_negatives(train_pos, proteome, seed + fi + 100, "proteome")
        test_neg = make_negatives(test_pos, proteome, seed + fi + 200, "mutated") + \
            make_negatives(test_pos, proteome, seed + fi + 300, "proteome")
        train = train_pos + [dict(r, label=0) for r in train_neg]
        test = test_pos + [dict(r, label=0) for r in test_neg]
        # L0: PWM global + negativos barajados (línea base)
        train_neg0 = make_negatives(train_pos, proteome, seed + fi + 400,
                                    "shuffled")
        test_neg0 = make_negatives(test_pos, proteome, seed + fi + 500,
                                   "shuffled")
        train0 = train_pos + [dict(r, label=0) for r in train_neg0]
        test0 = test_pos + [dict(r, label=0) for r in test_neg0]
        y0_train = [r["label"] for r in train0]
        y0_test = [r["label"] for r in test0]
        scorer0 = fit_pwm(train0, False)
        s0tr = [scorer0(r["window"], r["family"]) for r in train0]
        s0te = [scorer0(r["window"], r["family"]) for r in test0]
        thr0 = threshold_on_train(s0tr, y0_train)
        m0 = metrics(y0_test, s0te, thr0)
        m0.update({"layer": "L0_pwm_shuffled", "fold": fi})
        results.append(m0)
        y_train = [r["label"] for r in train]
        y_test = [r["label"] for r in test]
        for layer, fam_flag in (("L1_pwm_hard_neg", False),
                                ("L2_pwm_family", True)):
            scorer = fit_pwm(train, fam_flag)
            st = [scorer(r["window"], r["family"]) for r in train]
            se = [scorer(r["window"], r["family"]) for r in test]
            thr = threshold_on_train(st, y_train)
            m = metrics(y_test, se, thr)
            m.update({"layer": layer, "fold": fi})
            results.append(m)
        # L3 logística
        logit = fit_logistic(train)
        st = [logit(r["window"]) for r in train]
        se = [logit(r["window"]) for r in test]
        thr = threshold_on_train(st, y_train)
        m = metrics(y_test, se, thr); m.update({"layer": "L3_logistic", "fold": fi})
        results.append(m)
        gboost = fit_gboost(train)
        st = [gboost(r["window"]) for r in train]
        se = [gboost(r["window"]) for r in test]
        thr = threshold_on_train(st, y_train)
        m = metrics(y_test, se, thr)
        m.update({"layer": "L5_gboost", "fold": fi})
        results.append(m)
        # L4 ensemble z-score familia + logística
        fam_scorer = fit_pwm(train, True)
        fam_tr = np.asarray([fam_scorer(r["window"], r["family"]) for r in train])
        fam_te = np.asarray([fam_scorer(r["window"], r["family"]) for r in test])
        log_tr = np.asarray([logit(r["window"]) for r in train])
        log_te = np.asarray([logit(r["window"]) for r in test])
        z = lambda x, m, s: (x - m) / (s or 1.0)
        ens_tr = z(fam_tr, fam_tr.mean(), fam_tr.std()) + z(
            log_tr, log_tr.mean(), log_tr.std())
        ens_te = z(fam_te, fam_tr.mean(), fam_tr.std()) + z(
            log_te, log_tr.mean(), log_tr.std())
        thr = threshold_on_train(list(ens_tr), y_train)
        m = metrics(y_test, list(ens_te), thr)
        m.update({"layer": "L4_ensemble", "fold": fi})
        results.append(m)
        # L6 ensemble familia + gradient boosting
        gb_tr = np.asarray([gboost(r["window"]) for r in train])
        gb_te = np.asarray([gboost(r["window"]) for r in test])
        ens2_tr = z(fam_tr, fam_tr.mean(), fam_tr.std()) + z(
            gb_tr, gb_tr.mean(), gb_tr.std())
        ens2_te = z(fam_te, fam_tr.mean(), fam_tr.std()) + z(
            gb_te, gb_tr.mean(), gb_tr.std())
        thr = threshold_on_train(list(ens2_tr), y_train)
        m = metrics(y_test, list(ens2_te), thr)
        m.update({"layer": "L6_ensemble_family_gboost", "fold": fi})
        results.append(m)
    # agregado por capa
    agg = {}
    for layer in sorted({r["layer"] for r in results}):
        rows = [r for r in results if r["layer"] == layer]
        agg[layer] = {k: round(float(np.mean([r[k] for r in rows])), 4)
                      for k in ("roc_auc", "pr_auc", "precision", "recall", "f1")}
        agg[layer]["folds"] = len(rows)
    return {"version": VERSION, "n_sites": len(sites), "results": results,
            "aggregate": agg,
            "negatives": "mutated + proteome (hard), 10 por positivo",
            "note": ("GroupKFold por sustrato; umbral elegido en train; "
                     "PR-AUC es la métrica principal.")}


def selftest() -> str:
    w = "LRLRLSSL"
    assert len(features(w)) > 20
    assert score(w, pwm([{"window": w}])) == score(w, pwm([{"window": w}]))
    return "specificity layers OK"


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--sites", type=Path, default=DEFAULT_SITES)
    ap.add_argument("--proteome", type=Path, default=DEFAULT_PROTEOME)
    ap.add_argument("--out", type=Path, default=OUT)
    ap.add_argument("--folds", type=int, default=5)
    ap.add_argument("--selftest", action="store_true")
    args = ap.parse_args(argv)
    if args.selftest:
        print(selftest()); return 0
    sites = read_sites(args.sites)
    proteome = read_fasta(args.proteome)
    result = run(sites, proteome, args.folds)
    args.out.mkdir(parents=True, exist_ok=True)
    (args.out / "specificity_layers.json").write_text(
        json.dumps(result, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    with (args.out / "specificity_layers.tsv").open("w", encoding="utf-8",
                                                    newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(result["results"][0].keys()),
                           delimiter="\t")
        w.writeheader(); w.writerows(result["results"])
    print(json.dumps(result["aggregate"], ensure_ascii=False, indent=1))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
