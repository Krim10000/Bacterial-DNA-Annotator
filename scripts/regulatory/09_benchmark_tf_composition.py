#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""¿Longitud o composición de aminoácidos mejoran la detección de TF?

Compara, con validación cruzada y transferencia K-12 → B. subtilis:

  * longitud;
  * composición de 20 aminoácidos;
  * composición + propiedades fisicoquímicas;
  * baseline actual (HMM ∪ DIAMOND ∪ arquitectura).

No usa anotación como entrada: solo secuencia. Las etiquetas se usan para
evaluar, no para predecir.
"""
from __future__ import annotations

import csv
import json
from pathlib import Path

import numpy as np
from Bio.SeqUtils.ProtParam import ProteinAnalysis
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import (f1_score, precision_score, recall_score,
                             roc_auc_score)
from sklearn.model_selection import StratifiedKFold, cross_val_predict
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data"
OUT = DATA / "benchmark" / "tf_detection" / "composition"
SETS = {
    "ecoli_k12": DATA / "benchmark/tf_detection/k12_sets.tsv",
    "subtilis": DATA / "benchmark/tf_detection/bsu/sets.tsv",
}
PROT = {
    "ecoli_k12": DATA / "regulation/ecoli_k12/proteins.faa",
    "subtilis": DATA / "regulation/subtilis/proteins.faa",
}
MODULE = {
    "ecoli_k12": DATA / "tf_candidates/ecoli_k12/tf_candidates.tsv",
    "subtilis": DATA / "tf_candidates/subtilis/tf_candidates.tsv",
}
AA = "ACDEFGHIKLMNPQRSTVWY"


def _read(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", errors="replace", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _fasta(path: Path) -> dict[str, str]:
    out, name, buf = {}, None, []
    for line in path.read_text(errors="ignore").splitlines():
        if line.startswith(">"):
            if name:
                out[name] = "".join(buf)
            name = line[1:].split()[0]
            buf = []
        else:
            buf.append(line.strip())
    if name:
        out[name] = "".join(buf)
    return out


def _features(seq: str) -> dict[str, float]:
    seq = "".join(c for c in seq.upper() if c in AA)
    n = max(1, len(seq))
    f = {f"aa_{a}": seq.count(a) / n for a in AA}
    basic = sum(seq.count(a) for a in "KRH") / n
    acidic = sum(seq.count(a) for a in "DE") / n
    arom = sum(seq.count(a) for a in "FWY") / n
    hydro = sum(seq.count(a) for a in "AVILMFWY") / n
    try:
        pa = ProteinAnalysis(seq)
        gravy = pa.gravy()
        pi = pa.isoelectric_point()
    except Exception:
        gravy, pi = 0.0, 7.0
    f.update(length=len(seq), log_length=float(np.log1p(len(seq))),
             basic=basic, acidic=acidic, aromatic=arom, hydrophobic=hydro,
             gravy=gravy, pI=pi)
    return f


def _xy(genome: str) -> tuple[np.ndarray, np.ndarray, list[dict], list[str]]:
    seqs = _fasta(PROT[genome])
    labels = _read(SETS[genome])
    flags = {r["protein_id"]: r for r in _read(MODULE[genome])}
    rows, y = [], []
    for r in labels:
        pid = r["protein_id"]
        if pid not in seqs:
            continue
        rows.append({"protein_id": pid, "label": r["label"],
                     "gene": r.get("gene_name", ""),
                     "baseline": flags.get(pid, {}).get("tf_candidate") == "yes",
                     **_features(seqs[pid])})
        y.append(1 if r["label"] == "positive" else 0)
    cols = ["length", "log_length", "basic", "acidic", "aromatic",
            "hydrophobic", "gravy", "pI"] + [f"aa_{a}" for a in AA]
    X = np.array([[r[c] for c in cols] for r in rows], dtype=float)
    return X, np.array(y), rows, cols


def _metrics(y, pred, prob=None) -> dict:
    out = {"n": len(y), "precision": round(precision_score(y, pred, zero_division=0), 4),
           "recall": round(recall_score(y, pred, zero_division=0), 4),
           "f1": round(f1_score(y, pred, zero_division=0), 4)}
    if prob is not None and len(set(y)) > 1:
        out["auc"] = round(roc_auc_score(y, prob), 4)
    return out


def _fit_eval(X, y, cols, name):
    model = make_pipeline(StandardScaler(),
                          LogisticRegression(max_iter=2000, class_weight="balanced"))
    cv = StratifiedKFold(n_splits=5, shuffle=True, random_state=13)
    prob = cross_val_predict(model, X, y, cv=cv, method="predict_proba")[:, 1]
    pred = (prob >= 0.5).astype(int)
    model.fit(X, y)
    return {"cv": _metrics(y, pred, prob),
            "coefficients": {c: round(float(v), 4)
                             for c, v in zip(cols, model[-1].coef_[0])}}


def _cv_prob(X, y) -> np.ndarray:
    model = make_pipeline(StandardScaler(),
                          LogisticRegression(max_iter=2000, class_weight="balanced"))
    cv = StratifiedKFold(n_splits=5, shuffle=True, random_state=13)
    return cross_val_predict(model, X, y, cv=cv, method="predict_proba")[:, 1]


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    X, y, rows, cols = _xy("ecoli_k12")
    sets = {
        "length": [cols.index("length")],
        "phys": [cols.index(c) for c in ("length", "log_length", "basic",
                                         "acidic", "aromatic", "hydrophobic",
                                         "gravy", "pI")],
        "aa": [i for i, c in enumerate(cols) if c.startswith("aa_")],
        "all": list(range(len(cols))),
    }
    result: dict = {"n": len(y), "positive": int(y.sum()),
                    "negative": int((1 - y).sum()), "features": {}}
    for name, idx in sets.items():
        result["features"][name] = _fit_eval(X[:, idx], y,
                                             [cols[i] for i in idx], name)
    # Baseline actual: HMM ∪ DIAMOND ∪ arquitectura.
    base = np.array([1 if r["baseline"] else 0 for r in rows])
    result["baseline_hmm_diamond_arch"] = _metrics(y, base)
    # La composición no reemplaza al baseline; se prueba como rescate/filtro.
    prob_all = _cv_prob(X, y)
    result["combinations"] = {}
    for th in (0.5, 0.6, 0.7, 0.8, 0.9):
        pred_or = (base | (prob_all >= th)).astype(int)
        pred_and = (base & (prob_all >= th)).astype(int)
        result["combinations"][f"or_{th}"] = _metrics(y, pred_or, prob_all)
        result["combinations"][f"and_{th}"] = _metrics(y, pred_and, prob_all)
    # Transferencia K-12 → B. subtilis.
    Xb, yb, rowsb, colsb = _xy("subtilis")
    model = make_pipeline(StandardScaler(),
                          LogisticRegression(max_iter=2000, class_weight="balanced"))
    model.fit(X, y)
    prob = model.predict_proba(Xb)[:, 1]
    base_b = np.array([1 if r["baseline"] else 0 for r in rowsb])
    result["transfer_bsu"] = {
        "composition": _metrics(yb, (prob >= 0.5).astype(int), prob),
        "baseline": _metrics(yb, base_b),
        "n": len(yb), "positive": int(yb.sum()),
    }
    for th in (0.5, 0.7, 0.8):
        result["transfer_bsu"][f"or_{th}"] = _metrics(
            yb, (base_b | (prob >= th)).astype(int), prob)
    # Regla simple de longitud: rango de los positivos K-12.
    pos_len = [r["length"] for r in rows if r["label"] == "positive"]
    lo, hi = min(pos_len), max(pos_len)
    length_rule = np.array([1 if lo <= r["length"] <= hi else 0 for r in rows])
    result["length_range_rule"] = {"range": [lo, hi],
                                   "k12": _metrics(y, length_rule)}
    (OUT / "results.json").write_text(json.dumps(result, ensure_ascii=False,
                                                  indent=2), encoding="utf-8")
    print(json.dumps(result, ensure_ascii=False, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
