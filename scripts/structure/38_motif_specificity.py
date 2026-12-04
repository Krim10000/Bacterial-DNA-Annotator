#!/usr/bin/env python3
"""38 - Modelo simple de especificidad de motivos TF->operon (solo CPU).

Pregunta: dado un hit de PWM ya detectado, ?que probabilidad hay de que el
operon sea una diana curada de ese TF? Se evalua un modelo transparente
(regresion logistica con L2) frente a tres baselines: score PWM solo,
context_score solo y score calibrado contra el fondo genomico.

Unidad de analisis: par (TF, operon) con un hit del escaneo. El escaneo emite
un solo hit (el mejor) por par (TF, operon), asi que cada fila es un hit.

Reglas:
  - Solo CPU; el proceso se baja a nice 19.
  - No modifica hits, contexto, umbrales, benchmark, webapp ni tests.
  - No alimenta circuitos. Un hit NO es una arista TF->gen.
  - No es calibracion: n de dianas = 23 (GntR 7, CytR 11, GalR 5).
  - Validacion: leave-one-operon-out (LOOO). Al dejar fuera un operon se
    eliminan tambien las filas de train que compartan el mismo hit fisico
    (tf, start, strand, hit_sequence), para que ningun hit este en train y
    test a la vez.

Salida:
  data/benchmark/structural_filters/v4/run/motif_specificity.tsv
  (formato largo con columna `section`; ver docs/MOTIF_SPECIFICITY.md)

Uso:
  nice -n 19 python3 scripts/structure/38_motif_specificity.py
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import os
from collections import defaultdict
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
RUN = ROOT / "data/benchmark/structural_filters/v4/run"
PWM_TFS = ("GntR", "CytR", "GalR")
EXACT_TFS = ("LacI", "Zur")
ALL_TFS = PWM_TFS + EXACT_TFS
CONF_RANK = {"C": 0, "S": 1, "W": 2}

# Features del modelo completo. `score_z` se normaliza por TF en cada fold;
# el resto se estandariza con la media/desviacion del train de cada fold.
MODEL_FEATURES = (
    "score_z",
    "context_score",
    "prox_tss",
    "promoter_consensus",
    "gc_hit",
    "entropy_hit",
)
MODEL_FEATURES_NO_GC = tuple(f for f in MODEL_FEATURES if f != "gc_hit")
FEATURE_LABELS = {
    "score_z": "PWM score, z intra-TF",
    "context_score": "context_score (0-7, ordinal)",
    "prox_tss": "proximidad al TSS: 1 - min(|d|,250)/250",
    "promoter_consensus": "promoter_status == consensus",
    "gc_hit": "GC del footprint del hit",
    "entropy_hit": "entropia de Shannon del hit (bits)",
}

COLS = [
    "section", "model", "tf", "feature", "n_features", "n_pos", "n_neg",
    "n_pred", "tp", "fp", "fn", "precision", "recall", "f1",
    "auc", "auc_lo", "auc_hi", "auc_macro", "auc_macro_lo", "auc_macro_hi",
    "precision_at_r", "recall_at_r", "f1_at_r",
    "precision_at_10", "precision_at_25",
    "precision_at_1pct", "recall_at_1pct", "f1_at_1pct",
    "precision_at_bg", "recall_at_bg", "f1_at_bg",
    "coef", "odds_ratio", "coef_sd_loto", "sign_stability", "extra",
]


# --------------------------------------------------------------------------- io
def read_tsv(path: Path) -> list[dict]:
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def load_operons(path: Path) -> list[dict]:
    out = []
    for r in read_tsv(path):
        oid = r["operon_id"]
        parts = oid.split(":")
        if len(parts) < 4:
            continue
        try:
            pos = int(parts[2])
        except ValueError:
            continue
        out.append({
            "operon_id": oid,
            "pos": pos,
            "strand": parts[3],
            "genes": [g for g in r.get("gene_names", "").split(",") if g],
        })
    return out


def load_gene2operon(path: Path) -> dict[str, set[str]]:
    g2o: dict[str, set[str]] = defaultdict(set)
    for r in read_tsv(path):
        gene = r.get("gene_name", "").strip()
        if gene:
            g2o[gene].add(r["operon_id"])
    return g2o


def load_targets(path: Path, g2o: dict[str, set[str]],
                 universe: set[str]) -> dict[str, dict]:
    """Dianas curadas TF->gen de RegulonDB, agregadas por operon.

    Misma convencion que 37_motif_thresholds.py: se usan todos los niveles de
    confianza (C/S/W). El gold es RegulonDB; los hits no son gold.
    """
    out: dict[str, dict] = {}
    for tf in ALL_TFS:
        out[tf] = {
            "pairs": 0,
            "genes": {},
            "ops": set(),
            "ops_C": set(),
            "genes_by_op": defaultdict(set),
            "conf_by_op": defaultdict(set),
        }
    for r in read_tsv(path):
        tf = r["2)regulatorName"].strip()
        if tf not in out:
            continue
        gene = r["6)regulatedName"].strip()
        conf = r["8)confidenceLevel"].strip()
        if not gene:
            continue
        e = out[tf]
        e["pairs"] += 1
        prev = e["genes"].get(gene)
        if prev is None or CONF_RANK.get(conf, 9) < CONF_RANK.get(prev, 9):
            e["genes"][gene] = conf
        for o in g2o.get(gene, ()):
            if o in universe:
                e["ops"].add(o)
                e["genes_by_op"][o].add(gene)
                e["conf_by_op"][o].add(conf)
                if conf == "C":
                    e["ops_C"].add(o)
    return out


# ---------------------------------------------------------------------- model
def sigmoid(z: np.ndarray) -> np.ndarray:
    out = np.empty_like(z, dtype=float)
    pos = z >= 0
    out[pos] = 1.0 / (1.0 + np.exp(-z[pos]))
    ez = np.exp(z[~pos])
    out[~pos] = ez / (1.0 + ez)
    return out


def fit_logistic(X: np.ndarray, y: np.ndarray, l2: float,
                 max_iter: int = 100, tol: float = 1e-9) -> np.ndarray:
    """Regresion logistica con L2 (intercepto no penalizado), Newton/IRLS.

    Objetivo: log-loss total + (l2/2) * ||w||^2. X ya estandarizada.
    l2=1.0 equivale a C=1.0 de sklearn (misma convencion: suma, no media).
    Devuelve w con w[0] = intercepto.
    """
    n, d = X.shape
    Xa = np.column_stack([np.ones(n), X])
    pen = np.full(d + 1, l2, dtype=float)
    pen[0] = 0.0
    w = np.zeros(d + 1, dtype=float)
    for _ in range(max_iter):
        p = sigmoid(Xa @ w)
        wgt = p * (1.0 - p)
        wgt = np.maximum(wgt, 1e-6)  # evita Hessiana singular
        grad = Xa.T @ (p - y) + pen * w
        hess = (Xa * wgt[:, None]).T @ Xa + np.diag(pen)
        hess += np.eye(d + 1) * 1e-9
        try:
            step = np.linalg.solve(hess, grad)
        except np.linalg.LinAlgError:
            step = np.linalg.lstsq(hess, grad, rcond=None)[0]
        w -= step
        if np.max(np.abs(step)) < tol:
            break
    return w


def per_tf_z(score: np.ndarray, tf: np.ndarray, mask: np.ndarray) -> np.ndarray:
    """z-score del PWM dentro de cada TF, con media/sd solo del train."""
    z = np.zeros_like(score, dtype=float)
    for t in PWM_TFS:
        m = mask & (tf == t)
        if not m.any():
            continue
        mu = float(score[m].mean())
        sd = float(score[m].std())
        if sd <= 0:
            sd = 1.0
        z[tf == t] = (score[tf == t] - mu) / sd
    return z


def standardize(X: np.ndarray, train: np.ndarray) -> np.ndarray:
    """Estandariza columnas 1.. con media/sd del train; deja la 0 tal cual."""
    Xs = X.copy()
    mu = X[train, 1:].mean(axis=0)
    sd = X[train, 1:].std(axis=0)
    sd[sd == 0] = 1.0
    Xs[:, 1:] = (X[:, 1:] - mu) / sd
    return Xs


# ------------------------------------------------------------------- metrics
def auc_score(y: np.ndarray, s: np.ndarray) -> float | None:
    n_pos = int(y.sum())
    n_neg = int((1 - y).sum())
    if n_pos == 0 or n_neg == 0:
        return None
    order = np.argsort(s, kind="mergesort")
    sorted_s = s[order]
    ranks = np.empty(len(s), dtype=float)
    i = 0
    while i < len(s):
        j = i
        while j + 1 < len(s) and sorted_s[j + 1] == sorted_s[i]:
            j += 1
        ranks[order[i:j + 1]] = (i + j) / 2.0 + 1.0
        i = j + 1
    u = float(ranks[y == 1].sum()) - n_pos * (n_pos + 1) / 2.0
    return u / (n_pos * n_neg)


def win_stats(s: np.ndarray, y: np.ndarray, tf: np.ndarray) -> dict:
    """AUC pooled (pares intra y cross-TF), macro (media de AUC por TF) y por TF.

    Precalcula, para cada positivo, la fraccion de negativos a los que gana
    (1 si score mayor, 0.5 si empate). Permite bootstrap sin reordenar.
    """
    pos = s[y == 1]
    neg = s[y == 0]
    ptf = tf[y == 1]
    ntf = tf[y == 0]
    W = (pos[:, None] > neg[None, :]).astype(float)
    W += 0.5 * (pos[:, None] == neg[None, :])
    row_all = W.mean(axis=1)
    row_tf = np.empty(len(pos), dtype=float)
    auc_tf: dict[str, float | None] = {}
    for t in PWM_TFS:
        pm = ptf == t
        nm = ntf == t
        if pm.any() and nm.any():
            row_tf[pm] = W[np.ix_(pm, nm)].mean(axis=1)
            auc_tf[t] = float(row_tf[pm].mean())
        else:
            row_tf[pm] = 0.0
            auc_tf[t] = None
    auc_pooled = float(row_all.mean()) if len(row_all) else None
    valid = [v for v in auc_tf.values() if v is not None]
    auc_macro = float(np.mean(valid)) if valid else None
    return {
        "row_all": row_all,
        "row_tf": row_tf,
        "ptf": ptf,
        "auc_pooled": auc_pooled,
        "auc_macro": auc_macro,
        "auc_tf": auc_tf,
    }


def topk_metrics(y: np.ndarray, s: np.ndarray, k: int) -> dict:
    k = int(min(max(k, 1), len(y)))
    order = np.argsort(-s, kind="stable")
    sel = order[:k]
    tp = int(y[sel].sum())
    fp = k - tp
    fn = int(y.sum()) - tp
    prec = tp / k if k else None
    rec = tp / int(y.sum()) if y.sum() else None
    f1 = (2 * prec * rec / (prec + rec)
          if prec is not None and rec is not None and (prec + rec) else 0.0)
    cutoff = s[sel[-1]]
    ties = int((s == cutoff).sum())
    return {"k": k, "tp": tp, "fp": fp, "fn": fn,
            "precision": prec, "recall": rec, "f1": f1,
            "ties_at_cutoff": ties}


def binary_metrics(y: np.ndarray, pred: np.ndarray) -> dict:
    pred = pred.astype(bool)
    tp = int((pred & (y == 1)).sum())
    fp = int((pred & (y == 0)).sum())
    fn = int((~pred & (y == 1)).sum())
    n_pred = tp + fp
    prec = tp / n_pred if n_pred else None
    rec = tp / int(y.sum()) if y.sum() else None
    f1 = (2 * prec * rec / (prec + rec)
          if prec is not None and rec is not None and (prec + rec) else 0.0)
    return {"tp": tp, "fp": fp, "fn": fn, "n_pred": n_pred,
            "precision": prec, "recall": rec, "f1": f1}


def bootstrap_auc(row_all: np.ndarray, row_tf: np.ndarray, ptf: np.ndarray,
                  n_boot: int, seed: int) -> dict:
    """Bootstrap estratificado por TF, remuestreando solo positivos.

    Los negativos quedan fijos; el IC refleja la incertidumbre del lado
    positivo (23 pares), que es la dominante. No es un IC de calibracion.
    """
    rng = np.random.default_rng(seed)
    pos_cols: dict[str, np.ndarray] = {t: np.where(ptf == t)[0] for t in PWM_TFS}
    idx = np.empty((n_boot, len(row_all)), dtype=int)
    col = 0
    for t in PWM_TFS:
        c = pos_cols[t]
        # c son posiciones globales (0..22) de los positivos de esa TF.
        idx[:, col:col + len(c)] = c[
            rng.integers(0, len(c), size=(n_boot, len(c)))]
        col += len(c)
    pooled = row_all[idx].mean(axis=1)
    macro_parts = []
    col = 0
    for t in PWM_TFS:
        c = pos_cols[t]
        macro_parts.append(row_tf[idx[:, col:col + len(c)]].mean(axis=1))
        col += len(c)
    macro = np.mean(np.vstack(macro_parts), axis=0)
    return {"pooled": pooled, "macro": macro}


def percentile_ci(x: np.ndarray) -> tuple[float, float]:
    return (float(np.percentile(x, 2.5)), float(np.percentile(x, 97.5)))


# --------------------------------------------------------------------- output
def ff(v, nd: int = 4):
    if v is None:
        return "NA"
    if isinstance(v, (float, np.floating)):
        if math.isnan(float(v)):
            return "NA"
        return f"{float(v):.{nd}f}"
    return v


def empty_row() -> dict:
    return {c: "NA" for c in COLS}


def json_extra(obj: dict) -> str:
    return json.dumps(obj, ensure_ascii=False, sort_keys=True)


def main() -> int:
    try:
        os.nice(19)  # prioridad CPU baja; si ya esta en 19 no cambia
    except OSError:
        pass

    ap = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--hits", type=Path,
                    default=RUN / "motif_hits_context_fixed.tsv")
    ap.add_argument("--background", type=Path,
                    default=RUN / "motif_background_ecoli.tsv")
    ap.add_argument("--background-json", type=Path,
                    default=RUN / "motif_background_ecoli.json")
    ap.add_argument("--regulondb", type=Path,
                    default=ROOT / "data/regulondb/NetworkRegulatorConfGene.tsv")
    ap.add_argument("--operons", type=Path,
                    default=ROOT / "data/regulation/ecoli_k12/operons.tsv")
    ap.add_argument("--operon-genes", type=Path,
                    default=ROOT / "data/regulation/ecoli_k12/operon_genes.tsv")
    ap.add_argument("--out", type=Path,
                    default=RUN / "motif_specificity.tsv")
    ap.add_argument("--l2", type=float, default=1.0,
                    help="L2 sobre coeficientes estandarizados (intercepto libre)")
    ap.add_argument("--n-boot", type=int, default=2000)
    ap.add_argument("--seed", type=int, default=20261127)
    a = ap.parse_args()

    operons = load_operons(a.operons)
    universe = {o["operon_id"] for o in operons}
    pos_of = {o["operon_id"]: o for o in operons}
    g2o = load_gene2operon(a.operon_genes)
    targets = load_targets(a.regulondb, g2o, universe)

    raw_hits = read_tsv(a.hits)
    pwm_hits = [r for r in raw_hits if r["tf"] in PWM_TFS]
    n_pwm_raw = len(pwm_hits)
    pos_pairs = {(tf, o) for tf in PWM_TFS for o in targets[tf]["ops"]}
    n_pos_targets = len(pos_pairs)

    # --- etiquetas y ambiguedad de asignacion operon<-hit -------------------
    # Un mismo hit fisico puede caer en la ventana de >=2 operones y aparecer
    # como negativo en un operon y positivo en otro. Esas filas negativas se
    # excluyen: no son negativos limpios (el sitio es el mismo).
    pos_phys = {
        (r["tf"], r["start"], r["strand"], r["hit_sequence"])
        for r in pwm_hits if (r["tf"], r["operon_id"]) in pos_pairs
    }
    kept, dropped_ambiguous = [], []
    for r in pwm_hits:
        lab = (r["tf"], r["operon_id"]) in pos_pairs
        pkey = (r["tf"], r["start"], r["strand"], r["hit_sequence"])
        if not lab and pkey in pos_phys:
            dropped_ambiguous.append(r)
        else:
            kept.append(r)
    kept.sort(key=lambda r: (r["tf"], r["operon_id"], int(r["start"])))
    rows = kept
    n = len(rows)

    y = np.array([1 if (r["tf"], r["operon_id"]) in pos_pairs else 0
                  for r in rows], dtype=int)
    tf = np.array([r["tf"] for r in rows])
    operon = np.array([r["operon_id"] for r in rows])
    phys = [(r["tf"], r["start"], r["strand"], r["hit_sequence"]) for r in rows]
    score = np.array([float(r["score"]) for r in rows])
    ctx = np.array([float(r["context_score"]) for r in rows])
    dist = np.array([float(r["dist_to_tss"]) for r in rows])
    prox = 1.0 - np.minimum(np.abs(dist), 250.0) / 250.0
    prom = np.array([1.0 if r["promoter_status"] == "consensus" else 0.0
                     for r in rows])
    gc = np.array([float(r["gc_hit"]) for r in rows])
    ent = np.array([float(r["entropy_hit"]) for r in rows])
    gcf = np.array([float(r["gc_flank25"]) for r in rows])
    entf = np.array([float(r["entropy_flank25"]) for r in rows])
    gcd = np.array([float(r["gc_local_delta"]) for r in rows])

    n_pos = int(y.sum())
    n_neg = n - n_pos
    if n_pos != n_pos_targets:
        print(f"WARN: {n_pos_targets - n_pos} dianas sin hit; quedan fuera "
              "del denominador de recall")

    # --- fondo genomico ------------------------------------------------------
    bg = read_tsv(a.background)
    bg_meta = {"windows": 300, "length": 500}
    if a.background_json.exists():
        bg_meta.update(json.loads(a.background_json.read_text()))
    n_bg_windows = int(bg_meta.get("windows") or 300)
    bg_scores: dict[str, np.ndarray] = {}
    bg_window_max: dict[str, np.ndarray] = {}
    for t in PWM_TFS:
        by_win: dict[int, float] = {}
        for r in bg:
            if r["tf"] != t:
                continue
            w = int(r["window"])
            by_win[w] = max(by_win.get(w, 0.0), float(r["score"]))
        bg_scores[t] = np.array(list(by_win.values()), dtype=float)
        bg_window_max[t] = np.sort(bg_scores[t])

    grid = [round(5.0 + 0.5 * i, 2) for i in range(61)]  # 5.0 .. 35.0
    max_bg_fpr = 0.01
    max_bg_windows = int(math.floor(max_bg_fpr * n_bg_windows))
    bg_threshold: dict[str, float | None] = {}
    for t in PWM_TFS:
        arr = bg_window_max[t]
        th = None
        for cand in grid:
            n_ge = int((arr >= cand).sum())
            if n_ge <= max_bg_windows:
                th = cand
                break
        bg_threshold[t] = th

    def bg_pvalue(t: str, s: float) -> float:
        arr = bg_window_max[t]
        n_ge = int((arr >= s).sum())
        return (n_ge + 1.0) / (n_bg_windows + 1.0)

    bg_score = np.array([-math.log10(bg_pvalue(r["tf"], float(r["score"])))
                         for r in rows])
    bg_thr_per_row = np.array([bg_threshold[r["tf"]] for r in rows])
    bg_pred = np.array([float(s >= th) if th is not None else 0.0
                        for s, th in zip(score, bg_thr_per_row)])

    # --- LOOO ----------------------------------------------------------------
    phys_to_idx: dict[tuple, list[int]] = defaultdict(list)
    for i, p in enumerate(phys):
        phys_to_idx[p].append(i)
    operons_with_hits = sorted(set(operon.tolist()))

    oof = {name: np.zeros(n, dtype=float)
           for name in ("score_only", "score_context", "full", "full_no_gc")}
    oof["score_raw"] = score.copy()
    oof["context_only"] = ctx.copy()
    oof["background"] = bg_score.copy()
    oof["background_threshold"] = bg_pred.copy()

    leak_removed_total = 0
    leak_removed_max = 0

    for op in operons_with_hits:
        test = operon == op
        test_phys = {phys[i] for i in np.flatnonzero(test)}
        leak_idx = [j for p in test_phys for j in phys_to_idx.get(p, [])]
        leak = np.zeros(n, dtype=bool)
        if leak_idx:
            leak[np.array(sorted(set(leak_idx)), dtype=int)] = True
        leak &= ~test
        leak_removed_total += int(leak.sum())
        leak_removed_max = max(leak_removed_max, int(leak.sum()))
        train = ~test & ~leak
        assert not np.any(train & test)
        z = per_tf_z(score, tf, train)
        oof["score_only"][test] = z[test]

        Xraw = np.column_stack([z, ctx, prox, prom, gc, ent])
        Xs = standardize(Xraw, train)
        w_full = fit_logistic(Xs[train], y[train].astype(float), a.l2)
        oof["full"][test] = sigmoid(
            np.column_stack([np.ones(test.sum()), Xs[test]]) @ w_full)
        w_sc = fit_logistic(Xs[train][:, :2], y[train].astype(float), a.l2)
        oof["score_context"][test] = sigmoid(
            np.column_stack([np.ones(test.sum()), Xs[test][:, :2]]) @ w_sc)
        idx_no_gc = [0, 1, 2, 3, 5]  # score_z, context, prox, promoter, entropy
        w_ng = fit_logistic(Xs[train][:, idx_no_gc], y[train].astype(float),
                            a.l2)
        oof["full_no_gc"][test] = sigmoid(
            np.column_stack([np.ones(test.sum()), Xs[test][:, idx_no_gc]])
            @ w_ng)

    # Comprobacion de fuga: ningun hit fisico en train y test a la vez.
    # (se comprueba de forma agregada con el conteo de filas eliminadas)
    oof_complete = all(np.isfinite(oof[k]).all() for k in
                       ("score_only", "score_context", "full", "full_no_gc"))
    assert oof_complete, "OOF incompleto"

    # --- modelos y metricas --------------------------------------------------
    model_scores = {
        "score_raw": score,
        "score_only": oof["score_only"],
        "context_only": oof["context_only"],
        "background": oof["background"],
        "score_context": oof["score_context"],
        "full": oof["full"],
        "full_no_gc": oof["full_no_gc"],
    }
    model_nfeat = {
        "score_raw": 1, "score_only": 1, "context_only": 1, "background": 1,
        "background_threshold": 1, "score_context": 2, "full": 6,
        "full_no_gc": 5,
    }

    r_budget = n_pos
    k_1pct = max(1, int(math.ceil(0.01 * n)))
    k_bg = binary_metrics(y, bg_pred)["n_pred"]

    stats, boots = {}, {}
    for name, s in model_scores.items():
        ws = win_stats(s, y, tf)
        stats[name] = ws
        boots[name] = bootstrap_auc(ws["row_all"], ws["row_tf"], ws["ptf"],
                                    a.n_boot, a.seed)

    out: list[dict] = []

    # --- cv_pooled -----------------------------------------------------------
    for name in ("score_raw", "score_only", "context_only", "background",
                 "background_threshold", "score_context", "full",
                 "full_no_gc"):
        s = (bg_pred if name == "background_threshold" else model_scores[name])
        row = empty_row()
        row.update({
            "section": "cv_pooled", "model": name, "tf": "all",
            "feature": "", "n_features": model_nfeat[name],
            "n_pos": n_pos, "n_neg": n_neg,
        })
        if name == "background_threshold":
            bm = binary_metrics(y, s)
            row.update({
                "n_pred": bm["n_pred"], "tp": bm["tp"], "fp": bm["fp"],
                "fn": bm["fn"], "precision": ff(bm["precision"]),
                "recall": ff(bm["recall"]), "f1": ff(bm["f1"]),
            })
            row["extra"] = json_extra({
                "thresholds": {t: bg_threshold[t] for t in PWM_TFS},
                "bg_window_fpr_max": max_bg_fpr,
                "n_bg_windows": n_bg_windows,
            })
        else:
            ws = stats[name]
            tm_r = topk_metrics(y, s, r_budget)
            tm_10 = topk_metrics(y, s, 10)
            tm_25 = topk_metrics(y, s, 25)
            tm_1 = topk_metrics(y, s, k_1pct)
            tm_bg = topk_metrics(y, s, k_bg)
            lo, hi = percentile_ci(boots[name]["pooled"])
            mlo, mhi = percentile_ci(boots[name]["macro"])
            row.update({
                "auc": ff(ws["auc_pooled"]), "auc_lo": ff(lo),
                "auc_hi": ff(hi), "auc_macro": ff(ws["auc_macro"]),
                "auc_macro_lo": ff(mlo), "auc_macro_hi": ff(mhi),
                "precision_at_r": ff(tm_r["precision"]),
                "recall_at_r": ff(tm_r["recall"]),
                "f1_at_r": ff(tm_r["f1"]),
                "precision_at_10": ff(tm_10["precision"]),
                "precision_at_25": ff(tm_25["precision"]),
                "precision_at_1pct": ff(tm_1["precision"]),
                "recall_at_1pct": ff(tm_1["recall"]),
                "f1_at_1pct": ff(tm_1["f1"]),
                "precision_at_bg": ff(tm_bg["precision"]),
                "recall_at_bg": ff(tm_bg["recall"]),
                "f1_at_bg": ff(tm_bg["f1"]),
                "extra": json_extra({
                    "r_budget": r_budget, "k_1pct": k_1pct,
                    "k_bg_matched": k_bg,
                    "macro_precision_at_r": float(np.mean([
                        topk_metrics(y[tf == t], s[tf == t],
                                     int(y[tf == t].sum()))["precision"]
                        for t in PWM_TFS])),
                    "macro_recall_at_r": float(np.mean([
                        topk_metrics(y[tf == t], s[tf == t],
                                     int(y[tf == t].sum()))["recall"]
                        for t in PWM_TFS])),
                    "ties_at_r": tm_r["ties_at_cutoff"],
                    "ties_at_1pct": tm_1["ties_at_cutoff"],
                    "n_candidates": n,
                }),
            })
        out.append(row)

    # --- cv_per_tf -----------------------------------------------------------
    for name in ("score_raw", "score_only", "context_only", "background",
                 "background_threshold", "score_context", "full",
                 "full_no_gc"):
        s = (bg_pred if name == "background_threshold" else model_scores[name])
        for t in PWM_TFS:
            m = tf == t
            row = empty_row()
            row.update({
                "section": "cv_per_tf", "model": name, "tf": t,
                "feature": "", "n_features": model_nfeat[name],
                "n_pos": int(y[m].sum()), "n_neg": int(m.sum() - y[m].sum()),
            })
            if name == "background_threshold":
                bm = binary_metrics(y[m], s[m])
                row.update({
                    "n_pred": bm["n_pred"], "tp": bm["tp"], "fp": bm["fp"],
                    "fn": bm["fn"], "precision": ff(bm["precision"]),
                    "recall": ff(bm["recall"]), "f1": ff(bm["f1"]),
                })
            else:
                r_tf = int(y[m].sum())
                k_tf = max(1, int(math.ceil(0.01 * m.sum())))
                tm_r = topk_metrics(y[m], s[m], r_tf)
                tm_10 = topk_metrics(y[m], s[m], 10)
                tm_25 = topk_metrics(y[m], s[m], 25)
                tm_1 = topk_metrics(y[m], s[m], k_tf)
                k_bg_tf = binary_metrics(y[m], bg_pred[m])["n_pred"]
                tm_bg = topk_metrics(y[m], s[m], k_bg_tf)
                row.update({
                    "auc": ff(stats[name]["auc_tf"][t]),
                    "precision_at_r": ff(tm_r["precision"]),
                    "recall_at_r": ff(tm_r["recall"]),
                    "f1_at_r": ff(tm_r["f1"]),
                    "precision_at_10": ff(tm_10["precision"]),
                    "precision_at_25": ff(tm_25["precision"]),
                    "precision_at_1pct": ff(tm_1["precision"]),
                    "recall_at_1pct": ff(tm_1["recall"]),
                    "f1_at_1pct": ff(tm_1["f1"]),
                    "precision_at_bg": ff(tm_bg["precision"]),
                    "recall_at_bg": ff(tm_bg["recall"]),
                    "f1_at_bg": ff(tm_bg["f1"]),
                    "extra": json_extra({
                        "r_budget": r_tf, "k_1pct": k_tf,
                        "k_bg_matched": k_bg_tf,
                        "ties_at_r": tm_r["ties_at_cutoff"],
                    }),
                })
            out.append(row)

    # --- delta AUC (bootstrap pareado sobre positivos) ----------------------
    delta_pairs = [
        ("full_minus_score_only", "full", "score_only"),
        ("score_context_minus_score_only", "score_context", "score_only"),
        ("full_minus_score_context", "full", "score_context"),
        ("background_minus_score_only", "background", "score_only"),
        ("score_only_minus_score_raw", "score_only", "score_raw"),
        ("full_no_gc_minus_score_only", "full_no_gc", "score_only"),
        ("full_minus_full_no_gc", "full", "full_no_gc"),
        ("full_minus_score_raw", "full", "score_raw"),
        ("full_no_gc_minus_score_raw", "full_no_gc", "score_raw"),
    ]
    for label, m1, m2 in delta_pairs:
        d_pooled = boots[m1]["pooled"] - boots[m2]["pooled"]
        d_macro = boots[m1]["macro"] - boots[m2]["macro"]
        plo, phi = percentile_ci(d_pooled)
        mlo, mhi = percentile_ci(d_macro)
        row = empty_row()
        row.update({
            "section": "delta_auc", "model": label, "tf": "all",
            "n_features": "", "n_pos": n_pos, "n_neg": n_neg,
            "auc": ff(stats[m1]["auc_pooled"] - stats[m2]["auc_pooled"]),
            "auc_lo": ff(plo), "auc_hi": ff(phi),
            "auc_macro": ff(stats[m1]["auc_macro"] - stats[m2]["auc_macro"]),
            "auc_macro_lo": ff(mlo), "auc_macro_hi": ff(mhi),
            "extra": json_extra({
                "p_delta_pooled_gt0": float(np.mean(d_pooled > 0)),
                "p_delta_macro_gt0": float(np.mean(d_macro > 0)),
                "n_boot": a.n_boot,
            }),
        })
        out.append(row)

    # --- coeficientes --------------------------------------------------------
    z_all = per_tf_z(score, tf, np.ones(n, dtype=bool))
    Xraw_all = np.column_stack([z_all, ctx, prox, prom, gc, ent])
    Xs_all = standardize(Xraw_all, np.ones(n, dtype=bool))
    w_full_all = fit_logistic(Xs_all, y.astype(float), a.l2)
    w_sc_all = fit_logistic(Xs_all[:, :2], y.astype(float), a.l2)
    idx_no_gc = [0, 1, 2, 3, 5]
    w_ng_all = fit_logistic(Xs_all[:, idx_no_gc], y.astype(float), a.l2)

    # LOTO: un fold por operon diana; coeficientes estandarizados por fold.
    target_operons = sorted({o for _, o in pos_pairs})
    coef_folds: list[np.ndarray] = []
    for op in target_operons:
        test = operon == op
        test_phys = {phys[i] for i in np.flatnonzero(test)}
        leak_idx = [j for p in test_phys for j in phys_to_idx.get(p, [])]
        leak = np.zeros(n, dtype=bool)
        if leak_idx:
            leak[np.array(sorted(set(leak_idx)), dtype=int)] = True
        leak &= ~test
        train = ~test & ~leak
        z = per_tf_z(score, tf, train)
        X = np.column_stack([z, ctx, prox, prom, gc, ent])
        Xs = standardize(X, train)
        coef_folds.append(fit_logistic(Xs[train], y[train].astype(float),
                                       a.l2)[1:])
    coef_folds_arr = np.vstack(coef_folds)

    def add_coef_rows(model: str, w: np.ndarray, folds: np.ndarray | None):
        if model == "full":
            names = ["_intercept"] + list(MODEL_FEATURES)
        elif model == "full_no_gc":
            names = ["_intercept"] + list(MODEL_FEATURES_NO_GC)
        else:
            names = ["_intercept", "score_z", "context_score"]
        for i, name in enumerate(names):
            row = empty_row()
            row.update({
                "section": "coefficient", "model": model, "tf": "all",
                "feature": name, "n_features": model_nfeat[model],
                "n_pos": n_pos, "n_neg": n_neg,
            })
            coef = float(w[i])
            row["coef"] = ff(coef)
            if name != "_intercept":
                row["odds_ratio"] = ff(math.exp(coef))
            if folds is not None and name != "_intercept":
                col = i - 1
                sd = float(np.std(folds[:, col], ddof=1))
                row["coef_sd_loto"] = ff(sd)
                same = np.mean(np.sign(folds[:, col]) == np.sign(coef))
                row["sign_stability"] = ff(float(same))
            row["extra"] = json_extra({
                "loto_folds": len(folds) if folds is not None else 0,
                "features": names[1:],
            })
            out.append(row)

    add_coef_rows("full", w_full_all, coef_folds_arr)
    add_coef_rows("score_context", w_sc_all, None)
    add_coef_rows("full_no_gc", w_ng_all, None)

    # --- AUC univariante de cada feature ------------------------------------
    feat_arrays = {
        "score_raw": score,
        "score_z": z_all,
        "context_score": ctx,
        "prox_tss": prox,
        "promoter_consensus": prom,
        "gc_hit": gc,
        "entropy_hit": ent,
        "gc_flank25": gcf,
        "entropy_flank25": entf,
        "gc_local_delta": gcd,
    }
    for name, s in feat_arrays.items():
        row = empty_row()
        au = auc_score(y, s)
        per_tf = {t: auc_score(y[tf == t], s[tf == t]) for t in PWM_TFS}
        valid = [v for v in per_tf.values() if v is not None]
        row.update({
            "section": "feature_auc", "model": "univariate", "tf": "all",
            "feature": name, "n_features": 1, "n_pos": n_pos, "n_neg": n_neg,
            "auc": ff(au),
            "auc_macro": ff(float(np.mean(valid)) if valid else None),
            "extra": json_extra({t: per_tf[t] for t in PWM_TFS}),
        })
        out.append(row)
        for t in PWM_TFS:
            row = empty_row()
            row.update({
                "section": "feature_auc_tf", "model": "univariate", "tf": t,
                "feature": name, "n_features": 1,
                "n_pos": int(y[tf == t].sum()),
                "n_neg": int((tf == t).sum() - y[tf == t].sum()),
                "auc": ff(per_tf[t]),
            })
            out.append(row)

    # --- detalle LOTO de cada diana -----------------------------------------
    full_s = oof["full"]
    for tf_name, op in sorted(pos_pairs):
        m_tf = tf == tf_name
        idx = np.flatnonzero(m_tf)
        order = idx[np.argsort(-full_s[m_tf], kind="stable")]
        rank = int(np.flatnonzero(order == np.flatnonzero(
            m_tf & (operon == op))[0])[0]) + 1
        i = int(np.flatnonzero(m_tf & (operon == op))[0])
        r_tf = int(y[m_tf].sum())
        row = empty_row()
        row.update({
            "section": "loto_target", "model": "full", "tf": tf_name,
            "feature": op, "n_features": 6, "n_pos": 1, "n_neg": "",
            "extra": json_extra({
                "operon": op,
                "genes": pos_of[op]["genes"],
                "target_genes": sorted(targets[tf_name]["genes_by_op"].get(op, [])),
                "confidence": sorted(targets[tf_name]["conf_by_op"].get(op, [])),
                "score": float(score[i]),
                "score_z_full": float(z_all[i]),
                "context_score": float(ctx[i]),
                "dist_to_tss": float(dist[i]),
                "promoter_status": rows[i]["promoter_status"],
                "gc_hit": float(gc[i]),
                "entropy_hit": float(ent[i]),
                "oof_score": float(full_s[i]),
                "rank_in_tf": rank,
                "n_tf_candidates": int(m_tf.sum()),
                "in_top_r": bool(rank <= r_tf),
                "top_r": r_tf,
            }),
        })
        out.append(row)

    # --- modo exacto (LacI/Zur): descriptivo, fuera del modelo --------------
    exact_rows = [r for r in raw_hits if r["motif_type"] == "exact"]
    for tf_name in EXACT_TFS:
        hits_tf = [r for r in exact_rows if r["tf"] == tf_name]
        tgt = targets[tf_name]["ops"]
        hit_ops = {r["operon_id"] for r in hits_tf}
        tp = len(hit_ops & tgt)
        fp = len(hit_ops - tgt)
        fn = len(tgt - hit_ops)
        n_pred = len(hits_tf)
        prec = tp / n_pred if n_pred else None
        rec = tp / len(tgt) if tgt else None
        f1 = (2 * prec * rec / (prec + rec)
              if prec is not None and rec is not None and (prec + rec) else 0.0)
        row = empty_row()
        row.update({
            "section": "exact_mode", "model": "exact", "tf": tf_name,
            "feature": "exact_match", "n_features": 1,
            "n_pos": len(tgt), "n_neg": "", "n_pred": n_pred,
            "tp": tp, "fp": fp, "fn": fn,
            "precision": ff(prec), "recall": ff(rec), "f1": ff(f1),
            "extra": json_extra({
                "n_hits": len(hits_tf),
                "n_target_operons": len(tgt),
                "n_target_with_hit": tp,
                "hits": [{
                    "operon": r["operon_id"],
                    "genes": r["operon_gene_names"],
                    "score": float(r["score"]),
                    "dist_to_tss": float(r["dist_to_tss"]),
                    "promoter_status": r["promoter_status"],
                    "context_score": int(r["context_score"]),
                    "is_target": r["operon_id"] in tgt,
                } for r in hits_tf],
            }),
        })
        out.append(row)
    # exacto agregado (solo descriptivo; TFs distintos)
    all_exact_ops = {(r["tf"], r["operon_id"]) for r in exact_rows}
    all_exact_tgt = {(t, o) for t in EXACT_TFS for o in targets[t]["ops"]}
    tp = len(all_exact_ops & all_exact_tgt)
    row = empty_row()
    row.update({
        "section": "exact_mode", "model": "exact", "tf": "all",
        "feature": "exact_match", "n_features": 1,
        "n_pos": len(all_exact_tgt), "n_neg": "",
        "n_pred": len(all_exact_ops), "tp": tp,
        "fp": len(all_exact_ops - all_exact_tgt),
        "fn": len(all_exact_tgt - all_exact_ops),
        "precision": ff(tp / len(all_exact_ops)) if all_exact_ops else "NA",
        "recall": ff(tp / len(all_exact_tgt)) if all_exact_tgt else "NA",
        "f1": ff(2 * tp / (len(all_exact_ops) + len(all_exact_tgt)))
        if (all_exact_ops and all_exact_tgt) else "NA",
        "extra": json_extra({
            "note": "LacI/Zur usan motivo exacto (largo 21/33), no PWM; "
                    "no comparable con score PWM ni con fondo. n=6 dianas",
        }),
    })
    out.append(row)

    # --- detalle del fondo por TF -------------------------------------------
    for t in PWM_TFS:
        m = tf == t
        s = score[m]
        th = bg_threshold[t]
        pred = s >= th if th is not None else np.zeros(len(s), dtype=bool)
        bm = binary_metrics(y[m], pred)
        arr = bg_window_max[t]
        n_ge = int((arr >= th).sum()) if th is not None else 0
        tgt_rate = (bm["tp"] / int(y[m].sum())) if y[m].sum() else None
        row = empty_row()
        row.update({
            "section": "background_tf", "model": "background", "tf": t,
            "feature": "pwm_score_threshold", "n_features": 1,
            "n_pos": int(y[m].sum()), "n_neg": int(m.sum() - y[m].sum()),
            "n_pred": bm["n_pred"], "tp": bm["tp"], "fp": bm["fp"],
            "fn": bm["fn"], "precision": ff(bm["precision"]),
            "recall": ff(bm["recall"]), "f1": ff(bm["f1"]),
            "extra": json_extra({
                "threshold": th,
                "bg_window_rate_at_threshold": n_ge / n_bg_windows,
                "bg_windows_with_hit_at_threshold": n_ge,
                "n_bg_windows": n_bg_windows,
                "n_bg_hits": int(len(bg_scores[t])),
                "max_bg_score": float(arr.max()) if len(arr) else None,
                "target_detection_rate": tgt_rate,
                "target_vs_bg_fold": (tgt_rate / (n_ge / n_bg_windows))
                if tgt_rate is not None and n_ge else None,
                "max_bg_fpr": max_bg_fpr,
            }),
        })
        out.append(row)

    # --- resumen de datos ----------------------------------------------------
    row = empty_row()
    row.update({
        "section": "data_summary", "model": "input", "tf": "all",
        "feature": "counts", "n_pos": n_pos, "n_neg": n_neg,
        "extra": json_extra({
            "pwm_hits_raw": n_pwm_raw,
            "pwm_hits_used": n,
            "ambiguous_negative_rows_dropped": len(dropped_ambiguous),
            "n_target_pairs": n_pos_targets,
            "n_candidate_operons": len(operons_with_hits),
            "targets_by_tf": {t: len(targets[t]["ops"]) for t in PWM_TFS},
            "targets_by_tf_conf_C": {t: len(targets[t]["ops_C"])
                                     for t in PWM_TFS},
            "n_bg_windows": n_bg_windows,
            "n_bg_hits": {t: int(len(bg_scores[t])) for t in PWM_TFS},
            "loo_folds": len(operons_with_hits),
            "loto_folds": len(target_operons),
            "leak_rows_removed_total": leak_removed_total,
            "leak_rows_removed_max_per_fold": leak_removed_max,
            "l2": a.l2,
            "seed": a.seed,
            "n_boot": a.n_boot,
        }),
    })
    out.append(row)

    # --- escribir TSV --------------------------------------------------------
    a.out.parent.mkdir(parents=True, exist_ok=True)
    with a.out.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=COLS, delimiter="\t",
                           extrasaction="ignore")
        w.writeheader()
        w.writerows(out)

    # --- resumen por stdout --------------------------------------------------
    summary = {
        "out": str(a.out),
        "rows_tsv": len(out),
        "data": {
            "pwm_hits_raw": n_pwm_raw,
            "pwm_hits_used": n,
            "positives": n_pos,
            "negatives": n_neg,
            "ambiguous_negative_rows_dropped": len(dropped_ambiguous),
            "targets_by_tf": {t: len(targets[t]["ops"]) for t in PWM_TFS},
            "candidate_operons": len(operons_with_hits),
            "loo_folds": len(operons_with_hits),
            "loto_folds": len(target_operons),
            "leak_rows_removed_total": leak_removed_total,
            "leak_rows_removed_max_per_fold": leak_removed_max,
        },
        "background": {
            t: {"threshold": bg_threshold[t],
                "n_bg_hits": int(len(bg_scores[t])),
                "n_bg_windows": n_bg_windows}
            for t in PWM_TFS
        },
        "cv_pooled": {
            name: {
                "auc": stats[name]["auc_pooled"],
                "auc_macro": stats[name]["auc_macro"],
                "precision_at_r": topk_metrics(y, model_scores[name],
                                               r_budget)["precision"],
                "precision_at_1pct": topk_metrics(y, model_scores[name],
                                                  k_1pct)["precision"],
            }
            for name in model_scores
        },
        "background_threshold": binary_metrics(y, bg_pred),
        "coefficients_full": {
            name: float(w_full_all[i + 1])
            for i, name in enumerate(MODEL_FEATURES)
        },
        "coefficients_full_no_gc": {
            name: float(w_ng_all[i + 1])
            for i, name in enumerate(MODEL_FEATURES_NO_GC)
        },
        "coefficients_loto_sd": {
            name: float(np.std(coef_folds_arr[:, i], ddof=1))
            for i, name in enumerate(MODEL_FEATURES)
        },
        "exact_mode": {
            "n_exact_hits": len(exact_rows),
            "tp": tp,
        },
    }
    print(json.dumps(summary, indent=2, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
