#!/usr/bin/env python3
"""37 - Umbrales por TF y comparacion con fondo genomico (solo CPU).

Lee los hits PWM/exactos (33), el control de fondo (34), RegulonDB y los
operones. Calcula TP/FP/FN, precision, recall, F1, precision@k, AUC por TF y
comparacion con el fondo para varios umbrales.

Salida:
  data/benchmark/structural_filters/v4/run/motif_thresholds.tsv

Reglas:
  - No modifica 33/34 ni el benchmark principal.
  - No usa GPU. Coste CPU bajo (solo lectura de TSV).
  - Un hit NO es una arista TF->gen. Esto solo mide un escaneo de motivos.
  - No alimenta circuitos ni usa los hits como gold: el gold es RegulonDB.
"""
from __future__ import annotations

import argparse
import bisect
import csv
import json
import math
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
RUN = ROOT / "data/benchmark/structural_filters/v4/run"
TFS = ("GntR", "CytR", "GalR", "LacI", "Zur")
CONF_RANK = {"C": 0, "S": 1, "W": 2}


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
        out.append({"operon_id": oid, "pos": pos, "strand": parts[3],
                    "genes": [g for g in r.get("gene_names", "").split(",") if g]})
    return out


def load_gene2operon(path: Path) -> dict[str, set[str]]:
    g2o: dict[str, set[str]] = defaultdict(set)
    for r in read_tsv(path):
        g = r.get("gene_name", "").strip()
        if g:
            g2o[g].add(r["operon_id"])
    return g2o


def load_targets(path: Path, g2o: dict[str, set[str]], universe: set[str]) -> dict[str, dict]:
    """Dianas curadas TF->gen de RegulonDB, agregadas por operon."""
    out: dict[str, dict] = {}
    for tf in TFS:
        out[tf] = {"pairs": 0, "genes": {}, "ops": set(), "ops_C": set()}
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
                if conf == "C":
                    e["ops_C"].add(o)
    return out


def load_best_hits(path: Path) -> tuple[dict[str, dict[str, dict]], dict[str, int]]:
    """Mejor hit por (TF, operon): el escaneo 33 ya emite uno solo."""
    best: dict[str, dict[str, dict]] = defaultdict(dict)
    counts: Counter = Counter()
    for r in read_tsv(path):
        tf = r["tf"]
        oid = r["operon_id"]
        score = float(r["score"])
        counts[tf] += 1
        cur = best[tf].get(oid)
        if cur is None or score > cur["score"]:
            best[tf][oid] = {"score": score, "start": int(r["start"]),
                             "strand": r["strand"], "seq": r["hit_sequence"],
                             "motif_mode": "exact" if r["motif_type"] == "exact" else "pwm"}
    return best, dict(counts)


def load_background(path: Path) -> list[dict]:
    return [{"window": int(r["window"]), "start": int(r["start"]), "tf": r["tf"],
             "score": float(r["score"]), "strand": r["strand"],
             "seq": r["hit_sequence"]}
            for r in read_tsv(path)]


# ------------------------------------------------------------------- statistics
def count_ge(sorted_vals: list[float], t: float) -> int:
    return len(sorted_vals) - bisect.bisect_left(sorted_vals, t)


def metrics(pos_sorted: list[float], all_sorted: list[float], n_pos: int, t: float) -> dict:
    tp = count_ge(pos_sorted, t)
    n_pred = count_ge(all_sorted, t)
    fp = n_pred - tp
    fn = n_pos - tp
    precision = tp / n_pred if n_pred else None
    recall = tp / n_pos if n_pos else None
    f1 = (2 * precision * recall / (precision + recall)
          if precision and recall and (precision + recall) else 0.0)
    return {"tp": tp, "fp": fp, "fn": fn, "n_pred": n_pred,
            "precision": precision, "recall": recall, "f1": f1}


def f1_optimal(pos_sorted: list[float], all_sorted: list[float], n_pos: int,
               grid: list[float]) -> tuple[float | None, float | None]:
    """Umbral de maximo F1 (en caso de empate, el umbral mas bajo)."""
    if n_pos <= 0:
        return None, None
    best_t, best_f = None, -1.0
    for t in grid:
        m = metrics(pos_sorted, all_sorted, n_pos, t)
        if m["f1"] > best_f + 1e-12:
            best_t, best_f = t, m["f1"]
    if best_f <= 0:
        return None, None
    return best_t, best_f


def mann_whitney_greater(pos: list[float], neg: list[float]):
    """AUC (P(pos>neg)) y p unilateral con aproximacion normal y ties."""
    n1, n2 = len(pos), len(neg)
    if n1 == 0 or n2 == 0:
        return None, None
    combined = sorted([(v, 1) for v in pos] + [(v, 0) for v in neg])
    n = n1 + n2
    rank_sum_pos = 0.0
    tie_term = 0
    i = 0
    while i < n:
        j = i
        while j + 1 < n and combined[j + 1][0] == combined[i][0]:
            j += 1
        avg = (i + j + 2) / 2.0
        t = j - i + 1
        tie_term += t ** 3 - t
        rank_sum_pos += avg * sum(combined[k][1] for k in range(i, j + 1))
        i = j + 1
    u = rank_sum_pos - n1 * (n1 + 1) / 2.0
    mu = n1 * n2 / 2.0
    sigma = math.sqrt(n1 * n2 / 12.0 * ((n + 1) - tie_term / (n * (n - 1))))
    if sigma == 0:
        return None, None
    z = (u - mu - 0.5) / sigma
    p = 0.5 * math.erfc(z / math.sqrt(2.0))
    return u / (n1 * n2), min(1.0, max(0.0, p))


def binom_sf(k: int, n: int, p: float) -> float | None:
    """P(X >= k) con X ~ Binom(n, p)."""
    if n <= 0 or p is None:
        return None
    if k <= 0:
        return 1.0
    if p <= 0:
        return 0.0
    if p >= 1:
        return 1.0
    total = 0.0
    for i in range(k, n + 1):
        total += math.comb(n, i) * (p ** i) * ((1 - p) ** (n - i))
    return min(1.0, total)


def precision_at_k(ranked: list[tuple[float, str]], pos: set[str], k: int) -> float | None:
    if len(ranked) < k:
        return None
    return sum(1 for _, oid in ranked[:k] if oid in pos) / k


# ----------------------------------------------------------------------- format
def ff(v, nd=4) -> str:
    if v is None:
        return "NA"
    return f"{v:.{nd}f}"


def fp_(v) -> str:
    if v is None:
        return "NA"
    return f"{v:.3g}"


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--hits", type=Path, default=RUN / "motif_hits_ecoli.tsv")
    ap.add_argument("--background", type=Path, default=RUN / "motif_background_ecoli.tsv")
    ap.add_argument("--background-json", type=Path,
                    default=RUN / "motif_background_ecoli.json")
    ap.add_argument("--regulondb", type=Path,
                    default=ROOT / "data/regulondb/NetworkRegulatorConfGene.tsv")
    ap.add_argument("--operons", type=Path,
                    default=ROOT / "data/regulation/ecoli_k12/operons.tsv")
    ap.add_argument("--operon-genes", type=Path,
                    default=ROOT / "data/regulation/ecoli_k12/operon_genes.tsv")
    ap.add_argument("--out", type=Path, default=RUN / "motif_thresholds.tsv")
    ap.add_argument("--grid-min", type=float, default=5.0)
    ap.add_argument("--grid-max", type=float, default=35.0)
    ap.add_argument("--grid-step", type=float, default=0.5)
    ap.add_argument("--flank", type=int, default=250,
                    help="flanco del escaneo (33) para marcar fondo cerca de promotor")
    ap.add_argument("--bg-fpr", type=float, default=0.01,
                    help="tasa de ventanas de fondo aceptada al calibrar contra fondo")
    ap.add_argument("--min-targets", type=int, default=10,
                    help="minimo de dianas (operones) para declarar un umbral calibrado")
    ap.add_argument("--top", type=int, default=5)
    a = ap.parse_args()

    operons = load_operons(a.operons)
    universe = {o["operon_id"] for o in operons}
    pos_of = {o["operon_id"]: o for o in operons}
    n_scan = len(universe)

    g2o = load_gene2operon(a.operon_genes)
    targets = load_targets(a.regulondb, g2o, universe)
    best, hit_counts = load_best_hits(a.hits)
    bg = load_background(a.background)
    bg_meta = {"windows": 300, "length": 500}
    if a.background_json.exists():
        bg_meta.update(json.loads(a.background_json.read_text()))
    n_bg_windows = int(bg_meta.get("windows") or (max(r["window"] for r in bg) + 1))

    # El fondo son ventanas aleatorias; parte cae sobre promotores escaneados.
    prom_pos = sorted(o["pos"] for o in operons)

    def near_promoter(start: int) -> bool:
        lo = bisect.bisect_left(prom_pos, start - a.flank)
        hi = bisect.bisect_right(prom_pos, start + a.flank)
        return hi > lo

    real_index = {(tf, h["start"], h["seq"])
                  for tf, d in best.items() for h in d.values()}
    bg_by_tf: dict[str, list[dict]] = defaultdict(list)
    for r in bg:
        r["near_promoter"] = near_promoter(r["start"])
        r["identical_real"] = (r["tf"], r["start"], r["seq"]) in real_index
        bg_by_tf[r["tf"]].append(r)

    grid = []
    t = a.grid_min
    while t <= a.grid_max + 1e-9:
        grid.append(round(t, 2))
        t += a.grid_step

    rows: list[dict] = []
    summary: dict[str, dict] = {}

    for tf in TFS:
        tgt = targets[tf]
        pos = set(tgt["ops"])
        n_pos = len(pos)
        hits_tf = best.get(tf, {})
        all_sorted = sorted(hits_tf[o]["score"] for o in hits_tf)
        pos_sorted = sorted(hits_tf.get(o, {}).get("score", 0.0) for o in pos)
        modes = {h["motif_mode"] for h in hits_tf.values()}
        mode = "exact" if modes == {"exact"} else "pwm"

        ranked = sorted(((h["score"], oid) for oid, h in hits_tf.items()), reverse=True)
        patk = {k: precision_at_k(ranked, pos, k) for k in (1, 5, 10)}

        auc = auc_p = None
        neg_scores = [hits_tf.get(o, {}).get("score", 0.0) for o in universe if o not in pos]
        if mode == "pwm" and n_pos >= 3 and len(hits_tf) >= 2:
            auc, auc_p = mann_whitney_greater(pos_sorted, neg_scores)

        bgs = bg_by_tf.get(tf, [])
        bg_scores = [r["score"] for r in bgs]
        bg_rate = {}
        bg_rate_off = {}
        bg_win = {}
        for th in grid:
            ws = {r["window"] for r in bgs if r["score"] >= th}
            ws_off = {r["window"] for r in bgs if r["score"] >= th and not r["near_promoter"]}
            bg_win[th] = len(ws)
            bg_rate[th] = len(ws) / n_bg_windows if n_bg_windows else None
            bg_rate_off[th] = len(ws_off) / n_bg_windows if n_bg_windows else None

        # --- umbral por F1 (in-sample) y estabilidad LOTO
        t_star, f_star, loto = None, None, []
        if mode == "pwm":
            t_star, f_star = f1_optimal(pos_sorted, all_sorted, n_pos, grid)
            for o in sorted(pos):
                rest = [hits_tf.get(x, {}).get("score", 0.0) for x in pos if x != o]
                t_fold, _ = f1_optimal(sorted(rest), all_sorted, len(rest), grid)
                if t_fold is not None:
                    loto.append(t_fold)
        loto_agreement = (max(Counter(loto).values()) / len(loto)) if loto else None
        loto_min = min(loto) if loto else None
        loto_max = max(loto) if loto else None

        # --- umbral calibrado solo contra fondo (no usa el gold)
        t_bg = None
        if bgs and mode == "pwm":
            for th in grid:
                if bg_rate[th] is not None and bg_rate[th] <= a.bg_fpr:
                    t_bg = th
                    break

        m_star = metrics(pos_sorted, all_sorted, n_pos, t_star) if t_star is not None else None
        m_bg = metrics(pos_sorted, all_sorted, n_pos, t_bg) if t_bg is not None else None

        # --- criterios de calibracion (todos deben cumplirse)
        checks = {
            "exact_only_no_pwm": mode == "exact",
            f"n_targets_lt_{a.min_targets}": n_pos < a.min_targets,
            "auc_lt_0.70": auc is None or auc < 0.70,
            "auc_p_ge_0.05": auc_p is None or auc_p >= 0.05,
            "f1_lt_0.30": m_star is None or m_star["f1"] < 0.30,
            "loto_agreement_lt_0.60": loto_agreement is None or loto_agreement < 0.60,
            f"bg_rate_at_f1_gt_{a.bg_fpr:g}": (
                t_star is None or bg_rate.get(t_star) is None
                or bg_rate[t_star] > a.bg_fpr),
        }
        failed = [k for k, bad in checks.items() if bad]
        calibrated = "yes" if not failed else "no"

        summary[tf] = {
            "motif_mode": mode,
            "n_regulondb_pairs": tgt["pairs"],
            "n_target_genes": len(tgt["genes"]),
            "n_target_operons": n_pos,
            "n_target_operons_conf_C": len(tgt["ops_C"]),
            "n_target_operons_with_hit": sum(1 for o in pos if o in hits_tf),
            "n_hits": hit_counts.get(tf, 0),
            "n_operons_with_hit": len(hits_tf),
            "threshold_f1": t_star,
            "f1_at_threshold": m_star,
            "threshold_bg_fpr": t_bg,
            "metrics_at_bg_threshold": m_bg,
            "bg_fpr_target": a.bg_fpr,
            "loto_thresholds": loto,
            "loto_agreement": loto_agreement,
            "loto_min": loto_min,
            "loto_max": loto_max,
            "auc": auc,
            "auc_p": auc_p,
            "precision_at_k": patk,
            "targets": [
                {"operon": o, "score": hits_tf.get(o, {}).get("score", 0.0),
                 "genes": pos_of[o]["genes"],
                 "conf": [tgt["genes"][g] for g in pos_of[o]["genes"] if g in tgt["genes"]]}
                for o in sorted(pos, key=lambda x: (-hits_tf.get(x, {}).get("score", 0.0), x))
            ],
            "top_hits": [
                {"operon": o, "score": s, "is_target": o in pos,
                 "genes": pos_of[o]["genes"]}
                for s, o in ranked[:a.top]
            ],
            "bg": {
                "n_hits": len(bgs),
                "n_hits_near_promoter": sum(1 for r in bgs if r["near_promoter"]),
                "n_identical_to_real_hit": sum(1 for r in bgs if r["identical_real"]),
                "max_score": max(bg_scores) if bg_scores else None,
                "windows_with_hit": len({r["window"] for r in bgs}),
            },
            "tf_calibrated": calibrated,
            "noncal_reasons": failed,
        }

        # --- filas del TSV
        if mode == "exact":
            ths = sorted({h["score"] for h in hits_tf.values()}) or [a.grid_min]
        else:
            ths = grid
        for th in ths:
            m = metrics(pos_sorted, all_sorted, n_pos, th)
            rate = bg_rate.get(th)
            n_neg = n_scan - n_pos
            exp_tp = (n_pos * rate) if (rate is not None and n_pos) else None
            target_fold = ((m["tp"] / n_pos) / rate) if (rate and n_pos) else None
            fp_rate = (m["fp"] / n_neg) if n_neg else None
            fp_fold = (fp_rate / rate) if (rate and fp_rate is not None) else None
            rows.append({
                "tf": tf,
                "motif_mode": mode,
                "threshold": f"{th:.1f}" if mode == "pwm" else f"{th:.0f}",
                "n_regulondb_pairs": tgt["pairs"],
                "n_target_genes": len(tgt["genes"]),
                "n_target_operons": n_pos,
                "n_target_operons_with_hit": sum(1 for o in pos if o in hits_tf),
                "n_operons_scanned": n_scan,
                "n_hits": hit_counts.get(tf, 0),
                "n_pred": m["n_pred"],
                "tp": m["tp"], "fp": m["fp"], "fn": m["fn"],
                "precision": ff(m["precision"]),
                "recall": ff(m["recall"]),
                "f1": ff(m["f1"]),
                "precision_at_1": ff(patk[1]) if patk[1] is not None else "NA",
                "precision_at_5": ff(patk[5]) if patk[5] is not None else "NA",
                "precision_at_10": ff(patk[10]) if patk[10] is not None else "NA",
                "bg_hits": str(sum(1 for r in bgs if r["score"] >= th)) if bgs else "NA",
                "bg_windows_hit": str(bg_win.get(th, "NA")) if bgs else "NA",
                "bg_rate": ff(rate) if rate is not None else "NA",
                "bg_rate_offprom": ff(bg_rate_off.get(th)) if bgs else "NA",
                "bg_expected_tp": ff(exp_tp, 3) if exp_tp is not None else "NA",
                "p_binom": fp_(binom_sf(m["tp"], n_pos, rate)) if (rate is not None and n_pos) else "NA",
                "fp_rate": ff(fp_rate) if fp_rate is not None else "NA",
                "target_rate_fold": ff(target_fold, 2) if target_fold is not None else "NA",
                "fp_rate_fold": ff(fp_fold, 2) if fp_fold is not None else "NA",
                "is_f1_optimal": "yes" if (t_star is not None and th == t_star) else "no",
                "is_bg1pct_optimal": "yes" if (t_bg is not None and th == t_bg) else "no",
                "loto_agreement": ff(loto_agreement, 2) if loto_agreement is not None else "NA",
                "loto_min": f"{loto_min:.1f}" if loto_min is not None else "NA",
                "loto_max": f"{loto_max:.1f}" if loto_max is not None else "NA",
                "auc": ff(auc) if auc is not None else "NA",
                "auc_p": fp_(auc_p) if auc_p is not None else "NA",
                "tf_calibrated": calibrated,
                "tf_noncal_reasons": "|".join(failed) if failed else "",
            })

    cols = list(rows[0].keys())
    a.out.parent.mkdir(parents=True, exist_ok=True)
    with a.out.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t")
        w.writeheader()
        w.writerows(rows)

    print(json.dumps({"out": str(a.out), "rows": len(rows), "summary": summary},
                     indent=2, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
