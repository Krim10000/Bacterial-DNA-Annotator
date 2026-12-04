#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Cruza PWM de TF, sigma, función y regulón curado para priorizar CASES.

No usa la etiqueta curada como feature del score: la usa solo para evaluar.
El score es evidencia independiente:
  - percentil PWM (compatibilidad de secuencia)
  - z del PWM normalizado
  - confianza del sigma en el operón diana
  - función/pathway disponible en el operón diana

Uso:
    python scripts/sigma/94_cross_evidence.py --genome ecoli_k12
    python scripts/sigma/94_cross_evidence.py --selftest
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import sys
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

VERSION = "1.0.0"
W_PCT = 0.60
W_Z = 0.25
W_SIGMA = 0.10
W_FUNC = 0.05


def _read(path: Path) -> list[dict[str, str]]:
    if not path.exists():
        return []
    with path.open(encoding="utf-8", errors="replace", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _f(v: Any, d: float = 0.0) -> float:
    try:
        return float(v)
    except (TypeError, ValueError):
        return d


def _sigma_support(label: str, status: str) -> float:
    lab = (label or "").lower()
    st = (status or "").lower()
    if lab == "sospecha_fuerte":
        return 1.0
    if lab == "sospecha_media":
        return 0.7
    if lab == "sospecha_baja":
        return 0.35
    if st == "assigned":
        return 0.5
    return 0.0


def score(pct: float, z: float, sigma_conf: float, func: float) -> float:
    zn = 1.0 / (1.0 + math.exp(-(z - 1.0) / 1.5))  # z~1 -> 0.5
    return round(W_PCT * pct + W_Z * zn + W_SIGMA * sigma_conf + W_FUNC * func, 5)


def build(data_root: Path, genome: str) -> dict[str, Any]:
    sites = _read(data_root / "sigma" / "tf_scan" / "tf_sites.tsv")
    cases = _read(data_root / "sigma" / "cases" / genome / "regulondb_cases.tsv")
    sigma = {r.get("operon_id", ""): r for r in _read(
        data_root / "sigma" / "regulon" / genome / "sigma_regulon.tsv") if r.get("operon_id")}
    # fallback a sigma_promoters si no hay regulón
    if not sigma:
        sigma = {r.get("operon_id", ""): r for r in _read(
            data_root / "sigma" / genome / "sigma_promoters.tsv") if r.get("operon_id")}
    curated = {(r.get("tf", "").lower(), r.get("target_operon", ""))
               for r in cases}
    curated_sign = defaultdict(set)
    for r in cases:
        curated_sign[(r.get("tf", "").lower(), r.get("target_operon", ""))].add(r.get("sign", ""))

    rows = []
    for r in sites:
        tf = r.get("tf", "")
        op = r.get("operon_id", "")
        pct = _f(r.get("percentile"))
        z = _f(r.get("z"))
        s = sigma.get(op, {})
        sc = _sigma_support(s.get("confidence_label", ""), s.get("sigma_status", ""))
        func = 1.0 if (s.get("target_functions") or s.get("pathway_context") == "yes") else 0.0
        cs = score(pct, z, sc, func)
        key = (tf.lower(), op)
        rows.append({
            "genome": genome,
            "tf": tf,
            "operon_id": op,
            "operon_label": r.get("operon_label", ""),
            "pwm_rank": r.get("rank", ""),
            "pwm_score": r.get("score", ""),
            "pwm_z": z,
            "pwm_pct": pct,
            "sigma": s.get("sigma", ""),
            "sigma_confidence": s.get("confidence_label", ""),
            "sigma_support": sc,
            "function_support": func,
            "pathway_context": s.get("pathway_context", "not_available"),
            "cross_score": cs,
            "curated_pair": "yes" if key in curated else "no",
            "curated_signs": ",".join(sorted(curated_sign.get(key, set()))) or "not_available",
            "status": "cross_evidence_candidate" if key not in curated else "curated_anchor",
        })
    rows.sort(key=lambda x: (-x["cross_score"], -x["pwm_z"], x["tf"], x["operon_id"]))
    for i, r in enumerate(rows, 1):
        r["cross_rank"] = i
    return {"version": VERSION, "genome": genome, "n_sites": len(sites),
            "n_cases": len(cases), "n_rows": len(rows),
            "n_curated_pairs": len(curated), "rows": rows}


COLS = ["cross_rank", "genome", "tf", "operon_id", "operon_label",
        "pwm_rank", "pwm_score", "pwm_z", "pwm_pct", "sigma",
        "sigma_confidence", "sigma_support", "function_support",
        "pathway_context", "cross_score", "curated_pair", "curated_signs",
        "status"]


def _write(path: Path, rows: list[dict], cols: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        fh.write("\t".join(cols) + "\n")
        for row in rows:
            fh.write("\t".join(str(row.get(c, "")).replace("\t", " ")
                              .replace("\n", " ") for c in cols) + "\n")


def evaluate(rows: list[dict[str, Any]], k: int = 3) -> dict[str, Any]:
    """Precision/recall top-k por TF y por operón, sin usar la etiqueta en el score."""
    by_tf = defaultdict(list)
    by_op = defaultdict(list)
    for r in rows:
        by_tf[r["tf"]].append(r)
        by_op[r["operon_id"]].append(r)
    out = {}
    for mode, groups in (("per_tf", by_tf), ("per_operon", by_op)):
        preds = set()
        for g, rs in groups.items():
            for r in sorted(rs, key=lambda x: -x["cross_score"])[:k]:
                preds.add((r["tf"].lower(), r["operon_id"]))
        truth = {(r["tf"].lower(), r["operon_id"])
                 for r in rows if r["curated_pair"] == "yes"}
        tp = len(preds & truth)
        out[mode] = {
            "k": k, "n_pred": len(preds), "n_truth": len(truth), "tp": tp,
            "precision": tp / len(preds) if preds else None,
            "recall": tp / len(truth) if truth else None,
            "f1": (2 * tp / (len(preds) + len(truth))
                   if preds and truth else None),
        }
    return out


def _report(res: dict[str, Any], metrics: dict[str, Any]) -> str:
    lines = [f"# Cruce de evidencia — {res['genome']}", "",
             f"Pares: {res['n_rows']} · CASES curados: {res['n_cases']} · "
             f"pares curados: {res['n_curated_pairs']}", "",
             "## Score", "",
             f"`0.60×pct + 0.25×sigmoid(z) + 0.10×sigma + 0.05×función`", "",
             "## Métricas top-k", "",
             "| modo | k | pred | verdad | TP | P | R | F1 |",
             "|---|---:|---:|---:|---:|---:|---:|---:|"]
    for k, mm in metrics.items():
        for mode, m in mm.items():
            lines.append(f"| {mode} | {m['k']} | {m['n_pred']} | {m['n_truth']} | "
                         f"{m['tp']} | {m['precision']} | {m['recall']} | {m['f1']} |")
    lines += ["", "## Límites", "",
              "El score no usa la etiqueta curada; `curated_pair` solo evalúa.",
              "Sin expresión/condición no se valida el CASE.",
              "El sigma puede ser ambiguo; su soporte es una prior, no una prueba.",
              "El cruce prioriza; no confirma unión ni función.",
              ""]
    return "\n".join(lines)


def selftest() -> str:
    assert score(1.0, 3.0, 1.0, 1.0) > score(0.5, 1.0, 0.0, 0.0)
    assert abs(score(0.0, 0.0, 0.0, 0.0)) < 0.1
    rows = [
        {"tf": "A", "operon_id": "o1", "cross_score": 0.9, "curated_pair": "yes"},
        {"tf": "A", "operon_id": "o2", "cross_score": 0.8, "curated_pair": "no"},
    ]
    m = evaluate(rows, k=1)
    assert m["per_tf"]["tp"] == 1
    return "cruce de evidencia OK"


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--genome", default="ecoli_k12")
    ap.add_argument("--out", type=Path, default=ROOT / "data" / "sigma" / "cross")
    ap.add_argument("--selftest", action="store_true")
    args = ap.parse_args(argv)
    if args.selftest:
        print(selftest()); return 0
    res = build(ROOT / "data", args.genome)
    metrics = {k: evaluate(res["rows"], k) for k in (1, 3, 5)}
    out = args.out / args.genome
    _write(out / "cross_candidates.tsv", res["rows"], COLS)
    (out / "cross_metrics.json").write_text(
        json.dumps({k: v for k, v in res.items() if k != "rows"} | {"metrics": metrics},
                   ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    (out / "cross_report.md").write_text(_report(res, metrics), encoding="utf-8")
    print(f"{args.genome}: {res['n_rows']} pares, {len(res['rows'])} cruces")
    print(json.dumps(metrics, indent=2))
    print(f"salida: {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
