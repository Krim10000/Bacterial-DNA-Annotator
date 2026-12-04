#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Benchmark de la tabla TF → gen sigma.

Compara las fuentes entre sí sobre K-12:

  * gold interno: RegulonDB NetworkRegulatorGene (signo curado);
  * predictor 1: RegulonDB TF-RISet (sitio + distancia);
  * predictor 2: PRODORIC (otra base, otra curación).

No es un gold independiente: mide consistencia entre tablas de la misma base.
El objetivo es detectar qué aporta cada fuente y dónde se contradice.

Salidas:
    data/regulatory/tf_sigma_benchmark.json
    docs/TF_SIGMA_BENCHMARK.md
"""
from __future__ import annotations

import csv
import json
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data"
SIGMA = {"rpod": "sigma70", "rpos": "sigma38", "rpoh": "sigma32",
         "rpon": "sigma54", "rpoe": "sigma24", "flia": "sigma28",
         "feci": "sigma19", "rsed": "sigma24"}


def _read(path: Path) -> list[dict[str, str]]:
    if not path.exists():
        return []
    with path.open(encoding="utf-8", errors="replace", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _sign(value: str) -> str:
    v = (value or "").strip().lower()
    if v in {"+", "activator", "activation"}:
        return "+"
    if v in {"-", "repressor", "repression"}:
        return "-"
    return "unknown"


def _tokens(target: str) -> list[str]:
    text = (target or "").strip()
    if ":" in text:
        text = text.split(":", 1)[1]
    return [x for x in re.split(r"[-;,/| ]+", text) if x]


def _sigma_in(target: str) -> str:
    for token in _tokens(target):
        if token.lower() in SIGMA:
            return token.lower()
    return ""


def _edges(rows: list[dict[str, str]], tf_key: str, target_key: str,
           sign_key: str) -> set[tuple[str, str]]:
    out = set()
    for r in rows:
        sigma = _sigma_in(r.get(target_key, ""))
        tf = (r.get(tf_key) or "").strip()
        if tf and sigma:
            out.add((tf, sigma))
    return out


def _signed(rows: list[dict[str, str]], tf_key: str, target_key: str,
            sign_key: str) -> dict[tuple[str, str], str]:
    out = {}
    for r in rows:
        sigma = _sigma_in(r.get(target_key, ""))
        tf = (r.get(tf_key) or "").strip()
        if tf and sigma:
            out[(tf, sigma)] = _sign(r.get(sign_key, ""))
    return out


def _prf(pred: set, gold: set) -> dict:
    tp = len(pred & gold)
    p = tp / len(pred) if pred else 0.0
    r = tp / len(gold) if gold else 0.0
    f1 = 2 * p * r / (p + r) if p + r else 0.0
    return {"pred": len(pred), "gold": len(gold), "tp": tp,
            "precision": round(p, 4), "recall": round(r, 4),
            "f1": round(f1, 4)}


def main() -> int:
    net = _read(DATA / "regulondb" / "NetworkRegulatorGene.tsv")
    tfriset = _read(DATA / "regulondb" / "TF-RISet.tsv")
    edges = _read(DATA / "regulatory" / "evidence_edges.tsv")
    prodoric = [r for r in edges if (r.get("source_db") or "").upper() == "PRODORIC"]
    regdb = [r for r in edges if (r.get("source_db") or "").upper() == "REGULONDB"]

    gold = _edges(net, "2)regulatorName", "5)regulatedGeneName", "6)function")
    pred_tf = _edges(tfriset, "4)regulatorName", "19)targetTuOrGene", "11)riFunction")
    pred_prod = _edges(prodoric, "tf_name", "target", "regulation")
    pred_edges = _edges(regdb, "tf_name", "target", "regulation")

    result = {
        "gold": "RegulonDB NetworkRegulatorGene",
        "gold_edges": len(gold),
        "tfriset_vs_gold": _prf(pred_tf, gold),
        "prodoric_vs_gold": _prf(pred_prod, gold),
        "regdb_edges_vs_gold": _prf(pred_edges, gold),
        "overlap_tfriset_prodoric": len(pred_tf & pred_prod),
        "gold_not_in_tfriset": sorted(gold - pred_tf),
        "gold_not_in_regdb_edges": sorted(gold - pred_edges),
    }
    # Acuerdo de signo en la intersección TF-RISet ∩ gold.
    signed_gold = _signed(net, "2)regulatorName", "5)regulatedGeneName", "6)function")
    signed_tf = _signed(tfriset, "4)regulatorName", "19)targetTuOrGene", "11)riFunction")
    both = sorted(set(signed_gold) & set(signed_tf))
    agree = [k for k in both if signed_gold[k] == signed_tf[k] and signed_gold[k] in {"+", "-"}]
    result["sign_overlap"] = len(both)
    result["sign_agree"] = len(agree)
    result["sign_agreement"] = round(len(agree) / len(both), 4) if both else 0.0
    result["sign_disagreements"] = [
        {"tf": k[0], "sigma": k[1], "gold": signed_gold[k], "tfriset": signed_tf[k]}
        for k in both if signed_gold[k] != signed_tf[k]
    ]

    out = DATA / "regulatory" / "tf_sigma_benchmark.json"
    out.write_text(json.dumps(result, ensure_ascii=False, indent=2), encoding="utf-8")

    lines = [
        "# Benchmark TF → gen sigma",
        "",
        "> **Última modificación:** 2026-11-27",
        "> **Gold interno:** RegulonDB `NetworkRegulatorGene` (signo curado).",
        "> **No es un gold independiente:** las tablas comparten base de datos.",
        "",
        "## Resultados",
        "",
        "| Comparación | pred | gold | TP | precision | recall | F1 |",
        "|---|---:|---:|---:|---:|---:|---:|",
    ]
    for label, key in (("TF-RISet", "tfriset_vs_gold"),
                       ("PRODORIC", "prodoric_vs_gold"),
                       ("evidence_edges RegulonDB", "regdb_edges_vs_gold")):
        m = result[key]
        lines.append(f"| {label} | {m['pred']} | {m['gold']} | {m['tp']} | "
                     f"{m['precision']:.3f} | {m['recall']:.3f} | {m['f1']:.3f} |")
    lines += [
        "",
        f"- Acuerdo de signo en la intersección: **{result['sign_agree']}/{result['sign_overlap']}** "
        f"({result['sign_agreement']:.1%}).",
        f"- Aristas curadas que TF-RISet no cubre: **{len(result['gold_not_in_tfriset'])}**.",
        f"- Conflictos de signo: **{len(result['sign_disagreements'])}**.",
        "",
        "## Lectura",
        "",
        "TF-RISet aporta sitio y distancia; NetworkRegulatorGene aporta signo",
        "curado, incluidas sRNAs y ppGpp. La unión de ambas es la tabla",
        "`tf_sigma_edges.tsv`. El benchmark mide **consistencia**, no precisión",
        "biológica: las dos tablas vienen de RegulonDB.",
        "",
        "## Límites",
        "",
        "- K-12 es la única especie con gold de signo; las demás son transferencia",
        "  o PRODORIC.",
        "- `TF-RISet` no incluye sRNAs/ppGpp; por eso el recall contra Network es",
        "  menor.",
        "- Un desacuerdo de signo no se resuelve aquí: se marca `conflict`.",
    ]
    doc = ROOT / "docs" / "TF_SIGMA_BENCHMARK.md"
    doc.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(json.dumps(result, ensure_ascii=False, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
