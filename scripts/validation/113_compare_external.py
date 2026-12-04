#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Compara nuestra capa con una herramienta externa sobre el mismo gold.

No asume que lo externo sea mejor. Calcula:

  - métricas de cada capa contra gold;
  - unión e intersección;
  - veredicto: ours_better | external_better | complementary | tie | cannot_rank.

Uso:
    python scripts/validation/113_compare_external.py \
      --kind edges \
      --ours data/regulation/ecoli_k12/regulon.json \
      --external external_edges.tsv \
      --gold data/regulondb/gt/gt_tus.tsv
"""
from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path


def read(path: Path) -> list[dict]:
    if path.suffix == ".json":
        data = json.loads(path.read_text(encoding="utf-8"))
        if isinstance(data, dict):
            return list(data.get("edges") or [])
        return list(data)
    with path.open(encoding="utf-8", errors="replace", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _get(row: dict, names: tuple[str, ...], default="") -> str:
    for n in names:
        if n in row and row[n] not in (None, ""):
            return str(row[n])
    return default


def key(kind: str, row: dict) -> tuple[str, ...] | None:
    if kind == "edges":
        tf = _get(row, ("tf", "regulator", "source", "TF"))
        target = _get(row, ("target_operon", "operon_id", "target", "operon"))
        if tf and target:
            return (tf.split("tf:", 1)[-1].strip(),
                    target.split("operon:", 1)[-1].strip())
        return None
    if kind == "operons":
        genes = _get(row, ("genes", "gene_ids", "members", "gene_list"))
        if not genes:
            return None
        return (",".join(sorted(g.strip() for g in genes.replace(";", ",").split(",")
                               if g.strip())),)
    if kind == "gaps":
        g = _get(row, ("genome", "genome_id"))
        gap = _get(row, ("gap", "metabolite", "name"))
        return (g, gap) if g and gap else None
    return None


def metrics(pred: set, gold: set) -> dict:
    tp = len(pred & gold); fp = len(pred - gold); fn = len(gold - pred)
    p = tp / (tp + fp) if tp + fp else 0.0
    r = tp / (tp + fn) if tp + fn else 0.0
    f = 2 * p * r / (p + r) if p + r else 0.0
    return {"tp": tp, "fp": fp, "fn": fn,
            "precision": round(p, 4), "recall": round(r, 4),
            "f1": round(f, 4)}


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--kind", choices=("edges", "operons", "gaps"), required=True)
    ap.add_argument("--ours", type=Path, required=True)
    ap.add_argument("--external", type=Path, required=True)
    ap.add_argument("--gold", type=Path, default=None)
    ap.add_argument("--json", type=Path, default=None)
    ap.add_argument("--md", type=Path, default=None)
    args = ap.parse_args()
    ours = {k for r in read(args.ours) if (k := key(args.kind, r))}
    ext = {k for r in read(args.external) if (k := key(args.kind, r))}
    out = {"kind": args.kind, "ours_n": len(ours), "external_n": len(ext),
           "both": len(ours & ext), "ours_only": len(ours - ext),
           "external_only": len(ext - ours),
           "jaccard": round(len(ours & ext) / max(1, len(ours | ext)), 4)}
    if args.gold:
        gold = {k for r in read(args.gold) if (k := key(args.kind, r))}
        out["ours_metrics"] = metrics(ours, gold)
        out["external_metrics"] = metrics(ext, gold)
        out["union_metrics"] = metrics(ours | ext, gold)
        out["intersection_metrics"] = metrics(ours & ext, gold)
        o = out["ours_metrics"]["f1"]; e = out["external_metrics"]["f1"]
        u = out["union_metrics"]["f1"]
        if u >= max(o, e) + 0.01:
            verdict = "complementary"
        elif e >= o + 0.01:
            verdict = "external_better_on_this_gold"
        elif o >= e + 0.01:
            verdict = "ours_better_on_this_gold"
        else:
            verdict = "tie_or_inconclusive"
        out["verdict"] = verdict
        out["recommendation"] = {
            "complementary": "mantener ambas; la unión mejora el gold",
            "external_better_on_this_gold": "revisar la externa; no adoptar sin más gold",
            "ours_better_on_this_gold": "mantener la nuestra; usar la externa como contraste",
            "tie_or_inconclusive": "no hay evidencia para preferir una",
        }[verdict]
    else:
        out["verdict"] = "cannot_rank_without_gold"
        out["recommendation"] = "medir contra un gold común antes de adoptar"
    text = json.dumps(out, ensure_ascii=False, indent=2)
    print(text)
    if args.json:
        args.json.parent.mkdir(parents=True, exist_ok=True)
        args.json.write_text(text + "\n", encoding="utf-8")
    if args.md:
        args.md.parent.mkdir(parents=True, exist_ok=True)
        lines = [f"# Comparación externa — {args.kind}", "",
                 f"- ours: {len(ours)}", f"- external: {len(ext)}",
                 f"- ambos: {len(ours & ext)}", f"- jaccard: {out['jaccard']}",
                 f"- veredicto: **{out['verdict']}**", "",
                 out["recommendation"]]
        args.md.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
