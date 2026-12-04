#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Resumen de control_loops para todos los genomas con evidencia.

No escribe el grafo completo de cada genoma: agrega métricas para no inflar
disco. Usa `modules.control_loops.module.build` (misma lógica que la GUI).
"""
from __future__ import annotations

import argparse
import csv
import json
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from modules.control_loops.module import build  # noqa: E402

OUT = ROOT / "data/sigma/control/_all"


def candidates(data: Path) -> list[str]:
    out = []
    for d in sorted((data / "regulation").iterdir()):
        if not d.is_dir():
            continue
        g = d.name
        if not (d / "operons.tsv").exists():
            continue
        if not (data / "sigma" / g / "sigma_promoters.tsv").exists():
            continue
        if not (d / "regulon.json").exists():
            continue
        out.append(g)
    return out


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--limit", type=int, default=0)
    ap.add_argument("--out", type=Path, default=OUT)
    args = ap.parse_args()
    genomes = candidates(ROOT / "data")
    if args.limit:
        genomes = genomes[:args.limit]
    rows = []
    t0 = time.time()
    for i, g in enumerate(genomes, 1):
        try:
            res = build(ROOT / "data", g)
        except Exception as exc:  # noqa: BLE001
            rows.append({"genome": g, "ok": "no", "error": str(exc)[:200]})
            continue
        tf_edges = sum(1 for e in res["edges"] if e.type == "tf_regulon")
        sigma_edges = sum(1 for e in res["edges"]
                          if e.type == "sigma_promoter")
        loops = res["loops"]
        rows.append({
            "genome": g, "ok": "yes", "nodes": len(res["nodes"]),
            "edges": len(res["edges"]), "tf_edges": tf_edges,
            "sigma_edges": sigma_edges, "loops": len(loops),
            "signed_loops": sum(1 for l in loops
                                if l.status == "signed_loop_candidate"),
            "incomplete": sum(1 for l in loops if l.status == "incomplete"),
            "statements": len(res["statements"]),
            "gt_supported": sum(1 for r in res.get("validation", [])
                                if r["gt_supported"] == "yes"),
            "gt_missing": sum(1 for r in res.get("validation", [])
                              if r["gt_supported"] == "no"),
            "error": "",
        })
        if i % 50 == 0:
            print(f"  [{i}/{len(genomes)}] edges={len(res['edges'])} "
                  f"loops={len(loops)}", flush=True)
    args.out.mkdir(parents=True, exist_ok=True)
    with (args.out / "control_loops_summary.tsv").open(
            "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    summary = {
        "genomes": len(rows),
        "ok": sum(1 for r in rows if r["ok"] == "yes"),
        "with_edges": sum(1 for r in rows if r.get("edges", 0)),
        "with_tf_edges": sum(1 for r in rows if r.get("tf_edges", 0)),
        "with_loops": sum(1 for r in rows if r.get("loops", 0)),
        "signed_loops": sum(r.get("signed_loops", 0) for r in rows),
        "incomplete": sum(r.get("incomplete", 0) for r in rows),
        "statements": sum(r.get("statements", 0) for r in rows),
        "gt_supported": sum(r.get("gt_supported", 0) for r in rows),
        "gt_missing": sum(r.get("gt_missing", 0) for r in rows),
        "elapsed_s": round(time.time() - t0, 1),
    }
    (args.out / "control_loops_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8")
    print(json.dumps(summary, ensure_ascii=False, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
