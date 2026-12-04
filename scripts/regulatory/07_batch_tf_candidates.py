#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Corre `tf_candidates` sobre todos los proteomas de `annotations_ab_initio`.

No es un benchmark: es un censo de candidatos. Para cada genoma guarda
`data/tf_candidates/<genoma>/tf_candidates.tsv` y agrega conteos.

Uso:
    python scripts/regulatory/07_batch_tf_candidates.py --limit 3 --workers 2
    python scripts/regulatory/07_batch_tf_candidates.py --workers 4
"""
from __future__ import annotations

import argparse
import csv
import json
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data"
OUT = DATA / "tf_candidates" / "_all"


def genomes(limit: int = 0, stride: int = 0) -> list[str]:
    base = DATA / "annotations_ab_initio"
    ids = sorted(p.name for p in base.iterdir()
                 if p.is_dir() and (p / "proteins.faa").exists())
    if stride and stride > 1:
        ids = ids[::stride]
    return ids[:limit] if limit else ids


def _one(genome: str, threads: int = 2, family: bool = True) -> dict:
    import sys
    sys.path.insert(0, str(ROOT))
    from modules.base import RunContext
    from modules.tf_candidates.module import MODULE, _run
    cfg = MODULE.defaults()
    cfg["threads"] = threads
    cfg["family_rescue"] = family
    ctx = RunContext(data_root=DATA, out_root=DATA, config=cfg)
    t0 = time.perf_counter()
    try:
        res = _run(ctx, genome)
        return {"genome": genome, "ok": res.ok, "error": res.error or "",
                "elapsed": round(time.perf_counter() - t0, 1),
                "proteins": res.metrics.get("proteins", 0),
                "candidates": res.metrics.get("candidates", 0),
                "high_confidence": res.metrics.get("high_confidence", 0)}
    except Exception as exc:  # noqa: BLE001
        return {"genome": genome, "ok": False, "error": str(exc),
                "elapsed": round(time.perf_counter() - t0, 1),
                "proteins": 0, "candidates": 0, "high_confidence": 0}


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--limit", type=int, default=0)
    ap.add_argument("--threads", type=int, default=2)
    ap.add_argument("--stride", type=int, default=0,
                    help="toma 1 de cada N genomas (muestreo determinista)")
    ap.add_argument("--no-family", action="store_true",
                    help="desactiva family_rescue; censo de cobertura")
    args = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    ids = genomes(args.limit, args.stride)
    print(f"genomas: {len(ids)} · workers: {args.workers}", flush=True)
    rows = []
    t0 = time.perf_counter()
    with ProcessPoolExecutor(max_workers=max(1, args.workers)) as ex:
        futs = {ex.submit(_one, g, args.threads, not args.no_family): g
                for g in ids}
        for i, fut in enumerate(as_completed(futs), 1):
            r = fut.result()
            rows.append(r)
            print(f"[{i}/{len(ids)}] {r['genome']} ok={r['ok']} "
                  f"prot={r['proteins']} cand={r['candidates']} "
                  f"t={r['elapsed']}s {r['error'][:60]}", flush=True)
    rows.sort(key=lambda r: r["genome"])
    table = OUT / "by_genome.tsv"
    with table.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    summary = {
        "genomes": len(rows), "ok": sum(1 for r in rows if r["ok"]),
        "failed": sum(1 for r in rows if not r["ok"]),
        "proteins": sum(r["proteins"] for r in rows),
        "candidates": sum(r["candidates"] for r in rows),
        "high_confidence": sum(r["high_confidence"] for r in rows),
        "elapsed": round(time.perf_counter() - t0, 1),
        "table": str(table),
    }
    (OUT / "summary.json").write_text(json.dumps(summary, ensure_ascii=False,
                                                 indent=2), encoding="utf-8")
    print(json.dumps(summary, ensure_ascii=False, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
