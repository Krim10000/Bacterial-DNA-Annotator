#!/usr/bin/env python3
"""Ejecuta sigma_general en lote, baja prioridad, cache-first.

Uso:
  nice -n 19 .venv/bin/python tools/sigma/batch_sigma_general.py \
      --workers 6 --out results/sigma_400 --no-fimo
"""
from __future__ import annotations

import argparse
import json
import os
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
import sys
sys.path.insert(0, str(ROOT))


def genomes(data_root: Path) -> list[str]:
    base = data_root / "regulation"
    out = []
    for p in sorted(base.iterdir()):
        if not p.is_dir() or p.name.startswith("."):
            continue
        if (p / "operons.tsv").exists() or (p / "genes.tsv").exists():
            out.append(p.name)
    return out


def run_one(genome: str, data_root: str, out_root: str, use_fimo: bool) -> dict:
    try:
        os.nice(19)
    except OSError:
        pass
    os.environ.setdefault("OMP_NUM_THREADS", "1")
    os.environ.setdefault("MKL_NUM_THREADS", "1")
    os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
    from modules import get
    from modules.base import RunContext
    out = Path(out_root)
    done = out / "sigma_general" / genome / "promoter_candidates.tsv"
    if done.exists():
        return {"genome": genome, "status": "cached", "path": str(done)}
    started = time.time()
    try:
        module = get("sigma_general")
        ctx = RunContext(data_root=Path(data_root), out_root=out,
                         config=module.config({"use_fimo": bool(use_fimo)}))
        result = module.run(ctx, genome)
        return {"genome": genome, "status": "ok" if result.ok else "error",
                "error": result.error or "",
                "elapsed_s": round(time.time() - started, 1),
                "metrics": result.metrics}
    except Exception as exc:  # noqa: BLE001
        return {"genome": genome, "status": "exception", "error": str(exc),
                "elapsed_s": round(time.time() - started, 1)}


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--data-root", type=Path, default=ROOT / "data")
    ap.add_argument("--out", type=Path, default=ROOT / "results" / "sigma_400")
    ap.add_argument("--workers", type=int, default=6)
    ap.add_argument("--no-fimo", action="store_true")
    ap.add_argument("--limit", type=int, default=0)
    ap.add_argument("--dry-run", action="store_true")
    args = ap.parse_args()
    gs = genomes(args.data_root)
    if args.limit:
        gs = gs[:args.limit]
    print(f"genomas={len(gs)} workers={args.workers} low_priority=nice19 "
          f"fimo={not args.no_fimo}", flush=True)
    if args.dry_run:
        print("dry-run", gs[:5], "...")
        return 0
    args.out.mkdir(parents=True, exist_ok=True)
    log_path = args.out / "batch_log.jsonl"
    ok = errors = 0
    with log_path.open("a", encoding="utf-8") as log:
        with ProcessPoolExecutor(max_workers=max(1, args.workers)) as ex:
            futures = {ex.submit(run_one, g, str(args.data_root),
                                 str(args.out), not args.no_fimo): g for g in gs}
            for i, fut in enumerate(as_completed(futures), 1):
                rec = fut.result()
                log.write(json.dumps(rec, ensure_ascii=False) + "\n")
                log.flush()
                if rec["status"] in {"ok", "cached"}:
                    ok += 1
                else:
                    errors += 1
                if i % 10 == 0 or rec["status"] not in {"ok", "cached"}:
                    print(f"{i}/{len(gs)} ok={ok} err={errors} "
                          f"{rec['genome']} {rec['status']}", flush=True)
    print(f"FIN ok={ok} errores={errors} log={log_path}", flush=True)
    return 1 if errors else 0


if __name__ == "__main__":
    raise SystemExit(main())
