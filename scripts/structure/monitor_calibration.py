#!/usr/bin/env python3
"""Espera carga baja sostenida y lanza el benchmark 30+30.

Carga baja = load1 / n_cpu <= umbral, durante N muestras consecutivas.
"""
from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
import time
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
LOG = ROOT / "data/benchmark/structural_filters/monitor.log"
STATUS = ROOT / "data/benchmark/structural_filters/monitor_status.json"
LOCK = ROOT / "data/benchmark/structural_filters/.monitor.lock"


def _now() -> str:
    return datetime.now(timezone.utc).isoformat()


def _write(status: dict) -> None:
    LOG.parent.mkdir(parents=True, exist_ok=True)
    STATUS.write_text(json.dumps(status, indent=2, ensure_ascii=False))
    with open(LOG, "a") as fh:
        fh.write(f"{_now()}\t{json.dumps(status, ensure_ascii=False)}\n")


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--max-load-per-core", type=float, default=0.75)
    ap.add_argument("--samples", type=int, default=10)
    ap.add_argument("--interval", type=int, default=60)
    ap.add_argument("--dry-run", action="store_true")
    a = ap.parse_args()

    if LOCK.exists() and not a.dry_run:
        print(f"Ya hay un monitor: {LOCK}")
        return 1
    if not a.dry_run:
        LOCK.write_text(str(os.getpid()))

    n_cpu = os.cpu_count() or 1
    low = 0
    status = {"state": "waiting", "started": _now(), "samples_low": 0,
              "required": a.samples, "threshold": a.max_load_per_core,
              "ncpu": n_cpu}
    _write(status)
    try:
        while True:
            load = os.getloadavg()[0]
            per_core = load / n_cpu
            ok = per_core <= a.max_load_per_core
            low = low + 1 if ok else 0
            status.update({"state": "low" if ok else "high", "load1": round(load, 2),
                           "load_per_core": round(per_core, 2),
                           "samples_low": low, "checked_at": _now()})
            _write(status)
            print(json.dumps(status), flush=True)
            if a.dry_run:
                return 0
            if low >= a.samples:
                status["state"] = "running"
                _write(status)
                cmd = [sys.executable, str(ROOT / "scripts/structure/run_benchmark_filters.py"),
                       "--root", str(ROOT / "data/benchmark/structural_filters")]
                print("LANZANDO", " ".join(cmd), flush=True)
                r = subprocess.run(["nice", "-n", "19", *cmd], text=True)
                status.update({"state": "done" if r.returncode == 0 else "failed",
                               "returncode": r.returncode, "finished_at": _now()})
                _write(status)
                return 0 if r.returncode == 0 else r.returncode
            time.sleep(a.interval)
    finally:
        if not a.dry_run:
            LOCK.unlink(missing_ok=True)


if __name__ == "__main__":
    raise SystemExit(main())
