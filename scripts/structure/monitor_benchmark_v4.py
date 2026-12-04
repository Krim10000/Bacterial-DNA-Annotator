#!/usr/bin/env python3
"""Espera CPU libre y lanza el benchmark v4 una sola vez."""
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
BASE = ROOT / "data/benchmark/structural_filters/v4"
LOG = BASE / "monitor.log"
STATUS = BASE / "monitor_status.json"
LOCK = BASE / ".monitor.lock"
HEAVY = ("diamond", "foldseek", "enzymm", ".prank", "p2rank")


def now() -> str:
    return datetime.now(timezone.utc).isoformat()


def write(status: dict) -> None:
    BASE.mkdir(parents=True, exist_ok=True)
    STATUS.write_text(json.dumps(status, indent=2, ensure_ascii=False))
    with open(LOG, "a") as fh:
        fh.write(f"{now()}\t{json.dumps(status, ensure_ascii=False)}\n")


def heavy() -> list[str]:
    out = subprocess.run(["pgrep", "-af", "|".join(HEAVY)], capture_output=True, text=True)
    lines = []
    for line in out.stdout.splitlines():
        # excluir este monitor y comandos de shell que solo contienen el texto
        if "monitor_benchmark_v2" in line or "pgrep -af" in line:
            continue
        cmd = line.split(None, 1)[1] if " " in line else line
        if any(x in cmd for x in ("diamond", "foldseek", "enzymm", "p2rank", "cz.siret.prank")):
            lines.append(cmd[:180])
    return lines


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--max-load-per-core", type=float, default=0.75)
    ap.add_argument("--samples", type=int, default=5)
    ap.add_argument("--interval", type=int, default=60)
    ap.add_argument("--dry-run", action="store_true")
    a = ap.parse_args()
    BASE.mkdir(parents=True, exist_ok=True)
    if LOCK.exists() and not a.dry_run:
        print("ya hay monitor")
        return 1
    if not a.dry_run:
        LOCK.write_text(str(os.getpid()))
    n = os.cpu_count() or 1
    low = 0
    st = {"state": "waiting", "started": now(), "samples_low": 0,
          "required": a.samples, "threshold": a.max_load_per_core, "ncpu": n}
    write(st)
    try:
        while True:
            load = os.getloadavg()[0]
            per = load / n
            pressure = 0.0
            try:
                for line in Path("/proc/pressure/cpu").read_text().splitlines():
                    if line.startswith("some"):
                        pressure = float(line.split("avg10=")[1].split()[0])
            except Exception:
                pass
            h = heavy()
            ok = per <= a.max_load_per_core and pressure <= 30 and not h
            low = low + 1 if ok else 0
            st.update({"state": "idle" if ok else "busy",
                       "load1": round(load, 2), "load_per_core": round(per, 2),
                       "psi_some": round(pressure, 1), "samples_low": low,
                       "heavy": h[:5], "checked_at": now()})
            write(st)
            print(json.dumps(st), flush=True)
            if a.dry_run:
                return 0
            if low >= a.samples:
                st["state"] = "running"; write(st)
                cmd = [sys.executable, str(ROOT / "scripts/structure/run_benchmark_v2.py"),
                       "--root", str(BASE), "--outdir", str(BASE / "run")]
                r = subprocess.run(["nice", "-n", "19", "ionice", "-c3", *cmd], text=True)
                st.update({"state": "done" if r.returncode == 0 else "failed",
                           "returncode": r.returncode, "finished_at": now()})
                write(st)
                return 0 if r.returncode == 0 else r.returncode
            time.sleep(a.interval)
    finally:
        if not a.dry_run:
            LOCK.unlink(missing_ok=True)


if __name__ == "__main__":
    raise SystemExit(main())
