#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Estado de P2Rank por tier: hechas, faltan, locks y load."""
from __future__ import annotations

import fcntl
import json
import os
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from scripts.sigma.structure_store import StructureStore  # noqa: E402

P2RANK = ROOT / "data" / "sigma" / "structures" / "p2rank"


def lock_busy(tier: str) -> bool:
    path = P2RANK / f".tier_{tier}.lock"
    if not path.exists():
        return False
    with path.open("a") as fh:
        try:
            fcntl.flock(fh, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            return True
        fcntl.flock(fh, fcntl.LOCK_UN)
    return False


def main() -> int:
    try:
        load = os.getloadavg()
    except OSError:
        load = (0.0, 0.0, 0.0)
    store = StructureStore()
    print(f"CPU: {os.cpu_count()} cores · load {load[0]:.2f} / "
          f"{load[1]:.2f} / {load[2]:.2f}")
    print()
    print(f"{'tier':4} {'hechas':>7} {'total':>6} {'faltan':>7}  lock")
    total_done = total_all = 0
    for tier in ("A", "B", "C"):
        accs = sorted(store.tier_members(tier))
        done = sum(1 for a in accs
                   if (P2RANK / a / f"{a}.pdb_predictions.csv").exists())
        total_done += done
        total_all += len(accs)
        print(f"{tier:4} {done:7d} {len(accs):6d} {len(accs)-done:7d}  "
              f"{'ocupado' if lock_busy(tier) else 'libre'}")
    print(f"{'ALL':4} {total_done:7d} {total_all:6d} "
          f"{total_all-total_done:7d}")
    if total_all:
        print(f"\ncobertura: {100*total_done/total_all:.1f} %")
    logs = sorted(Path('/tmp').glob('p2rank_*.log'), key=lambda p: p.stat().st_mtime,
                  reverse=True)[:3]
    if logs:
        print("\nlogs recientes:")
        for log in logs:
            print(f"  {log}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
