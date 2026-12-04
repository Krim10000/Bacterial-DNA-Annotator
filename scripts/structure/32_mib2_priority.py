#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Envía primero los controles de MIB2, con espaciado y parada ante bloqueo.

El servidor acepta ~8 trabajos por ventana de 24 h. Este driver:
- lee `mib2_unconfirmed.tsv`;
- envía los controles en orden, esperando `--interval` desde el último envío;
- si el `bg` falla, se detiene (no martilla) y deja el resto para otra ventana.

Uso:
    python3 scripts/structure/32_mib2_priority.py --interval 750
"""
from __future__ import annotations

import argparse
import csv
import importlib.util
import time
from datetime import datetime, timedelta
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "data" / "sigma" / "structures"
JOBS = BASE / "mib2_jobs.tsv"
UNCONF = BASE / "mib2_unconfirmed.tsv"
ORDER = ["Q60348", "Q57597", "Q58769", "P40982", "P77318", "P9WLT2",
         "P67700", "Q99342", "Q9ZFU6"]


def load_module():
    spec = importlib.util.spec_from_file_location(
        "mib2_run", ROOT / "scripts" / "structure" / "30_mib2_submit.py")
    mod = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(mod)
    return mod


def read_tsv(path: Path) -> tuple[list[dict], list[str]]:
    if not path.is_file():
        return [], []
    with path.open(encoding="utf-8", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        return list(reader), list(reader.fieldnames or [])


def write_tsv(path: Path, rows: list[dict], fields: list[str]) -> None:
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fields, delimiter="\t",
                                extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--interval", type=int, default=750)
    args = ap.parse_args()
    mod = load_module()
    session = mod.session()
    unconfirmed, fields = read_tsv(UNCONF)
    pending = {r["accession"] for r in unconfirmed}
    rows = list(unconfirmed)

    for acc in ORDER:
        if acc not in pending:
            continue
        jobs, _ = read_tsv(JOBS)
        stamps = [datetime.fromisoformat(r["submitted_at"])
                  for r in jobs if r.get("submitted_at")]
        if stamps:
            due = max(stamps) + timedelta(seconds=args.interval)
            wait = (due - datetime.now().astimezone()).total_seconds()
            if wait > 0:
                print(f"[{datetime.now().isoformat(timespec='seconds')}] "
                      f"esperando {wait / 60:.1f} min antes de {acc}", flush=True)
                time.sleep(wait)
        print(f"[{datetime.now().isoformat(timespec='seconds')}] enviando {acc}",
              flush=True)
        row = mod.submit_one(session, acc)
        print(f"  {row['status']} job={row['job_id']} {row['notes'][:160]}",
              flush=True)
        if row["status"] != "submitted":
            print("  se detiene: el servidor no arrancó el trabajo", flush=True)
            return 1
        mod.append_job(row)
        rows = [r for r in rows if r["accession"] != acc]
        write_tsv(UNCONF, rows, fields)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
