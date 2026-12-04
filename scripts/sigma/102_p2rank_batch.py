#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Corre P2Rank sobre tier A/B y agrega pockets en una tabla reusable.

Uso:
    python scripts/sigma/102_p2rank_batch.py --tier A --limit 10
    python scripts/sigma/102_p2rank_batch.py --tier A
    python scripts/sigma/102_p2rank_batch.py --selftest
"""
from __future__ import annotations

import argparse
import csv
import json
import fcntl
import subprocess
import sys
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor, as_completed
from typing import Any

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from scripts.sigma.structure_store import StructureStore  # noqa: E402

VERSION = "1.0.0"
COLS = ["accession", "tier", "pocket_rank", "score", "probability",
        "sas_points", "surf_atoms", "residue_ids", "status"]


def _parse_predictions(path: Path) -> list[dict[str, str]]:
    if not path.exists():
        return []
    rows = []
    with path.open(encoding="utf-8", errors="replace", newline="") as fh:
        reader = csv.DictReader(fh, skipinitialspace=True)
        for r in reader:
            rows.append({(k or "").strip(): (v or "").strip()
                         for k, v in r.items()})
    return rows


def run_one(store: StructureStore, acc: str, out_root: Path,
            force: bool = False) -> list[dict[str, Any]]:
    pdb = store.extract(acc)
    if not pdb:
        return []
    outdir = (out_root / acc).resolve()
    outdir.mkdir(parents=True, exist_ok=True)
    pred = outdir / f"{pdb.name}_predictions.csv"
    if not pred.exists() or force:
        cmd = ["p2rank", "predict", "-f", str(pdb.resolve()),
               "-o", str(outdir)]
        subprocess.run(cmd, check=False, capture_output=True, text=True)
    rows = _parse_predictions(pred)
    out = []
    for r in rows:
        out.append({
            "accession": acc,
            "tier": store.tier(acc),
            "pocket_rank": r.get("rank", ""),
            "score": r.get("score", ""),
            "probability": r.get("probability", ""),
            "sas_points": r.get("sas_points", ""),
            "surf_atoms": r.get("surf_atoms", ""),
            "residue_ids": r.get("residue_ids", ""),
            "status": "p2rank_ok" if rows else "p2rank_no_pockets",
        })
    return out


def build(store: StructureStore, tier: str, limit: int = 0,
          force: bool = False, jobs: int = 1,
          missing: bool = False) -> dict[str, Any]:
    accs = sorted(store.tier_members(tier))
    out_root = ROOT / "data" / "sigma" / "structures" / "p2rank"
    if missing:
        accs = [a for a in accs
                if not (out_root / a / f"{a}.pdb_predictions.csv").exists()]
    if limit:
        accs = accs[:limit]
    rows = []
    if args_jobs := int(jobs):
        with ThreadPoolExecutor(max_workers=max(1, args_jobs)) as ex:
            futs = {ex.submit(run_one, store, acc, out_root, force): acc
                    for acc in accs}
            for i, fut in enumerate(as_completed(futs), 1):
                rows.extend(fut.result())
                if i % 5 == 0:
                    print(f"  {i}/{len(accs)}...", file=sys.stderr)
    else:
        for i, acc in enumerate(accs, 1):
            rows.extend(run_one(store, acc, out_root, force))
            if i % 5 == 0:
                print(f"  {i}/{len(accs)}...", file=sys.stderr)
    return {"version": VERSION, "tier": tier, "n_structures": len(accs),
            "n_pockets": len(rows), "rows": rows}


def rebuild(store: StructureStore, tier: str) -> dict[str, Any]:
    """Reconstruye la tabla acumulada desde los predictions.csv existentes."""
    accs = sorted(store.tier_members(tier))
    out_root = ROOT / "data" / "sigma" / "structures" / "p2rank"
    rows = []
    for acc in accs:
        rows.extend(run_one(store, acc, out_root, force=False))
    return {"version": VERSION, "tier": tier, "n_structures": len(accs),
            "n_pockets": len(rows), "rows": rows}


def _write(path: Path, rows: list[dict], cols: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        fh.write("\t".join(cols) + "\n")
        for row in rows:
            fh.write("\t".join(str(row.get(c, "")).replace("\t", " ")
                              .replace("\n", " ") for c in cols) + "\n")


def selftest() -> str:
    assert _parse_predictions(Path("/nonexistent")) == []
    return "p2rank batch OK"


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--tier", choices=["A", "B", "C"], default="A")
    ap.add_argument("--limit", type=int, default=0)
    ap.add_argument("--force", action="store_true")
    ap.add_argument("--jobs", type=int, default=1)
    ap.add_argument("--missing", action="store_true",
                    help="Procesa solo accesiones sin predictions.csv.")
    ap.add_argument("--out", type=Path, default=ROOT / "data" / "sigma" / "structures")
    ap.add_argument("--rebuild", action="store_true",
                    help="Reconstruye la tabla desde predictions.csv existentes.")
    ap.add_argument("--selftest", action="store_true")
    args = ap.parse_args(argv)
    if args.selftest:
        print(selftest()); return 0
    store = StructureStore()
    # Evita que dos bloques del mismo tier corran P2Rank en paralelo sobre
    # las mismas accesiones.
    lock_path = (ROOT / "data" / "sigma" / "structures" / "p2rank"
                 / f".tier_{args.tier}.lock")
    lock_path.parent.mkdir(parents=True, exist_ok=True)
    lock_fh = lock_path.open("w")
    try:
        fcntl.flock(lock_fh, fcntl.LOCK_EX | fcntl.LOCK_NB)
    except BlockingIOError:
        print(f"ya hay un P2Rank corriendo para tier {args.tier}; "
              "esperá o matá el proceso anterior", file=sys.stderr)
        return 3
    try:
        res = (rebuild(store, args.tier) if args.rebuild else
               build(store, args.tier, args.limit, args.force, args.jobs,
                     args.missing))
    finally:
        fcntl.flock(lock_fh, fcntl.LOCK_UN)
        lock_fh.close()
    tier_dir = args.out / f"p2rank_tier_{args.tier.lower()}"
    # Los bloques son incrementales: conservar los pockets de bloques previos.
    old_rows = []
    old_path = tier_dir / "pockets.tsv"
    if old_path.exists():
        try:
            with old_path.open(encoding="utf-8", errors="replace",
                               newline="") as fh:
                old_rows = list(csv.DictReader(fh, delimiter="\t"))
        except OSError:
            old_rows = []
    merged = {}
    for row in old_rows + res["rows"]:
        key = (row.get("accession", ""), row.get("pocket_rank", ""))
        merged[key] = row
    _write(tier_dir / "pockets.tsv", list(merged.values()), COLS)
    (tier_dir / "summary.json").write_text(
        json.dumps({k: v for k, v in res.items() if k != "rows"},
                   ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(f"tier {args.tier}: {res['n_structures']} estructuras, "
          f"{res['n_pockets']} pockets")
    print(f"salida: {tier_dir}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
