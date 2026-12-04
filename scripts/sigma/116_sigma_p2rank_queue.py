#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""P2Rank sobre sigma factors, resumible y con guardia de CPU.

- Construye manifest sigma -> UniProt -> AFDB.
- Baja AFDB v6 una vez por accesión única.
- Corre P2Rank de a una estructura, nice 19.
- Si CPU > max-cpu, espera poll-seconds (default 45 min).
- Si predictions.csv existe, salta.

Uso:
    python scripts/sigma/116_sigma_p2rank_queue.py --manifest-only
    python scripts/sigma/116_sigma_p2rank_queue.py --limit 3
    python scripts/sigma/116_sigma_p2rank_queue.py --max-cpu 90 --poll-seconds 2700
"""
from __future__ import annotations

import argparse
import csv
import fcntl
import json
import os
import shutil
import subprocess
import sys
import time
from pathlib import Path
from typing import Any

import requests

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "data" / "sigma" / "structures"
AFDB = BASE / "sigma_afdb"
P2R = BASE / "sigma_p2rank"
MANIFEST = BASE / "sigma_structure_manifest.tsv"
SIGMA_POCKETS = BASE / "sigma_pockets.tsv"
COLS = ["genome", "gene_id", "gene_name", "sigma_type", "countable",
        "accession", "structure_path", "pdb_status", "p2rank_dir",
        "p2rank_status"]

def read_tsv(path: Path) -> list[dict[str, str]]:
    if not path.exists():
        return []
    with path.open(encoding="utf-8", errors="replace", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))

def build_manifest() -> list[dict[str, str]]:
    genomes = {r["genome"] for r in read_tsv(
        ROOT / "data" / "sigma" / "summary_all.tsv")}
    acc: dict[tuple[str, str], str] = {}
    for g in genomes:
        for r in read_tsv(ROOT / "data" / "regulation" / g / "genes.tsv"):
            if r.get("acc"):
                acc[(g, r.get("gene_id", ""))] = r["acc"]
    rows = []
    for f in sorted((ROOT / "data" / "sigma").glob("*/sigma_factors.tsv")):
        g = f.parent.name
        if g not in genomes:
            continue
        for s in read_tsv(f):
            a = acc.get((g, s.get("gene_id", "")), "")
            rows.append({
                "genome": g, "gene_id": s.get("gene_id", ""),
                "gene_name": s.get("gene_name", ""),
                "sigma_type": s.get("sigma_type", ""),
                "countable": s.get("countable", ""),
                "accession": a, "structure_path": "", "pdb_status": "",
                "p2rank_dir": "", "p2rank_status": "",
            })
    return rows

def write_manifest(rows: list[dict[str, str]]) -> None:
    BASE.mkdir(parents=True, exist_ok=True)
    with MANIFEST.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=COLS, delimiter="\t")
        w.writeheader(); w.writerows(rows)

def cpu_busy() -> float:
    """% de CPU ocupada en ~1 s, desde /proc/stat."""
    def snap():
        vals = Path("/proc/stat").read_text().splitlines()[0].split()[1:]
        vals = [int(x) for x in vals]
        idle = vals[3] + (vals[4] if len(vals) > 4 else 0)
        return sum(vals), idle
    a, ia = snap()
    time.sleep(1.0)
    b, ib = snap()
    total = b - a
    idle = ib - ia
    return 100.0 * (1.0 - idle / total) if total else 0.0

def fetch_afdb(acc: str) -> Path | None:
    if not acc:
        return None
    path = AFDB / f"{acc}.pdb"
    if path.exists() and path.stat().st_size > 1000:
        return path
    AFDB.mkdir(parents=True, exist_ok=True)
    url = f"https://alphafold.ebi.ac.uk/files/AF-{acc}-F1-model_v6.pdb"
    try:
        r = requests.get(url, timeout=60)
        if r.status_code != 200 or len(r.content) < 1000:
            return None
        path.write_bytes(r.content)
        return path
    except Exception:
        return None

def p2rank_pdb(pdb: Path, acc: str) -> Path | None:
    out = P2R / acc
    existing = sorted(out.glob("*_predictions.csv"))
    if existing:
        return existing[0]
    out.mkdir(parents=True, exist_ok=True)
    exe = shutil.which("p2rank")
    if not exe:
        raise RuntimeError("p2rank no está instalado")
    cmd = [exe, "predict", "-f", str(pdb.resolve()), "-o", str(out.resolve())]
    subprocess.run(["nice", "-n", "19", *cmd], check=True,
                   stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL,
                   timeout=300)
    existing = sorted(out.glob("*_predictions.csv"))
    return existing[0] if existing else None

def process(limit: int, max_cpu: float, poll_seconds: int,
            skip_download: bool = False) -> tuple[list[dict], dict]:
    rows = build_manifest()
    # estructura única por accesión
    unique = []
    seen = set()
    for r in rows:
        a = r["accession"]
        if a and a not in seen:
            seen.add(a); unique.append(a)
    if limit:
        unique = unique[:limit]
    summary = {"n_sigma_rows": len(rows), "n_unique_acc": len(seen),
               "n_processed": 0, "n_ok": 0, "n_no_pdb": 0,
               "n_no_predict": 0, "waits": 0, "skipped": 0}
    for i, acc in enumerate(unique, 1):
        pdb = AFDB / f"{acc}.pdb"
        if not pdb.exists() and not skip_download:
            busy = cpu_busy()
            while busy > max_cpu:
                summary["waits"] += 1
                print(f"[{i}/{len(unique)}] CPU {busy:.1f}% > {max_cpu}%: "
                      f"espero {poll_seconds//60} min", flush=True)
                time.sleep(poll_seconds)
                busy = cpu_busy()
            pdb = fetch_afdb(acc) or pdb
        if not pdb.exists():
            for r in rows:
                if r["accession"] == acc:
                    r["pdb_status"] = "no_pdb"
            summary["n_no_pdb"] += 1
            continue
        for r in rows:
            if r["accession"] == acc:
                r["structure_path"] = str(pdb)
                r["pdb_status"] = "ok"
        # Guardia antes de cada P2Rank, no solo antes de descargar.
        busy = cpu_busy()
        while busy > max_cpu:
            summary["waits"] += 1
            print(f"[{i}/{len(unique)}] CPU {busy:.1f}% > {max_cpu}%: "
                  f"espero {poll_seconds//60} min", flush=True)
            time.sleep(poll_seconds)
            busy = cpu_busy()
        pred = None
        try:
            pred = p2rank_pdb(pdb, acc)
        except Exception as exc:
            print(f"[{i}] P2Rank error {acc}: {exc}", flush=True)
        if pred:
            for r in rows:
                if r["accession"] == acc:
                    r["p2rank_dir"] = str(pred.parent)
                    r["p2rank_status"] = "ok"
            summary["n_ok"] += 1
        else:
            for r in rows:
                if r["accession"] == acc:
                    r["p2rank_status"] = "no_predictions"
            summary["n_no_predict"] += 1
        summary["n_processed"] += 1
        if i % 10 == 0:
            write_manifest(rows)
            print(f"{i}/{len(unique)} · ok={summary['n_ok']} "
                  f"sin_pdb={summary['n_no_pdb']} waits={summary['waits']}",
                  flush=True)
    write_manifest(rows)
    return rows, summary

def map_pockets(rows: list[dict]) -> list[dict]:
    out = []
    for r in rows:
        if not r.get("p2rank_dir"):
            continue
        d = Path(r["p2rank_dir"])
        preds = sorted(d.glob("*_predictions.csv"))
        if not preds:
            continue
        with preds[0].open(encoding="utf-8", errors="replace") as fh:
            for raw in csv.DictReader(fh):
                x = {(k or "").strip(): (v or "").strip()
                     for k, v in raw.items()}
                out.append({
                    "genome": r["genome"], "gene_id": r["gene_id"],
                    "gene_name": r["gene_name"], "sigma_type": r["sigma_type"],
                    "countable": r["countable"], "accession": r["accession"],
                    "pocket_rank": x.get("rank", ""),
                    "score": x.get("score", ""),
                    "probability": x.get("probability", ""),
                    "residues": x.get("residue_ids", ""),
                })
    return out

def write_pockets(rows: list[dict]) -> None:
    cols = ["genome", "gene_id", "gene_name", "sigma_type", "countable",
            "accession", "pocket_rank", "score", "probability", "residues"]
    with SIGMA_POCKETS.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t")
        w.writeheader(); w.writerows(rows)

def selftest() -> str:
    assert 0 <= cpu_busy() <= 100
    return "sigma p2rank queue OK"

def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--limit", type=int, default=0)
    ap.add_argument("--max-cpu", type=float, default=90.0)
    ap.add_argument("--poll-seconds", type=int, default=2700)
    ap.add_argument("--manifest-only", action="store_true")
    ap.add_argument("--skip-download", action="store_true")
    ap.add_argument("--selftest", action="store_true")
    args = ap.parse_args(argv)
    if args.selftest:
        print(selftest()); return 0
    if args.manifest_only:
        rows = build_manifest(); write_manifest(rows)
        print(f"manifest: {len(rows)} filas"); return 0
    BASE.mkdir(parents=True, exist_ok=True)
    lock_path = BASE / ".sigma_p2rank.lock"
    lock_fh = lock_path.open("w")
    try:
        fcntl.flock(lock_fh, fcntl.LOCK_EX | fcntl.LOCK_NB)
    except BlockingIOError:
        print("ya hay un sigma P2Rank corriendo; no duplicar", file=sys.stderr)
        return 3
    try:
        rows, summary = process(args.limit, args.max_cpu, args.poll_seconds,
                                args.skip_download)
    finally:
        fcntl.flock(lock_fh, fcntl.LOCK_UN)
        lock_fh.close()
    pockets = map_pockets(rows)
    write_pockets(pockets)
    (BASE / "sigma_p2rank_summary.json").write_text(
        json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(summary, indent=2))
    return 0

if __name__ == "__main__":
    raise SystemExit(main())
