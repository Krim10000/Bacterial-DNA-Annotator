#!/usr/bin/env python3
"""Batch de features P2Rank+fpocket para un subconjunto de labels."""
from __future__ import annotations

import argparse
import csv
import os
import shutil
import signal
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "webapp"))

from fpocket_adapter import run_fpocket  # noqa: E402
from pocket_compare import best_match  # noqa: E402
from structural_filters import p2rank  # noqa: E402


def resolve(rec: dict) -> Path:
    s = rec.get("source", "")
    if ":" in s:
        s = s.split(":", 1)[1]
    p = Path(s)
    return p if p.is_absolute() else ROOT / p




def _bounded_p2rank(pdb: Path, timeout: int = 120):
    """P2Rank con timeout de grupo: no deja JVM huérfano."""
    exe = shutil.which("p2rank") or str(Path.home() / ".local/bin/p2rank")
    with tempfile.TemporaryDirectory(prefix="p2r_") as td:
        out = Path(td) / "out"
        cmd = [exe, "predict", "-threads", "2", "-f", str(pdb.resolve()), "-o", str(out)]
        proc = subprocess.Popen(cmd, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL,
                                start_new_session=True)
        try:
            proc.wait(timeout=timeout)
        except subprocess.TimeoutExpired:
            os.killpg(proc.pid, signal.SIGKILL)
            proc.wait()
            return {"pockets": [], "error": "timeout"}
        csvs = list(out.glob("*_predictions.csv"))
        if not csvs:
            return {"pockets": [], "error": "sin csv"}
        pockets = []
        with open(csvs[0]) as fh:
            rd = csv.reader(fh)
            header = [x.strip() for x in next(rd)]
            for row in rd:
                pockets.append({header[i]: row[i].strip()
                                for i in range(min(len(header), len(row)))})
        return {"pockets": pockets, "error": ""}


def one(rec: dict, td: Path) -> list[dict]:
    pdb = resolve(rec)
    p2 = _bounded_p2rank(pdb)
    fp = run_fpocket(pdb, td / pdb.stem)
    by_id = {p["pocket_id"]: p for p in fp.get("pockets", [])}
    out = []
    for pocket in p2.get("pockets", []):
        m = best_match(pocket, fp.get("pockets", []))
        f = by_id.get(m["fpocket_id"], {})
        out.append({
            "pdb": rec["pdb"], "label": rec["label"],
            "source": rec.get("source", "").split(":")[0],
            "p2rank_pocket": pocket.get("name") or "pocket",
            "p2rank_score": pocket.get("score"),
            "fpocket_id": m["fpocket_id"], "jaccard": m["jaccard"],
            "fpocket_score": f.get("score"), "druggability": f.get("druggability"),
            "volume": f.get("volume"), "sasa_total": f.get("sasa_total"),
            "hydrophobicity": f.get("hydrophobicity"), "charge": f.get("charge"),
            "fpocket_residues": ";".join(f.get("residues", [])),
        })
    return out


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--labels", type=Path, required=True)
    ap.add_argument("--source", default="", help="AFDB, PDB, AF2LOCAL; vacío=todos")
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--workers", type=int, default=2)
    a = ap.parse_args()
    labels = [r for r in csv.DictReader(open(a.labels), delimiter="\t")
              if not a.source or r.get("source", "").split(":")[0] == a.source]
    rows = []
    with tempfile.TemporaryDirectory(prefix="pfb_") as td:
        with ThreadPoolExecutor(max_workers=max(1, a.workers)) as ex:
            futs = [ex.submit(one, r, Path(td)) for r in labels]
            for i, f in enumerate(as_completed(futs), 1):
                rows.extend(f.result())
                print(f"[pockets] {i}/{len(labels)}", flush=True)
    a.out.parent.mkdir(parents=True, exist_ok=True)
    with a.out.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]) if rows else ["pdb"], delimiter="\t")
        w.writeheader(); w.writerows(rows)
    print({"pdbs": len(labels), "rows": len(rows), "out": str(a.out)}, flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
