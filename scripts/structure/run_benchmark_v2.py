#!/usr/bin/env python3
"""Corre F1/F2/F3 sobre el benchmark v2 12+12.

No es calibración: n=24, mezcla PDB/AF2, F4/F5 sin datos.
"""
from __future__ import annotations

import argparse
import csv
import os
import shutil
import signal
import subprocess
import sys
import tempfile
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "webapp"))

from structural_filters import p2rank  # noqa: E402


def _load_labels(path: Path) -> list[dict]:
    rows = list(csv.DictReader(open(path), delimiter="\t"))
    out = []
    for r in rows:
        src = r.get("source", "")
        if ":" in src:
            src = src.split(":", 1)[1]
        p = Path(src)
        if not p.is_absolute():
            p = ROOT / p
        if not p.exists():
            raise FileNotFoundError(p)
        out.append({**r, "pdb_path": p, "key": Path(r["pdb"]).stem})
    return out


def _run(cmd: list[str], log: Path, timeout: int | None = None) -> None:
    with open(log, "a") as fh:
        fh.write("$ " + " ".join(cmd) + "\n")
        fh.flush()
        subprocess.run(cmd, check=True, stdout=fh, stderr=subprocess.STDOUT, timeout=timeout)


def _foldseek(pdbs: list[Path], out: Path, log: Path) -> dict[str, bool]:
    out.mkdir(parents=True, exist_ok=True)
    qdb, res, tmp, m8 = out / "qdb", out / "res", out / "tmp", out / "hits.m8"
    for p in (qdb, res, tmp, m8):
        if p.is_dir():
            shutil.rmtree(p)
        elif p.exists():
            p.unlink()
    dbdir = out / "pdbs"
    dbdir.mkdir(parents=True, exist_ok=True)
    for p in pdbs:
        shutil.copy2(p, dbdir / p.name)
    _run(["foldseek", "createdb", str(dbdir), str(qdb), "--threads", "2"], log)
    _run(["foldseek", "search", str(qdb), "data/db/foldseek_swissprot",
          str(res), str(tmp), "--threads", "2"], log, timeout=3600)
    _run(["foldseek", "convertalis", str(qdb), "data/db/foldseek_swissprot",
          str(res), str(m8), "--format-output", "query,target,fident,alnlen,evalue,bits"], log)
    hits = set()
    if m8.exists():
        for line in m8.read_text().splitlines():
            if line.split("\t"):
                hits.add(Path(line.split("\t")[0]).stem)
    return {p.stem: p.stem in hits for p in pdbs}


def _enzymm(pdbs: list[Path], out: Path, log: Path) -> dict[str, bool]:
    out.mkdir(parents=True, exist_ok=True)
    exe = ROOT / ".venv/bin/enzymm"
    enzymm = str(exe) if exe.exists() else (shutil.which("enzymm") or "enzymm")
    qlist = out / "query_pdbs.list"
    qlist.write_text("\n".join(str(p) for p in pdbs) + "\n")
    hits = out / "enzymm.tsv"
    _run([enzymm, "-l", str(qlist), "-o", str(hits), "-j", "2"], log, timeout=3600)
    found = set()
    if hits.exists():
        with open(hits) as fh:
            next(fh, None)
            next(fh, None)
            for line in fh:
                c = line.split("\t")
                if c:
                    found.add(Path(c[0]).stem)
    return {p.stem: p.stem in found for p in pdbs}


def _p2rank_one(pdb: Path, outdir: Path, log: Path, timeout: int = 120) -> dict:
    """P2Rank con timeout de grupo para no dejar JVM huérfano."""
    outdir.mkdir(parents=True, exist_ok=True)
    exe = shutil.which("p2rank") or str(Path.home() / ".local/bin/p2rank")
    cmd = [exe, "predict", "-threads", "2", "-f", str(pdb.resolve()), "-o", str(outdir / "out")]
    with open(log, "a") as fh:
        fh.write("$ " + " ".join(cmd) + "\n"); fh.flush()
        proc = subprocess.Popen(cmd, stdout=fh, stderr=subprocess.STDOUT, start_new_session=True)
        try:
            rc = proc.wait(timeout=timeout)
        except subprocess.TimeoutExpired:
            os.killpg(proc.pid, signal.SIGKILL)
            proc.wait()
            return {"error": "timeout", "pockets": []}
    if rc != 0:
        return {"error": f"rc={rc}", "pockets": []}
    csvs = list((outdir / "out").glob("*_predictions.csv"))
    if not csvs:
        return {"error": "sin csv", "pockets": []}
    pockets = []
    with open(csvs[0]) as fh:
        rd = csv.reader(fh)
        header = [x.strip() for x in next(rd)]
        for row in rd:
            pockets.append({header[i]: row[i].strip() for i in range(min(len(header), len(row)))})
    return {"error": "", "pockets": pockets}


def _p2rank_all(pdbs: list[Path], out: Path, log: Path) -> dict[str, dict]:
    out.mkdir(parents=True, exist_ok=True)
    res = {}
    for i, p in enumerate(pdbs, 1):
        r = p2rank(p, timeout=120)
        # Si el wrapper no dejó datos, usar CLI con timeout de grupo.
        if not r.get("pockets") and r.get("error"):
            r = _p2rank_one(p, out / p.stem, log)
        scores = []
        for x in r.get("pockets") or []:
            try:
                scores.append(float(str(x.get("score", "")).strip()))
            except ValueError:
                pass
        mx = max(scores) if scores else None
        res[p.stem] = {"p2rank_max_score": mx,
                       "f3_pocket_any": bool(r.get("pockets")),
                       "f3_pocket_score": bool(mx is not None and mx >= 2.0),
                       "error": r.get("error", "")}
        print(f"[p2rank] {i}/{len(pdbs)} {p.name} max={mx} err={r.get('error','')}", flush=True)
    return res


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", type=Path, default=ROOT / "data/benchmark/structural_filters/v2")
    ap.add_argument("--outdir", type=Path, default=ROOT / "data/benchmark/structural_filters/v2/run")
    a = ap.parse_args()
    a.outdir.mkdir(parents=True, exist_ok=True)
    log = a.outdir / "run.log"
    labels = _load_labels(a.root / "labels.tsv")
    pdbs = [x["pdb_path"] for x in labels]
    print({"n": len(labels), "pos": sum(int(x["label"]) for x in labels)}, flush=True)
    f1 = _foldseek(pdbs, a.outdir / "foldseek", log)
    print({"f1_hits": sum(f1.values())}, flush=True)
    f2 = _enzymm(pdbs, a.outdir / "enzymm", log)
    print({"f2_hits": sum(f2.values())}, flush=True)
    f3 = _p2rank_all(pdbs, a.outdir / "p2rank", log)
    filters = a.outdir / "filters.tsv"
    with open(filters, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["pdb", "f1_foldseek", "f2_enzymm", "f3_pocket",
                    "f3_pocket_score", "p2rank_max_score"])
        for x in labels:
            k = x["key"]
            w.writerow([x["pdb"], str(f1.get(k, False)).lower(),
                        str(f2.get(k, False)).lower(),
                        str(f3[k]["f3_pocket_any"]).lower(),
                        str(f3[k]["f3_pocket_score"]).lower(),
                        f3[k]["p2rank_max_score"] if f3[k]["p2rank_max_score"] is not None else ""])
    metrics = a.outdir / "metrics.tsv"
    _run([sys.executable, str(ROOT / "scripts/structure/benchmark_filters.py"),
          "--labels", str(a.root / "labels.tsv"), "--filters", str(filters),
          "--out", str(metrics), "--skip", "f4_alphafill,f5_active_site"], log)
    print({"filters": str(filters), "metrics": str(metrics)}, flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
