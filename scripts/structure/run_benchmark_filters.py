#!/usr/bin/env python3
"""Genera F1/F2/F3 para el benchmark 30+30 y ejecuta la calibración.

No calcula F4/F5: no hay AlphaFill ni sitios activos para estos PDBs.
"""
from __future__ import annotations

import argparse
import csv
import json
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "webapp"))

from structural_filters import p2rank  # noqa: E402
from structural_annotation import scan_pdbs  # noqa: E402


def _norm(p: str) -> str:
    return Path(str(p)).stem


def _bool(v) -> str:
    return "true" if str(v).strip().lower() in {"1", "true", "yes", "si", "sí"} else "false"


def foldseek_hits(pdbs: list[Path], outdir: Path) -> dict[str, bool]:
    outdir.mkdir(parents=True, exist_ok=True)
    qdb = outdir / "qdb"
    res = outdir / "res"
    tmp = outdir / "tmp"
    m8 = outdir / "hits.m8"
    import shutil
    for p in (qdb, res, tmp, m8):
        if p.is_dir():
            shutil.rmtree(p)
        elif p.exists():
            p.unlink()
    subprocess.run(["foldseek", "createdb", str(pdbs[0].parent.parent), str(qdb),
                    "--threads", "4"], check=True, capture_output=True, text=True)
    subprocess.run(["foldseek", "search", str(qdb), "data/db/foldseek_swissprot",
                    str(res), str(tmp), "--threads", "4"], check=True,
                   capture_output=True, text=True)
    subprocess.run(["foldseek", "convertalis", str(qdb), "data/db/foldseek_swissprot",
                    str(res), str(m8), "--format-output",
                    "query,target,fident,alnlen,evalue,bits"], check=True,
                   capture_output=True, text=True)
    hits = {}
    if m8.exists():
        for line in open(m8):
            c = line.split("\t")
            if c:
                hits[_norm(c[0])] = True
    return hits


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", type=Path,
                    default=ROOT / "data/benchmark/structural_filters")
    ap.add_argument("--outdir", type=Path, default=None)
    a = ap.parse_args()
    root = a.root
    out = a.outdir or root / "run30"
    out.mkdir(parents=True, exist_ok=True)
    pdbs = sorted((root / "pdb30/pos").glob("*.pdb")) + sorted((root / "pdb30/neg").glob("*.pdb"))
    print({"pdbs": len(pdbs), "outdir": str(out)}, flush=True)
    if len(pdbs) < 60:
        print("ERROR: faltan PDBs; se esperaban 60", flush=True)
        return 2

    f1 = foldseek_hits(pdbs, out / "foldseek")
    print({"f1_hits": len(f1)}, flush=True)

    enz = scan_pdbs(pdbs, out / "enzymm", jobs=4)
    f2 = {_norm(h.get("query_id", "")) for h in (enz.get("hits") or [])}
    print({"f2_hits": len(f2), "enz_error": enz.get("error", "")}, flush=True)

    rows = []
    for p in pdbs:
        key = p.stem
        pk = p2rank(p)
        pockets = pk.get("pockets") or []
        rows.append({
            "pdb": p.name,
            "f1_foldseek": _bool(key in f1),
            "f2_enzymm": _bool(key in f2),
            "f3_pocket": _bool(len(pockets) > 0),
            "f4_alphafill": "false",
            "f5_active_site": "false",
        })
        print({"pdb": p.name, "pockets": len(pockets), "err": pk.get("error", "")}, flush=True)

    filt = root / "filters30.tsv"
    with open(filt, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t")
        w.writeheader(); w.writerows(rows)
    metrics = root / "metrics30.tsv"
    subprocess.run([sys.executable, str(ROOT / "scripts/structure/benchmark_filters.py"),
                    "--labels", str(root / "labels30.tsv"),
                    "--filters", str(filt), "--out", str(metrics),
                    "--skip", "f4_alphafill,f5_active_site"],
                   check=True)
    print({"filters": str(filt), "metrics": str(metrics)}, flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
