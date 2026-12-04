#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Valida sitios UniProt publicados contra pockets de AF.

Casos: TreR (trehalosa-6-P) y BirA (biotina). El sitio se toma de UniProt
Binding site; se alinea la secuencia UniProt al AF y se comparan residuos.
No usa la etiqueta como feature.
"""
from __future__ import annotations

import argparse
import csv
import importlib.util
import json
import shutil
import subprocess
import sys
from pathlib import Path

import requests
from Bio import Align

ROOT = Path(__file__).resolve().parents[2]
CASES = [
    {"tf": "TreR", "accession": "P36673",
     "pdb": "data/allostery/work/af/TreR.pdb",
     "out": "data/allostery/p2r_test/TreR_uniprot"},
    {"tf": "BirA", "accession": "P06709",
     "pdb": "data/allostery/work/af/BirA.pdb",
     "out": "data/allostery/p2r_test/BirA_uniprot"},
]
COLS = ["tf", "accession", "site_type", "n_site_residues", "n_pockets",
        "best_rank", "best_overlap", "top1_overlap", "identity", "coverage",
        "status", "site_residues"]


def _load_114():
    spec = importlib.util.spec_from_file_location(
        "m114", ROOT / "scripts" / "sigma" / "114_map_uniprot_pdb.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def fetch_uniprot(acc: str) -> dict:
    cache = ROOT / "data" / "allostery" / "work" / "uniprot_sites"
    cache.mkdir(parents=True, exist_ok=True)
    path = cache / f"{acc}.json"
    if path.exists():
        return json.loads(path.read_text())
    r = requests.get(f"https://rest.uniprot.org/uniprotkb/{acc}.json",
                     timeout=30)
    r.raise_for_status()
    path.write_bytes(r.content)
    return r.json()


def run_p2rank(pdb: Path, out: Path) -> Path:
    preds = sorted(out.glob("*_predictions.csv"))
    if preds:
        return preds[0]
    out.mkdir(parents=True, exist_ok=True)
    exe = shutil.which("p2rank")
    if not exe:
        raise RuntimeError("p2rank no está instalado")
    subprocess.run(["nice", "-n", "19", exe, "predict", "-f", str(pdb.resolve()),
                    "-o", str(out.resolve())], check=True,
                   stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL,
                   timeout=300)
    preds = sorted(out.glob("*_predictions.csv"))
    if not preds:
        raise RuntimeError("sin predictions")
    return preds[0]


def parse_pockets(path: Path) -> list[dict]:
    out = []
    with path.open(encoding="utf-8", errors="replace") as fh:
        for raw in csv.DictReader(fh):
            r = {(k or "").strip(): (v or "").strip() for k, v in raw.items()}
            res = set(r.get("residue_ids", "").split())
            if not res:
                continue
            out.append({"rank": int(r.get("rank", 0)),
                        "score": float(r.get("score", 0) or 0),
                        "residues": res})
    return sorted(out, key=lambda x: x["rank"])


def align(useq: str, tseq: str) -> tuple[dict[int, int], float, float]:
    a = Align.PairwiseAligner(); a.mode = "local"
    a.match_score = 2.0; a.mismatch_score = -1.0
    a.open_gap_score = -4.0; a.extend_gap_score = -1.0
    aln = a.align(useq, tseq)[0]
    q = t = 0; mp = {}; matches = length = 0
    for ca, cb in zip(str(aln.query), str(aln.target)):
        if ca != "-" and cb != "-":
            mp[q] = t; length += 1
            matches += int(ca == cb); q += 1; t += 1
        elif ca != "-":
            q += 1
        else:
            t += 1
    return mp, matches / length if length else 0.0, len(mp) / max(1, len(tseq))


def evaluate(case: dict) -> dict:
    m = _load_114()
    pdb_text = (ROOT / case["pdb"]).read_text(errors="replace")
    parsed = m.parse_pdb(pdb_text)
    chain = m.best_chain(parsed)
    tseq, nums = m.chain_sequence(parsed, chain)
    uni = fetch_uniprot(case["accession"])
    useq = uni.get("sequence", {}).get("value", "")
    mp, ident, cov = align(useq, tseq)
    site = set()
    types = []
    for f in uni.get("features", []):
        if f.get("type") not in {"Binding site", "Active site", "Metal binding"}:
            continue
        try:
            s = int(f["location"]["start"]["value"])
            e = int(f["location"]["end"]["value"])
        except Exception:
            continue
        types.append(f["type"])
        for i in range(s, e + 1):
            if (i - 1) in mp:
                idx = mp[i - 1]
                if 0 <= idx < len(nums):
                    site.add(f"{chain}_{nums[idx]}")
    pred = run_p2rank(ROOT / case["pdb"], ROOT / case["out"])
    pockets = parse_pockets(pred)
    if not pockets:
        return {"tf": case["tf"], "accession": case["accession"],
                "site_type": ",".join(sorted(set(types))),
                "n_site_residues": len(site), "n_pockets": 0,
                "status": "no_pockets", "site_residues": " ".join(sorted(site))}
    best = max(pockets, key=lambda p: (len(p["residues"] & site), -p["rank"]))
    top1 = pockets[0]
    ov = len(best["residues"] & site)
    status = "recovered" if ov >= 2 else "not_recovered"
    return {"tf": case["tf"], "accession": case["accession"],
            "site_type": ",".join(sorted(set(types))),
            "n_site_residues": len(site), "n_pockets": len(pockets),
            "best_rank": best["rank"], "best_overlap": ov,
            "top1_overlap": len(top1["residues"] & site),
            "identity": round(ident, 3), "coverage": round(cov, 3),
            "status": status, "site_residues": " ".join(sorted(site))}


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--selftest", action="store_true")
    args = ap.parse_args(argv)
    if args.selftest:
        mp, idn, cov = align("ACDE", "ACDE")
        assert mp[0] == 0 and idn == 1.0
        return 0
    rows = [evaluate(c) for c in CASES]
    out = ROOT / "data" / "allostery" / "literature_validation_uniprot.tsv"
    with out.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=COLS, delimiter="\t")
        w.writeheader(); w.writerows(rows)
    for r in rows:
        print(r["tf"], r["status"], "rank", r.get("best_rank"),
              "overlap", r.get("best_overlap"), "site", r["n_site_residues"])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
