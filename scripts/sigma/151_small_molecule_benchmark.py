#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Cobertura del adaptador small_molecule por clase EC.

No es un benchmark de acierto: mide cuántas EC tienen reacción Rhea,
sustratos ChEBI y SMILES. Es la capa que el lookup puede validar.
"""
from __future__ import annotations

import argparse
import csv
import json
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
TSV = ROOT / "data" / "metabolism" / "tsv"
OUT = ROOT / "data" / "benchmark" / "substrate_search"


def read(path: Path) -> list[dict]:
    if not path.exists():
        return []
    with path.open(encoding="utf-8", errors="replace", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def ec_class(ec: str) -> str:
    parts = ec.split(".")
    return ".".join(parts[:2]) if len(parts) >= 2 else parts[0]


def run() -> dict:
    ec2rhea = defaultdict(set)
    for r in read(TSV / "rhea2ec.tsv"):
        rid = r.get("RHEA_ID") or ""
        ec = (r.get("ID") or "").strip()
        if rid and ec:
            ec2rhea[ec].add(rid)
    rhea_sub = defaultdict(set)
    for r in read(TSV / "rhea_participants.tsv"):
        rid = r.get("RHEA_ID") or r.get("# RHEA_ID") or ""
        if (r.get("ROLE") or "").strip().lower() != "substrates":
            continue
        if rid and r.get("CHEBI_ID"):
            rhea_sub[rid].add(r["CHEBI_ID"])
    smiles = set()
    for line in (TSV / "rhea-chebi-smiles.tsv").read_text(errors="replace").splitlines():
        cid, _, _ = line.partition("\t")
        if cid.startswith("CHEBI:"):
            smiles.add(cid.strip())
    classes = defaultdict(lambda: {"n_ec": 0, "with_rhea": 0,
                                   "with_substrate": 0, "with_smiles": 0})
    for ec, rids in ec2rhea.items():
        cls = ec_class(ec)
        c = classes[cls]
        c["n_ec"] += 1
        if rids:
            c["with_rhea"] += 1
        subs = {s for rid in rids for s in rhea_sub.get(rid, set())}
        if subs:
            c["with_substrate"] += 1
        if subs & smiles:
            c["with_smiles"] += 1
    rows = []
    for cls, c in sorted(classes.items()):
        n = c["n_ec"]
        rows.append({"ec_class": cls, **c,
                     "pct_rhea": round(100 * c["with_rhea"] / n, 1) if n else 0,
                     "pct_substrate": round(100 * c["with_substrate"] / n, 1) if n else 0,
                     "pct_smiles": round(100 * c["with_smiles"] / n, 1) if n else 0})
    return {"version": "small_molecule_benchmark_v1_2026-11-29",
            "n_ec": sum(c["n_ec"] for c in classes.values()),
            "rows": rows,
            "note": "cobertura de lookup EC→Rhea→sustrato→SMILES; no es accuracy"}


def selftest() -> str:
    result = run()
    assert result["n_ec"] > 0
    return "small_molecule coverage OK"


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--selftest", action="store_true")
    args = ap.parse_args(argv)
    if args.selftest:
        print(selftest()); return 0
    OUT.mkdir(parents=True, exist_ok=True)
    result = run()
    (OUT / "small_molecule_coverage.json").write_text(
        json.dumps(result, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    with (OUT / "small_molecule_coverage.tsv").open("w", encoding="utf-8",
                                                    newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(result["rows"][0]), delimiter="\t")
        w.writeheader(); w.writerows(result["rows"])
    print(json.dumps(result, ensure_ascii=False, indent=1))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
