#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Genera `data/complexes/<genoma>.complexes.tsv` desde genes.tsv.

Reutiliza `webapp.complexes.infer` (firmas curadas + vecindad). No es una
predicción de interfaz ni una prueba de interacción.
"""
from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "webapp"))
from complexes import infer  # noqa: E402

FIELDS = ["complex_id", "name", "contig", "start", "end", "subunits",
          "expected", "missing", "status", "evidence", "confidence", "source",
          "ecs", "flag", "limitation"]


def build(genome: str, data_root: Path) -> Path:
    rows = list(csv.DictReader(
        (data_root / "regulation" / genome / "genes.tsv").open(),
        delimiter="\t"))
    features, hits = [], {}
    for r in rows:
        gid = r.get("gene_id", "")
        if not gid:
            continue
        features.append({
            "id": gid, "type": "CDS", "contig": r.get("contig", ""),
            "start": int(r.get("start", 0) or 0),
            "end": int(r.get("end", 0) or 0),
            "strand": r.get("strand", "+"),
            "product": r.get("product", ""),
        })
        hits[gid] = {"gene": (r.get("gene_name") or "").lower(),
                     "ec": r.get("ec", "")}
    res = infer(features, hits, genome=genome)
    out = data_root / "complexes" / f"{genome}.complexes.tsv"
    out.parent.mkdir(parents=True, exist_ok=True)
    with out.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=FIELDS, delimiter="\t",
                           extrasaction="ignore")
        w.writeheader()
        for c in res["complexes"]:
            w.writerow(c if isinstance(c, dict) else c.__dict__)
    return out


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("genomes", nargs="+")
    ap.add_argument("--data-root", type=Path,
                    default=ROOT / "data")
    args = ap.parse_args()
    for g in args.genomes:
        out = build(g, args.data_root)
        print(f"{g}: {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
