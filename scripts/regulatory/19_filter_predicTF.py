#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Filtro post-hoc de PredicTF por clase no-TF.

No modifica pesos. Marca `tf=false` cuando la clase top-1 es una familia no-TF
evidente (peptidasa, ABC, Mur, chaperona, etc.). Sirve como evidencia de familia,
no para rescatar candidatos: la fuente sigue siendo untrusted.
"""
from __future__ import annotations

import argparse
import csv
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SRC = ROOT / "data/tf_external/predicTF"
DST = ROOT / "data/tf_external/predicTF_filtered"
NEG = re.compile(
    r"(peptidase|ABC|MurC|MurD|MurE|MurF|class-I|class-II|class-III|"
    r"DnaJ|heat|SNF2|D-alanine|SecA|Clp|DEAD|RelB|CarB|enoyl-CoA|"
    r"dihydrofolate|Ap4A|aldolase|transferase|binding-protein|short-chain|"
    r"catalase|azoreductase|chaperonin|GroES|FIS|Ruv|Fmt|TrpA|TrpB|UbiA|"
    r"peroxiredoxin|shikimate|FGGY|NlpA|EzrA|GSP|beta|universal)", re.I)


def filter_row(row: dict[str, str]) -> dict[str, str]:
    out = dict(row)
    if str(row.get("tf", "")).lower() == "true" and NEG.search(row.get("tf_class", "")):
        out["tf"] = "false"
        out["filtered_by"] = "non_tf_class"
        out["source"] = "PredicTF_filtered"
    else:
        out.setdefault("filtered_by", "")
    return out


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--genome", required=True)
    ap.add_argument("--src", type=Path, default=None)
    ap.add_argument("--out", type=Path, default=None)
    args = ap.parse_args()
    src = args.src or SRC / f"{args.genome}.tsv"
    dst = args.out or DST / f"{args.genome}.tsv"
    if not src.exists():
        raise SystemExit(f"Falta {src}")
    rows = list(csv.DictReader(src.open(encoding="utf-8"), delimiter="\t"))
    fields = list(rows[0]) if rows else ["protein_id", "tf", "score", "source"]
    if "filtered_by" not in fields:
        fields.append("filtered_by")
    dst.parent.mkdir(parents=True, exist_ok=True)
    with dst.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t",
                           extrasaction="ignore")
        w.writeheader()
        w.writerows(filter_row(r) for r in rows)
    n = sum(1 for r in rows if str(r.get("tf", "")).lower() == "true")
    kept = sum(1 for r in rows
               if str(filter_row(r).get("tf", "")).lower() == "true")
    print(f"{args.genome}: tf {n} -> {kept} · {dst}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
