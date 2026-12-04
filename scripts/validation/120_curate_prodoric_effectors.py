#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Cura efectores TF de PRODORIC desde su API pública.

Salida canónica:
  source, organism, tf, mx, effector_type, effector, condition, regulation,
  protein, references

No es gold de brechas; es una tabla curada de moduladores TF.
"""
from __future__ import annotations

import argparse
import csv
import json
import urllib.request
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
API = "https://www.prodoric.de/api/matrix/"


def get_json(mx: int) -> dict:
    with urllib.request.urlopen(f"{API}MX{int(mx):06d}", timeout=30) as fh:
        return json.load(fh)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--matrix-list", type=Path,
                    default=ROOT / ".scratch/gap_gold/raw/prodoric_matrix_list.json")
    ap.add_argument("--out", type=Path,
                    default=ROOT / "data/metabolism/effectors_prodoric.tsv")
    ap.add_argument("--workers", type=int, default=6)
    args = ap.parse_args()
    matrices = json.loads(args.matrix_list.read_text())
    rows = []
    errors = []
    with ThreadPoolExecutor(max_workers=args.workers) as ex:
        futs = {ex.submit(get_json, int(m["mx"])): m for m in matrices}
        for fut in as_completed(futs):
            try:
                d = fut.result()
            except Exception as exc:  # noqa: BLE001
                errors.append({"mx": futs[fut].get("mx"), "error": str(exc)[:200]})
                continue
            organism = (d.get("organism") or {}).get("name", "")
            for e in d.get("effectors") or []:
                rows.append({
                    "source": "PRODORIC",
                    "organism": organism,
                    "tf": d.get("name", ""),
                    "mx": d.get("mx", ""),
                    "effector_type": "metabolite" if e.get("metabolite") else
                                     "condition" if e.get("condition") else
                                     "protein" if e.get("protein") else "",
                    "effector": e.get("metabolite") or e.get("condition") or
                                e.get("protein") or "",
                    "condition": e.get("condition", ""),
                    "regulation": e.get("regulation", ""),
                    "protein": e.get("protein", ""),
                    "references": ";".join(map(str, e.get("references") or [])),
                })
    args.out.parent.mkdir(parents=True, exist_ok=True)
    cols = ["source", "organism", "tf", "mx", "effector_type", "effector",
            "condition", "regulation", "protein", "references"]
    with args.out.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t")
        w.writeheader(); w.writerows(rows)
    print(f"{len(matrices)} matrices, {len(rows)} efectores, {len(errors)} errores -> {args.out}")
    if errors:
        print("errores:", errors[:5])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
