#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Cura el gold de brechas de GapMind a nivel de paso.

`aa.known.gaps.tsv` = brecha conocida (protótrofo sin candidato).
`aa.curated.gaps.tsv` = brecha espuria (negativo curado).
No es gold por metabolito ni por todas las rutas.
"""
from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]


def read(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", errors="replace", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--raw-dir", type=Path,
                    default=ROOT / ".scratch/gap_gold/raw")
    ap.add_argument("--out", type=Path,
                    default=ROOT / "data/metabolism/gap_gold_gapmind.tsv")
    args = ap.parse_args()
    rows = []
    for name, label in (("aa.known.gaps.tsv", "gap"),
                        ("aa.curated.gaps.tsv", "spurious")):
        for r in read(args.raw_dir / name):
            rows.append({
                "source": "GapMind",
                "gdb": r.get("gdb", ""), "genome_id": r.get("gid", ""),
                "genome_name": r.get("genomeName", ""),
                "pathway": r.get("pathway", ""), "step": r.get("step", ""),
                "label": label, "class": r.get("class", ""),
                "comment": r.get("comment", ""),
            })
    args.out.parent.mkdir(parents=True, exist_ok=True)
    cols = ["source", "gdb", "genome_id", "genome_name", "pathway", "step",
            "label", "class", "comment"]
    with args.out.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t")
        w.writeheader(); w.writerows(rows)
    summary = {"rows": len(rows),
               "gaps": sum(1 for r in rows if r["label"] == "gap"),
               "spurious": sum(1 for r in rows if r["label"] == "spurious")}
    (ROOT / "reports").mkdir(exist_ok=True)
    (ROOT / "reports/gap_gold_summary.json").write_text(
        json.dumps(summary, indent=2), encoding="utf-8")
    print(summary, "->", args.out)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
