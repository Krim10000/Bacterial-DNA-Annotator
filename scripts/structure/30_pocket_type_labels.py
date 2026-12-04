#!/usr/bin/env python3
"""Etiquetas iniciales de tipo de pocket: catálisis por EnzyMM vs P2Rank."""
from __future__ import annotations

import csv
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "webapp"))

from pocket_compare import p2rank_residues  # noqa: E402
from pocket_type_rules import classify_pocket  # noqa: E402
from structural_filters import p2rank  # noqa: E402

BASE = ROOT / "data/benchmark/structural_filters/v4"


def load_enzymm() -> dict[str, set[str]]:
    out: dict[str, set[str]] = {}
    p = BASE / "run/enzymm/enzymm.tsv"
    with open(p) as fh:
        next(fh, None); next(fh, None); header = next(fh).rstrip("\n").split("\t")
        idx = {k: i for i, k in enumerate(header)}
        for line in fh:
            c = line.rstrip("\n").split("\t")
            if len(c) <= idx["matched_residues"]:
                continue
            q = Path(c[0]).stem
            out.setdefault(q, set()).update(p2rank_residues(c[idx["matched_residues"]]))
    return out


def resolve(rec: dict) -> Path:
    s = rec.get("source", "")
    if ":" in s:
        s = s.split(":", 1)[1]
    p = Path(s)
    return p if p.is_absolute() else ROOT / p


def main() -> int:
    labels = list(csv.DictReader(open(BASE / "labels.tsv"), delimiter="\t"))
    enz = load_enzymm()
    rows = []
    for rec in labels:
        pdb = resolve(rec)
        try:
            r = p2rank(pdb)
        except Exception:
            continue
        residues = enz.get(pdb.stem, set())
        for pocket in r.get("pockets") or []:
            pr = p2rank_residues(pocket.get("residue_ids") or pocket.get("residues"))
            overlap = len(pr & residues)
            cls = classify_pocket(catalytic_overlap=overlap,
                                  p2rank_score=float(pocket["score"]) if pocket.get("score") else None)
            rows.append({
                "pdb": rec["pdb"], "label": rec["label"],
                "source": rec.get("source", "").split(":")[0],
                "p2rank_pocket": pocket.get("name") or "pocket",
                "p2rank_score": pocket.get("score"),
                "catalytic_overlap": overlap,
                "pocket_type": cls["pocket_type"],
                "compatible_types": ";".join(cls["compatible_types"]),
                "confidence": cls["confidence"],
                "residues": pocket.get("residue_ids") or "",
                "notes": cls["notes"],
            })
    out = BASE / "run/pocket_type_labels.tsv"
    with out.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]) if rows else ["pdb"], delimiter="\t")
        w.writeheader(); w.writerows(rows)
    print({"rows": len(rows), "catalytic": sum(r["pocket_type"] == "catalytic" for r in rows), "out": str(out)}, flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
