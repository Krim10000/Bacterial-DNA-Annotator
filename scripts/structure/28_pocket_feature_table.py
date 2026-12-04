#!/usr/bin/env python3
"""Tabla de features P2Rank + fpocket para pockets de un PDB."""
from __future__ import annotations

import argparse
import csv
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "webapp"))

from fpocket_adapter import run_fpocket  # noqa: E402
from pocket_compare import best_match  # noqa: E402
from structural_filters import p2rank  # noqa: E402


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--pdb", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    a = ap.parse_args()
    p2 = p2rank(a.pdb)
    with tempfile.TemporaryDirectory(prefix="pf_") as td:
        fp = run_fpocket(a.pdb, Path(td))
        fp_by_id = {p["pocket_id"]: p for p in fp.get("pockets", [])}
        rows = []
        for pocket in p2.get("pockets", []):
            m = best_match(pocket, fp.get("pockets", []))
            f = fp_by_id.get(m["fpocket_id"], {})
            rows.append({
                "pdb": a.pdb.name,
                "p2rank_pocket": pocket.get("name") or "pocket",
                "p2rank_score": pocket.get("score"),
                "fpocket_id": m["fpocket_id"],
                "jaccard": m["jaccard"],
                "fpocket_score": f.get("score"),
                "druggability": f.get("druggability"),
                "volume": f.get("volume"),
                "sasa_total": f.get("sasa_total"),
                "hydrophobicity": f.get("hydrophobicity"),
                "charge": f.get("charge"),
                "fpocket_residues": ";".join(f.get("residues", [])),
            })
    a.out.parent.mkdir(parents=True, exist_ok=True)
    with a.out.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]) if rows else ["pdb"], delimiter="\t")
        w.writeheader(); w.writerows(rows)
    print({"rows": len(rows), "out": str(a.out)}, flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
