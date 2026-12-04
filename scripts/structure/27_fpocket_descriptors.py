#!/usr/bin/env python3
"""Genera descriptores fpocket para uno o varios PDB."""
from __future__ import annotations

import argparse
import csv
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "webapp"))

from fpocket_adapter import run_fpocket  # noqa: E402


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--pdb", type=Path, action="append", required=True)
    ap.add_argument("--out", type=Path, required=True)
    a = ap.parse_args()
    a.out.parent.mkdir(parents=True, exist_ok=True)
    rows = []
    with tempfile.TemporaryDirectory(prefix="fpd_") as td:
        for i, pdb in enumerate(a.pdb):
            r = run_fpocket(pdb, Path(td) / f"{i}_{pdb.stem}")
            for p in r["pockets"]:
                rows.append({"pdb": pdb.name, **p,
                             "residues": ";".join(p.get("residues", [])),
                             "error": r.get("error", "")})
    fields = ["pdb", "pocket_id", "score", "druggability", "volume", "sasa_total",
              "sasa_polar", "sasa_apolar", "hydrophobicity", "charge", "flexibility",
              "alpha_spheres", "residues", "error"]
    with a.out.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        w.writeheader(); w.writerows(rows)
    print({"rows": len(rows), "out": str(a.out)}, flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
