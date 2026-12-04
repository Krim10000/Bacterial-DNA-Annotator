#!/usr/bin/env python3
"""Une contactos PDB (ADN/ligando) con pockets P2Rank."""
from __future__ import annotations

import argparse
import csv
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "webapp"))

from structural_filters import p2rank  # noqa: E402
from pocket_compare import p2rank_residues  # noqa: E402
from pocket_type_rules import classify_pocket  # noqa: E402

RE = re.compile(r"([A-Za-z]{3})(\d+):([^;,\s]+)")


def cset(text: str) -> set[str]:
    return {f"{m.group(3)}:{m.group(2)}" for m in RE.finditer(text or "")}


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--contacts", type=Path, required=True)
    ap.add_argument("--features", type=Path, required=True)
    ap.add_argument("--pdb-dir", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    a = ap.parse_args()
    contacts = {}
    for r in csv.DictReader(open(a.contacts), delimiter="\t"):
        c = contacts.setdefault(r["pdb"], {"dna": set(), "lig": set(), "uniprot": r["uniprot"]})
        c["dna"] |= cset(r["dna_contact_residues"])
        c["lig"] |= cset(r["ligand_contact_residues"])
    rows = []
    for feat in csv.DictReader(open(a.features), delimiter="\t"):
        pdb = Path(feat["pdb"]).stem
        if pdb not in contacts:
            continue
        r = p2rank(a.pdb_dir / f"{pdb}.pdb")
        for pocket in r.get("pockets", []):
            if (pocket.get("name") or "pocket") != feat["p2rank_pocket"]:
                continue
            res = p2rank_residues(pocket.get("residue_ids") or pocket.get("residues"))
            c = contacts[pdb]
            dna = len(res & c["dna"])
            lig = len(res & c["lig"])
            cls = classify_pocket(dna_contacts=dna, effector_ligand=lig > 0,
                                  p2rank_score=float(pocket["score"]) if pocket.get("score") else None)
            rows.append({
                "pdb": pdb + ".pdb", "uniprot": c["uniprot"],
                "p2rank_pocket": pocket.get("name"),
                "p2rank_score": pocket.get("score"),
                "dna_overlap": dna, "ligand_overlap": lig,
                "pocket_type": cls["pocket_type"],
                "compatible_types": ";".join(cls["compatible_types"]),
                "confidence": cls["confidence"], "notes": cls["notes"],
            })
    a.out.parent.mkdir(parents=True, exist_ok=True)
    with a.out.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]) if rows else ["pdb"], delimiter="\t")
        w.writeheader(); w.writerows(rows)
    print({"rows": len(rows), "out": str(a.out)}, flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
