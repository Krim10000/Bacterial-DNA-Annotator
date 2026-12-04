#!/usr/bin/env python3
"""Combina site labels checked (30 nuevos) con los 5 PDB existentes.

No recalcula contactos: solo une las filas ya etiquetadas y rellena las
columnas nuevas de los 5 existentes a partir de ``pdb_site_labels.tsv``.
"""
from __future__ import annotations

import argparse
import csv
from pathlib import Path


def read(path: Path) -> list[dict]:
    with path.open() as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def classify(lig: str) -> str:
    if lig == "NPF":
        return "organic"
    if lig == "ZN":
        return "inorganic"
    return "unknown"


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--new-site", type=Path, required=True)
    ap.add_argument("--existing-site", type=Path, required=True)
    ap.add_argument("--existing-meta", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    a = ap.parse_args()
    new = read(a.new_site)
    old = read(a.existing_site)
    meta = {r["pdb"][:-4]: r for r in read(a.existing_meta)}
    fields = ["is_new"] + list(new[0])
    rows = [{"is_new": "yes", **r} for r in new]
    for r in old:
        pdb = r["pdb"]
        m = meta[pdb]
        ligs = [x for x in (r.get("ligands") or "").split(";") if x]
        eff = r.get("effector_candidate") or "no"
        rows.append({
            "is_new": "no",
            "pdb": pdb,
            "protein_chain": r["protein_chain"],
            "uniprot": r["uniprot"],
            "uniprot_pdb_dbref": "",
            "dna_contact_residues": r["dna_contact_residues"],
            "dna_binding": r["dna_binding"],
            "ligands": r["ligands"],
            "ligand_contact_residues": r["ligand_contact_residues"],
            "effector_candidate": eff,
            "effector": eff,
            "effector_biological": eff,
            "effector_ligands": ";".join(ligs) if eff == "yes" else "",
            "effector_biological_ligands": ";".join(ligs) if eff == "yes" else "",
            "ligand_classes": ";".join(f"{x}:{classify(x)}" for x in ligs),
            "pdb_protein_length": m["length"],
            "uniprot_length": m["length"],
            "length_comparable": "yes",
            "resolution": "",
            "title": "",
            "selection_group": "existing_5",
            "selection_reason": "ya integrado en v4",
            "source": "PDB",
            "evidence": "contact_4A",
            "notes": "existente v4; no re-etiquetado",
        })
    a.out.parent.mkdir(parents=True, exist_ok=True)
    with a.out.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    print({
        "rows": len(rows),
        "pdbs": len({r["pdb"] for r in rows}),
        "dna_rows": sum(r["dna_binding"] == "yes" for r in rows),
        "effector_rows": sum(r["effector"] == "yes" for r in rows),
        "out": str(a.out),
    }, flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
