#!/usr/bin/env python3
"""Parser rápido de contactos PDB usando cKDTree."""
from __future__ import annotations

import argparse
import csv
from collections import defaultdict
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

ROOT = Path(__file__).resolve().parents[2]
AA = set("ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL".split())
DNA = {"DA", "DC", "DG", "DT", "DI"}
RNA = {"A", "C", "G", "U"}
SKIP = {"HOH", "WAT", "DOD"}


def parse(path: Path):
    atoms, dbref = [], {}
    for line in path.read_text(errors="replace").splitlines():
        if line.startswith("DBREF"):
            c = line.split()
            if len(c) > 6:
                dbref[(c[2], c[5])] = c[6]
        if not line.startswith(("ATOM", "HETATM")):
            continue
        try:
            atoms.append({
                "res": line[17:20].strip(), "chain": line[21:22].strip() or "-",
                "seq": int(line[22:26]),
                "xyz": (float(line[30:38]), float(line[38:46]), float(line[46:54])),
                "het": line.startswith("HETATM"),
            })
        except Exception:
            pass
    return atoms, dbref


def contacts(prot, other, cutoff):
    if not prot or not other:
        return set()
    a = np.array([x["xyz"] for x in prot])
    b = np.array([x["xyz"] for x in other])
    tree = cKDTree(a)
    pairs = tree.query_ball_point(b, r=cutoff)
    out = set()
    for j, idxs in enumerate(pairs):
        for i in idxs:
            p = prot[i]
            out.add(f"{p['res']}{p['seq']}:{p['chain']}")
    return out


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--pdb-dir", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--cutoff", type=float, default=4.0)
    a = ap.parse_args()
    rows = []
    for path in sorted(a.pdb_dir.glob("*.pdb")):
        atoms, dbref = parse(path)
        pchains = sorted({x["chain"] for x in atoms if x["res"] in AA})
        dchains = sorted({x["chain"] for x in atoms if x["res"] in DNA})
        rchains = sorted({x["chain"] for x in atoms if x["res"] in RNA})
        dna_atoms = [x for x in atoms if x["chain"] in dchains]
        rna_atoms = [x for x in atoms if x["chain"] in rchains]
        lig_atoms = [x for x in atoms if x["het"] and x["res"] not in SKIP | DNA | RNA]
        for chain in pchains:
            prot = [x for x in atoms if x["chain"] == chain and x["res"] in AA]
            dna = contacts(prot, dna_atoms, a.cutoff)
            rna = contacts(prot, rna_atoms, a.cutoff)
            by_lig = defaultdict(set)
            if prot and lig_atoms:
                ptree = cKDTree(np.array([x["xyz"] for x in prot]))
                for i in ptree.query_ball_point(np.array([x["xyz"] for x in lig_atoms]), r=a.cutoff):
                    pass
                # map ligand atoms to nearby protein atoms
                lig_hits = ptree.query_ball_point(np.array([x["xyz"] for x in lig_atoms]), r=a.cutoff)
                for h, idxs in zip(lig_atoms, lig_hits):
                    for i in idxs:
                        p = prot[i]
                        by_lig[h["res"]].add(f"{p['res']}{p['seq']}:{p['chain']}")
            rows.append({
                "pdb": path.stem, "protein_chain": chain,
                "uniprot": dbref.get((chain, "UNP"), ""),
                "dna_chains": ",".join(dchains), "rna_chains": ",".join(rchains),
                "dna_contact_residues": ";".join(sorted(dna)),
                "rna_contact_residues": ";".join(sorted(rna)),
                "ligands": ";".join(sorted(by_lig)),
                "ligand_contact_residues": ";".join(
                    f"{k}={','.join(sorted(v))}" for k, v in sorted(by_lig.items())),
            })
    a.out.parent.mkdir(parents=True, exist_ok=True)
    with a.out.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]) if rows else ["pdb"], delimiter="\t")
        w.writeheader(); w.writerows(rows)
    print({"pdbs": len(list(a.pdb_dir.glob('*.pdb'))), "rows": len(rows), "out": str(a.out)}, flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
