#!/usr/bin/env python3
"""Descarga PDBs y calcula contactos ADN/ligando por cadena.

Salida: etiquetas auxiliares de sitio para pockets (no benchmark principal).
"""
from __future__ import annotations

import argparse
import csv
import math
import urllib.request
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
CACHE = ROOT / "data/structures/pdb_contacts"
AA = set("ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL".split())
DNA = {"DA", "DC", "DG", "DT", "DI"}
RNA = {"A", "C", "G", "U"}
SKIP_LIG = {"HOH", "WAT", "DOD"}


def fetch(pdb: str) -> Path:
    CACHE.mkdir(parents=True, exist_ok=True)
    p = CACHE / f"{pdb}.pdb"
    if not p.exists():
        url = f"https://files.rcsb.org/download/{pdb}.pdb"
        with urllib.request.urlopen(url, timeout=30) as r:
            p.write_bytes(r.read())
    return p


def parse(path: Path):
    atoms = []
    dbref = {}
    for line in path.read_text(errors="replace").splitlines():
        if line.startswith("DBREF"):
            c = line.split()
            if len(c) > 5:
                dbref[(c[2], c[5])] = c[6]
        if not line.startswith(("ATOM", "HETATM")):
            continue
        try:
            name = line[12:16].strip()
            res = line[17:20].strip()
            chain = line[21:22].strip() or "-"
            seq = int(line[22:26])
            x, y, z = float(line[30:38]), float(line[38:46]), float(line[46:54])
        except Exception:
            continue
        atoms.append({"name": name, "res": res, "chain": chain, "seq": seq,
                      "xyz": (x, y, z), "het": line.startswith("HETATM")})
    return atoms, dbref


def close(a, b, cutoff=4.0):
    return math.dist(a, b) <= cutoff


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--pdb", action="append", required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--cutoff", type=float, default=4.0)
    a = ap.parse_args()
    rows = []
    for pdb in a.pdb:
        path = fetch(pdb)
        atoms, dbref = parse(path)
        protein_chains = sorted({x["chain"] for x in atoms if x["res"] in AA})
        dna_chains = sorted({x["chain"] for x in atoms if x["res"] in DNA})
        rna_chains = sorted({x["chain"] for x in atoms if x["res"] in RNA})
        for chain in protein_chains:
            prot = [x for x in atoms if x["chain"] == chain and x["res"] in AA]
            dna_atoms = [x for x in atoms if x["chain"] in dna_chains]
            rna_atoms = [x for x in atoms if x["chain"] in rna_chains]
            dna_res = set(); rna_res = set()
            for p in prot:
                for d in dna_atoms:
                    if close(p["xyz"], d["xyz"], a.cutoff):
                        dna_res.add(f"{p['res']}{p['seq']}:{chain}")
                for d in rna_atoms:
                    if close(p["xyz"], d["xyz"], a.cutoff):
                        rna_res.add(f"{p['res']}{p['seq']}:{chain}")
            lig = defaultdict(set)
            for p in prot:
                for h in atoms:
                    if not h["het"] or h["res"] in SKIP_LIG or h["res"] in DNA or h["res"] in RNA:
                        continue
                    if close(p["xyz"], h["xyz"], a.cutoff):
                        lig[h["res"]].add(f"{p['res']}{p['seq']}:{chain}")
            rows.append({
                "pdb": pdb, "protein_chain": chain,
                "uniprot": dbref.get((chain, "UNP"), dbref.get((chain, "UNP"), "")),
                "dna_chains": ",".join(dna_chains), "rna_chains": ",".join(rna_chains),
                "dna_contact_residues": ";".join(sorted(dna_res)),
                "rna_contact_residues": ";".join(sorted(rna_res)),
                "ligands": ";".join(sorted(lig)),
                "ligand_contact_residues": ";".join(
                    f"{k}=" + ",".join(sorted(v)) for k, v in sorted(lig.items())),
            })
    a.out.parent.mkdir(parents=True, exist_ok=True)
    with a.out.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]) if rows else ["pdb"], delimiter="\t")
        w.writeheader(); w.writerows(rows)
    print({"pdbs": len(a.pdb), "rows": len(rows), "out": str(a.out)}, flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
