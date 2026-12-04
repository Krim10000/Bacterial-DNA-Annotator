#!/usr/bin/env python3
"""Parser rapido de contactos ADN/ligando, compatible con 31_pdb_contact_labels.

Misma definicion geometrica (residuo proteico a <= cutoff A de ADN o ligando)
y mismo esquema de salida. Usa una rejilla espacial para evitar el coste
cuadratico del parser de referencia; no modifica el parser 31.
"""
from __future__ import annotations

import argparse
import csv
import math
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
CACHE = ROOT / "data/structures/pdb_contacts"
AA = set("ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL".split())
DNA = {"DA", "DC", "DG", "DT", "DI"}
RNA = {"A", "C", "G", "U"}
SKIP_LIG = {"HOH", "WAT", "DOD"}


def fetch(pdb: str) -> Path:
    import urllib.request

    CACHE.mkdir(parents=True, exist_ok=True)
    p = CACHE / f"{pdb}.pdb"
    if not p.exists():
        url = f"https://files.rcsb.org/download/{pdb}.pdb"
        req = urllib.request.Request(url, headers={"User-Agent": "dna-poc-structural-labels/1.0"})
        with urllib.request.urlopen(req, timeout=120) as r:
            p.write_bytes(r.read())
    return p


def parse(path: Path):
    atoms = []
    dbref = {}
    for line in path.read_text(errors="replace").splitlines():
        if line.startswith("DBREF"):
            c = line.split()
            if len(c) > 6:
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


def grid_add(grid: dict, atom: dict, cell: float) -> None:
    key = tuple(int(math.floor(v / cell)) for v in atom["xyz"])
    grid[key].append(atom)


def neighbours(grid: dict, xyz: tuple, cell: float):
    cx, cy, cz = (int(math.floor(v / cell)) for v in xyz)
    for dx in (-1, 0, 1):
        for dy in (-1, 0, 1):
            for dz in (-1, 0, 1):
                yield from grid.get((cx + dx, cy + dy, cz + dz), ())


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--pdb", action="append", required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--cutoff", type=float, default=4.0)
    a = ap.parse_args()
    cell = max(a.cutoff, 0.1)
    rows = []
    for pdb in a.pdb:
        path = fetch(pdb)
        atoms, dbref = parse(path)
        protein_chains = sorted({x["chain"] for x in atoms if x["res"] in AA})
        dna_chains = sorted({x["chain"] for x in atoms if x["res"] in DNA})
        rna_chains = sorted({x["chain"] for x in atoms if x["res"] in RNA})
        dna_atoms = [x for x in atoms if x["chain"] in dna_chains and x["res"] in DNA]
        rna_atoms = [x for x in atoms if x["chain"] in rna_chains and x["res"] in RNA]
        lig_atoms = [x for x in atoms if x["het"] and x["res"] not in SKIP_LIG
                     and x["res"] not in DNA and x["res"] not in RNA]
        dna_grid: dict = defaultdict(list)
        rna_grid: dict = defaultdict(list)
        lig_grid: dict = defaultdict(list)
        for x in dna_atoms:
            grid_add(dna_grid, x, cell)
        for x in rna_atoms:
            grid_add(rna_grid, x, cell)
        for x in lig_atoms:
            grid_add(lig_grid, x, cell)
        for chain in protein_chains:
            prot = [x for x in atoms if x["chain"] == chain and x["res"] in AA]
            dna_res = set()
            rna_res = set()
            lig = defaultdict(set)
            for p in prot:
                tag = f"{p['res']}{p['seq']}:{chain}"
                for d in neighbours(dna_grid, p["xyz"], cell):
                    if math.dist(p["xyz"], d["xyz"]) <= a.cutoff:
                        dna_res.add(tag)
                for d in neighbours(rna_grid, p["xyz"], cell):
                    if math.dist(p["xyz"], d["xyz"]) <= a.cutoff:
                        rna_res.add(tag)
                for h in neighbours(lig_grid, p["xyz"], cell):
                    if math.dist(p["xyz"], h["xyz"]) <= a.cutoff:
                        lig[h["res"]].add(tag)
            rows.append({
                "pdb": pdb, "protein_chain": chain,
                "uniprot": dbref.get((chain, "UNP"), ""),
                "dna_chains": ",".join(dna_chains), "rna_chains": ",".join(rna_chains),
                "dna_contact_residues": ";".join(sorted(dna_res)),
                "rna_contact_residues": ";".join(sorted(rna_res)),
                "ligands": ";".join(sorted(lig)),
                "ligand_contact_residues": ";".join(
                    f"{k}=" + ",".join(sorted(v)) for k, v in sorted(lig.items())),
            })
    a.out.parent.mkdir(parents=True, exist_ok=True)
    fields = list(rows[0]) if rows else ["pdb"]
    with a.out.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    print({"pdbs": len(a.pdb), "rows": len(rows), "out": str(a.out)}, flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
