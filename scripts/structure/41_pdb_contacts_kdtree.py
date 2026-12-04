#!/usr/bin/env python3
"""Parser cKDTree de contactos ADN/ligando (salida compatible con 31).

Corrige el mapeo de contactos de ligando: anota residuos PROTEICOS, no
residuos del ligando. No modifica 31 ni 39_fast.
"""
from __future__ import annotations

import argparse
import csv
from collections import defaultdict
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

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
            atoms.append({
                "res": line[17:20].strip(),
                "chain": line[21:22].strip() or "-",
                "seq": int(line[22:26]),
                "xyz": (float(line[30:38]), float(line[38:46]), float(line[46:54])),
                "het": line.startswith("HETATM"),
            })
        except Exception:
            pass
    return atoms, dbref


def close_pairs(prot, other, cutoff):
    """Devuelve, por cada atomo de other, los indices de prot a <= cutoff."""
    if not prot or not other:
        return [[] for _ in other]
    tree = cKDTree(np.asarray([x["xyz"] for x in prot], dtype=float))
    return tree.query_ball_point(np.asarray([x["xyz"] for x in other], dtype=float), r=cutoff)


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
        pchains = sorted({x["chain"] for x in atoms if x["res"] in AA})
        dchains = sorted({x["chain"] for x in atoms if x["res"] in DNA})
        rchains = sorted({x["chain"] for x in atoms if x["res"] in RNA})
        dna_atoms = [x for x in atoms if x["chain"] in dchains and x["res"] in DNA]
        rna_atoms = [x for x in atoms if x["chain"] in rchains and x["res"] in RNA]
        lig_atoms = [x for x in atoms if x["het"] and x["res"] not in SKIP_LIG
                     and x["res"] not in DNA and x["res"] not in RNA]
        for chain in pchains:
            prot = [x for x in atoms if x["chain"] == chain and x["res"] in AA]
            dna_res, rna_res = set(), set()
            for other, out in ((dna_atoms, dna_res), (rna_atoms, rna_res)):
                for j, idxs in enumerate(close_pairs(prot, other, a.cutoff)):
                    for i in idxs:
                        p = prot[i]
                        out.add(f"{p['res']}{p['seq']}:{chain}")
            by_lig = defaultdict(set)
            for h, idxs in zip(lig_atoms, close_pairs(prot, lig_atoms, a.cutoff)):
                for i in idxs:
                    p = prot[i]
                    by_lig[h["res"]].add(f"{p['res']}{p['seq']}:{chain}")
            rows.append({
                "pdb": pdb, "protein_chain": chain,
                "uniprot": dbref.get((chain, "UNP"), ""),
                "dna_chains": ",".join(dchains), "rna_chains": ",".join(rchains),
                "dna_contact_residues": ";".join(sorted(dna_res)),
                "rna_contact_residues": ";".join(sorted(rna_res)),
                "ligands": ";".join(sorted(by_lig)),
                "ligand_contact_residues": ";".join(
                    f"{k}=" + ",".join(sorted(v)) for k, v in sorted(by_lig.items())),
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
