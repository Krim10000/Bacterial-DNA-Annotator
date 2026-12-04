#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Adaptador small_molecule: EC → Rhea → sustratos → compatibilidad de pocket.

No hace docking ni afirma reacción. Genera candidatos de metabolito/cofactor
con evidencia de reacción y una heurística de compatibilidad fisicoquímica.
"""
from __future__ import annotations

import argparse
import csv
import json
import math
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "data" / "sigma" / "structures"
TSV = ROOT / "data" / "metabolism" / "tsv"
VERSION = "small_molecule_v1_2026-11-29"
HYDRO = set("AVILMFWYC")
AROM = set("FWYH")
POS = set("KRH")
NEG = set("DE")
VOL = {"A": 1, "G": 1, "S": 2, "C": 2, "T": 3, "V": 4, "I": 4,
       "L": 4, "M": 4, "F": 5, "W": 5, "Y": 5, "H": 3, "D": 3,
       "E": 3, "N": 3, "Q": 3, "K": 4, "R": 4, "P": 3}


def _read(path: Path) -> list[dict]:
    if not path.exists():
        return []
    with path.open(encoding="utf-8", errors="replace", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def pocket_profile(accession: str, rank: str) -> dict:
    row = next((r for r in _read(BASE / "pocket_candidates_enriched.tsv")
                if r.get("accession") == accession
                and str(r.get("pocket_rank")) == str(rank)), {})
    residues = []
    for token in str(row.get("residues", "")).replace(",", " ").split():
        if "_" not in token:
            continue
        chain, _, num = token.partition("_")
        try:
            residues.append((chain, int(num)))
        except ValueError:
            continue
    if not residues:
        return {"n": 0, "hydro": 0.5, "charge": 0.0,
                "arom": 0.5, "available": False}
    aa = []
    pdb = BASE / "pdb" / f"{accession}.pdb"
    if pdb.exists():
        wanted = set(residues)
        for line in pdb.read_text(errors="replace").splitlines():
            if not line.startswith("ATOM") or line[12:16].strip() != "CA":
                continue
            try:
                key = (line[21], int(line[22:26]))
            except ValueError:
                continue
            if key in wanted:
                aa.append({"ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D",
                           "CYS": "C", "GLN": "Q", "GLU": "E", "GLY": "G",
                           "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K",
                           "MET": "M", "PHE": "F", "PRO": "P", "SER": "S",
                           "THR": "T", "TRP": "W", "TYR": "Y",
                           "VAL": "V"}.get(line[17:20].strip(), "X"))
    aa = [a for a in aa if a in VOL]
    if not aa:
        return {"n": 0, "hydro": 0.5, "charge": 0.0,
                "arom": 0.5, "available": False}
    n = len(aa)
    return {"n": n,
            "hydro": sum(a in HYDRO for a in aa) / n,
            "charge": (sum(a in POS for a in aa) - sum(a in NEG for a in aa)) / n,
            "arom": sum(a in AROM for a in aa) / n,
            "available": True}


def ligand_props(smiles: str) -> dict:
    if not smiles:
        return {}
    try:
        from rdkit import Chem
        from rdkit.Chem import Descriptors
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            return {}
        return {"mw": round(Descriptors.MolWt(mol), 1),
                "logp": round(Descriptors.MolLogP(mol), 2),
                "hbd": int(Descriptors.NumHDonors(mol)),
                "hba": int(Descriptors.NumHAcceptors(mol)),
                "arom_rings": int(Descriptors.NumAromaticRings(mol)),
                "tpsa": round(Descriptors.TPSA(mol), 1),
                "charge": int(Chem.GetFormalCharge(mol)),
                "heavy": int(mol.GetNumHeavyAtoms())}
    except Exception:  # noqa: BLE001
        return {}


def load_reactions() -> tuple[dict[str, set[str]], dict[str, list[str]]]:
    ec2rhea: dict[str, set[str]] = {}
    for r in _read(TSV / "rhea2ec.tsv"):
        rid = r.get("RHEA_ID") or r.get("# RHEA_ID") or ""
        ec = r.get("ID", "").strip()
        if rid and ec:
            ec2rhea.setdefault(ec, set()).add(rid)
    rhea_sub: dict[str, list[str]] = {}
    for r in _read(TSV / "rhea_participants.tsv"):
        if r.get("ROLE", "").strip().lower() != "substrates":
            continue
        rid = r.get("RHEA_ID") or r.get("# RHEA_ID") or ""
        chebi = r.get("CHEBI_ID", "")
        if rid and chebi:
            rhea_sub.setdefault(rid, []).append(chebi)
    return ec2rhea, rhea_sub


def load_ligands() -> tuple[dict[str, str], dict[str, str]]:
    names = {}
    for line in (TSV / "chebiId_name.tsv").read_text(errors="replace").splitlines():
        if not line.strip():
            continue
        cid, _, name = line.partition("\t")
        names[cid.strip()] = name.strip()
    smiles = {}
    for line in (TSV / "rhea-chebi-smiles.tsv").read_text(errors="replace").splitlines():
        cid, _, smi = line.partition("	")
        if cid.startswith("CHEBI:"):
            smiles[cid.strip()] = smi.strip()
    return names, smiles


def compatibility(lig: dict, pocket: dict) -> float:
    if not lig or not pocket.get("available"):
        return 0.0
    hydro = lig.get("logp", 0.0) / 5.0
    hydro = max(-1.0, min(1.0, hydro))
    charge = max(-1.0, min(1.0, lig.get("charge", 0) / 3.0))
    size = max(0.0, min(1.0, 1.0 - abs(lig.get("heavy", 0) - pocket["n"] * 2) / 40))
    return round(0.45 * (1 - abs((hydro + 1) / 2 - pocket["hydro"]))
                 + 0.35 * (1 - abs((charge + 1) / 2 - (pocket["charge"] + 1) / 2))
                 + 0.20 * size, 4)


def build(accession: str, rank: str, top: int,
          card_path: Path | None = None) -> list[dict]:
    ec2rhea, rhea_sub = load_reactions()
    names, smiles = load_ligands()
    if card_path is None:
        card_path = BASE / "cards" / f"{accession}_p{rank}_card.json"
    card = json.loads(card_path.read_text(encoding="utf-8")) if card_path.exists() else {}
    ecs = [e.strip() for e in str(card.get("candidate", {}).get("catalytic_ecs", ""))
           .replace(",", ";").split(";") if e.strip()]
    pocket = pocket_profile(accession, rank)
    seen = set()
    rows = []
    for ec in ecs:
        for rid in sorted(ec2rhea.get(ec, ())):
            for chebi in rhea_sub.get(rid, []):
                key = (ec, rid, chebi)
                if key in seen:
                    continue
                seen.add(key)
                props = ligand_props(smiles.get(chebi, ""))
                rows.append({"accession": accession, "pocket_rank": rank,
                             "ec": ec, "rhea_id": rid, "chebi": chebi,
                             "name": names.get(chebi, ""),
                             "smiles": smiles.get(chebi, ""), **props,
                             "pocket_n": pocket["n"],
                             "pocket_hydro": round(pocket["hydro"], 3),
                             "pocket_charge": round(pocket["charge"], 3),
                             "compatibility": compatibility(props, pocket),
                             "evidence": "EC→Rhea→sustrato; química heurística"})
    rows.sort(key=lambda r: -r["compatibility"])
    return rows[:top]


def selftest() -> str:
    ec2rhea, rhea_sub = load_reactions()
    assert ec2rhea and rhea_sub
    props = ligand_props("CC(=O)O")
    assert props["mw"] > 0
    return "small_molecule adapter OK"


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--accession", default="")
    ap.add_argument("--pocket-rank", default="1")
    ap.add_argument("--top", type=int, default=50)
    ap.add_argument("--out", type=Path, default=BASE / "small_molecule")
    ap.add_argument("--card", type=Path, default=None)
    ap.add_argument("--selftest", action="store_true")
    args = ap.parse_args(argv)
    if args.selftest:
        print(selftest()); return 0
    if not args.accession:
        ap.error("--accession es obligatorio")
    rows = build(args.accession, args.pocket_rank, args.top, args.card)
    args.out.mkdir(parents=True, exist_ok=True)
    tag = f"{args.accession}_p{args.pocket_rank}"
    path = args.out / f"{tag}_small_molecule.tsv"
    if not rows:
        print("Sin sustratos Rhea para las EC del candidato.", flush=True)
        path.write_text("accession\tpocket_rank\tnote\n" +
                        f"{args.accession}\t{args.pocket_rank}\tsin_sustratos_rhea\n",
                        encoding="utf-8")
        return 0
    with path.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t")
        w.writeheader(); w.writerows(rows)
    print(f"{len(rows)} filas → {path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
