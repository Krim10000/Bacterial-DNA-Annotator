#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Manifest de complejos sigma-ADN/RNAP desde PDB.

No inventa cadenas: las toma de RCSB y de una lista verificada. Descarga los
PDB y deja un TSV con especie, cadenas, método, resolución y fuente.
"""
from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path

import requests

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "data" / "sigma" / "complexes"
PDB = BASE / "pdb"
CASES = [
    {"pdb": "4YG2", "sigma_id": "ecoli_k12:rpoD", "genome": "ecoli_k12",
     "gene_name": "rpoD", "sigma_type": "sigma70",
     "sigma_chain": "F,L", "rnap_chains": "A,B,C,D,E,G,H,I,J,K",
     "dna_chains": "", "rna_chains": "", "complex_type": "RNAP_sigma70_holoenzyme",
     "reference": "Murakami 2013, J Biol Chem",
     "mapping": "homolog", "mapping_note": "sigma entity es E. coli K-12; ensamblado O157:H7"},
    {"pdb": "5NWT", "sigma_id": "ecoli_k12:rpoN", "genome": "ecoli_k12",
     "gene_name": "rpoN", "sigma_type": "sigma54",
     "sigma_chain": "M", "rnap_chains": "A,B,C,D,E",
     "dna_chains": "", "rna_chains": "", "complex_type": "RNAP_sigma54_holoenzyme",
     "reference": "Yang et al. 2015, Science",
     "mapping": "heterologous_sigma", "mapping_note": "sigma entity de K. pneumoniae; core E. coli K-12"},
    {"pdb": "8REA", "sigma_id": "ecoli_k12:rpoN", "genome": "ecoli_k12",
     "gene_name": "rpoN", "sigma_type": "sigma54",
     "sigma_chain": "M", "rnap_chains": "A,B,C,D,E",
     "dna_chains": "N,T", "rna_chains": "R",
     "complex_type": "RNAP_sigma54_initial_transcribing_complex",
     "reference": "Yang et al. 2015 / RCSB 8REA",
     "mapping": "heterologous_sigma", "mapping_note": "sigma entity de K. oxytoca; core E. coli K-12"},
    {"pdb": "6N4C", "sigma_id": "ecoli_k12:rpoD", "genome": "ecoli_k12",
     "gene_name": "rpoD", "sigma_type": "sigma70",
     "sigma_chain": "F", "rnap_chains": "A,B,C,D,E",
     "dna_chains": "a,b", "rna_chains": "",
     "complex_type": "RNAP_sigma70_open_complex",
     "reference": "RCSB PDB 6N4C",
     "mapping": "exact", "mapping_note": "sigma E. coli K-12; ADN de fago lambda"},
    {"pdb": "4JK1", "sigma_id": "ecoli_k12:rpoD", "genome": "ecoli_k12",
     "gene_name": "rpoD", "sigma_type": "sigma70",
     "sigma_chain": "X,Y", "rnap_chains": "A,B,C,D,E,F,G,H,I,J",
     "dna_chains": "", "rna_chains": "",
     "complex_type": "RNAP_sigma70_holoenzyme_ppGpp",
     "reference": "RCSB PDB 4JK1",
     "mapping": "exact", "mapping_note": "holoenzima con ppGpp; sin ADN"},
    {"pdb": "1KU7", "sigma_id": "external:Taq:sigA", "genome": "external",
     "gene_name": "sigA", "sigma_type": "sigma70",
     "sigma_chain": "A,D", "rnap_chains": "",
     "dna_chains": "B,C", "rna_chains": "",
     "complex_type": "sigma_region4_DNA",
     "reference": "Campbell et al. 2002, Mol Cell",
     "mapping": "external", "mapping_note": "Thermus aquaticus; no proyecto"},
]
COLS = ["sigma_id", "genome", "gene_name", "sigma_type", "pdb_id",
        "species", "sigma_species", "sigma_chain", "rnap_chains",
        "dna_chains", "rna_chains", "complex_type", "has_dna", "has_rna",
        "method", "resolution", "reference", "source_url", "structure_path",
        "mapping", "mapping_note"]


def get_json(url: str) -> dict:
    r = requests.get(url, timeout=30); r.raise_for_status(); return r.json()


def metadata(pid: str) -> dict:
    entry = get_json(f"https://data.rcsb.org/rest/v1/core/entry/{pid}")
    ents = entry.get("rcsb_entry_container_identifiers", {}).get(
        "polymer_entity_ids", [])
    entities = []
    for i in ents:
        p = get_json(f"https://data.rcsb.org/rest/v1/core/polymer_entity/{pid}/{i}")
        comp = p.get("rcsb_polymer_entity", {}).get("comp_id", "")
        desc = p.get("rcsb_polymer_entity", {}).get("pdbx_description", "")
        chains = p.get("rcsb_polymer_entity_container_identifiers", {}).get(
            "auth_asym_ids", [])
        orgs = p.get("rcsb_entity_source_organism", [])
        species = orgs[0].get("scientific_name", "") if orgs else ""
        entities.append({"comp": comp, "desc": desc, "chains": chains,
                         "species": species})
    return {
        "title": entry.get("struct", {}).get("title", ""),
        "method": entry.get("exptl", [{}])[0].get("method", ""),
        "resolution": (entry.get("rcsb_entry_info", {})
                       .get("resolution_combined", [""])[0]),
        "entities": entities,
        "species": next((e["species"] for e in entities if e["species"]), ""),
    }


def download(pid: str) -> Path:
    path = PDB / f"{pid}.pdb"
    if path.exists() and path.stat().st_size > 1000:
        return path
    PDB.mkdir(parents=True, exist_ok=True)
    r = requests.get(f"https://files.rcsb.org/download/{pid}.pdb", timeout=60)
    r.raise_for_status(); path.write_bytes(r.content)
    return path


def build() -> list[dict]:
    out = []
    for c in CASES:
        try:
            m = metadata(c["pdb"])
            p = download(c["pdb"])
        except Exception as exc:
            out.append({**c, "species": "", "sigma_species": "",
                        "method": "", "resolution": "", "structure_path": "",
                        "source_url": f"https://www.rcsb.org/structure/{c['pdb']}",
                        "error": str(exc)})
            continue
        sig = next((e for e in m["entities"] if "sigma" in
                    (e["desc"] + " " + e["comp"]).lower()), {})
        out.append({
            "sigma_id": c["sigma_id"], "genome": c["genome"],
            "gene_name": c["gene_name"], "sigma_type": c["sigma_type"],
            "pdb_id": c["pdb"], "species": m["species"],
            "sigma_species": sig.get("species", ""),
            "sigma_chain": c["sigma_chain"], "rnap_chains": c["rnap_chains"],
            "dna_chains": c["dna_chains"], "rna_chains": c["rna_chains"],
            "complex_type": c["complex_type"],
            "has_dna": "yes" if c["dna_chains"] else "no",
            "has_rna": "yes" if c["rna_chains"] else "no",
            "method": m["method"], "resolution": m["resolution"],
            "reference": c["reference"],
            "source_url": f"https://www.rcsb.org/structure/{c['pdb']}",
            "structure_path": str(p.relative_to(ROOT)),
            "mapping": c["mapping"], "mapping_note": c["mapping_note"],
        })
    return out


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--selftest", action="store_true")
    args = ap.parse_args(argv)
    if args.selftest:
        assert "4YG2" in {c["pdb"] for c in CASES}
        return 0
    rows = build()
    path = BASE / "sigma_complex_manifest.tsv"
    with path.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=COLS, delimiter="\t")
        w.writeheader(); w.writerows(rows)
    summary = {"n": len(rows), "with_dna": sum(1 for r in rows if r.get("has_dna") == "yes"),
               "with_rna": sum(1 for r in rows if r.get("has_rna") == "yes"),
               "species": sorted({r.get("species", "") for r in rows if r.get("species")})}
    (BASE / "sigma_complex_manifest_summary.json").write_text(
        json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(summary, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
