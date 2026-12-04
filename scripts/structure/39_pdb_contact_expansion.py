#!/usr/bin/env python3
"""Expande etiquetas de contacto ADN/efector a PDB experimentales de v4.

Selecciona PDB no enzimaticos (mayoritariamente TFs/reguladores) con crossref
UniProt, descarga <=30 estructuras, ejecuta el parser de contactos de
``31_pdb_contact_labels.py`` a <=4 A y escribe etiquetas auxiliares.

No modifica el benchmark v4, webapp, tests ni los 5 PDB ya integrados.
"""
from __future__ import annotations

import argparse
import csv
import json
import re
import shutil
import subprocess
import sys
import time
import urllib.parse
import urllib.request
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
V4 = ROOT / "data/benchmark/structural_filters/v4"
CACHE = ROOT / "data/structures/pdb_contacts"
SCRIPT31 = ROOT / "scripts/structure/31_pdb_contact_labels.py"
SCRIPT40 = ROOT / "scripts/structure/40_pdb_contacts_fast.py"
SCRIPT41 = ROOT / "scripts/structure/41_pdb_contacts_kdtree.py"
UA = "dna-poc-structural-labels/1.0 (metadata + small PDB files)"
EXISTING = {"4MTD", "4MTE", "1EFA", "1LBG", "1JWL"}
AA = set("ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL".split())
WATER = {"HOH", "WAT", "DOD"}
ADDITIVES = {
    # buffers, cryoprotectants, detergents and common crystallisation additives
    "GOL", "EDO", "PEG", "PG4", "1PE", "PGE", "MPD", "MES", "TRS", "BTB",
    "EPE", "FMT", "ACE", "ACT", "DMS", "DMF", "IPA", "BME", "DTT", "TCEP",
    "CIT", "TAR", "MAL", "SIN", "IMD", "BOG", "LDA", "C8E", "HEZ", "POV",
    "FLC", "144", "SO4", "PO4", "NO3", "CO3", "NH4",
}
GLYCO = {"NAG", "FUC", "MAN", "BMA", "GAL", "GLC", "NDG", "XYS", "SIA", "FUL"}
HEAVY = {"EMC", "I3C", "HG", "PT", "AU", "AG"}
COFACTOR = {
    "ATP", "ADP", "AMP", "ANP", "AGS", "GTP", "GDP", "GMP", "NAD", "NAP",
    "FAD", "FMN", "SAM", "SAH", "HEM", "PLP", "TPP", "COA",
}
ORGANIC_CLASSES = {"organic", "cofactor", "additive", "glyco", "heavy_atom"}
BIO_CLASSES = {"organic", "cofactor"}

# Seleccion curada (30). El criterio esta en docs/PDB_CONTACT_EXPANSION.md.
# (pdb, grupo, motivo)
SELECTION = [
    ("2PE5", "tf_dna_effector", "LacI full-length, ADN + ONPG; unico complejo ADN full-length nuevo"),
    ("1CJG", "tf_dna_fragment", "LacI DBD-ADN especifico (62 aa; fragmento, excepcion)"),
    ("1L1M", "tf_dna_fragment", "LacI DBD-ADN (62 aa; fragmento, excepcion)"),
    ("1LCD", "tf_dna_fragment", "LacI DBD-medio operador (51 aa; fragmento, excepcion)"),
    ("1OSL", "tf_dna_fragment", "LacI DBD-ADN no especifico (62 aa; fragmento, excepcion)"),
    ("2BJC", "tf_dna_fragment", "LacI DBD mutante de especificidad-ADN (62 aa; fragmento)"),
    ("1LBH", "tf_effector", "LacI + IPTG (inductor)"),
    ("2P9H", "tf_effector", "LacI + IPTG, alta resolucion"),
    ("2PAF", "tf_effector", "LacI + ONPF (antiinductor)"),
    ("1TLF", "tf_effector", "LacI + IPTG (tetramero)"),
    ("1LBI", "tf_apo", "LacI apo, control sin ligando"),
    ("2F07", "tf_ligand_additive", "YvdT (HTH) + BTB (tampon; ligando organico no biologico)"),
    ("2LCV", "tf_apo", "CytR DBD (67 aa), TF sin ADN ni ligando"),
    ("3Q7S", "tf_ligand_additive", "ChxR receptor domain + I3C (derivado pesado)"),
    ("3Q7T", "tf_apo", "ChxR receptor domain + Na (ion; sin efector)"),
    ("1SGM", "tf_apo", "YxaF (HTH) apo"),
    ("2M1B", "tf_apo", "ChxR DBD (NMR)"),
    ("7TXK", "non_tf_ligand", "EgtU SBP + ergotioneina (sustrato)"),
    ("9EGH", "non_tf_ligand", "EgtU SBP mutante + ergotioneina"),
    ("8ZXK", "non_tf_ligand", "TmaT + trimetilamina (sustrato)"),
    ("7Q0M", "non_tf_ligand", "YePEPT + peptidos (sustratos)"),
    ("3QEL", "non_tf_ligand", "GluN1 ATD + QEL (ligando)"),
    ("6E7R", "non_tf_ligand", "GluN1b/GluN2B ATD + HYS (ligando)"),
    ("3QF4", "non_tf_ligand", "Transportador ABC + ANP (analogo ATP)"),
    ("6QUZ", "non_tf_ligand", "Transportador ABC + AGS (analogo ATP)"),
    ("6NPH", "non_tf_ligand", "NKCC1 + POV (lipidico/detergente)"),
    ("8CT8", "non_tf_apo", "uex 161 aa + IOD (ion; control sin efector)"),
    ("5TSA", "non_tf_apo", "ZIPB + Cd/Zn (iones; control)"),
    ("6NJ8", "non_tf_apo", "Encapsulina apo"),
    ("8RVJ", "non_tf_apo", "Encapsulina ingenierizada apo"),
]

ENTRY_FIELDS = """
rcsb_id
struct { title }
rcsb_entry_info {
  polymer_composition polymer_entity_count_DNA polymer_entity_count_RNA
  na_polymer_entity_types nonpolymer_bound_components experimental_method
  resolution_combined deposited_atom_count deposited_polymer_monomer_count
  deposited_solvent_atom_count polymer_entity_count nonpolymer_entity_count
}
polymer_entities {
  rcsb_id
  entity_poly { type rcsb_sample_sequence_length }
  rcsb_polymer_entity { pdbx_description }
}
nonpolymer_entities {
  rcsb_id
  pdbx_entity_nonpoly { comp_id name }
  nonpolymer_comp { chem_comp { id name type formula formula_weight } }
}
""".strip()


def read_tsv(path: Path) -> list[dict]:
    with path.open() as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def length_bin(n: int | None) -> str:
    if not n:
        return ""
    if n < 150:
        return "<150"
    if n < 200:
        return "150-199"
    if n < 300:
        return "200-299"
    if n < 400:
        return "300-399"
    if n < 500:
        return "400-499"
    if n < 700:
        return "500-699"
    if n < 900:
        return "700-899"
    return "900+"


def is_tf(name: str, keywords: str) -> bool:
    text = f"{name} {keywords}".lower()
    terms = (
        "dna-binding", "transcription", "transcriptional", "repressor",
        "activator", "sigma factor", "response regulator", "hth",
        "two-component", "regulon", "operator",
    )
    return any(t in text for t in terms)


def graphql(query: str) -> dict:
    url = "https://data.rcsb.org/graphql?query=" + urllib.parse.quote(query)
    req = urllib.request.Request(url, headers={"User-Agent": UA})
    with urllib.request.urlopen(req, timeout=120) as resp:
        data = json.load(resp)
    if "errors" in data:
        raise RuntimeError(f"RCSB GraphQL error: {data['errors'][:2]}")
    return data["data"]


def fetch_entry_metadata(ids: list[str], chunk: int = 50) -> list[dict]:
    out = []
    for i in range(0, len(ids), chunk):
        part = ids[i:i + chunk]
        q = "{ entries(entry_ids: " + json.dumps(part) + ") { " + ENTRY_FIELDS + " } }"
        data = graphql(q)
        out.extend(data.get("entries") or [])
        print(f"[rcsb] metadata {min(i + chunk, len(ids))}/{len(ids)}", flush=True)
        if i + chunk < len(ids):
            time.sleep(0.4)
    by_id = {e["rcsb_id"]: e for e in out}
    return [by_id[x] for x in ids if x in by_id]


def has_carbon(formula: str) -> bool:
    """True si la formula contiene carbono elemental (no Cd, Cl, Ca, ...)."""
    return bool(re.search(r"(?:^|\s)C(?:\d+)?(?=\s|$)", formula or ""))


def normalize_entry(e: dict, accessions: list[str], acc_meta: dict) -> dict:
    info = e.get("rcsb_entry_info") or {}
    polymers = e.get("polymer_entities") or []
    dna_entities = [
        p for p in polymers
        if "deoxyribo" in ((p.get("entity_poly") or {}).get("type") or "").lower()
    ]
    prot_lengths = [
        (p.get("entity_poly") or {}).get("rcsb_sample_sequence_length") or 0
        for p in polymers
        if ((p.get("entity_poly") or {}).get("type") or "") == "polypeptide(L)"
    ]
    prot_len = max(prot_lengths) if prot_lengths else 0
    method = info.get("experimental_method")
    if isinstance(method, list):
        method = ";".join(str(x) for x in method)
    res = (info.get("resolution_combined") or [None])[0]
    ligs = {}
    for n in (e.get("nonpolymer_entities") or []):
        cc = ((n.get("nonpolymer_comp") or {}).get("chem_comp") or {})
        comp = cc.get("id") or ((n.get("pdbx_entity_nonpoly") or {}).get("comp_id"))
        if not comp:
            continue
        ligs[comp] = {
            "name": cc.get("name") or ((n.get("pdbx_entity_nonpoly") or {}).get("name") or ""),
            "formula": cc.get("formula") or "",
            "type": cc.get("type") or "",
        }
    names = [acc_meta[a]["protein_name"] for a in accessions if a in acc_meta]
    keywords = " ".join(acc_meta[a]["keywords"] for a in accessions if a in acc_meta)
    lengths = [int(acc_meta[a]["length"]) for a in accessions
               if a in acc_meta and str(acc_meta[a]["length"]).isdigit()]
    tf = any(is_tf(acc_meta[a]["protein_name"], acc_meta[a]["keywords"])
             for a in accessions if a in acc_meta)
    organic = sorted(
        c for c, m in ligs.items()
        if m["formula"] and has_carbon(m["formula"]) and c not in WATER
    )
    inorganic = sorted(
        c for c, m in ligs.items()
        if (not m["formula"]) or (not has_carbon(m["formula"]))
    )
    dna_count = int(info.get("polymer_entity_count_DNA") or 0)
    return {
        "pdb": e["rcsb_id"],
        "uniprot": ";".join(accessions),
        "protein_names": "; ".join(dict.fromkeys(names)),
        "tf": "yes" if tf else "no",
        "dna": "yes" if (dna_count > 0 or dna_entities) else "no",
        "dna_entities": len(dna_entities) if dna_entities else dna_count,
        "rna": "yes" if int(info.get("polymer_entity_count_RNA") or 0) else "no",
        "pdb_protein_length": prot_len,
        "uniprot_length": max(lengths) if lengths else 0,
        "length_comparable": "yes" if 120 <= prot_len <= 900 else "no",
        "method": method or "",
        "resolution": res if res is not None else "",
        "deposited_atom_count": info.get("deposited_atom_count") or "",
        "polymer_composition": info.get("polymer_composition") or "",
        "title": (e.get("struct") or {}).get("title") or "",
        "ligands": dict(sorted(ligs.items())),
        "ligands_organic": organic,
        "ligands_inorganic": inorganic,
    }


def download(pdb: str, path: Path) -> None:
    if path.exists() and path.stat().st_size > 1000:
        return
    url = f"https://files.rcsb.org/download/{pdb}.pdb"
    last = None
    for attempt in range(3):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": UA})
            with urllib.request.urlopen(req, timeout=120) as resp:
                data = resp.read()
            if len(data) < 1000 or not data.lstrip().startswith((b"HEADER", b"TITLE", b"CRYST")):
                raise ValueError(f"respuesta PDB inesperada ({len(data)} bytes)")
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_bytes(data)
            print(f"[download] {pdb} {len(data)} bytes", flush=True)
            return
        except Exception as exc:  # reintento acotado
            last = exc
            time.sleep(1.5 * (attempt + 1))
    raise RuntimeError(f"No se pudo descargar {pdb}: {last}")


def pdb_chain_lengths(path: Path) -> dict[str, int]:
    residues = defaultdict(set)
    for line in path.read_text(errors="replace").splitlines():
        if not line.startswith("ATOM"):
            continue
        res = line[17:20].strip()
        if res not in AA:
            continue
        chain = line[21:22].strip() or "-"
        try:
            seq = int(line[22:26])
        except ValueError:
            continue
        residues[chain].add(seq)
    return {chain: len(v) for chain, v in residues.items()}


def ligand_class(comp: str, info: dict | None) -> str:
    if comp in WATER:
        return "water"
    info = info or {}
    formula = info.get("formula") or ""
    if not formula:
        return "unknown"
    if not has_carbon(formula):
        return "inorganic"
    if comp in ADDITIVES:
        return "additive"
    if comp in GLYCO:
        return "glyco"
    if comp in HEAVY:
        return "heavy_atom"
    if comp in COFACTOR:
        return "cofactor"
    return "organic"


def split_ligands(text: str) -> list[str]:
    return [x for x in (text or "").split(";") if x]


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--crossrefs", type=Path,
                    default=V4 / "run/uniprot_pdb_crossrefs.tsv")
    ap.add_argument("--out-dir", type=Path, default=V4 / "run")
    ap.add_argument("--pdb-dir", type=Path, default=CACHE)
    ap.add_argument("--cutoff", type=float, default=4.0)
    ap.add_argument("--max-pdb", type=int, default=30)
    ap.add_argument("--skip-download", action="store_true")
    ap.add_argument("--parser", choices=["kdtree", "fast", "31"], default="kdtree",
                    help="kdtree=41 (recomendado); fast=40; 31=referencia")
    ap.add_argument("--reuse-contacts", action="store_true",
                    help="no re-ejecuta el parser; usa pdb_contacts_expanded.tsv")
    a = ap.parse_args()
    a.out_dir.mkdir(parents=True, exist_ok=True)
    a.pdb_dir.mkdir(parents=True, exist_ok=True)

    cross = read_tsv(a.crossrefs)
    acc_meta = {r["uniprot"]: r for r in cross}
    neg = [r for r in cross if r["label"] == "0"]
    candidate_acc = {r["uniprot"]: r for r in neg}
    candidates = defaultdict(list)
    for r in neg:
        for pdb in [x for x in r["pdbs"].split(";") if x]:
            candidates[pdb].append(r["uniprot"])
    new_candidates = {p: accs for p, accs in candidates.items() if p not in EXISTING}
    print(f"[select] negative accessions={len(neg)} candidate PDBs={len(candidates)} "
          f"new={len(new_candidates)}", flush=True)

    ids = sorted(candidates)
    entries = fetch_entry_metadata(ids)
    meta = {
        e["rcsb_id"]: normalize_entry(e, candidates.get(e["rcsb_id"], []), acc_meta)
        for e in entries
    }
    missing = [p for p in ids if p not in meta]
    if missing:
        raise RuntimeError(f"Sin metadatos RCSB: {missing}")

    selected = [x[0] for x in SELECTION]
    if len(selected) > a.max_pdb:
        selected = selected[:a.max_pdb]
    selected = list(dict.fromkeys(selected))
    for pdb in selected:
        if pdb not in candidates:
            raise RuntimeError(f"{pdb} no es crossref de un negativo v4")
        if pdb in EXISTING:
            raise RuntimeError(f"{pdb} ya esta integrado; no debe re-etiquetarse")

    selection = {pdb: (grp, why) for pdb, grp, why in SELECTION}
    for pdb in selected:
        if not a.skip_download:
            download(pdb, a.pdb_dir / f"{pdb}.pdb")
        else:
            path = a.pdb_dir / f"{pdb}.pdb"
            if not path.exists():
                raise RuntimeError(f"Falta {path} y se pidio --skip-download")

    contacts_path = a.out_dir / "pdb_contacts_expanded.tsv"
    if a.reuse_contacts:
        if not contacts_path.exists():
            raise RuntimeError(f"--reuse-contacts: falta {contacts_path}")
        print(f"[parser] reutilizando {contacts_path}", flush=True)
    else:
        parser_script = {"kdtree": SCRIPT41, "fast": SCRIPT40, "31": SCRIPT31}[a.parser]
        cmd = [sys.executable, str(parser_script), "--out", str(contacts_path),
               "--cutoff", str(a.cutoff)]
        for pdb in selected:
            cmd += ["--pdb", pdb]
        nice = shutil.which("nice")
        if nice:
            cmd = [nice, "-n", "19"] + cmd
        print("[parser] " + " ".join(cmd), flush=True)
        subprocess.run(cmd, check=True, cwd=str(ROOT))

    contacts = defaultdict(list)
    for r in read_tsv(contacts_path):
        contacts[r["pdb"]].append(r)
    absent = [p for p in selected if p not in contacts]
    if absent:
        raise RuntimeError(f"El parser no devolvio filas para: {absent}")

    chain_lengths = {p: pdb_chain_lengths(a.pdb_dir / f"{p}.pdb") for p in selected}

    site_rows = []
    neg_rows = []
    for pdb in selected:
        m = meta[pdb]
        accs = candidates[pdb]
        group, why = selection[pdb]
        lig_info = m["ligands"]
        all_chain_len = max(chain_lengths[pdb].values()) if chain_lengths[pdb] else m["pdb_protein_length"]
        pdb_dna = "no"
        pdb_eff = "no"
        pdb_bio = "no"
        pdb_lig_org: set[str] = set()
        pdb_lig_bio: set[str] = set()
        pdb_lig_inorg: set[str] = set()
        for r in contacts[pdb]:
            chain = r["protein_chain"]
            ligands = split_ligands(r["ligands"])
            classes = {lig: ligand_class(lig, lig_info.get(lig)) for lig in ligands}
            organic = [lig for lig in ligands if classes[lig] in ORGANIC_CLASSES]
            bio = [lig for lig in ligands if classes[lig] in BIO_CLASSES]
            inorganic = [lig for lig in ligands if classes[lig] in {"inorganic", "water"}]
            dna = "yes" if (r.get("dna_contact_residues") or "").strip() else "no"
            eff = "yes" if organic else "no"
            eff_bio = "yes" if bio else "no"
            pdb_dna = "yes" if dna == "yes" else pdb_dna
            pdb_eff = "yes" if eff == "yes" else pdb_eff
            pdb_bio = "yes" if eff_bio == "yes" else pdb_bio
            pdb_lig_org.update(organic)
            pdb_lig_bio.update(bio)
            pdb_lig_inorg.update(inorganic)
            clen = chain_lengths[pdb].get(chain, 0)
            site_rows.append({
                "pdb": pdb,
                "protein_chain": chain,
                "uniprot": ";".join(accs),
                "uniprot_pdb_dbref": r.get("uniprot") or "",
                "dna_contact_residues": r.get("dna_contact_residues", ""),
                "dna_binding": dna,
                "ligands": r.get("ligands", ""),
                "ligand_contact_residues": r.get("ligand_contact_residues", ""),
                "effector_candidate": eff,
                "effector": eff,
                "effector_biological": eff_bio,
                "effector_ligands": ";".join(organic),
                "effector_biological_ligands": ";".join(bio),
                "ligand_classes": ";".join(f"{x}:{classes[x]}" for x in ligands),
                "pdb_protein_length": clen,
                "uniprot_length": m["uniprot_length"],
                "length_comparable": "yes" if 120 <= clen <= 900 else "no",
                "resolution": m["resolution"],
                "title": m["title"],
                "selection_group": group,
                "selection_reason": why,
                "source": "PDB",
                "evidence": f"contact_{a.cutoff:g}A",
                "notes": "etiqueta auxiliar expandida; no benchmark v4",
            })
        neg_rows.append({
            "pdb": f"{pdb}.pdb",
            "label": 0,
            "label_status": "non_enzyme_pdb_expanded",
            "uniprot": ";".join(accs),
            "ec": "",
            "length": all_chain_len,
            "length_bin": length_bin(all_chain_len),
            "uniprot_length": m["uniprot_length"],
            "source": f"PDB:data/structures/pdb_contacts/{pdb}.pdb",
            "notes": (f"{group}; DNA={pdb_dna}; effector={pdb_eff}; "
                      f"effector_biological={pdb_bio}; "
                      f"ligands_organic={','.join(sorted(pdb_lig_org)) or '-'}; "
                      f"{why}"),
            "dna_binding": pdb_dna,
            "effector": pdb_eff,
            "effector_biological": pdb_bio,
            "pdb_protein_length": all_chain_len,
            "length_comparable": "yes" if 120 <= all_chain_len <= 900 else "no",
            "ligands_organic": ";".join(sorted(pdb_lig_org)),
            "ligands_inorganic": ";".join(sorted(pdb_lig_inorg)),
            "resolution": m["resolution"],
            "title": m["title"],
            "selection_group": group,
            "selection_reason": why,
        })

    site_fields = list(site_rows[0]) if site_rows else ["pdb"]
    with (a.out_dir / "pdb_site_labels_expanded.tsv").open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=site_fields, delimiter="\t")
        w.writeheader()
        w.writerows(site_rows)

    neg_fields = list(neg_rows[0]) if neg_rows else ["pdb"]
    with (a.out_dir / "pdb_negative_candidates_expanded.tsv").open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=neg_fields, delimiter="\t")
        w.writeheader()
        w.writerows(neg_rows)

    # Lista compacta de los PDB nuevos.
    new_rows = []
    for r in neg_rows:
        pdb = r["pdb"][:-4]
        m = meta[pdb]
        new_rows.append({
            "pdb": pdb,
            "uniprot": r["uniprot"],
            "selection_group": r["selection_group"],
            "dna_binding": r["dna_binding"],
            "effector": r["effector"],
            "effector_biological": r["effector_biological"],
            "pdb_protein_length": r["pdb_protein_length"],
            "uniprot_length": r["uniprot_length"],
            "length_bin": r["length_bin"],
            "resolution": r["resolution"],
            "title": r["title"],
        })
    new_fields = list(new_rows[0]) if new_rows else ["pdb"]
    with (a.out_dir / "pdb_new_pdbs.tsv").open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=new_fields, delimiter="\t")
        w.writeheader()
        w.writerows(new_rows)

    # Resumen de los 5 PDB ya integrados (no se re-etiquetan ni se tocan).
    old_site = V4 / "run/pdb_site_labels.tsv"
    old_pdbs = V4 / "run/pdb_site_pdbs.tsv"
    existing_neg = []
    if old_site.exists() and old_pdbs.exists():
        old_meta = {r["pdb"][:-4]: r for r in read_tsv(old_pdbs)}
        agg = defaultdict(lambda: {"chains": 0, "dna": False, "eff": False,
                                   "bio": False, "ligs": set()})
        for r in read_tsv(old_site):
            pdb = r["pdb"]
            x = agg[pdb]
            x["chains"] += 1
            x["dna"] = x["dna"] or r.get("dna_binding") == "yes"
            x["eff"] = x["eff"] or r.get("effector_candidate") == "yes"
            if r.get("effector_candidate") == "yes":
                x["bio"] = True
            x["ligs"].update(split_ligands(r.get("ligands", "")))
        summary = []
        for pdb in sorted(agg):
            x = agg[pdb]
            m = old_meta.get(pdb, {})
            acc = m.get("uniprot", "")
            summary.append({
                "pdb": f"{pdb}.pdb",
                "uniprot": acc,
                "protein_name": acc_meta.get(acc, {}).get("protein_name", ""),
                "length": m.get("length", ""),
                "length_bin": m.get("length_bin", ""),
                "protein_chains": x["chains"],
                "dna_binding": "yes" if x["dna"] else "no",
                "effector": "yes" if x["eff"] else "no",
                "ligands": ";".join(sorted(x["ligs"])),
                "source": f"PDB:data/structures/pdb_contacts/{pdb}.pdb",
                "notes": "ya integrado en v4; no re-etiquetado",
            })
            existing_neg.append({
                "pdb": f"{pdb}.pdb",
                "label": 0,
                "label_status": "non_enzyme_curated_existing",
                "uniprot": acc,
                "ec": "",
                "length": m.get("length", ""),
                "length_bin": m.get("length_bin", ""),
                "uniprot_length": m.get("length", ""),
                "source": f"PDB:data/structures/pdb_contacts/{pdb}.pdb",
                "notes": ("existente v4; DNA=" + ("yes" if x["dna"] else "no")
                          + "; effector=" + ("yes" if x["eff"] else "no")
                          + "; ligands=" + (";".join(sorted(x["ligs"])) or "-")),
                "dna_binding": "yes" if x["dna"] else "no",
                "effector": "yes" if x["eff"] else "no",
                "effector_biological": "yes" if x["bio"] else "no",
                "pdb_protein_length": m.get("length", ""),
                "length_comparable": "yes",
                "ligands_organic": ";".join(sorted(x["ligs"])),
                "ligands_inorganic": "",
                "resolution": "",
                "title": "",
                "selection_group": "existing_5",
                "selection_reason": "ya integrado en v4",
            })
        if summary:
            with (a.out_dir / "pdb_existing5_summary.tsv").open("w", newline="") as fh:
                w = csv.DictWriter(fh, fieldnames=list(summary[0]), delimiter="\t")
                w.writeheader()
                w.writerows(summary)
        if existing_neg:
            with (a.out_dir / "pdb_negative_candidates_existing5.tsv").open("w", newline="") as fh:
                w = csv.DictWriter(fh, fieldnames=neg_fields, delimiter="\t")
                w.writeheader()
                w.writerows(existing_neg)
            combined = []
            for r in neg_rows:
                combined.append({"is_new": "yes", **r})
            for r in existing_neg:
                combined.append({"is_new": "no", **r})
            with (a.out_dir / "pdb_negative_candidates_combined35.tsv").open("w", newline="") as fh:
                w = csv.DictWriter(fh, fieldnames=["is_new"] + neg_fields, delimiter="\t")
                w.writeheader()
                w.writerows(combined)

    # Tabla de seleccion: todos los crossrefs negativos (incluye reserva).
    sel_rows = []
    for pdb in ids:
        m = meta[pdb]
        if pdb in EXISTING:
            status, group, why = "no", "existing_5", "ya integrado en v4"
        elif pdb in selected:
            status, group, why = "yes", selection[pdb][0], selection[pdb][1]
        else:
            status, group, why = "no", "reserve", "candidato de reserva"
        if pdb in EXISTING:
            why_not = "already_integrated"
        elif pdb in selected:
            why_not = ""
        elif m["pdb_protein_length"] > 900:
            why_not = "length_gt_900"
        elif m["dna"] == "yes":
            why_not = "dna_reserve"
        elif m["tf"] == "yes":
            why_not = "tf_reserve"
        elif m["ligands_organic"]:
            why_not = "ligand_reserve"
        else:
            why_not = "apo_reserve"
        sel_rows.append({
            "pdb": pdb,
            "selected": status,
            "selection_group": group,
            "selection_reason": why,
            "why_not": why_not,
            "uniprot": m["uniprot"],
            "protein_names": m["protein_names"],
            "tf": m["tf"],
            "dna": m["dna"],
            "dna_entities": m["dna_entities"],
            "rna": m["rna"],
            "method": m["method"],
            "resolution": m["resolution"],
            "pdb_protein_length": m["pdb_protein_length"],
            "uniprot_length": m["uniprot_length"],
            "length_comparable": m["length_comparable"],
            "deposited_atom_count": m["deposited_atom_count"],
            "ligands_organic": ";".join(m["ligands_organic"]),
            "ligands_inorganic": ";".join(m["ligands_inorganic"]),
            "title": m["title"],
        })
    sel_fields = list(sel_rows[0]) if sel_rows else ["pdb"]
    with (a.out_dir / "pdb_expansion_selection.tsv").open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=sel_fields, delimiter="\t")
        w.writeheader()
        w.writerows(sel_rows)

    n_dna = sum(1 for r in neg_rows if r["dna_binding"] == "yes")
    n_eff = sum(1 for r in neg_rows if r["effector"] == "yes")
    n_bio = sum(1 for r in neg_rows if r["effector_biological"] == "yes")
    n_tf = sum(1 for r in neg_rows if meta[r["pdb"][:-4]]["tf"] == "yes")
    reserve = [r for r in sel_rows if r["selected"] == "no" and r["why_not"] != "already_integrated"]
    summary = {
        "new_pdbs": len(selected),
        "with_dna": n_dna,
        "with_effector_organic": n_eff,
        "with_effector_biological": n_bio,
        "tf": n_tf,
        "non_tf": len(selected) - n_tf,
        "candidate_pdbs_total": len(ids),
        "candidate_pdbs_new": len(new_candidates),
        "reserve_not_downloaded": len(reserve),
        "reserve_with_dna": sum(1 for r in reserve if r["dna"] == "yes"),
        "reserve_tf": sum(1 for r in reserve if r["tf"] == "yes"),
        "total_bytes": sum((a.pdb_dir / f"{p}.pdb").stat().st_size for p in selected),
        "out_dir": str(a.out_dir),
    }
    (a.out_dir / "pdb_expansion_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
