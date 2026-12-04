#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Mapea features UniProt y sitios de templates PDB a pockets P2Rank.

Para cada proteína de la lista corta:
- baja UniProt JSON y features (active/binding/metal/site/region/domain);
- baja PDB de los templates que aparecen en ``ligand(CODIGO)``;
- alinea secuencia target ↔ UniProt y target ↔ template;
- traduce posiciones y compara con los residuos del pocket.

No asigna función. Marca solapamiento posicional y calidad de alineamiento.

Uso:
    python scripts/sigma/114_map_uniprot_pdb.py
    python scripts/sigma/114_map_uniprot_pdb.py --limit 3 --no-network
    python scripts/sigma/114_map_uniprot_pdb.py --selftest
"""
from __future__ import annotations

import argparse
import csv
import json
import re
import shutil
import subprocess
import sys
import tempfile
from collections import defaultdict
from pathlib import Path
from typing import Any

import requests
from Bio import Align

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from scripts.sigma.structure_store import StructureStore  # noqa: E402

VERSION = "1.0.0"
UA = {"User-Agent": "dna-poc-mapping/1.0"}
AA3 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q",
    "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K",
    "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
    "TYR": "Y", "VAL": "V", "MSE": "M", "SEC": "U", "PYL": "O",
}
FEATURE_TYPES = {"Active site", "Binding site", "Metal binding", "Site",
                 "Region", "Domain", "Motif", "Pfam"}
COLS = ["accession", "source", "feature_type", "label", "uni_start", "uni_end",
        "target_start", "target_end", "pocket_overlap", "pocket_residues",
        "alignment_identity", "alignment_coverage", "tm_score",
        "alignment_method", "status", "detail"]


def _cache_get(url: str, path: Path, timeout: int = 30) -> bytes | None:
    if path.exists():
        return path.read_bytes()
    try:
        resp = requests.get(url, headers=UA, timeout=timeout)
        resp.raise_for_status()
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(resp.content)
        return resp.content
    except Exception:
        return None


def parse_pdb(text: str) -> dict[str, Any]:
    """Devuelve cadenas, secuencias, átomos y HETATM."""
    atoms = []
    residues: dict[tuple[str, int], str] = {}
    chains: dict[str, list[tuple[int, str]]] = defaultdict(list)
    het = []
    for line in text.splitlines():
        rec = line[:6]
        if rec == "ATOM  ":
            try:
                name = line[12:16].strip()
                resn = line[17:20].strip()
                chain = line[21].strip() or "A"
                resi = int(line[22:26])
                x, y, z = float(line[30:38]), float(line[38:46]), float(line[46:54])
            except (ValueError, IndexError):
                continue
            atoms.append((chain, resi, name, x, y, z))
            residues[(chain, resi)] = AA3.get(resn, "X")
            if name == "CA" and (not chains[chain] or chains[chain][-1][0] != resi):
                chains[chain].append((resi, AA3.get(resn, "X")))
        elif rec == "HETATM":
            try:
                resn = line[17:20].strip()
                chain = line[21].strip() or "A"
                resi = int(line[22:26])
                x, y, z = float(line[30:38]), float(line[38:46]), float(line[46:54])
            except (ValueError, IndexError):
                continue
            het.append((resn, chain, resi, x, y, z))
    return {"atoms": atoms, "residues": residues, "chains": chains, "het": het}


def chain_sequence(parsed: dict[str, Any], chain: str) -> tuple[str, list[int]]:
    rows = parsed["chains"].get(chain, [])
    return "".join(a for _, a in rows), [n for n, _ in rows]


def best_chain(parsed: dict[str, Any]) -> str:
    return max(parsed["chains"], key=lambda c: len(parsed["chains"][c]),
               default="A")


def align_map(query: str, target: str) -> tuple[dict[int, int], float, float]:
    """Mapea posiciones 0-based de query a target y devuelve identidad/cobertura."""
    if not query or not target:
        return {}, 0.0, 0.0
    aligner = Align.PairwiseAligner()
    aligner.mode = "local"
    aligner.match_score = 2.0
    aligner.mismatch_score = -1.0
    aligner.open_gap_score = -4.0
    aligner.extend_gap_score = -1.0
    try:
        aln = aligner.align(query, target)[0]
    except Exception:
        return {}, 0.0, 0.0
    a, b = str(aln.query), str(aln.target)
    q = t = 0
    mapping: dict[int, int] = {}
    matches = length = 0
    for ca, cb in zip(a, b):
        if ca != "-" and cb != "-":
            mapping[q] = t
            length += 1
            if ca == cb:
                matches += 1
            q += 1
            t += 1
        elif ca != "-":
            q += 1
        else:
            t += 1
    identity = matches / length if length else 0.0
    coverage = len(mapping) / max(1, min(len(query), len(target)))
    return mapping, identity, coverage


def _res_tokens(residues) -> list[str]:
    out = []
    for item in str(residues or "").replace(",", " ").split():
        out.append(item)
    return out


def _parse_resi(token: str) -> tuple[str, int] | None:
    chain, _, resi = token.rpartition("_")
    try:
        return (chain or "A", int(resi))
    except ValueError:
        return None


def template_site(parsed: dict[str, Any], codes: set[str],
                  radius: float = 5.0) -> tuple[list[str], list[str]]:
    """Residuos de proteína a <= radius Å de HETATM de los códigos dados."""
    lig_atoms = [(x, y, z) for resn, _, _, x, y, z in parsed["het"]
                 if resn in codes]
    if not lig_atoms:
        return [], []
    site = []
    for (chain, resi, name, x, y, z) in parsed["atoms"]:
        if name != "CA":
            continue
        if any((x-lx)**2 + (y-ly)**2 + (z-lz)**2 <= radius**2
               for lx, ly, lz in lig_atoms):
            site.append(f"{chain}_{resi}")
    return site, sorted(codes & {h[0] for h in parsed["het"]})


def _feature_rows(uni: dict[str, Any], target_seq: str,
                  mapping: dict[int, int], identity: float,
                  coverage: float, pocket: set[tuple[str, int]],
                  chain: str) -> list[dict[str, Any]]:
    out = []
    target_pocket = {n for c, n in pocket if c == chain}
    for feat in uni.get("features", []):
        ftype = feat.get("type", "")
        if ftype not in FEATURE_TYPES:
            continue
        loc = feat.get("location", {})
        try:
            start = int(loc["start"]["value"])
            end = int(loc["end"]["value"])
        except (KeyError, TypeError, ValueError):
            continue
        # UniProt es 1-based; target mapeado 0-based.
        mapped = [mapping[i-1] for i in range(start, end + 1) if (i-1) in mapping]
        if not mapped:
            status = "unmapped"
            overlap = []
        else:
            overlap = sorted({n + 1 for n in mapped if (n + 1) in target_pocket})
            status = "overlap" if overlap else "no_overlap"
        out.append({
            "source": "uniprot", "feature_type": ftype,
            "label": feat.get("description", ""),
            "uni_start": start, "uni_end": end,
            "target_start": min(mapped) + 1 if mapped else "",
            "target_end": max(mapped) + 1 if mapped else "",
            "pocket_overlap": len(overlap), "pocket_residues": " ".join(
                f"{chain}_{n}" for n in overlap),
            "alignment_identity": round(identity, 3),
            "alignment_coverage": round(coverage, 3),
            "status": status, "detail": feat.get("featureId", ""),
        })
    return out


def _foldseek_map(target_pdb: str, template_pdb: str,
                  target_seq: str, template_seq: str) -> tuple[dict[int, int], float, float, float]:
    """Alinea estructuras con Foldseek y mapea target (query) -> template."""
    exe = shutil.which("foldseek")
    if not exe:
        return {}, 0.0, 0.0, 0.0
    with tempfile.TemporaryDirectory(prefix="map_fs_") as tmp:
        q = Path(tmp) / "q.pdb"
        t = Path(tmp) / "t.pdb"
        out = Path(tmp) / "out.tsv"
        q.write_text(target_pdb)
        t.write_text(template_pdb)
        cmd = [exe, "easy-search", str(q), str(t), str(out),
               str(Path(tmp) / "tmp"),
               "--format-output", "query,target,qaln,taln,alntmscore",
               "--threads", "1"]
        try:
            subprocess.run(["nice", "-n", "19", *cmd], check=True,
                           stdout=subprocess.DEVNULL,
                           stderr=subprocess.DEVNULL, timeout=120)
        except Exception:
            return {}, 0.0, 0.0, 0.0
        if not out.exists():
            return {}, 0.0, 0.0, 0.0
        best = None
        for line in out.read_text(errors="replace").splitlines():
            parts = line.split("	")
            if len(parts) < 5:
                continue
            best = parts
            break
        if not best:
            return {}, 0.0, 0.0, 0.0
        _, _, qaln, taln, tm = best[:5]
    q = t = 0
    mapping: dict[int, int] = {}
    matches = length = 0
    for a, b in zip(qaln, taln):
        if a != "-" and b != "-":
            mapping[q] = t
            length += 1
            if a == b:
                matches += 1
            q += 1
            t += 1
        elif a != "-":
            q += 1
        else:
            t += 1
    ident = matches / length if length else 0.0
    cov = len(mapping) / max(1, min(len(target_seq), len(template_seq)))
    try:
        tm_score = float(tm)
    except ValueError:
        tm_score = 0.0
    return mapping, ident, cov, tm_score


def _template_rows(parsed: dict[str, Any], codes: set[str],
                   target_seq: str, pocket: set[tuple[str, int]],
                   chain: str, target_pdb: str = "",
                   template_pdb: str = "",
                   use_foldseek: bool = True) -> list[dict[str, Any]]:
    site, present = template_site(parsed, codes)
    if not site:
        return [{"source": "pdb_template", "feature_type": "ligand_site",
                 "label": ",".join(sorted(codes)),
                 "pocket_overlap": 0, "pocket_residues": "",
                 "alignment_identity": "", "alignment_coverage": "",
                 "tm_score": "", "alignment_method": "",
                 "status": "ligand_not_found", "detail": ""}]
    tchain = max(parsed["chains"], key=lambda c: len(parsed["chains"][c]),
                 default="A")
    tseq, _ = chain_sequence(parsed, tchain)
    mapping, identity, coverage, tm_score = (
        _foldseek_map(target_pdb, template_pdb, target_seq, tseq)
        if use_foldseek else ({}, 0.0, 0.0, 0.0))
    method = "foldseek"
    if not mapping:
        mapping, identity, coverage = align_map(tseq, target_seq)
        method = "sequence"
        tm_score = 0.0
    # Foldseek mapea target(query) -> template; invertir para template -> target.
    inv = {t: q for q, t in mapping.items()}
    target_site = []
    for tok in site:
        t_chain, t_resi = _parse_resi(tok)
        # índice en la cadena del template
        nums = [n for n, _ in parsed["chains"].get(t_chain, [])]
        if t_resi not in nums:
            continue
        idx = nums.index(t_resi)
        if idx in inv:
            target_site.append(inv[idx] + 1)
    target_pocket = {n for c, n in pocket if c == chain}
    overlap = sorted(set(target_site) & target_pocket)
    status = "overlap" if overlap else (
        "no_overlap" if target_site else "unmapped")
    if method == "sequence" and identity < 0.20:
        status = "low_alignment"
    return [{"source": "pdb_template", "feature_type": "ligand_site",
             "label": ",".join(present),
             "pocket_overlap": len(overlap),
             "pocket_residues": " ".join(f"{chain}_{n}" for n in overlap),
             "alignment_identity": round(identity, 3),
             "alignment_coverage": round(coverage, 3),
             "tm_score": round(tm_score, 3),
             "alignment_method": method,
             "status": status,
             "detail": f"template_site={len(site)} mapped={len(target_site)}"}]


def build(limit: int = 0, no_network: bool = False,
          no_foldseek: bool = False) -> list[dict[str, Any]]:
    short = ROOT / "data" / "sigma" / "structures" / "ligand_review_top10.tsv"
    rows = list(csv.DictReader(short.open(), delimiter="\t"))
    if limit:
        rows = rows[:limit]
    enriched = {r["accession"]: r for r in csv.DictReader(
        (ROOT / "data" / "sigma" / "structures"
         / "pocket_candidates_enriched.tsv").open(), delimiter="\t")
        if r.get("ligand") not in ("", "not_available")}
    cache = ROOT / "data" / "sigma" / "mapping"
    out = []
    for r in rows:
        acc = r["accession"]
        pocket_row = enriched.get(acc, {})
        pocket = {x for x in (_parse_resi(t) for t in
                              _res_tokens(pocket_row.get("residues", "")))
                  if x}
        store = StructureStore()
        pdb_text = store.read_pdb(acc)
        if not pdb_text:
            out.append({"accession": acc, "source": "target", "status": "no_pdb"})
            continue
        target = parse_pdb(pdb_text)
        chain = best_chain(target)
        target_seq, _ = chain_sequence(target, chain)
        uni_bytes = _cache_get(
            f"https://rest.uniprot.org/uniprotkb/{acc}.json",
            cache / "uniprot" / f"{acc}.json") if not no_network else None
        if not uni_bytes:
            out.append({"accession": acc, "source": "uniprot",
                        "status": "uniprot_unavailable"})
        else:
            uni = json.loads(uni_bytes)
            useq = uni.get("sequence", {}).get("value", "")
            umap, uident, ucov = align_map(useq, target_seq)
            out.extend({"accession": acc, **x} for x in
                       _feature_rows(uni, target_seq, umap, uident, ucov,
                                     pocket, chain))
        codes = set(re.findall(r"([A-Z0-9]{2,3})\(([A-Z0-9]{4})\)",
                               r.get("ligand", "")))
        code_set = {c for c, _ in codes}
        pdb_ids = sorted({p for _, p in codes})
        for pdb_id in pdb_ids:
            tb = _cache_get(f"https://files.rcsb.org/download/{pdb_id}.pdb",
                            cache / "pdb" / f"{pdb_id}.pdb") if not no_network else None
            if not tb:
                out.append({"accession": acc, "source": "pdb_template",
                            "label": pdb_id, "status": "pdb_unavailable"})
                continue
            parsed = parse_pdb(tb.decode("utf-8", errors="replace"))
            out.extend({"accession": acc, "label": pdb_id, **x} for x in
                       _template_rows(parsed, code_set, target_seq, pocket,
                                      chain, pdb_text,
                                      tb.decode("utf-8", errors="replace"),
                                      use_foldseek=not no_foldseek))
    return out


def _write(path: Path, rows: list[dict]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        fh.write("\t".join(COLS) + "\n")
        for row in rows:
            fh.write("\t".join(str(row.get(c, "")).replace("\t", " ")
                              .replace("\n", " ") for c in COLS) + "\n")


def selftest() -> str:
    pdb = ("ATOM      1  CA  ALA A   1      0.000   0.000   0.000  1.00  0.90\n"
           "HETATM    2  C1  NAD A 100      1.000   0.000   0.000  1.00  0.90\n")
    p = parse_pdb(pdb)
    assert p["chains"]["A"][0] == (1, "A")
    assert template_site(p, {"NAD"})[0] == ["A_1"]
    mapping, ident, cov = align_map("ACDE", "ACDE")
    assert mapping[0] == 0 and ident == 1.0
    return "uniprot/pdb mapping OK"


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--limit", type=int, default=0)
    ap.add_argument("--no-network", action="store_true")
    ap.add_argument("--no-foldseek", action="store_true",
                    help="Mapeo rápido por secuencia; marca low_alignment.")
    ap.add_argument("--selftest", action="store_true")
    args = ap.parse_args(argv)
    if args.selftest:
        print(selftest()); return 0
    rows = build(args.limit, args.no_network, args.no_foldseek)
    out = ROOT / "data" / "sigma" / "mapping"
    _write(out / "mapping_rows.tsv", rows)
    counts = defaultdict(int)
    for r in rows:
        counts[r.get("status", "")] += 1
    (out / "mapping_summary.json").write_text(json.dumps(
        {"version": VERSION, "n_rows": len(rows), "status": dict(counts)},
        ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(f"filas: {len(rows)} · estados: {dict(counts)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
