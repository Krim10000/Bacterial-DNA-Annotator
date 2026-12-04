#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""pLDDT local + HMMER para pockets de sigma.

- pLDDT: B-factor de CA en sigma_afdb/<acc>.pdb para los residuos del pocket.
- HMMER: panel_regulation.hmm (Sigma70_r1_2/r2/r3/r4) sobre la secuencia de
  cada accesión.
No asigna función; solo agrega evidencia.
"""
from __future__ import annotations

import argparse
import csv
import json
import shutil
import subprocess
import sys
from collections import defaultdict
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "data" / "sigma" / "structures"
AFDB = BASE / "sigma_afdb"
POCKETS = BASE / "sigma_pockets.tsv"
PANEL = ROOT / "data" / "db" / "pfam" / "panel_regulation.hmm"
COLS = ["genome", "gene_id", "gene_name", "sigma_type", "countable",
        "accession", "pocket_rank", "score", "probability", "residues",
        "local_plddt_mean", "local_plddt_min", "local_plddt_max",
        "local_class", "local_n_found"]


def _read(path: Path) -> list[dict[str, str]]:
    if not path.exists():
        return []
    with path.open(encoding="utf-8", errors="replace", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def parse_ca(pdb_text: str) -> tuple[dict[tuple[str, int], float], str]:
    """B-factor de CA y secuencia de la cadena más larga."""
    bf: dict[tuple[str, int], float] = {}
    chains: dict[str, list[tuple[int, str]]] = defaultdict(list)
    aa3 = {"ALA":"A","ARG":"R","ASN":"N","ASP":"D","CYS":"C","GLN":"Q",
           "GLU":"E","GLY":"G","HIS":"H","ILE":"I","LEU":"L","LYS":"K",
           "MET":"M","PHE":"F","PRO":"P","SER":"S","THR":"T","TRP":"W",
           "TYR":"Y","VAL":"V","MSE":"M"}
    for line in pdb_text.splitlines():
        if not line.startswith("ATOM  "):
            continue
        try:
            name = line[12:16].strip()
            chain = line[21].strip() or "A"
            resi = int(line[22:26])
            resn = line[17:20].strip()
            b = float(line[60:66])
        except (ValueError, IndexError):
            continue
        if name == "CA":
            bf[(chain, resi)] = b
            chains[chain].append((resi, aa3.get(resn, "X")))
    if not chains:
        return bf, ""
    chain = max(chains, key=lambda c: len(chains[c]))
    return bf, "".join(a for _, a in sorted(chains[chain]))


def classify(values: list[float]) -> str:
    if not values:
        return "not_available"
    m = sum(values) / len(values)
    if m <= 1.5:
        m *= 100.0
    return "high" if m >= 80 else "medium" if m >= 70 else "low"


def local_plddt(rows: list[dict[str, str]]) -> list[dict[str, str]]:
    by = defaultdict(list)
    for r in rows:
        by[r["accession"]].append(r)
    out = []
    for acc, group in by.items():
        pdb = AFDB / f"{acc}.pdb"
        bf = parse_ca(pdb.read_text(errors="replace"))[0] if pdb.exists() else {}
        for r in group:
            vals = []
            for tok in r.get("residues", "").replace(",", " ").split():
                chain, _, resi = tok.rpartition("_")
                try:
                    v = bf.get((chain or "A", int(resi)))
                except ValueError:
                    v = None
                if v is not None:
                    vals.append(v)
            out.append({**r,
                        "local_plddt_mean": round(sum(vals)/len(vals), 2) if vals else "",
                        "local_plddt_min": round(min(vals), 2) if vals else "",
                        "local_plddt_max": round(max(vals), 2) if vals else "",
                        "local_class": classify(vals),
                        "local_n_found": len(vals)})
    return out


def write_fasta(out: Path) -> int:
    seen = set()
    n = 0
    with out.open("w", encoding="utf-8") as fh:
        for pdb in sorted(AFDB.glob("*.pdb")):
            acc = pdb.stem
            if acc in seen:
                continue
            seen.add(acc)
            seq = parse_ca(pdb.read_text(errors="replace"))[1]
            if seq:
                fh.write(f">{acc}\n{seq}\n"); n += 1
    return n


def run_hmmer(fasta: Path, out: Path, force: bool = False) -> Path | None:
    if out.exists() and not force:
        return out
    exe = shutil.which("hmmsearch")
    if not exe or not PANEL.exists():
        return None
    out.parent.mkdir(parents=True, exist_ok=True)
    cmd = [exe, "--cpu", "2", "--noali", "--domtblout", str(out),
           str(PANEL), str(fasta)]
    subprocess.run(["nice", "-n", "19", *cmd], check=True,
                   stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL,
                   timeout=600)
    return out if out.exists() else None


def parse_domtbl(path: Path) -> list[dict[str, str]]:
    out = []
    if not path.exists():
        return out
    for line in path.read_text(errors="replace").splitlines():
        if line.startswith("#") or not line.strip():
            continue
        p = line.split()
        if len(p) < 22:
            continue
        out.append({
            "accession": p[0], "domain": p[3], "full_evalue": p[6],
            "domain_evalue": p[11], "score": p[13],
            "ali_from": p[17], "ali_to": p[18],
        })
    return out


def merge_domains(rows: list[dict[str, str]],
                  domains: list[dict[str, str]]) -> list[dict[str, str]]:
    """Una fila por accesión/dominio; no duplicar por pocket."""
    meta = {}
    for r in rows:
        meta.setdefault(r["accession"], r)
    by = defaultdict(list)
    for d in domains:
        by[d["accession"]].append(d)
    out = []
    for acc, r in sorted(meta.items()):
        ds = by.get(acc, [])
        base = {"genome": r["genome"], "gene_id": r["gene_id"],
                "gene_name": r["gene_name"], "sigma_type": r["sigma_type"],
                "countable": r["countable"], "accession": acc}
        if not ds:
            out.append({**base, "domain": "no_hit", "full_evalue": "",
                        "domain_evalue": "", "score": "", "ali_from": "",
                        "ali_to": ""})
        for d in ds:
            out.append({**base, "domain": d["domain"],
                        "full_evalue": d["full_evalue"],
                        "domain_evalue": d["domain_evalue"],
                        "score": d["score"], "ali_from": d["ali_from"],
                        "ali_to": d["ali_to"]})
    return out


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--force-hmmer", action="store_true")
    ap.add_argument("--selftest", action="store_true")
    args = ap.parse_args(argv)
    if args.selftest:
        pdb = ("ATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00  0.80           C\n")
        bf, seq = parse_ca(pdb)
        assert bf[("A", 1)] == 0.8 and seq == "A"
        assert classify([0.85, 0.75]) == "high"
        return 0
    rows = _read(POCKETS)
    enriched = local_plddt(rows)
    with (BASE / "sigma_pockets_enriched.tsv").open("w", newline="",
                                                    encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=COLS, delimiter="\t")
        w.writeheader(); w.writerows(enriched)
    fasta = BASE / "sigma_afdb_sequences.faa"
    nseq = write_fasta(fasta)
    dom = run_hmmer(fasta, BASE / "sigma_hmmer.domtbl", args.force_hmmer)
    domains = parse_domtbl(dom) if dom else []
    merged = merge_domains(enriched, domains)
    hcols = list(merged[0].keys()) if merged else COLS
    with (BASE / "sigma_hmmer_domains.tsv").open("w", newline="",
                                                 encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=hcols, delimiter="\t")
        w.writeheader(); w.writerows(merged)
    summary = {
        "n_pockets": len(enriched), "n_sequences": nseq,
        "n_domains": len(domains),
        "pockets_with_hit": len({r["accession"] for r in merged
                                 if r.get("domain") != "no_hit"}),
        "pockets_without_hit": len({r["accession"] for r in merged
                                    if r.get("domain") == "no_hit"}),
        "local_classes": {c: sum(1 for r in enriched if r["local_class"] == c)
                          for c in ("high", "medium", "low", "not_available")},
    }
    (BASE / "sigma_evidence_summary.json").write_text(
        json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(summary, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
