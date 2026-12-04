#!/usr/bin/env python3
"""Obtiene metadatos UniProt y crossrefs PDB para las etiquetas de v4.

Solo metadatos (REST de UniProt). No descarga estructuras.
Salida por defecto:
  data/benchmark/structural_filters/v4/run/uniprot_pdb_crossrefs.tsv

Uso:
  python3 scripts/structure/38_uniprot_pdb_crossrefs.py --label all
"""
from __future__ import annotations

import argparse
import csv
import json
import time
import urllib.parse
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
V4 = ROOT / "data/benchmark/structural_filters/v4"
BASE = "https://rest.uniprot.org/uniprotkb/accessions"
FIELDS = ",".join([
    "accession", "protein_name", "length", "xref_pdb", "keyword",
    "ec", "organism_name", "reviewed", "gene_names",
])
UA = "dna-poc-structural-labels/1.0 (metadata-only)"


def read_labels(path: Path, want: str) -> list[dict]:
    rows = []
    with path.open() as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if want != "all" and r["label"] != want:
                continue
            rows.append(r)
    return rows


def query(accessions: list[str]) -> list[dict]:
    params = urllib.parse.urlencode({
        "accessions": ",".join(accessions),
        "fields": FIELDS,
        "format": "tsv",
    })
    req = urllib.request.Request(f"{BASE}?{params}", headers={"User-Agent": UA})
    with urllib.request.urlopen(req, timeout=60) as resp:
        text = resp.read().decode("utf-8")
    return list(csv.DictReader(text.splitlines(), delimiter="\t"))


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--labels", type=Path, default=V4 / "labels.tsv")
    ap.add_argument("--label", choices=["0", "1", "all"], default="all")
    ap.add_argument("--chunk", type=int, default=50)
    ap.add_argument("--out", type=Path,
                    default=V4 / "run/uniprot_pdb_crossrefs.tsv")
    ap.add_argument("--sleep", type=float, default=1.0)
    a = ap.parse_args()

    labels = read_labels(a.labels, a.label)
    by_acc = {}
    for r in labels:
        by_acc.setdefault(r["uniprot"], {"label": r["label"], "pdb_labels": []})
        by_acc[r["uniprot"]]["pdb_labels"].append(r["pdb"])

    accessions = sorted(by_acc)
    out = []
    for i in range(0, len(accessions), a.chunk):
        chunk = accessions[i:i + a.chunk]
        print(f"[uniprot] {i + 1}-{i + len(chunk)}/{len(accessions)}", flush=True)
        recs = query(chunk)
        found = {r["Entry"]: r for r in recs}
        for acc in chunk:
            r = found.get(acc, {})
            pdbs = [x for x in (r.get("PDB") or "").split(";") if x]
            meta = by_acc[acc]
            out.append({
                "uniprot": acc,
                "label": meta["label"],
                "v4_pdb_ids": ";".join(meta["pdb_labels"]),
                "protein_name": r.get("Protein names", ""),
                "gene_names": r.get("Gene Names", ""),
                "organism": r.get("Organism", ""),
                "length": r.get("Length", ""),
                "ec": r.get("EC number", ""),
                "reviewed": r.get("Reviewed", ""),
                "keywords": r.get("Keywords", ""),
                "pdb_count": len(pdbs),
                "pdbs": ";".join(pdbs),
                "uniprot_found": "yes" if acc in found else "no",
            })
        if i + a.chunk < len(accessions):
            time.sleep(a.sleep)

    a.out.parent.mkdir(parents=True, exist_ok=True)
    fields = list(out[0]) if out else ["uniprot"]
    with a.out.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t")
        w.writeheader()
        w.writerows(out)
    n_neg = sum(1 for r in out if r["label"] == "0")
    n_pos = sum(1 for r in out if r["label"] == "1")
    with_pdb = sum(1 for r in out if int(r["pdb_count"] or 0) > 0)
    print(json.dumps({
        "accessions": len(out), "negatives": n_neg, "positives": n_pos,
        "with_pdb": with_pdb, "out": str(a.out),
    }, indent=1), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
