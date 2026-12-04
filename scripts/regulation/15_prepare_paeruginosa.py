#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Prepara el proteoma y la tabla de genes de P. aeruginosa PAO1.

No usa la tabla `genes.tsv` vieja (cds_1, hypothetical): traduce los CDS del
GFF de NCBI y conserva producto, gen y locus_tag. Así el benchmark de TF puede
mapear PRODORIC y construir negativos por producto.
"""
from __future__ import annotations

import csv
import gzip
import re
from pathlib import Path

from Bio import SeqIO
from Bio.Seq import Seq

ROOT = Path(__file__).resolve().parents[2]
REF = ROOT / "data/reference_genomes/paeruginosa"
GFF = REF / "paeruginosa_genomic.gff.gz"
FNA = REF / "paeruginosa_genomic.fna.gz"
OUT = ROOT / "data/regulation/paeruginosa"
GENES = OUT / "genes.tsv"
PROT = OUT / "proteins.faa"


def _attrs(text: str) -> dict[str, str]:
    out = {}
    for part in text.split(";"):
        if "=" in part:
            k, v = part.split("=", 1)
            out[k] = v
    return out


def main() -> int:
    seqs = {rec.id: str(rec.seq).upper()
            for rec in SeqIO.parse(gzip.open(FNA, "rt"), "fasta")}
    rows, proteins = [], []
    with gzip.open(GFF, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) != 9 or f[2] != "CDS":
                continue
            at = _attrs(f[8])
            pid = at.get("protein_id") or at.get("ID", "").replace("cds-", "")
            if not pid or not f[3].isdigit() or not f[4].isdigit():
                continue
            seq = seqs.get(f[0], "")[int(f[3]) - 1:int(f[4])]
            if f[6] == "-":
                seq = str(Seq(seq).reverse_complement())
            aa = str(Seq(seq).translate(table=11)).rstrip("*")
            if not aa or len(aa) < 20:
                continue
            gene = at.get("gene") or at.get("locus_tag") or pid
            rows.append({
                "genome": "paeruginosa", "contig": f[0], "start": f[3],
                "end": f[4], "strand": 1 if f[6] == "+" else -1,
                "gene_id": pid, "locus_tag": at.get("locus_tag", ""),
                "gene_name": gene, "product": at.get("product", ""),
                "ec": at.get("EC_number", ""), "acc": "",
                "gene_type": "CDS", "source": "ncbi_gff", "confidence": "high",
            })
            proteins.append((pid, aa))
    OUT.mkdir(parents=True, exist_ok=True)
    with GENES.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    with PROT.open("w", encoding="utf-8") as fh:
        for pid, aa in proteins:
            fh.write(f">{pid}\n{aa}\n")
    print(f"genes={len(rows)} proteins={len(proteins)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
