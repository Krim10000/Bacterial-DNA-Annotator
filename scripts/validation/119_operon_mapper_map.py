#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Mapea genes OFCEFJBC_* de Operon-mapper a b-numbers por coordenadas.

No inventa correspondencias: exige mismo contig/hebra y solapamiento alto.
Salida canónica para benchmark por gen.
"""
from __future__ import annotations

import argparse
import csv
from pathlib import Path


def read_genes(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", errors="replace", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def overlap(a0: int, a1: int, b0: int, b1: int) -> float:
    inter = max(0, min(a1, b1) - max(a0, b0))
    return inter / max(1, min(a1 - a0, b1 - b0))


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--input", type=Path, required=True)
    ap.add_argument("--genes", type=Path,
                    default=Path("data/regulation/ecoli_k12/genes.tsv"))
    ap.add_argument("--out", type=Path,
                    default=Path(".scratch/operon_mapper/external_operons_mapped.tsv"))
    args = ap.parse_args()
    genes = read_genes(args.genes)
    by_strand = {}
    for g in genes:
        if not g.get("gene_id"):
            continue
        key = (g.get("contig", ""), g.get("strand", ""))
        by_strand.setdefault(key, []).append(g)
    rows = []
    current = None
    with args.input.open(encoding="utf-8", errors="replace") as fh:
        for line in fh:
            line = line.rstrip("\n")
            if not line.strip() or line.startswith(("Operon\t", "#")):
                continue
            if line.strip().isdigit():
                if current:
                    rows.append(current)
                current = {"genes": [], "starts": [], "ends": [], "strands": []}
                continue
            if current is None or not line.startswith(("\t", " ")):
                continue
            f = line.strip().split("\t")
            if len(f) < 7:
                continue
            gene, _typ, _cog, left, right, strand = f[:6]
            try:
                a, b = int(left), int(right)
            except ValueError:
                continue
            s = min(a, b); e = max(a, b)
            # buscar gen K12 por coordenadas y hebra
            candidates = by_strand.get((None, None), [])
            # el raw no trae contig; K12 tiene uno solo
            hit = None
            best = 0.0
            for g in genes:
                if str(g.get("strand")) not in {strand, "1" if strand == "+" else "-1"}:
                    continue
                try:
                    gs, ge = int(g["start"]), int(g["end"])
                except (KeyError, ValueError):
                    continue
                ov = overlap(s, e, gs, ge)
                if ov > best:
                    best, hit = ov, g
            if hit and best >= 0.9:
                current["genes"].append(hit.get("locus_tag") or hit["gene_id"])
                current["starts"].append(int(hit["start"]))
                current["ends"].append(int(hit["end"]))
                current["strands"].append(hit.get("strand", strand))
    if current:
        rows.append(current)
    with args.out.open("w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["genome", "source", "kind", "operon_id", "genes", "start",
                    "end", "strand", "status", "evidence"])
        for i, r in enumerate(rows, 1):
            if not r["genes"]:
                continue
            strands = set(r["strands"])
            w.writerow(["ecoli_k12", "operon_mapper", "operon",
                        f"ecoli_k12:operon_{i}", ",".join(r["genes"]),
                        min(r["starts"]), max(r["ends"]),
                        r["strands"][0] if len(strands) == 1 else "mixed",
                        "predicted", "Operon-mapper cache; coordenadas→b-number"])
    print(f"{len(rows)} operones parseados; {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
