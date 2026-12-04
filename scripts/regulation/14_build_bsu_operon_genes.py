#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Construye `regulation/subtilis/operon_genes.tsv` desde BSGatlas/DBTBS.

El GFF de BSGatlas mapea `locus_tag=BSU_...` a `ID=BSGatlas-gene-*`; los
operones de `dbtbs/gt_operons.tsv` usan BSU. Este script cruza ambos y deja
la tabla que consume `tf_candidates` para el contexto de operón.
"""
from __future__ import annotations

import csv
import gzip
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GFF = ROOT / "data/dbtbs/BSGatlas_v1.1.gff"
OPS = ROOT / "data/dbtbs/gt_operons.tsv"
OUT = ROOT / "data/regulation/subtilis/operon_genes.tsv"


def _attrs(text: str) -> dict[str, str]:
    out = {}
    for part in text.split(";"):
        if "=" in part:
            k, v = part.split("=", 1)
            out[k] = v
    return out


def main() -> int:
    bsu_to_id, id_to_gene = {}, {}
    with GFF.open(errors="ignore") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) != 9 or f[2] != "gene":
                continue
            at = _attrs(f[8])
            gid = at.get("ID", "")
            tags = at.get("locus_tag", "").split(",")
            for t in tags:
                if t:
                    bsu_to_id[t] = gid
            id_to_gene[gid] = {"contig": f[0], "start": f[3], "end": f[4],
                               "strand": f[6], "name": at.get("Name", "")}
    rows = []
    with OPS.open(encoding="utf-8") as fh:
        for op in csv.DictReader(fh, delimiter="\t"):
            genes = [x.strip() for x in (op.get("genes") or "").split(",") if x.strip()]
            names = [x.strip() for x in (op.get("gene_names") or "").split(",") if x.strip()]
            for i, bsu in enumerate(genes, 1):
                gid = bsu_to_id.get(bsu, "")
                meta = id_to_gene.get(gid, {})
                rows.append({
                    "operon_id": op.get("operon_id", ""),
                    "position": i,
                    "gene_id": gid,
                    "gene_name": names[i - 1] if i - 1 < len(names) else meta.get("name", ""),
                    "locus_tag": bsu,
                    "contig": meta.get("contig", ""),
                    "start": meta.get("start", ""),
                    "end": meta.get("end", ""),
                    "strand": meta.get("strand", ""),
                })
    OUT.parent.mkdir(parents=True, exist_ok=True)
    with OUT.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    mapped = sum(1 for r in rows if r["gene_id"])
    print(f"operon_genes: {len(rows)} filas; mapeadas {mapped}; {OUT}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
