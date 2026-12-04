#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Contexto genómico por proteína y sigma: operón, vecinos, promotor y partners.

No asigna función. Solo agrega features de contexto.
"""
from __future__ import annotations

import argparse
import csv
import json
from collections import defaultdict
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "data" / "sigma" / "structures"
REG = ROOT / "data" / "regulation"
PROT_COLS = ["genome", "protein_id", "gene_id", "gene_name", "operon_id",
             "operon_size", "operon_position", "neighbor_left",
             "neighbor_right", "sigma_promoters", "partner_count",
             "partner_kinds", "is_sigma_gene", "context_status",
             "missing_reason"]
SIG_COLS = ["genome", "gene_id", "gene_name", "sigma_type", "countable",
            "operon_id", "operon_size", "operon_position", "promoter_sigma",
            "promoter_confidence", "partner_count", "partner_kinds",
            "neighbor_left", "neighbor_right", "context_status",
            "missing_reason"]


def read(path: Path) -> list[dict[str, str]]:
    if not path.exists():
        return []
    with path.open(encoding="utf-8", errors="replace", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def write(path: Path, rows: list[dict], cols: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t")
        w.writeheader()
        for r in rows:
            w.writerow({c: str(r.get(c, "")).replace("\t", " ")
                        .replace("\n", " ") for c in cols})


def load_genome(g: str,
                partners_by_genome: dict[str, list[dict[str, str]]]) -> dict[str, Any]:
    genes = {r.get("gene_id", ""): r for r in
             read(REG / g / "genes.tsv") if r.get("gene_id")}
    operon_genes = read(REG / g / "operon_genes.tsv")
    by_gene = {r.get("gene_id", ""): r for r in operon_genes
               if r.get("gene_id")}
    op_size = defaultdict(int)
    for r in operon_genes:
        op_size[r.get("operon_id", "")] += 1
    promoters = defaultdict(list)
    for r in read(ROOT / "data" / "sigma" / g / "sigma_promoters.tsv"):
        if r.get("operon_id"):
            promoters[r["operon_id"]].append(
                f"{r.get('sigma','')}:{r.get('confidence','')}")
    partners = defaultdict(list)
    for r in partners_by_genome.get(g, []):
        key = (r.get("regulator") or "").lower()
        if key:
            partners[key].append(r.get("partner_kind", ""))
    sigma_genes = {r.get("gene_id", "") for r in
                   read(ROOT / "data" / "sigma" / g / "sigma_factors.tsv")}
    return {"genes": genes, "by_gene": by_gene, "op_size": op_size,
            "promoters": promoters, "partners": partners,
            "sigma_genes": sigma_genes}


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--selftest", action="store_true")
    args = ap.parse_args(argv)
    if args.selftest:
        assert "operon_id" in PROT_COLS
        return 0
    prot_rows = read(BASE / "protein_evidence.tsv")
    sig_rows = read(BASE / "sigma_protein_evidence.tsv")
    needed = sorted({r["genome"] for r in prot_rows + sig_rows})
    partners_all = read(ROOT / "data" / "sigma" / "partners" / "partners_all.tsv")
    pbg = defaultdict(list)
    for r in partners_all:
        pbg[r.get("genome", "")].append(r)
    cache = {g: load_genome(g, pbg) for g in needed}
    out_p, out_s = [], []
    for r in prot_rows:
        g = r["genome"]; ctx = cache[g]
        gid = r["protein_id"]
        op = ctx["by_gene"].get(gid)
        oid = op.get("operon_id", "") if op else ""
        pos = op.get("position", "") if op else ""
        size = ctx["op_size"].get(oid, "") if oid else ""
        left = right = ""
        if oid:
            members = sorted([x for x in ctx["by_gene"].values()
                              if x.get("operon_id") == oid],
                             key=lambda x: int(x.get("position", 0) or 0))
            idx = next((i for i, x in enumerate(members)
                        if x.get("gene_id") == gid), None)
            if idx is not None:
                if idx > 0: left = members[idx-1].get("gene_name", "")
                if idx + 1 < len(members): right = members[idx+1].get("gene_name", "")
        partners = ctx["partners"].get((r.get("gene_name") or "").lower(), [])
        missing = []
        if not oid: missing.append("no_operon")
        if not ctx["promoters"].get(oid): missing.append("no_sigma_promoter")
        if not partners: missing.append("no_partner")
        out_p.append({
            "genome": g, "protein_id": gid,
            "gene_id": ctx["genes"].get(gid, {}).get("gene_id", ""),
            "gene_name": ctx["genes"].get(gid, {}).get("gene_name", ""),
            "operon_id": oid, "operon_size": size, "operon_position": pos,
            "neighbor_left": left, "neighbor_right": right,
            "sigma_promoters": ";".join(ctx["promoters"].get(oid, [])),
            "partner_count": len(partners),
            "partner_kinds": ",".join(sorted(set(partners))),
            "is_sigma_gene": "yes" if gid in ctx["sigma_genes"] else "no",
            "context_status": "with_context" if oid else "no_context",
            "missing_reason": ";".join(missing) or "none",
        })
    for r in sig_rows:
        g = r["genome"]; ctx = cache[g]; gid = r["gene_id"]
        op = ctx["by_gene"].get(gid)
        oid = op.get("operon_id", "") if op else ""
        pos = op.get("position", "") if op else ""
        size = ctx["op_size"].get(oid, "") if oid else ""
        prom = ctx["promoters"].get(oid, [])
        partners = ctx["partners"].get((r.get("gene_name") or "").lower(), [])
        left = right = ""
        if oid:
            members = sorted([x for x in ctx["by_gene"].values()
                              if x.get("operon_id") == oid],
                             key=lambda x: int(x.get("position", 0) or 0))
            idx = next((i for i, x in enumerate(members)
                        if x.get("gene_id") == gid), None)
            if idx is not None:
                if idx > 0: left = members[idx-1].get("gene_name", "")
                if idx + 1 < len(members): right = members[idx+1].get("gene_name", "")
        missing = []
        if not oid: missing.append("no_operon")
        if not prom: missing.append("no_sigma_promoter")
        if not partners: missing.append("no_partner")
        out_s.append({
            "genome": g, "gene_id": gid,
            "gene_name": r.get("gene_name", ""),
            "sigma_type": r.get("sigma_type", ""),
            "countable": r.get("countable", ""),
            "operon_id": oid, "operon_size": size, "operon_position": pos,
            "promoter_sigma": ";".join(prom),
            "promoter_confidence": "not_available",
            "partner_count": len(partners),
            "partner_kinds": ",".join(sorted(set(partners))),
            "neighbor_left": left, "neighbor_right": right,
            "context_status": "with_context" if oid else "no_context",
            "missing_reason": ";".join(missing) or "none",
        })
    write(BASE / "protein_context_evidence.tsv", out_p, PROT_COLS)
    write(BASE / "sigma_context_evidence.tsv", out_s, SIG_COLS)
    summary = {"protein": {"n": len(out_p),
                           "with_context": sum(1 for r in out_p if r["operon_id"]),
                           "with_sigma_promoter": sum(1 for r in out_p if r["sigma_promoters"]),
                           "with_partner": sum(1 for r in out_p if r["partner_count"])},
               "sigma": {"n": len(out_s),
                         "with_context": sum(1 for r in out_s if r["operon_id"]),
                         "with_promoter": sum(1 for r in out_s if r["promoter_sigma"]),
                         "with_partner": sum(1 for r in out_s if r["partner_count"])}}
    (BASE / "context_evidence_summary.json").write_text(
        json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(summary, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
