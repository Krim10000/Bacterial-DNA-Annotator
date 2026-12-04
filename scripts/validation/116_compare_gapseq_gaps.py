#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Mapea gapseq reacción/EC → Rhea → ChEBI y compara con nuestras brechas.

No convierte una coincidencia en cierre: solo dice qué brecha de metabolito
está asociada a una reacción candidata de gapseq.
"""
from __future__ import annotations

import argparse
import csv
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]


def read(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", errors="replace", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _rhea_id(value: str) -> str:
    v = (value or "").strip()
    if v.startswith("RHEA:"):
        v = v.split(":", 1)[1]
    return v if v.isdigit() else ""


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--genome", required=True)
    ap.add_argument("--gap-table", type=Path,
                    default=ROOT / "data/metabolism/gap_interpretation.tsv")
    ap.add_argument("--gapseq-reactions", type=Path, required=True)
    ap.add_argument("--out", type=Path, default=None)
    args = ap.parse_args()
    # EC → Rhea
    ec2rhea = defaultdict(set)
    for r in read(ROOT / "data/metabolism/rhea2ec.tsv"):
        ec = (r.get("ID") or "").strip()
        rid = _rhea_id(r.get("RHEA_ID", ""))
        if ec and rid:
            ec2rhea[ec].add(rid)
    # Rhea → ChEBI
    rhea2chebi = defaultdict(set)
    for r in read(ROOT / "data/metabolism/tsv/rhea_participants.tsv"):
        rid = _rhea_id(r.get("RHEA_ID", ""))
        ch = (r.get("CHEBI_ID") or "").strip()
        if rid and ch:
            rhea2chebi[rid].add(ch)
    # nuestras brechas
    gaps = [r for r in read(args.gap_table) if r.get("genome") == args.genome]
    by_chebi = defaultdict(list)
    for r in gaps:
        if r.get("chebi"):
            by_chebi[r["chebi"]].append(r)
    rows = []
    for r in read(args.gapseq_reactions):
        if r.get("status") not in {"good_blast", ""}:
            continue
        ec = (r.get("ec") or "").strip()
        rids = ec2rhea.get(ec, set())
        chebis = set()
        for rid in rids:
            chebis |= rhea2chebi.get(rid, set())
        hits = []
        for ch in chebis:
            hits.extend(by_chebi.get(ch, []))
        for g in hits or [{}]:
            rows.append({
                "genome": args.genome,
                "gapseq_pathway": r.get("pathway", ""),
                "gapseq_reaction": r.get("rxn", ""),
                "gapseq_ec": ec,
                "gapseq_gene": r.get("qseqid", ""),
                "gapseq_pident": r.get("pident", ""),
                "gapseq_evalue": r.get("evalue", ""),
                "rhea": ";".join(sorted(rids)[:5]),
                "chebi": ";".join(sorted(chebis)[:5]),
                "our_gap": g.get("gap", ""),
                "our_status": g.get("status", ""),
                "match": "yes" if g.get("gap") else "no",
            })
    cols = ["genome", "gapseq_pathway", "gapseq_reaction", "gapseq_ec",
            "gapseq_gene", "gapseq_pident", "gapseq_evalue", "rhea", "chebi",
            "our_gap", "our_status", "match"]
    out = args.out or ROOT / "data" / "regulation" / args.genome / "gapseq_gap_matches.tsv"
    out.parent.mkdir(parents=True, exist_ok=True)
    with out.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t")
        w.writeheader(); w.writerows(rows)
    n = sum(1 for r in rows if r["match"] == "yes")
    print(f"{args.genome}: {n} reaction-gap matches, {len(rows)} rows -> {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
