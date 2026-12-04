#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Enriquece el catálogo Kaggler con ligandos/pockets/sitios y extrae tier A/B.

Reutiliza `structure_store.StructureStore`. No inventa función: solo cruza
evidencia existente (AlphaFill, P2Rank, UniProt features).

Uso:
    python scripts/sigma/100_enrich_structures.py
    python scripts/sigma/100_enrich_structures.py --extract-tier A
    python scripts/sigma/100_enrich_structures.py --selftest
"""
from __future__ import annotations

import argparse
import csv
import json
import sys
from collections import Counter
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from scripts.sigma.structure_store import StructureStore  # noqa: E402

VERSION = "1.0.0"
COLS = ["accession", "tier", "plddt", "ptm", "length", "genome",
        "protein_id", "block", "pdb_member", "afdb_exists",
        "alpha_fill_ligands", "p2rank_pockets", "foldseek_top",
        "enzymm_templates", "uniprot_feature_count", "uniprot_feature_types",
        "has_ligands", "has_pockets", "has_sites", "status"]


def enrich(store: StructureStore, limit: int = 0) -> list[dict[str, Any]]:
    accs = sorted(store._by_acc)
    if limit:
        accs = accs[:limit]
    rows = []
    for acc in accs:
        f = store.features(acc)
        rows.append({
            "accession": acc,
            "tier": f.get("tier", ""),
            "plddt": f.get("plddt", ""),
            "ptm": f.get("ptm", ""),
            "length": f.get("length", ""),
            "genome": f.get("genome", ""),
            "protein_id": f.get("protein_id", ""),
            "block": f.get("block", ""),
            "pdb_member": f.get("pdb_member", ""),
            "afdb_exists": f.get("afdb_exists", ""),
            "alpha_fill_ligands": f.get("alpha_fill_ligands", ""),
            "p2rank_pockets": f.get("p2rank_pockets", ""),
            "foldseek_top": f.get("foldseek_top", ""),
            "enzymm_templates": f.get("enzymm_templates", ""),
            "uniprot_feature_count": f.get("uniprot_feature_count", 0),
            "uniprot_feature_types": f.get("uniprot_feature_types", ""),
            "has_ligands": "yes" if f.get("alpha_fill_ligands") else "no",
            "has_pockets": "yes" if f.get("p2rank_pockets") else "no",
            "has_sites": "yes" if f.get("uniprot_feature_count") else "no",
            "status": "structure_feature_candidate",
        })
    return rows


def _write(path: Path, rows: list[dict], cols: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        fh.write("\t".join(cols) + "\n")
        for row in rows:
            fh.write("\t".join(str(row.get(c, "")).replace("\t", " ")
                              .replace("\n", " ") for c in cols) + "\n")


def _report(rows: list[dict[str, Any]]) -> str:
    n = len(rows)
    tier = Counter(r["tier"] for r in rows)
    lines = ["# Estructuras enriquecidas", "",
             f"Total: {n} · tier A {tier.get('A',0)} · B {tier.get('B',0)} · "
             f"C {tier.get('C',0)}", "",
             "| feature | n |", "|---|---:|",
             f"| Con ligando AlphaFill | {sum(1 for r in rows if r['has_ligands']=='yes')} |",
             f"| Con pockets P2Rank | {sum(1 for r in rows if r['has_pockets']=='yes')} |",
             f"| Con sitios UniProt | {sum(1 for r in rows if r['has_sites']=='yes')} |",
             "", "## Límites", "",
             "Ligando/pocket no equivalen a función confirmada.",
             "UniProt features solo cubre una minoría.",
             "Tier C no sirve para residuos catalíticos.", ""]
    return "\n".join(lines)


def selftest() -> str:
    s = StructureStore()
    assert len(s) > 0
    acc = sorted(s._by_acc)[0]
    assert s.read_pdb(acc)
    return "structure enrich OK"


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", type=Path, default=ROOT / "data" / "sigma" / "structures")
    ap.add_argument("--extract-tier", choices=["A", "B", "AB"], default="")
    ap.add_argument("--limit", type=int, default=0)
    ap.add_argument("--selftest", action="store_true")
    args = ap.parse_args(argv)
    if args.selftest:
        print(selftest()); return 0
    store = StructureStore()
    rows = enrich(store, args.limit)
    _write(args.out / "structure_features.tsv", rows, COLS)
    (args.out / "structure_features_summary.json").write_text(
        json.dumps({"version": VERSION, "n": len(rows),
                    "tiers": dict(Counter(r["tier"] for r in rows)),
                    "ligands": sum(1 for r in rows if r["has_ligands"] == "yes"),
                    "pockets": sum(1 for r in rows if r["has_pockets"] == "yes"),
                    "sites": sum(1 for r in rows if r["has_sites"] == "yes")},
                   ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    (args.out / "structure_features_report.md").write_text(_report(rows), encoding="utf-8")
    if args.extract_tier:
        want = {"A": {"A"}, "B": {"B"}, "AB": {"A", "B"}}[args.extract_tier]
        n = 0
        for acc in store._by_acc:
            if store.tier(acc) in want and store.extract(acc):
                n += 1
        print(f"extraídas: {n} PDB")
    print(f"estructuras enriquecidas: {len(rows)}")
    print(f"salida: {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
