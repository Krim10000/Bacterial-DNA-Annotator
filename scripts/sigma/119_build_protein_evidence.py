#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Construye features por proteína para el super anotador.

No incluye GO/EC/ortología ni etiquetas. Solo evidencia estructural y
contexto; los campos faltantes van con missing_reason.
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
VERSION = "1.0.0"
PROT_COLS = ["accession", "genome", "protein_id", "description", "tier",
             "origin", "plddt", "ptm", "length", "has_structure",
             "n_pockets", "best_pocket_rank", "best_pocket_score",
             "best_pocket_probability", "best_pocket_local_plddt",
             "best_pocket_local_class", "ligand_template",
             "ligand_review_class", "foldseek_top",
             "uniprot_feature_types", "evidence_status", "missing_reason",
             "evidence_version"]
SIG_COLS = ["genome", "gene_id", "gene_name", "sigma_type", "countable",
            "accession", "has_structure", "n_pockets", "best_pocket_rank",
            "best_pocket_score", "best_local_plddt", "best_local_class",
            "hmmer_domains", "evidence_status", "missing_reason",
            "evidence_version"]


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


def prot_evidence() -> tuple[list[dict], dict[str, Any]]:
    cat = read(BASE / "kaggler_catalog.tsv")
    pockets = read(BASE / "pocket_candidates_enriched.tsv")
    review = {r["accession"]: r.get("review_class", "not_available")
              for r in read(BASE / "ligand_pocket_review.tsv")}
    by = defaultdict(list)
    for p in pockets:
        by[p["accession"]].append(p)
    rows = []
    for c in cat:
        ps = by.get(c["accession"], [])
        best = max(ps, key=lambda r: float(r.get("score") or 0)) if ps else {}
        lig = next((p["ligand"] for p in ps
                    if p.get("ligand") not in ("", "not_available")), "not_available")
        fs = next((p["foldseek_top"] for p in ps
                   if p.get("foldseek_top") not in ("", "not_available")),
                  "not_available")
        uni = next((p["uniprot_feature_types"] for p in ps
                    if p.get("uniprot_feature_types") not in ("", "not_available")),
                   "not_available")
        missing = []
        if not ps:
            missing.append("no_pocket")
        if lig == "not_available":
            missing.append("no_ligand")
        if fs == "not_available":
            missing.append("no_foldseek")
        rows.append({
            **{k: c.get(k, "") for k in
               ("accession", "genome", "protein_id", "description", "tier",
                "origin", "plddt", "ptm", "length")},
            "has_structure": "yes",
            "n_pockets": len(ps),
            "best_pocket_rank": best.get("pocket_rank", ""),
            "best_pocket_score": best.get("score", ""),
            "best_pocket_probability": best.get("probability", ""),
            "best_pocket_local_plddt": best.get("local_plddt_mean", ""),
            "best_pocket_local_class": best.get("local_class", ""),
            "ligand_template": lig,
            "ligand_review_class": review.get(c["accession"], "not_available"),
            "foldseek_top": fs,
            "uniprot_feature_types": uni,
            "evidence_status": "structure_plus_pocket" if ps else "structure_only",
            "missing_reason": ";".join(missing) or "none",
            "evidence_version": VERSION,
        })
    summary = {"n": len(rows), "with_pockets": sum(1 for r in rows if r["n_pockets"]),
               "with_ligand": sum(1 for r in rows if r["ligand_template"] != "not_available")}
    return rows, summary


def sigma_evidence() -> tuple[list[dict], dict[str, Any]]:
    manifest = read(BASE / "sigma_structure_manifest.tsv")
    pockets = read(BASE / "sigma_pockets_enriched.tsv")
    domains = read(BASE / "sigma_hmmer_domains.tsv")
    byp = defaultdict(list)
    for p in pockets:
        byp[(p["genome"], p["gene_id"])].append(p)
    byd = defaultdict(set)
    for d in domains:
        if d.get("domain") and d["domain"] != "no_hit":
            byd[(d["genome"], d["gene_id"])].add(d["domain"])
    rows = []
    for m in manifest:
        key = (m["genome"], m["gene_id"])
        ps = byp.get(key, [])
        best = max(ps, key=lambda r: float(r.get("score") or 0)) if ps else {}
        missing = []
        if m.get("pdb_status") != "ok":
            missing.append("no_structure")
        if not ps:
            missing.append("no_pocket")
        if not byd.get(key):
            missing.append("no_hmmer_hit")
        rows.append({
            **{k: m.get(k, "") for k in
               ("genome", "gene_id", "gene_name", "sigma_type", "countable",
                "accession")},
            "has_structure": "yes" if m.get("pdb_status") == "ok" else "no",
            "n_pockets": len(ps),
            "best_pocket_rank": best.get("pocket_rank", ""),
            "best_pocket_score": best.get("score", ""),
            "best_local_plddt": best.get("local_plddt_mean", ""),
            "best_local_class": best.get("local_class", ""),
            "hmmer_domains": ",".join(sorted(byd.get(key, []))) or "no_hit",
            "evidence_status": "sigma_structure_pocket" if ps else (
                "sigma_structure_only" if m.get("pdb_status") == "ok"
                else "no_structure"),
            "missing_reason": ";".join(missing) or "none",
            "evidence_version": VERSION,
        })
    summary = {"n": len(rows), "with_pockets": sum(1 for r in rows if r["n_pockets"]),
               "with_structure": sum(1 for r in rows if r["has_structure"] == "yes")}
    return rows, summary


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--selftest", action="store_true")
    args = ap.parse_args(argv)
    if args.selftest:
        assert VERSION
        return 0
    prows, psum = prot_evidence()
    srows, ssum = sigma_evidence()
    write(BASE / "protein_evidence.tsv", prows, PROT_COLS)
    write(BASE / "sigma_protein_evidence.tsv", srows, SIG_COLS)
    summary = {"version": VERSION, "protein": psum, "sigma": ssum}
    (BASE / "protein_evidence_summary.json").write_text(
        json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(summary, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
