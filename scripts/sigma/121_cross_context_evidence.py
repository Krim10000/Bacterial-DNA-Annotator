#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Cruza evidencia estructural + contexto genómico.

Proteínas: protein_evidence × protein_context_evidence.
Sigma: sigma_protein_evidence × sigma_context_evidence.

No asigna función. Reporta cuántos tienen pocket+contexto, pocket solo,
contexto solo o nada.
"""
from __future__ import annotations

import argparse
import csv
import json
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "data" / "sigma" / "structures"
PROT_COLS = ["genome", "protein_id", "accession", "tier", "plddt", "ptm",
             "n_pockets", "best_pocket_rank", "best_pocket_score",
             "best_pocket_local_class", "ligand_template",
             "ligand_review_class", "operon_id", "operon_size",
             "neighbor_left", "neighbor_right", "sigma_promoters",
             "partner_count", "partner_kinds", "cross_status",
             "missing_reason"]
SIG_COLS = ["genome", "gene_id", "gene_name", "sigma_type", "countable",
            "accession", "n_pockets", "best_pocket_rank", "best_pocket_score",
            "best_local_class", "hmmer_domains", "operon_id", "operon_size",
            "neighbor_left", "neighbor_right", "promoter_sigma",
            "partner_count", "partner_kinds", "cross_status",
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
        w.writeheader(); w.writerows(rows)


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--selftest", action="store_true")
    args = ap.parse_args(argv)
    if args.selftest:
        assert "cross_status" in PROT_COLS
        return 0
    pe = {(r["genome"], r["protein_id"]): r
          for r in read(BASE / "protein_evidence.tsv")}
    pc = {(r["genome"], r["protein_id"]): r
          for r in read(BASE / "protein_context_evidence.tsv")}
    se = {(r["genome"], r["gene_id"]): r
          for r in read(BASE / "sigma_protein_evidence.tsv")}
    sc = {(r["genome"], r["gene_id"]): r
          for r in read(BASE / "sigma_context_evidence.tsv")}
    pout, sout = [], []
    for key, e in pe.items():
        c = pc.get(key, {})
        np = int(e.get("n_pockets") or 0)
        has_context = bool(c.get("operon_id"))
        if np and has_context:
            status = "pocket_context"
        elif np:
            status = "pocket_only"
        elif has_context:
            status = "context_only"
        else:
            status = "no_data"
        pout.append({
            **{k: e.get(k, "") for k in
               ("genome", "protein_id", "accession", "tier", "plddt", "ptm",
                "n_pockets", "best_pocket_rank", "best_pocket_score",
                "best_pocket_local_class", "ligand_template",
                "ligand_review_class")},
            **{k: c.get(k, "") for k in
               ("operon_id", "operon_size", "neighbor_left", "neighbor_right",
                "sigma_promoters", "partner_count", "partner_kinds")},
            "cross_status": status,
            "missing_reason": ";".join(x for x in
                                       (e.get("missing_reason", ""),
                                        c.get("missing_reason", "")) if x and x != "none") or "none",
        })
    for key, e in se.items():
        c = sc.get(key, {})
        np = int(e.get("n_pockets") or 0)
        has_context = bool(c.get("operon_id"))
        if np and has_context:
            status = "pocket_context"
        elif np:
            status = "pocket_only"
        elif has_context:
            status = "context_only"
        else:
            status = "no_data"
        sout.append({
            **{k: e.get(k, "") for k in
               ("genome", "gene_id", "gene_name", "sigma_type", "countable",
                "accession", "n_pockets", "best_pocket_rank",
                "best_pocket_score", "best_local_class", "hmmer_domains")},
            **{k: c.get(k, "") for k in
               ("operon_id", "operon_size", "neighbor_left", "neighbor_right",
                "promoter_sigma", "partner_count", "partner_kinds")},
            "cross_status": status,
            "missing_reason": ";".join(x for x in
                                       (e.get("missing_reason", ""),
                                        c.get("missing_reason", "")) if x and x != "none") or "none",
        })
    write(BASE / "protein_context_cross.tsv", pout, PROT_COLS)
    write(BASE / "sigma_context_cross.tsv", sout, SIG_COLS)
    pcount = Counter(r["cross_status"] for r in pout)
    scount = Counter(r["cross_status"] for r in sout)
    sig_with_partner = sum(1 for r in sout
                           if int(r.get("partner_count") or 0) > 0)
    summary = {
        "protein": {"n": len(pout), "status": dict(pcount),
                    "tiers": dict(Counter(r["tier"] for r in pout
                                          if r["cross_status"] == "pocket_context"))},
        "sigma": {"n": len(sout), "status": dict(scount),
                  "countable": dict(Counter(r["countable"] for r in sout
                                            if r["cross_status"] == "pocket_context")),
                  "with_partner": sig_with_partner},
    }
    (BASE / "context_cross_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8")
    print(json.dumps(summary, ensure_ascii=False, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
