#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Anota sigma con especie, fuentes y evidencia, sin inventar referencias.

- especie: data/taxonomy/full/<genome>.json
- inventario: data/sigma/<genome>/sigma_factors.tsv
- estructura/pocket: sigma_structure_manifest.tsv + sigma_protein_evidence.tsv
- HMMER: sigma_hmmer_domains.tsv
- literatura: referencia de FAMILIA, no de gen individual.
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
COLS = ["genome", "species", "gene_id", "gene_name", "sigma_type",
        "sigma_class", "countable", "status", "confidence", "evidence",
        "detected_by", "source_status", "source_confidence",
        "source_evidence", "accession", "has_structure", "n_pockets",
        "best_pocket_rank", "best_pocket_score", "best_local_plddt",
        "hmmer_domains", "inventory_source", "species_source",
        "structure_source", "pocket_source", "hmmer_source",
        "literature_source", "literature_reference", "reference_scope",
        "missing_reason"]
LIT = {
    "sigma70": ("literatura/literatura_sigma_biologia.md",
                "Murakami 2013; Feklistov & Darst 2011"),
    "sigma54": ("literatura/literatura_sigma_contexto.md",
                "Yang et al. 2015"),
    "sigmaE": ("literatura/literatura_sigma_biologia.md",
               "Paget 2015"),
    "sigmaB": ("literatura/literatura_sigma_biologia.md",
               "Paget 2015"),
    "sigmaH": ("literatura/literatura_sigma_biologia.md",
               "Paget 2015"),
    "sigmaK": ("literatura/literatura_sigma_biologia.md",
               "Paget 2015"),
    "sigmaF": ("literatura/literatura_sigma_biologia.md",
               "Paget 2015"),
    "sigma28": ("literatura/literatura_sigma_biologia.md",
                "Paget 2015"),
    "sigma32": ("literatura/literatura_sigma_biologia.md",
                "Paget 2015"),
    "sigma38": ("literatura/literatura_sigma_biologia.md",
                "Paget 2015"),
    "sigma_unresolved": ("docs/SIGMA_EVIDENCE.md",
                         "sin referencia específica; familia no resuelta"),
}


def read(path: Path) -> list[dict[str, str]]:
    if not path.exists():
        return []
    with path.open(encoding="utf-8", errors="replace", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def species(genome: str) -> tuple[str, str]:
    curated = {"ecoli_k12": "Escherichia coli K-12",
               "subtilis": "Bacillus subtilis"}
    if genome in curated:
        return curated[genome], "curated:genome_label"
    p = ROOT / "data" / "taxonomy" / "full" / f"{genome}.json"
    if not p.exists():
        return "not_available", "not_available"
    try:
        d = json.loads(p.read_text())
        return d.get("species") or d.get("species_ncbi") or "not_available", str(p.relative_to(ROOT))
    except Exception:
        return "not_available", str(p.relative_to(ROOT))


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--selftest", action="store_true")
    args = ap.parse_args(argv)
    if args.selftest:
        assert "sigma70" in LIT
        return 0
    manifest = {(r["genome"], r["gene_id"]): r
                for r in read(BASE / "sigma_structure_manifest.tsv")}
    evidence = {(r["genome"], r["gene_id"]): r
                for r in read(BASE / "sigma_protein_evidence.tsv")}
    domains = defaultdict(set)
    for d in read(BASE / "sigma_hmmer_domains.tsv"):
        if d.get("domain") and d["domain"] != "no_hit":
            domains[d.get("accession", "")].add(d["domain"])
    rows = []
    for f in sorted((ROOT / "data" / "sigma").glob("*/sigma_factors.tsv")):
        g = f.parent.name
        if g == "ecoli_k12_test":
            continue
        sp, spsrc = species(g)
        for s in read(f):
            key = (g, s.get("gene_id", ""))
            m = manifest.get(key, {})
            e = evidence.get(key, {})
            typ = s.get("sigma_type", "")
            lit, ref = LIT.get(typ, ("not_available", "not_available"))
            missing = []
            if sp == "not_available": missing.append("no_species")
            if not m.get("pdb_status") == "ok": missing.append("no_structure")
            if int(e.get("n_pockets") or 0) == 0: missing.append("no_pocket")
            acc = s.get("accession", "") or m.get("accession", "")
            if not domains.get(acc): missing.append("no_hmmer_hit")
            rows.append({
                **{k: s.get(k, "") for k in
                   ("genome", "gene_id", "gene_name", "sigma_type",
                    "sigma_class", "countable", "status", "confidence",
                    "evidence", "detected_by", "source_status",
                    "source_confidence", "source_evidence")},
                "species": sp,
                "accession": acc,
                "has_structure": e.get("has_structure", "no"),
                "n_pockets": e.get("n_pockets", ""),
                "best_pocket_rank": e.get("best_pocket_rank", ""),
                "best_pocket_score": e.get("best_pocket_score", ""),
                "best_local_plddt": e.get("best_local_plddt", ""),
                "hmmer_domains": ",".join(sorted(domains.get(acc, []))) or "no_hit",
                "inventory_source": str(f.relative_to(ROOT)),
                "species_source": spsrc,
                "structure_source": (str(Path(m.get("structure_path")).relative_to(ROOT))
                                      if m.get("structure_path") else "not_available"),
                "pocket_source": "data/sigma/structures/sigma_pockets_enriched.tsv",
                "hmmer_source": "data/sigma/structures/sigma_hmmer_domains.tsv",
                "literature_source": lit, "literature_reference": ref,
                "reference_scope": "family-level" if typ != "sigma_unresolved" else "none",
                "missing_reason": ";".join(missing) or "none",
            })
    with (BASE / "sigma_annotations.tsv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=COLS, delimiter="\t")
        w.writeheader(); w.writerows(rows)
    summary = {"n": len(rows),
               "species": len({r["species"] for r in rows}),
               "with_structure": sum(1 for r in rows if r["has_structure"] == "yes"),
               "with_pocket": sum(1 for r in rows if int(r["n_pockets"] or 0) > 0),
               "with_hmmer": sum(1 for r in rows if r["hmmer_domains"] != "no_hit"),
               "with_species": sum(1 for r in rows if r["species"] != "not_available")}
    (BASE / "sigma_annotations_summary.json").write_text(
        json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(summary, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
