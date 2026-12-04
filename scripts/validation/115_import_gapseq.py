#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Importa tablas de gapseq a evidencia externa canónica.

gapseq `find` produce `*-all-Pathways.tbl` y `*-all-Reactions.tbl`.
No es gold: las filas quedan como `external_candidate`.
"""
from __future__ import annotations

import argparse
import csv
from pathlib import Path


def read(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", errors="replace", newline="") as fh:
        rows = [line for line in fh if not line.startswith("#")]
    return list(csv.DictReader(rows, delimiter="\t"))


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--genome", required=True)
    ap.add_argument("--gapseq-dir", type=Path, required=True)
    ap.add_argument("--out-dir", type=Path, default=None)
    args = ap.parse_args()
    outdir = args.out_dir or Path("data/regulation") / args.genome
    outdir.mkdir(parents=True, exist_ok=True)
    pathways = read(args.gapseq_dir / "proteins-all-Pathways.tbl")
    prows = [{
        "genome": args.genome, "source": "gapseq", "kind": "gap_pathway",
        "pathway_id": r.get("ID", ""), "pathway_name": r.get("Name", ""),
        "prediction": r.get("Prediction", ""),
        "completeness": r.get("Completeness", ""),
        "status": "external_candidate",
        "gapseq_status": r.get("Status", ""),
        "n_reactions": r.get("NrReaction", ""),
        "n_found": r.get("NrReactionFound", ""),
        "reactions_found": r.get("ReactionsFound", ""),
        "key_reactions": r.get("KeyReactions", ""),
    } for r in pathways]
    pout = outdir / "external_gapseq_pathways.tsv"
    with pout.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(prows[0]), delimiter="\t")
        w.writeheader(); w.writerows(prows)
    reactions = read(args.gapseq_dir / "proteins-all-Reactions.tbl")
    rrows = [{
        "genome": args.genome, "source": "gapseq", "kind": "gap_reaction",
        "pathway_id": r.get("pathway", ""), "reaction": r.get("rxn", ""),
        "name": r.get("name", ""), "ec": r.get("ec", ""),
        "gene_id": r.get("qseqid", ""), "pident": r.get("pident", ""),
        "evalue": r.get("evalue", ""), "bitscore": r.get("bitscore", ""),
        "qcovs": r.get("qcovs", ""), "key_reaction": r.get("keyrea", ""),
        "gapseq_status": r.get("status", ""),
        "status": "external_candidate",
        "evidence": "gapseq find -A diamond",
    } for r in reactions]
    rout = outdir / "external_gapseq_reactions.tsv"
    with rout.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rrows[0]), delimiter="\t")
        w.writeheader(); w.writerows(rrows)
    n_true = sum(1 for r in prows if r["prediction"] == "TRUE")
    print(f"{args.genome}: {len(prows)} pathways ({n_true} TRUE), "
          f"{len(rrows)} reaction hits -> {pout.parent}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
