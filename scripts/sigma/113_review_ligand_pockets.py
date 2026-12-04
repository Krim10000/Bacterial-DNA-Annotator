#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Revisión CPU de pockets con ligando/template (sin asignar función).

Agrupa por accesión, elige el mejor pocket por score y clasifica la evidencia:
cofactor, sustrato-like, solo iones/aditivos o descartar por pLDDT local.
"""
from __future__ import annotations

import argparse
import csv
import json
import re
import sys
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

VERSION = "1.0.0"
COFACTORS = {"FMN", "FAD", "NAD", "NAI", "NAP", "NDP", "GDP", "GTP", "ATP",
             "ADP", "AMP", "HEM", "PLP", "SAM", "SAH", "TPP", "COA", "ACP"}
SUBSTRATES = {"PUT", "SFG", "TAR", "OXL", "PYR", "MLA", "PAE", "POA", "BLA",
              "HBA", "HQE", "NCA", "ETF"}
IONS = {"CA", "MG", "ZN", "NI", "NA", "K", "CO", "MN", "CU", "FE", "CL",
        "CD", "HG", "SR", "BA", "CS", "RB", "LI", "AL"}
ADDITIVES = {"PEO", "GOL", "EDO", "PEG", "SO4", "PO4", "NO3", "ACT", "DMS",
             "MPD", "TRS", "CIT", "FMT", "ACE", "MES", "EPE"}
COLS = ["accession", "tier", "genome", "protein_id", "description",
        "n_ligand_pockets", "best_rank", "best_score", "local_class",
        "local_plddt_mean", "ligand", "review_class", "reason"]


def tokens(value: str) -> list[tuple[str, str]]:
    return re.findall(r"([A-Z0-9]{2,3})\(([A-Z0-9]{4})\)", str(value or ""))


def classify_ligands(value: str) -> tuple[str, str]:
    codes = [c for c, _ in tokens(value)]
    if not codes:
        return "sin_ligando", "sin código"
    cof = sorted({c for c in codes if c in COFACTORS})
    sub = sorted({c for c in codes if c in SUBSTRATES})
    ions = sorted({c for c in codes if c in IONS})
    add = sorted({c for c in codes if c in ADDITIVES})
    if cof:
        return "prioritario_cofactor", "cofactor: " + ",".join(cof)
    if sub:
        return "candidato_sustrato", "sustrato-like: " + ",".join(sub)
    if ions or add:
        return "solo_iones_aditivos", "iones/aditivos: " + ",".join(ions + add)
    return "revisar", "códigos no clasificados"


def build(rows: list[dict[str, str]],
          catalog: dict[str, dict[str, str]] | None = None) -> list[dict[str, str]]:
    by = defaultdict(list)
    for r in rows:
        if r.get("ligand") not in ("", "not_available", None):
            by[r["accession"]].append(r)
    out = []
    for acc, group in sorted(by.items()):
        best = max(group, key=lambda r: float(r.get("score") or 0))
        cls, reason = classify_ligands(best.get("ligand", ""))
        local = best.get("local_class", "")
        if local == "low":
            cls, reason = "descartar_plddt_bajo", "pLDDT local <0.70; " + reason
        meta = (catalog or {}).get(acc, {})
        out.append({
            "accession": acc, "tier": best.get("tier", ""),
            "genome": best.get("genome", ""),
            "protein_id": best.get("protein_id", ""),
            "description": meta.get("description") or best.get("description", ""),
            "n_ligand_pockets": len(group),
            "best_rank": best.get("pocket_rank", ""),
            "best_score": best.get("score", ""),
            "local_class": local,
            "local_plddt_mean": best.get("local_plddt_mean", ""),
            "ligand": best.get("ligand", ""),
            "review_class": cls, "reason": reason,
        })
    return out


def _write(path: Path, rows: list[dict], cols: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        fh.write("\t".join(cols) + "\n")
        for row in rows:
            fh.write("\t".join(str(row.get(c, "")).replace("\t", " ")
                              .replace("\n", " ") for c in cols) + "\n")


def selftest() -> str:
    assert classify_ligands("FMN(2R6V);MG(1VL8)")[0] == "prioritario_cofactor"
    assert classify_ligands("PUT(4UOX);TAR(5UC7)")[0] == "candidato_sustrato"
    assert classify_ligands("MG(1VL8);CA(4GKB)")[0] == "solo_iones_aditivos"
    return "ligand review OK"


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--input", type=Path,
                    default=ROOT / "data" / "sigma" / "structures"
                    / "pocket_candidates_enriched.tsv")
    ap.add_argument("--out", type=Path,
                    default=ROOT / "data" / "sigma" / "structures")
    ap.add_argument("--catalog", type=Path,
                    default=ROOT / "data" / "sigma" / "structures"
                    / "kaggler_catalog.tsv")
    ap.add_argument("--selftest", action="store_true")
    args = ap.parse_args(argv)
    if args.selftest:
        print(selftest()); return 0
    with args.input.open(encoding="utf-8", errors="replace", newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    catalog = {}
    if args.catalog.exists():
        with args.catalog.open(encoding="utf-8", errors="replace",
                               newline="") as fh:
            catalog = {r.get("accession", ""): r
                       for r in csv.DictReader(fh, delimiter="\t")}
    out = build(rows, catalog)
    _write(args.out / "ligand_pocket_review.tsv", out, COLS)
    summary = {"version": VERSION, "n_proteins": len(out),
               "n_pockets": sum(1 for r in rows if r.get("ligand")
                                not in ("", "not_available")),
               "classes": {c: sum(1 for r in out if r["review_class"] == c)
                           for c in sorted({r["review_class"] for r in out})}}
    (args.out / "ligand_pocket_review_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(f"proteínas: {len(out)} · clases: {summary['classes']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
