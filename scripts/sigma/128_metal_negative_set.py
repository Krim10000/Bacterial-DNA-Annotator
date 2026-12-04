#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Construye un set negativo de estructuras SIN evidencia de metal.

No es un "no une metales" demostrado: es ausencia de evidencia en las fuentes
disponibles. Tres niveles:

- ``strict``: identidad posicional (UniProt = modelo), sin metal curado, sin
  metal AlphaFill, sin ligando y sin palabra clave de metal.
- ``clean``: sin metal curado, sin metal AlphaFill, sin palabra clave y sin
  ningún ligando (identidad no necesariamente posicional).
- ``broad``: sin metal curado, sin metal AlphaFill y sin palabra clave; puede
  tener otros ligandos.

Salidas:
    data/sigma/structures/metal_negative_set.tsv
    data/sigma/structures/metal_negative_audit.tsv
    data/sigma/structures/metal_negative_summary.json
    docs/POCKET_METAL_NEGATIVE_SET.md

Uso:
    python scripts/sigma/128_metal_negative_set.py
    python scripts/sigma/128_metal_negative_set.py --selftest
"""
from __future__ import annotations

import argparse
import csv
import json
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[2]
VERSION = "metal_negative_v1_2026-11-27"
METALS = {"CA", "MG", "ZN", "FE", "FE2", "MN", "CU", "NI", "CO", "NA", "K",
          "CD", "HG", "SR", "BA", "CS", "RB", "LI", "AL", "MO", "W", "V", "CR"}
KEYWORD = re.compile(
    r"metal|zinc|iron|ferr|manganese|cobalt|nickel|copper|calcium|magnesium|"
    r"metall|ferritin|rubredoxin|ferredoxin|cytochrome|catalase|peroxidase|"
    r"superoxide dismutase|carbonic anhydrase|alkaline phosphatase|"
    r"alcohol dehydrogenase|zinc finger|hemerythrin|hemocyanin|nitrogenase|"
    r"urease|hydrogenase", re.I)
COLS = [
    "accession", "negative_tier", "tier", "genome", "protein_id",
    "description", "identity_class", "curated_join_allowed",
    "has_curated_metal", "has_alphafill_metal", "has_any_ligand",
    "metal_keyword", "reasons",
]


def _cell(value: Any) -> str:
    return "" if value is None else str(value).strip()


def classify_negative(has_curated_metal: bool, has_alphafill_metal: bool,
                      has_any_ligand: bool, metal_keyword: bool,
                      identity_class: str) -> dict:
    """Devuelve ``{tier, reasons}`` o ``{tier: 'excluded'}``."""
    reasons = []
    if has_curated_metal:
        reasons.append("metal curado")
    if has_alphafill_metal:
        reasons.append("metal AlphaFill")
    if metal_keyword:
        reasons.append("palabra clave de metal en la descripción")
    if reasons:
        return {"tier": "excluded", "reasons": "; ".join(reasons)}
    if identity_class == "positional" and not has_any_ligand:
        return {"tier": "strict",
                "reasons": "posicional, sin metal, sin ligando, sin keyword"}
    if not has_any_ligand:
        return {"tier": "clean",
                "reasons": "sin metal, sin ligando, sin keyword"}
    return {"tier": "broad",
            "reasons": "sin metal ni keyword; tiene otros ligandos"}


def build(cross_path: Path, identity_path: Path, reference_path: Path,
          catalog_path: Path) -> tuple[list[dict], list[dict], dict]:
    structures: dict[str, dict] = {}
    with cross_path.open(encoding="utf-8", errors="replace", newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            acc = _cell(row.get("accession"))
            if not acc or "_" in acc:
                continue
            item = structures.setdefault(acc, {
                "tier": _cell(row.get("tier")),
                "genome": _cell(row.get("genome")),
                "protein_id": _cell(row.get("protein_id")),
                "ligands": set(),
            })
            ligand = _cell(row.get("ligand"))
            if ligand and ligand != "not_available":
                item["ligands"].update(
                    x.split("(")[0].strip().upper()
                    for x in ligand.split(";") if x.strip())
    identity = {r["accession"]: r for r in csv.DictReader(
        identity_path.open(encoding="utf-8", errors="replace"), delimiter="\t")}
    curated = {r["accession"] for r in csv.DictReader(
        reference_path.open(encoding="utf-8", errors="replace"), delimiter="\t")}
    catalog = {r["accession"]: r.get("description", "") for r in csv.DictReader(
        catalog_path.open(encoding="utf-8", errors="replace"), delimiter="\t")}

    negatives, audit = [], []
    for acc, item in sorted(structures.items()):
        ident = identity.get(acc, {})
        ligands = item["ligands"]
        has_metal = bool(ligands & METALS)
        has_any = bool(ligands)
        keyword = bool(KEYWORD.search(_cell(catalog.get(acc, ""))))
        verdict = classify_negative(acc in curated, has_metal, has_any,
                                    keyword, _cell(ident.get("identity_class")))
        row = {
            "accession": acc, "negative_tier": verdict["tier"],
            "tier": item["tier"], "genome": item["genome"],
            "protein_id": item["protein_id"],
            "description": _cell(catalog.get(acc, ""))[:160],
            "identity_class": _cell(ident.get("identity_class")),
            "curated_join_allowed": _cell(ident.get("curated_join_allowed")),
            "has_curated_metal": acc in curated,
            "has_alphafill_metal": has_metal,
            "has_any_ligand": has_any, "metal_keyword": keyword,
            "reasons": verdict["reasons"],
        }
        audit.append(row)
        if verdict["tier"] != "excluded":
            negatives.append(row)

    summary = {
        "version": VERSION,
        "n_structures": len(structures),
        "by_negative_tier": dict(Counter(r["negative_tier"] for r in negatives)),
        "excluded": dict(Counter(
            r["reasons"] for r in audit if r["negative_tier"] == "excluded")),
        "n_curated_metal": len(curated),
        "n_alphafill_metal": sum(1 for r in audit if r["has_alphafill_metal"]),
        "n_keyword": sum(1 for r in audit if r["metal_keyword"]),
        "strict_accessions": [r["accession"] for r in negatives
                              if r["negative_tier"] == "strict"],
        "note": ("Ausencia de evidencia, no prueba de no unión. `strict` es el "
                 "único set con identidad posicional."),
    }
    return negatives, audit, summary


def _write(path: Path, rows: list[dict], cols: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        fh.write("\t".join(cols) + "\n")
        for row in rows:
            fh.write("\t".join(
                str(row.get(c, "")).replace("\t", " ").replace("\n", " ")
                for c in cols) + "\n")


def write_report(path: Path, summary: dict) -> None:
    lines = [
        "# Set negativo de metales (ausencia de evidencia)",
        "",
        f"Versión {summary['version']} · {summary['n_structures']} estructuras.",
        "",
        "> **No es un negativo demostrado**: es ausencia de metal curado, de metal "
        "AlphaFill y de palabra clave. `strict` exige además identidad posicional.",
        "",
        "## Tamaños",
        "",
        "| nivel | estructuras |",
        "|---|---:|",
    ]
    for tier in ("strict", "clean", "broad"):
        lines.append(f"| `{tier}` | {summary['by_negative_tier'].get(tier, 0)} |")
    lines += [
        "",
        "## Exclusiones",
        "",
        "| motivo | estructuras |",
        "|---|---:|",
    ]
    for reason, count in summary["excluded"].items():
        lines.append(f"| {reason} | {count} |")
    lines += [
        "",
        "## `strict` (identidad posicional)",
        "",
        "```text",
        " ".join(summary["strict_accessions"]),
        "```",
        "",
        "## Límites",
        "",
        "1. La ausencia de anotación no prueba que la proteína no una metales.",
        "2. El filtro de palabra clave usa la descripción UniProt (que puede ser "
        "un homólogo, no la secuencia modelada).",
        "3. AlphaFill no cubre todas las estructuras; su ausencia no es negativa.",
        "4. `clean` y `broad` no exigen identidad posicional: sirven para "
        "priorizar, no para validar residuo a residuo.",
        "",
    ]
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def selftest() -> str:
    v = classify_negative(False, False, False, False, "positional")
    assert v["tier"] == "strict"
    assert classify_negative(False, False, False, False, "none")["tier"] == "clean"
    assert classify_negative(False, False, True, False, "none")["tier"] == "broad"
    assert classify_negative(True, False, False, False, "none")["tier"] == "excluded"
    assert classify_negative(False, True, False, False, "none")["tier"] == "excluded"
    assert classify_negative(False, False, False, True, "none")["tier"] == "excluded"
    return "metal negative set OK"


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--cross", type=Path,
                    default=ROOT / "data" / "sigma" / "structures"
                    / "pocket_catalytic_cross.tsv")
    ap.add_argument("--identity", type=Path,
                    default=ROOT / "data" / "sigma" / "structures"
                    / "structure_identity.tsv")
    ap.add_argument("--reference", type=Path,
                    default=ROOT / "data" / "sigma" / "structures"
                    / "metal_reference.tsv")
    ap.add_argument("--catalog", type=Path,
                    default=ROOT / "data" / "sigma" / "structures"
                    / "kaggler_catalog.tsv")
    ap.add_argument("--out", type=Path,
                    default=ROOT / "data" / "sigma" / "structures")
    ap.add_argument("--docs", type=Path, default=ROOT / "docs")
    ap.add_argument("--selftest", action="store_true")
    args = ap.parse_args(argv)
    if args.selftest:
        print(selftest())
        return 0
    negatives, audit, summary = build(args.cross, args.identity,
                                      args.reference, args.catalog)
    _write(args.out / "metal_negative_set.tsv", negatives, COLS)
    _write(args.out / "metal_negative_audit.tsv", audit, COLS)
    (args.out / "metal_negative_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8")
    write_report(args.docs / "POCKET_METAL_NEGATIVE_SET.md", summary)
    print(f"strict {summary['by_negative_tier'].get('strict', 0)} · "
          f"clean {summary['by_negative_tier'].get('clean', 0)} · "
          f"broad {summary['by_negative_tier'].get('broad', 0)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
