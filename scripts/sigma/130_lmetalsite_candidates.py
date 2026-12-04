#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Cruza los candidatos LMetalSite con catálisis y alostería.

Entrada:
    data/sigma/structures/pocket_lmetalsite.tsv
    data/sigma/structures/pocket_multievidence.tsv

Salida:
    data/sigma/structures/lmetalsite_candidates.tsv
    data/sigma/structures/lmetalsite_candidates_summary.json
    docs/POCKET_LMETALSITE_CANDIDATES.md

Un candidato es un pocket con ``has_lmetalsite_site=True``. La categoría indica
si además tiene evidencia catalítica y/o alostérica. **No** es una confirmación:
LMetalSite es evidencia débil y el cruce solo prioriza revisión.

Uso:
    python scripts/sigma/130_lmetalsite_candidates.py
    python scripts/sigma/130_lmetalsite_candidates.py --selftest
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
VERSION = "lmetalsite_candidates_v1_2026-11-27"
COLS = [
    "accession", "tier", "pocket_rank", "pocket_type", "catalytic_overlap",
    "catalytic_ecs", "n_pocket_residues", "n_lmetalsite_residues",
    "lmetalsite_metals", "lmetalsite_max_prob", "biometall_site",
    "passer_prior", "allopred_prior", "allosteric_consensus", "pocket_class",
    "primary_class", "evidence_tier", "candidate_category", "candidate_priority",
]


def _cell(value: Any) -> str:
    return "" if value is None else str(value).strip()


def _norm_rank(value: Any) -> str:
    try:
        return str(int(float(str(value).strip())))
    except (TypeError, ValueError):
        return _cell(value)


def _num(value: Any) -> float:
    try:
        return float(str(value).strip())
    except (TypeError, ValueError):
        return 0.0


def _yes(value: Any) -> bool:
    return _cell(value).lower() in ("true", "1", "yes")


def classify(row: dict) -> tuple[str, str]:
    """Devuelve ``(categoria, prioridad)``."""
    catalytic = _num(row.get("catalytic_overlap")) > 0
    pocket_class = _cell(row.get("pocket_class"))
    allosteric = (
        any(part.startswith("allosteric") for part in pocket_class.split(";"))
        or _cell(row.get("passer_prior")) == "high"
        or _cell(row.get("allopred_prior")) == "high")
    parts = []
    if catalytic:
        parts.append("catalitico")
    if allosteric:
        parts.append("alosterico")
    category = "+".join(parts) if parts else "solo_metal"
    prob = _num(row.get("lmetalsite_max_prob"))
    n_res = int(_num(row.get("n_lmetalsite_residues")))
    if prob >= 0.90 and n_res >= 2 and (catalytic or allosteric):
        priority = "high"
    elif catalytic or allosteric or prob >= 0.90:
        priority = "medium"
    else:
        priority = "low"
    return category, priority


def load(path: Path) -> list[dict]:
    with path.open(encoding="utf-8", errors="replace", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def build(lmetalsite: list[dict], multievidence: list[dict]) -> tuple[list[dict], dict]:
    mv = {(r["accession"], _norm_rank(r["pocket_rank"])): r
          for r in multievidence}
    rows = []
    for lm in lmetalsite:
        if not _yes(lm.get("has_lmetalsite_site")):
            continue
        key = (lm["accession"], _norm_rank(lm["pocket_rank"]))
        other = mv.get(key, {})
        merged = {
            "accession": lm["accession"],
            "tier": _cell(lm.get("tier")),
            "pocket_rank": key[1],
            "pocket_type": _cell(lm.get("pocket_type")),
            "catalytic_overlap": _cell(lm.get("catalytic_overlap")),
            "catalytic_ecs": _cell(other.get("catalytic_ecs")),
            "n_pocket_residues": _cell(lm.get("n_pocket_residues")),
            "n_lmetalsite_residues": _cell(lm.get("n_lmetalsite_residues")),
            "lmetalsite_metals": _cell(lm.get("lmetalsite_metals")),
            "lmetalsite_max_prob": _cell(lm.get("lmetalsite_max_prob")),
            "biometall_site": _cell(other.get("biometall_site")),
            "passer_prior": _cell(other.get("passer_prior")),
            "allopred_prior": _cell(other.get("allopred_prior")),
            "allosteric_consensus": _cell(other.get("allosteric_consensus")),
            "pocket_class": _cell(other.get("pocket_class")),
            "primary_class": _cell(other.get("primary_class")),
            "evidence_tier": _cell(other.get("evidence_tier")),
        }
        category, priority = classify(merged)
        merged["candidate_category"] = category
        merged["candidate_priority"] = priority
        rows.append(merged)

    order = {"high": 0, "medium": 1, "low": 2}
    rows.sort(key=lambda r: (order.get(r["candidate_priority"], 9),
                             -_num(r["lmetalsite_max_prob"]),
                             -int(_num(r["n_lmetalsite_residues"]))))
    summary = {
        "version": VERSION,
        "n_candidates": len(rows),
        "by_category": dict(Counter(r["candidate_category"] for r in rows)),
        "by_priority": dict(Counter(r["candidate_priority"] for r in rows)),
        "by_tier": dict(Counter(r["evidence_tier"] for r in rows)),
        "n_high_catalytic": sum(
            1 for r in rows if r["candidate_priority"] == "high"
            and "catalitico" in r["candidate_category"]),
        "n_high_allosteric": sum(
            1 for r in rows if r["candidate_priority"] == "high"
            and "alosterico" in r["candidate_category"]),
        "top": [
            {k: r[k] for k in ("accession", "pocket_rank", "lmetalsite_metals",
                               "lmetalsite_max_prob", "catalytic_overlap",
                               "candidate_category", "evidence_tier")}
            for r in rows[:20]
        ],
        "limit": ("LMetalSite es evidencia débil; el cruce prioriza revisión y "
                  "no confirma unión metálica."),
    }
    return rows, summary


def write_report(path: Path, summary: dict, rows: list[dict]) -> None:
    lines = [
        "# Candidatos LMetalSite cruzados con catálisis y alostería",
        "",
        f"Versión {summary['version']} · {summary['n_candidates']} pockets.",
        "",
        "> LMetalSite es **evidencia débil**. Este cruce prioriza revisión; no "
        "confirma unión de metales ni función.",
        "",
        "## Categorías",
        "",
        "| categoría | pockets |",
        "|---|---:|",
    ]
    for cat, count in sorted(summary["by_category"].items(),
                             key=lambda kv: -kv[1]):
        lines.append(f"| `{cat}` | {count} |")
    lines += [
        "",
        "## Prioridad",
        "",
        "| prioridad | pockets |",
        "|---|---:|",
    ]
    for priority in ("high", "medium", "low"):
        lines.append(f"| {priority} | {summary['by_priority'].get(priority, 0)} |")
    lines += [
        "",
        "## Top 20",
        "",
        "| accesión | pocket | metales | prob | catálisis | categoría | tier |",
        "|---|---:|---|---:|---:|---|---|",
    ]
    for row in rows[:20]:
        lines.append(
            f"| {row['accession']} | {row['pocket_rank']} | "
            f"{row['lmetalsite_metals']} | {row['lmetalsite_max_prob']} | "
            f"{row['catalytic_overlap']} | {row['candidate_category']} | "
            f"{row['evidence_tier']} |")
    lines += [
        "",
        "## Reglas",
        "",
        "- `high`: prob ≥ 0,90, ≥2 residuos predichos y además catálisis o "
        "alostería.",
        "- `medium`: catálisis/alostería o prob ≥ 0,90.",
        "- `low`: solo metal predicho, sin otra evidencia.",
        "",
        "## Límites",
        "",
        "1. Los 288 pockets son predicción de secuencia, no sitios confirmados.",
        "2. El metal curado solo existe en 1 pocket (`P77539`), fuera de este set.",
        "3. La categoría alostérica incluye `allosteric_candidate` (un solo método); "
        "no equivale a consenso.",
        "",
    ]
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def _write(path: Path, rows: list[dict], cols: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        fh.write("\t".join(cols) + "\n")
        for row in rows:
            fh.write("\t".join(
                str(row.get(c, "")).replace("\t", " ").replace("\n", " ")
                for c in cols) + "\n")


def selftest() -> str:
    lm = [
        {"accession": "P1", "tier": "A", "pocket_rank": "1",
         "pocket_type": "catalytic", "catalytic_overlap": "3",
         "n_pocket_residues": "20", "n_lmetalsite_residues": "3",
         "lmetalsite_metals": "ZN", "lmetalsite_max_prob": "0.95",
         "has_lmetalsite_site": "True"},
        {"accession": "P2", "tier": "A", "pocket_rank": "1",
         "pocket_type": "unknown", "catalytic_overlap": "0",
         "n_pocket_residues": "10", "n_lmetalsite_residues": "1",
         "lmetalsite_metals": "ZN", "lmetalsite_max_prob": "0.4",
         "has_lmetalsite_site": "True"},
    ]
    mv = [
        {"accession": "P1", "pocket_rank": "1", "pocket_class": "catalytic",
         "passer_prior": "low", "allopred_prior": "none",
         "allosteric_consensus": "", "biometall_site": "False",
         "evidence_tier": "A", "catalytic_ecs": "1.1.1.1",
         "primary_class": "catalytic"},
        {"accession": "P2", "pocket_rank": "1", "pocket_class": "unknown",
         "passer_prior": "", "allopred_prior": "", "allosteric_consensus": "",
         "biometall_site": "False", "evidence_tier": "C",
         "catalytic_ecs": "", "primary_class": "unknown"},
    ]
    rows, summary = build(lm, mv)
    assert len(rows) == 2
    assert rows[0]["accession"] == "P1"
    assert rows[0]["candidate_category"] == "catalitico"
    assert rows[0]["candidate_priority"] == "high"
    assert rows[1]["candidate_priority"] == "low"
    assert summary["by_priority"]["high"] == 1
    return "lmetalsite candidates OK"


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--lmetalsite", type=Path,
                    default=ROOT / "data" / "sigma" / "structures"
                    / "pocket_lmetalsite.tsv")
    ap.add_argument("--multievidence", type=Path,
                    default=ROOT / "data" / "sigma" / "structures"
                    / "pocket_multievidence.tsv")
    ap.add_argument("--out", type=Path,
                    default=ROOT / "data" / "sigma" / "structures")
    ap.add_argument("--docs", type=Path, default=ROOT / "docs")
    ap.add_argument("--selftest", action="store_true")
    args = ap.parse_args(argv)
    if args.selftest:
        print(selftest())
        return 0
    lm = load(args.lmetalsite)
    mv = load(args.multievidence)
    rows, summary = build(lm, mv)
    _write(args.out / "lmetalsite_candidates.tsv", rows, COLS)
    (args.out / "lmetalsite_candidates_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8")
    write_report(args.docs / "POCKET_LMETALSITE_CANDIDATES.md", summary, rows)
    print(f"candidatos {summary['n_candidates']} · "
          f"high {summary['by_priority'].get('high', 0)} · "
          f"categorías {summary['by_category']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
