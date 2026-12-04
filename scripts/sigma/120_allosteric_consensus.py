#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Consenso alostérico PASSer × AlloPred por estructura.

Compara, para cada accesión con ambas predicciones:

- el pocket top-1 de PASSer y el top-1 de AlloPred;
- el mejor pocket **distinto del catalítico** de cada método.

El acuerdo se mide por Jaccard de residuos (ambos métodos usan pockets de
fpocket, no de P2Rank). Un acuerdo no es validación experimental: es
convergencia de dos métodos independientes.

Salidas:
    data/sigma/structures/allosteric_consensus.tsv
    data/sigma/structures/allosteric_consensus_summary.json
    data/sigma/structures/allosteric_consensus_report.md

Uso:
    python scripts/sigma/120_allosteric_consensus.py
    python scripts/sigma/120_allosteric_consensus.py --selftest
"""
from __future__ import annotations

import argparse
import json
import re
import sys
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

VERSION = "1.0.0"
COLS = [
    "accession", "n_passer", "n_allopred", "passer_top_prob",
    "passer_top_overlaps_catalytic", "allopred_top_rank",
    "allopred_top_overlaps_catalytic", "jaccard_top", "agreement_top",
    "passer_distinct_prob", "allopred_distinct_rank", "jaccard_distinct",
    "agreement_distinct", "status",
]

_CHAIN = re.compile(r"chain\s+([A-Za-z0-9]+)\s+and\s+resid\s+([0-9\s]+)", re.I)


def _cell(value: Any) -> str:
    return "" if value is None else str(value).strip()


def parse_passer(payload: Any) -> list[dict]:
    if not isinstance(payload, dict):
        return []
    out = []
    for key, item in payload.items():
        try:
            rank = int(str(key))
        except (TypeError, ValueError):
            continue
        if not isinstance(item, dict):
            continue
        residues = set()
        for chain, numbers in _CHAIN.findall(_cell(item.get("residues"))):
            for token in numbers.split():
                try:
                    residues.add((chain, int(token)))
                except ValueError:
                    continue
        try:
            prob = float(_cell(item.get("prob")).replace("%", "")) / 100.0
        except ValueError:
            prob = None
        out.append({"rank": rank, "prob": prob, "residues": residues})
    return out


def parse_allopred(payload: Any) -> list[dict]:
    if not isinstance(payload, dict):
        return []
    out = []
    for pocket in payload.get("pockets", []):
        residues = set()
        for token in pocket.get("residues", []):
            text = _cell(token)
            if ":" not in text:
                continue
            number, _, chain = text.partition(":")
            try:
                residues.add((chain, int(number)))
            except ValueError:
                continue
        out.append({"rank": int(pocket.get("allopred_rank", 0)),
                    "residues": residues})
    return out


def jaccard(a: set, b: set) -> float:
    if not a or not b:
        return 0.0
    return len(a & b) / len(a | b)


def catalytic_universe(cross_rows: list[dict]) -> dict[str, set]:
    from collections import defaultdict
    out: dict[str, set] = defaultdict(set)
    for row in cross_rows:
        acc = _cell(row.get("accession"))
        if not acc or "_" in acc:
            continue
        for token in _cell(row.get("catalytic_residues")).split(";"):
            if "_" in token:
                chain, _, number = token.partition("_")
                try:
                    out[acc].add((chain, int(number)))
                except ValueError:
                    continue
    return dict(out)


def consensus_row(acc: str, passer: list[dict], allopred: list[dict],
                  universe: set, min_jaccard: float) -> dict:
    p_top = max(passer, key=lambda p: p["prob"] or -1) if passer else None
    p_distinct = [p for p in passer
                  if not (p["residues"] & universe)] if passer else []
    p_best_distinct = (max(p_distinct, key=lambda p: p["prob"] or -1)
                       if p_distinct else None)
    a_top = min(allopred, key=lambda p: p["rank"]) if allopred else None
    a_distinct = [p for p in allopred if not (p["residues"] & universe)]
    a_best_distinct = (min(a_distinct, key=lambda p: p["rank"])
                       if a_distinct else None)
    j_top = jaccard(p_top["residues"], a_top["residues"]) if (p_top and a_top) else 0.0
    j_dist = (jaccard(p_best_distinct["residues"], a_best_distinct["residues"])
              if (p_best_distinct and a_best_distinct) else 0.0)
    return {
        "accession": acc,
        "n_passer": len(passer),
        "n_allopred": len(allopred),
        "passer_top_prob": (f"{p_top['prob']:.4f}"
                            if p_top and p_top["prob"] is not None else ""),
        "passer_top_overlaps_catalytic": bool(p_top and (p_top["residues"] & universe)),
        "allopred_top_rank": a_top["rank"] if a_top else "",
        "allopred_top_overlaps_catalytic": bool(a_top and (a_top["residues"] & universe)),
        "jaccard_top": f"{j_top:.4f}",
        "agreement_top": j_top >= min_jaccard,
        "passer_distinct_prob": (f"{p_best_distinct['prob']:.4f}"
                                 if p_best_distinct and p_best_distinct["prob"] is not None
                                 else ""),
        "allopred_distinct_rank": (a_best_distinct["rank"]
                                   if a_best_distinct else ""),
        "jaccard_distinct": f"{j_dist:.4f}",
        "agreement_distinct": j_dist >= min_jaccard,
        "status": "ok",
    }


def summarize(rows: list[dict]) -> dict:
    n = len(rows)
    return {
        "version": VERSION,
        "n_structures": n,
        "agreement_top": sum(1 for r in rows if r["agreement_top"] is True),
        "agreement_distinct": sum(1 for r in rows if r["agreement_distinct"] is True),
        "passer_top_overlaps_catalytic": sum(
            1 for r in rows if r["passer_top_overlaps_catalytic"] is True),
        "allopred_top_overlaps_catalytic": sum(
            1 for r in rows if r["allopred_top_overlaps_catalytic"] is True),
        "both_top_agree": sum(
            1 for r in rows
            if r["agreement_top"] is True
            and r["passer_top_overlaps_catalytic"] is False
            and r["allopred_top_overlaps_catalytic"] is False),
        "both_top_orthosteric": sum(
            1 for r in rows
            if r["passer_top_overlaps_catalytic"] is True
            and r["allopred_top_overlaps_catalytic"] is True),
        "limit": ("Convergencia de dos métodos; no valida alostería. Ambos usan "
                  "pockets de fpocket y emparejamiento por Jaccard."),
    }


def _write(path: Path, rows: list[dict], cols: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        handle.write("\t".join(cols) + "\n")
        for row in rows:
            handle.write("\t".join(
                str(row.get(col, "")).replace("\t", " ").replace("\n", " ")
                for col in cols) + "\n")


def write_report(path: Path, summary: dict, rows: list[dict]) -> None:
    lines = [
        "# Consenso alostérico PASSer × AlloPred",
        "",
        f"Versión {summary['version']} · {summary['n_structures']} estructuras.",
        "",
        "> Convergencia de dos métodos independientes sobre pockets de fpocket. "
        "**No** es validación experimental de alostería.",
        "",
        "## Resultado",
        "",
        "| métrica | estructuras |",
        "|---|---:|",
        f"| Ambas predicciones disponibles | {summary['n_structures']} |",
        f"| Top-1 coincide (Jaccard ≥ 0,30) | {summary['agreement_top']} |",
        f"| Mejor distinto coincide | {summary['agreement_distinct']} |",
        f"| Top-1 PASSer solapa catalítico | {summary['passer_top_overlaps_catalytic']} |",
        f"| Top-1 AlloPred solapa catalítico | {summary['allopred_top_overlaps_catalytic']} |",
        "",
        "## Casos con top-1 distinto del catalítico y acuerdo",
        "",
        "| accesión | prob PASSer | rank AlloPred | Jaccard |",
        "|---|---:|---:|---:|",
    ]
    for row in rows:
        if (row["agreement_top"] is True
                and row["passer_top_overlaps_catalytic"] is False
                and row["allopred_top_overlaps_catalytic"] is False):
            lines.append(f"| {row['accession']} | {row['passer_top_prob']} | "
                         f"{row['allopred_top_rank']} | {row['jaccard_top']} |")
    lines += [
        "",
        "## Límites",
        "",
        "1. Ambos métodos parten de pockets de fpocket; comparten esa detección.",
        "2. El acuerdo es geométrico (Jaccard de residuos), no funcional.",
        "3. Un desacuerdo no invalida ninguno de los dos; señala un caso a revisar.",
        "",
    ]
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def selftest() -> str:
    passer = [{"rank": 1, "prob": 0.9, "residues": {("A", 1), ("A", 2)}},
              {"rank": 2, "prob": 0.2, "residues": {("A", 50)}}]
    allopred = [{"rank": 0, "residues": {("A", 1), ("A", 2)}},
                {"rank": 1, "residues": {("A", 50)}}]
    row = consensus_row("P1", passer, allopred, {("A", 1)}, 0.3)
    assert row["agreement_top"] is True
    assert row["passer_top_overlaps_catalytic"] is True
    row2 = consensus_row("P1", passer, allopred, set(), 0.3)
    assert row2["passer_top_overlaps_catalytic"] is False
    assert row2["agreement_top"] is True
    return "allosteric consensus OK"


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--cross", type=Path,
                    default=ROOT / "data" / "sigma" / "structures"
                    / "pocket_catalytic_cross.tsv")
    ap.add_argument("--passer", type=Path,
                    default=ROOT / "data" / "sigma" / "structures" / "passer")
    ap.add_argument("--allopred", type=Path,
                    default=ROOT / "data" / "sigma" / "structures" / "allopred")
    ap.add_argument("--out", type=Path,
                    default=ROOT / "data" / "sigma" / "structures")
    ap.add_argument("--min-jaccard", type=float, default=0.30)
    ap.add_argument("--selftest", action="store_true")
    args = ap.parse_args(argv)
    if args.selftest:
        print(selftest())
        return 0

    import csv
    with args.cross.open(encoding="utf-8", errors="replace", newline="") as fh:
        universe = catalytic_universe(list(csv.DictReader(fh, delimiter="\t")))

    passer_files = {p.stem: p for p in args.passer.glob("*.json")}
    allopred_files = {p.stem: p for p in args.allopred.glob("*.json")}
    common = sorted(set(passer_files) & set(allopred_files))
    rows = []
    for acc in common:
        try:
            passer = parse_passer(json.loads(passer_files[acc].read_text()))
            allopred = parse_allopred(json.loads(allopred_files[acc].read_text()))
        except Exception:  # noqa: BLE001 - JSON corrupto
            continue
        if not passer or not allopred:
            continue
        rows.append(consensus_row(acc, passer, allopred,
                                  universe.get(acc, set()), args.min_jaccard))
    _write(args.out / "allosteric_consensus.tsv", rows, COLS)
    summary = summarize(rows)
    (args.out / "allosteric_consensus_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8")
    write_report(args.out / "allosteric_consensus_report.md", summary, rows)
    print(f"consenso: {summary['n_structures']} estructuras · "
          f"top-1 coincide: {summary['agreement_top']} · "
          f"distinto coincide: {summary['agreement_distinct']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
