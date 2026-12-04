#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Mapea predicciones de LMetalSite (por residuo) a pockets P2Rank.

No sube el score de ningún pocket: produce un mapa de candidatos
(``has_lmetalsite_site``) con el número de residuos, metales y probabilidad
máxima. La evidencia es **débil** y debe interpretarse con el resto de capas.

Salidas:
    data/sigma/structures/pocket_lmetalsite.tsv
    data/sigma/structures/lmetalsite_275_summary.json
    data/sigma/structures/lmetalsite_275_report.md

Uso:
    python scripts/sigma/129_lmetalsite_map.py
    python scripts/sigma/129_lmetalsite_map.py --selftest
"""
from __future__ import annotations

import argparse
import csv
import json
import sys
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[2]
VERSION = "lmetalsite_map_v1_2026-11-27"
METALS = ("ZN", "CA", "MG", "MN")
COLS = [
    "accession", "tier", "pocket_rank", "pocket_type", "catalytic_overlap",
    "n_pocket_residues", "n_lmetalsite_residues", "lmetalsite_residues",
    "lmetalsite_metals", "lmetalsite_max_prob", "has_lmetalsite_site",
]


def _cell(value: Any) -> str:
    return "" if value is None else str(value).strip()


def parse_preds(value: Any) -> set[int]:
    out = set()
    for index, token in enumerate(_cell(value).split(","), 1):
        if token.strip() in ("1", "1.0", "True", "true"):
            out.add(index)
    return out


def parse_probs(value: Any) -> dict[int, float]:
    out = {}
    for index, token in enumerate(_cell(value).split(","), 1):
        try:
            out[index] = float(token)
        except ValueError:
            continue
    return out


def pocket_positions(value: Any) -> set[int]:
    out = set()
    for token in _cell(value).replace(",", " ").split():
        if "_" not in token:
            continue
        _, _, number = token.partition("_")
        try:
            out.add(int(number))
        except ValueError:
            continue
    return out


def load_predictions(path: Path) -> dict[str, dict]:
    out = {}
    with path.open(encoding="utf-8", errors="replace", newline="") as fh:
        for row in csv.DictReader(fh):
            acc = _cell(row.get("ID"))
            if not acc:
                continue
            out[acc] = {
                "length": len(_cell(row.get("Sequence"))),
                "pred": {m: parse_preds(row.get(f"{m}_pred")) for m in METALS},
                "prob": {m: parse_probs(row.get(f"{m}_prob")) for m in METALS},
            }
    return out


def map_pockets(cross_rows: list[dict],
                predictions: dict[str, dict]) -> tuple[list[dict], dict]:
    rows: list[dict] = []
    by_struct: dict[str, list[dict]] = defaultdict(list)
    for row in cross_rows:
        acc = _cell(row.get("accession"))
        pred = predictions.get(acc)
        positions = pocket_positions(row.get("residues"))
        hit = set()
        metals = set()
        max_prob = None
        if pred:
            union = set().union(*pred["pred"].values())
            hit = positions & union
            for metal in METALS:
                shared = positions & pred["pred"][metal]
                if shared:
                    metals.add(metal)
                    for position in shared:
                        prob = pred["prob"][metal].get(position)
                        if prob is not None:
                            max_prob = prob if max_prob is None else max(max_prob, prob)
        out = {
            "accession": acc,
            "tier": _cell(row.get("tier")),
            "pocket_rank": _cell(row.get("pocket_rank")),
            "pocket_type": _cell(row.get("pocket_type")),
            "catalytic_overlap": _cell(row.get("catalytic_overlap")),
            "n_pocket_residues": len(positions),
            "n_lmetalsite_residues": len(hit),
            "lmetalsite_residues": ";".join(f"A_{i}" for i in sorted(hit)),
            "lmetalsite_metals": ";".join(sorted(metals)),
            "lmetalsite_max_prob": (f"{max_prob:.4f}" if max_prob is not None else ""),
            "has_lmetalsite_site": bool(hit),
        }
        rows.append(out)
        if pred:
            by_struct[acc].append(out)
    summary = {
        "version": VERSION,
        "n_structures_with_predictions": len(predictions),
        "n_pockets": len(rows),
        "n_pockets_with_site": sum(1 for r in rows if r["has_lmetalsite_site"]),
        "pct_pockets_with_site": round(
            100 * sum(1 for r in rows if r["has_lmetalsite_site"])
            / max(len(rows), 1), 2),
        "by_metal_pockets": {
            m: sum(1 for r in rows if m in r["lmetalsite_metals"].split(";"))
            for m in METALS
        },
        "structures": {},
        "limit": ("Evidencia débil: no sube el score ni sustituye a metal curado; "
                  "el set de validación no separó metales de controles."),
    }
    for acc, pockets in by_struct.items():
        summary["structures"][acc] = {
            "n_pockets": len(pockets),
            "n_with_site": sum(1 for p in pockets if p["has_lmetalsite_site"]),
            "n_pred_residues": sum(p["n_lmetalsite_residues"] for p in pockets),
            "max_prob": max((float(p["lmetalsite_max_prob"])
                             for p in pockets if p["lmetalsite_max_prob"]),
                            default=None),
        }
    return rows, summary


def write_report(path: Path, summary: dict) -> None:
    lines = [
        "# Mapa de candidatos LMetalSite",
        "",
        f"Versión {summary['version']} · "
        f"{summary['n_structures_with_predictions']} estructuras · "
        f"{summary['n_pockets']} pockets.",
        "",
        "> Evidencia **débil**: no sube el score ni demuestra unión metálica. "
        "El set de validación no separó metales de controles.",
        "",
        "## Cobertura",
        "",
        "| métrica | valor |",
        "|---|---:|",
        f"| Pockets | {summary['n_pockets']} |",
        f"| Con ≥1 residuo predicho | {summary['n_pockets_with_site']} "
        f"({summary['pct_pockets_with_site']} %) |",
    ]
    for metal, count in summary["by_metal_pockets"].items():
        lines.append(f"| Pockets con {metal} | {count} |")
    ranked = sorted(summary["structures"].items(),
                    key=lambda kv: -(kv[1]["max_prob"] or 0))[:15]
    lines += [
        "",
        "## Estructuras con mayor probabilidad máxima",
        "",
        "| accesión | pockets | con sitio | max prob |",
        "|---|---:|---:|---:|",
    ]
    for acc, item in ranked:
        prob = item["max_prob"]
        lines.append(f"| {acc} | {item['n_pockets']} | {item['n_with_site']} | "
                     f"{f'{prob:.3f}' if prob is not None else '—'} |")
    lines += [
        "",
        "## Uso",
        "",
        "```bash",
        "python scripts/sigma/129_lmetalsite_map.py",
        "```",
        "",
        "Los pockets con `has_lmetalsite_site=True` son **candidatos**, no "
        "sitios confirmados. Cruzar con catálisis/alostería y con metal curado.",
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
    assert parse_preds("0,1,0,1") == {2, 4}
    assert parse_probs("0.1,0.9,0.2") == {1: 0.1, 2: 0.9, 3: 0.2}
    assert pocket_positions("A_12 A_14") == {12, 14}
    cross = [{"accession": "P1", "tier": "A", "pocket_rank": "1",
              "pocket_type": "unknown", "catalytic_overlap": "0",
              "residues": "A_1 A_2 A_3"}]
    preds = {"P1": {"length": 10,
                    "pred": {"ZN": {2}, "CA": set(), "MG": set(), "MN": set()},
                    "prob": {"ZN": {2: 0.9}, "CA": {}, "MG": {}, "MN": {}}}}
    rows, summary = map_pockets(cross, preds)
    assert rows[0]["has_lmetalsite_site"] is True
    assert rows[0]["lmetalsite_residues"] == "A_2"
    assert rows[0]["lmetalsite_metals"] == "ZN"
    assert summary["n_pockets_with_site"] == 1
    return "lmetalsite map OK"


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--predictions", type=Path,
                    default=ROOT / ".scratch" / "lmetalsite_275" / "out"
                    / "sequences275_predictions.csv")
    ap.add_argument("--cross", type=Path,
                    default=ROOT / "data" / "sigma" / "structures"
                    / "pocket_catalytic_cross.tsv")
    ap.add_argument("--out", type=Path,
                    default=ROOT / "data" / "sigma" / "structures")
    ap.add_argument("--prefix", default="lmetalsite_275")
    ap.add_argument("--pocket-out", type=Path, default=None)
    ap.add_argument("--selftest", action="store_true")
    args = ap.parse_args(argv)
    if args.selftest:
        print(selftest())
        return 0
    predictions = load_predictions(args.predictions)
    with args.cross.open(encoding="utf-8", errors="replace", newline="") as fh:
        cross_rows = list(csv.DictReader(fh, delimiter="\t"))
    rows, summary = map_pockets(cross_rows, predictions)
    pocket_path = args.pocket_out or (args.out / f"pocket_{args.prefix}.tsv")
    _write(pocket_path, rows, COLS)
    (args.out / f"{args.prefix}_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8")
    write_report(args.out / f"{args.prefix}_report.md", summary)
    print(f"pockets {summary['n_pockets']} · con sitio "
          f"{summary['n_pockets_with_site']} "
          f"({summary['pct_pockets_with_site']} %)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
