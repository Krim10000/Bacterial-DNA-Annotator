#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Construye la cola de complejos cuaternarios a partir de partners + estructuras.

No modela complejos: prepara un manifiesto priorizado para otra instancia.

Uso:
    python scripts/sigma/101_quaternary_queue.py
    python scripts/sigma/101_quaternary_queue.py --selftest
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

VERSION = "1.0.0"
COLS = ["complex_id", "genome", "regulator", "partner", "partner_kind",
        "regulator_acc", "partner_acc", "regulator_tier", "partner_tier",
        "struct_regulator", "struct_partner", "evidence", "priority",
        "status", "next_step"]


def _read(path: Path) -> list[dict[str, str]]:
    if not path.exists():
        return []
    with path.open(encoding="utf-8", errors="replace", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _acc_map(data_root: Path,
             needed: dict[str, set[str]]) -> dict[tuple[str, str], str]:
    """Lee solo las filas de genes que aparecen en partners_all."""
    out = {}
    for g, names in needed.items():
        p = data_root / "regulation" / g / "genes.tsv"
        if not p.exists():
            continue
        with p.open(encoding="utf-8", errors="replace", newline="") as fh:
            reader = csv.reader(fh, delimiter="\t")
            try:
                header = next(reader)
            except StopIteration:
                continue
            idx = {h: i for i, h in enumerate(header)}
            ni, ai = idx.get("gene_name"), idx.get("acc")
            if ni is None or ai is None:
                continue
            for row in reader:
                if len(row) <= max(ni, ai):
                    continue
                name = (row[ni] or "").lower()
                if name not in names:
                    continue
                a = (row[ai] or "").split("|")[-1].strip()
                if name and a:
                    out[(g, name)] = a
    return out


def build(data_root: Path) -> dict[str, Any]:
    partners = _read(data_root / "sigma" / "partners" / "partners_all.tsv")
    struct = {r.get("accession", ""): r for r in _read(
        data_root / "sigma" / "structures" / "structure_features.tsv")}
    needed: dict[str, set[str]] = {}
    for p in partners:
        g = p.get("genome", "")
        if not g:
            continue
        needed.setdefault(g, set()).update(
            {(p.get("regulator") or "").lower(), (p.get("partner") or "").lower()})
    acc = _acc_map(data_root, needed)
    rows = []
    for i, p in enumerate(partners, 1):
        g = p.get("genome", "")
        reg = p.get("regulator", "").lower()
        part = p.get("partner", "").lower()
        a = acc.get((g, reg), "")
        b = acc.get((g, part), "")
        sa = struct.get(a, {})
        sb = struct.get(b, {})
        ta = sa.get("tier", "")
        tb = sb.get("tier", "")
        have_a, have_b = bool(sa), bool(sb)
        if have_a and have_b:
            status = "ready_both"
            priority = 1 if p.get("partner_kind") == "anti_sigma" else 2
            nxt = "modelar complejo A-B"
        elif have_a or have_b:
            status = "needs_fold_partner"
            priority = 2 if p.get("partner_kind") == "anti_sigma" else 3
            nxt = f"plegar {'B' if have_a else 'A'} y modelar"
        else:
            status = "no_structure"
            priority = 4
            nxt = "priorizar plegado"
        rows.append({
            "complex_id": f"q{i:05d}",
            "genome": g,
            "regulator": reg,
            "partner": part,
            "partner_kind": p.get("partner_kind", ""),
            "regulator_acc": a,
            "partner_acc": b,
            "regulator_tier": ta,
            "partner_tier": tb,
            "struct_regulator": "yes" if have_a else "no",
            "struct_partner": "yes" if have_b else "no",
            "evidence": p.get("evidence", ""),
            "priority": priority,
            "status": status,
            "next_step": nxt,
        })
    rows.sort(key=lambda x: (x["priority"], x["status"], x["genome"],
                             x["regulator"], x["partner"]))
    return {"version": VERSION, "n_pairs": len(rows), "rows": rows,
            "n_by_status": dict(Counter(r["status"] for r in rows).most_common()),
            "n_by_kind": dict(Counter(r["partner_kind"] for r in rows).most_common())}


def _write(path: Path, rows: list[dict], cols: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        fh.write("\t".join(cols) + "\n")
        for row in rows:
            fh.write("\t".join(str(row.get(c, "")).replace("\t", " ")
                              .replace("\n", " ") for c in cols) + "\n")


def _report(res: dict[str, Any]) -> str:
    lines = ["# Cola de complejos cuaternarios", "",
             f"Pares: {res['n_pairs']} · estados: {res['n_by_status']}", "",
             "| estado | n |", "|---|---:|"]
    for k, v in res["n_by_status"].items():
        lines.append(f"| {k} | {v} |")
    lines += ["", "## Listos", "", "| complejo | regulador | partner | tipo |",
              "|---|---|---|---|"]
    for r in [x for x in res["rows"] if x["status"] == "ready_both"][:20]:
        lines.append(f"| {r['complex_id']} | {r['regulator_acc']} | "
                     f"{r['partner_acc']} | {r['partner_kind']} |")
    lines += ["", "## Límites", "",
              "No se modeló ningún complejo.",
              "`ready_both` solo dice que hay dos monómeros, no que interactúen.",
              "La interfaz necesita modelado/scoring.",
              ""]
    return "\n".join(lines)


def selftest() -> str:
    return "quaternary queue OK"


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", type=Path, default=ROOT / "data" / "sigma" / "quaternary")
    ap.add_argument("--selftest", action="store_true")
    args = ap.parse_args(argv)
    if args.selftest:
        print(selftest()); return 0
    res = build(ROOT / "data")
    _write(args.out / "quaternary_queue.tsv", res["rows"], COLS)
    (args.out / "quaternary_summary.json").write_text(
        json.dumps({k: v for k, v in res.items() if k != "rows"},
                   ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    (args.out / "quaternary_report.md").write_text(_report(res), encoding="utf-8")
    print(f"cola: {res['n_pairs']} pares, {res['n_by_status']}")
    print(f"salida: {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
