#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Calcula pLDDT local de cada pocket P2Rank desde el B-factor del PDB.

No depende de terminar todos los P2Rank: procesa los pockets ya existentes y
se puede rerun cuando lleguen nuevos. No asigna función.

Uso:
    python scripts/sigma/108_local_plddt.py
    python scripts/sigma/108_local_plddt.py --pockets RUTA --limit 100
    python scripts/sigma/108_local_plddt.py --selftest
"""
from __future__ import annotations

import argparse
import csv
import json
import sys
from collections import defaultdict
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from scripts.sigma.structure_store import StructureStore  # noqa: E402

VERSION = "1.0.0"
COLS = ["accession", "tier", "pocket_rank", "score", "n_residues",
        "n_found", "local_plddt_mean", "local_plddt_min", "local_plddt_max",
        "local_class", "status"]


def _read(path: Path) -> list[dict[str, str]]:
    if not path.exists():
        return []
    with path.open(encoding="utf-8", errors="replace", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def parse_ca_bfactors(pdb_text: str) -> dict[tuple[str, int], float]:
    """``{(chain, resi): B-factor}`` usando CA (o primer átomo)."""
    out: dict[tuple[str, int], float] = {}
    for line in pdb_text.splitlines():
        if not line.startswith(("ATOM  ", "HETATM")):
            continue
        try:
            atom = line[12:16].strip()
            chain = line[21].strip()
            resi = int(line[22:26])
            b = float(line[60:66])
        except (ValueError, IndexError):
            continue
        if atom == "CA" or (chain, resi) not in out:
            out[(chain, resi)] = b
    return out


def _items(value: str) -> list[tuple[str, int]]:
    out = []
    for item in str(value or "").replace(",", " ").split():
        chain, _, resi = item.rpartition("_")
        try:
            out.append((chain, int(resi)))
        except ValueError:
            continue
    return out


def classify(values: list[float]) -> str:
    """Clasifica pLDDT; acepta escala 0-1 (ESMFold) o 0-100."""
    if not values:
        return "not_available"
    m = sum(values) / len(values)
    if m <= 1.5:
        m *= 100.0
    if m >= 80:
        return "high"
    if m >= 70:
        return "medium"
    return "low"


def build(pockets: Path, limit: int = 0) -> dict[str, Any]:
    store = StructureStore()
    rows = _read(pockets)
    if limit:
        rows = rows[:limit]
    by_acc: dict[str, list[dict[str, str]]] = defaultdict(list)
    for r in rows:
        by_acc[r.get("accession", "")].append(r)
    out = []
    for acc, group in sorted(by_acc.items()):
        pdb = store.read_pdb(acc)
        bf = parse_ca_bfactors(pdb) if pdb else {}
        for r in group:
            items = _items(r.get("residue_ids", ""))
            vals = [bf[k] for k in items if k in bf]
            out.append({
                "accession": acc,
                "tier": r.get("tier", ""),
                "pocket_rank": r.get("pocket_rank", ""),
                "score": r.get("score", ""),
                "n_residues": len(items),
                "n_found": len(vals),
                "local_plddt_mean": round(sum(vals) / len(vals), 2) if vals else "",
                "local_plddt_min": round(min(vals), 2) if vals else "",
                "local_plddt_max": round(max(vals), 2) if vals else "",
                "local_class": classify(vals),
                "status": "local_plddt_ok" if vals else "no_atoms",
            })
    return {"version": VERSION, "n_pockets": len(out),
            "n_structures": len(by_acc), "rows": out,
            "classes": {k: sum(1 for r in out if r["local_class"] == k)
                        for k in ("high", "medium", "low", "not_available")}}


def _write(path: Path, rows: list[dict], cols: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        fh.write("\t".join(cols) + "\n")
        for row in rows:
            fh.write("\t".join(str(row.get(c, "")).replace("\t", " ")
                              .replace("\n", " ") for c in cols) + "\n")


def selftest() -> str:
    pdb = ("ATOM      1  CA  ALA A   1      0.000   0.000   0.000  1.00 85.00\n"
           "ATOM      2  CA  GLY A   2      1.000   0.000   0.000  1.00 75.00\n")
    bf = parse_ca_bfactors(pdb)
    assert bf[("A", 1)] == 85.0 and bf[("A", 2)] == 75.0
    assert classify([0.85, 0.65]) == "medium"
    return "local pLDDT OK"


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--pockets", type=Path,
                    default=ROOT / "data" / "sigma" / "structures"
                    / "p2rank_tier_all" / "pockets.tsv")
    ap.add_argument("--out", type=Path,
                    default=ROOT / "data" / "sigma" / "structures")
    ap.add_argument("--limit", type=int, default=0)
    ap.add_argument("--selftest", action="store_true")
    args = ap.parse_args(argv)
    if args.selftest:
        print(selftest()); return 0
    res = build(args.pockets, args.limit)
    _write(args.out / "pocket_local_plddt.tsv", res["rows"], COLS)
    (args.out / "pocket_local_plddt_summary.json").write_text(
        json.dumps({k: v for k, v in res.items() if k != "rows"},
                   ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(f"pockets: {res['n_pockets']} · estructuras: {res['n_structures']} · "
          f"clases: {res['classes']}")
    print(f"salida: {args.out / 'pocket_local_plddt.tsv'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
