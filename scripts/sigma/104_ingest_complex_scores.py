#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Ingiere scores de complejos (AlphaFold-Multimer/Boltz/ColabFold) sin GPU.

Busca JSON recursivamente y extrae ipTM, pTM y PAE medio. Es tolerante a
formatos: claves `iptm`, `ipTM`, `iptm+ptm`, `ptm`, `pae`, `pae_matrix`,
`predicted_aligned_error`.

Uso:
    python scripts/sigma/104_ingest_complex_scores.py --input out/
    python scripts/sigma/104_ingest_complex_scores.py --selftest
"""
from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

VERSION = "1.0.0"
COLS = ["complex_id", "file", "model", "iptm", "ptm", "mean_pae",
        "n_pae", "status"]


def _num(v: Any) -> float | None:
    try:
        return float(v)
    except (TypeError, ValueError):
        return None


def _mean_pae(v: Any) -> tuple[float | None, int]:
    if isinstance(v, list):
        vals = []
        for row in v:
            if isinstance(row, list):
                for x in row:
                    x = _num(x)
                    if x is not None:
                        vals.append(x)
            else:
                x = _num(row)
                if x is not None:
                    vals.append(x)
        if vals:
            return round(sum(vals) / len(vals), 3), len(vals)
    return None, 0


def parse_obj(obj: Any) -> list[dict[str, Any]]:
    out = []
    if not isinstance(obj, dict):
        return out
    # AlphaFold ranking_debug: {"iptm+ptm": {"model_1": 0.8, ...}}
    for key in ("iptm+ptm", "iptm", "ipTM", "iptm_ptm"):
        if key in obj and isinstance(obj[key], dict):
            for model, val in obj[key].items():
                n = _num(val)
                if n is not None:
                    out.append({"model": model, "iptm": n, "ptm": None,
                                "mean_pae": None, "n_pae": 0})
    iptm = next((_num(obj[k]) for k in ("iptm", "ipTM", "iptm_ptm")
                 if k in obj), None)
    ptm = next((_num(obj[k]) for k in ("ptm", "pTM") if k in obj), None)
    pae = next((obj[k] for k in ("pae", "pae_matrix",
                                 "predicted_aligned_error") if k in obj), None)
    mean, n = _mean_pae(pae)
    if iptm is not None or ptm is not None or mean is not None:
        out.append({"model": str(obj.get("model", "")),
                    "iptm": iptm, "ptm": ptm, "mean_pae": mean, "n_pae": n})
    return out


def walk(path: Path) -> list[dict[str, Any]]:
    files = [path] if path.is_file() else sorted(path.rglob("*.json"))
    rows = []
    for p in files:
        try:
            obj = json.loads(p.read_text(encoding="utf-8", errors="replace"))
        except (OSError, ValueError):
            continue
        got = parse_obj(obj)
        if not got:
            continue
        cid = p.parent.name if p.parent != path else p.stem
        for r in got:
            rows.append({"complex_id": cid, "file": str(p),
                         "model": r.get("model", ""),
                         "iptm": r.get("iptm"), "ptm": r.get("ptm"),
                         "mean_pae": r.get("mean_pae"),
                         "n_pae": r.get("n_pae", 0),
                         "status": "score_ingested"})
    return rows


def _write(path: Path, rows: list[dict], cols: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        fh.write("\t".join(cols) + "\n")
        for row in rows:
            fh.write("\t".join(str(row.get(c, "")).replace("\t", " ")
                              .replace("\n", " ") for c in cols) + "\n")


def selftest() -> str:
    o = {"iptm": 0.72, "ptm": 0.8, "pae": [[1, 2], [3, 4]]}
    r = parse_obj(o)
    assert r and r[-1]["iptm"] == 0.72
    assert r[-1]["mean_pae"] == 2.5
    return "complex scores OK"


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--input", type=Path, required=False)
    ap.add_argument("--out", type=Path, default=ROOT / "data" / "sigma" / "quaternary")
    ap.add_argument("--selftest", action="store_true")
    args = ap.parse_args(argv)
    if args.selftest:
        print(selftest()); return 0
    if not args.input:
        ap.error("indica --input o --selftest")
    rows = walk(args.input)
    _write(args.out / "complex_scores.tsv", rows, COLS)
    print(f"scores: {len(rows)} · salida: {args.out / 'complex_scores.tsv'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
