#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""M20 C-terminal: modelo y escaneo del extremo C de las proteínas.

M20 son carboxipeptidasas: no se modelan con P4–P4′. El modelo usa las
posiciones P2, P1 y P1′ de MEROPS M20 (residuo terminal) y puntúa los últimos
3 residuos de cada proteína. Es un piloto `partial`, no un predictor validado.
"""
from __future__ import annotations

import argparse
import csv
import json
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SITES = ROOT / "data" / "reference" / "merops_m20_cterm.tsv"
MODEL = ROOT / "data" / "reference" / "merops_m20_cterm_model.json"
AA = "ACDEFGHIKLMNPQRSTVWY"
POSITIONS = ("P2", "P1", "P1p")


def build_model(sites: Path) -> dict:
    rows = []
    with sites.open(encoding="utf-8", errors="replace", newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            row = {p: (r.get(p) or "").strip().upper() for p in POSITIONS}
            if row["P1"] and row["P1p"]:
                rows.append(row)
    model = {"positions": {}, "n": len(rows),
             "note": "M20 C-terminal; orientación P1=penúltimo, P1p=terminal"}
    for pos in POSITIONS:
        valid = [r[pos] for r in rows if r[pos]]
        counts = {a: sum(1 for x in valid if x == a) + 0.5 for a in AA}
        total = sum(counts.values())
        model["positions"][pos] = {
            a: round(math.log2((counts[a] / total) / 0.05), 4) for a in AA}
    return model


def score(window: str, model: dict) -> float:
    return sum(model["positions"].get(p, {}).get(a, -4.0)
               for p, a in zip(POSITIONS, window))


def read_fasta(path: Path) -> list[tuple[str, str]]:
    out, name, chunks = [], "", []
    for line in path.read_text(errors="replace").splitlines():
        if line.startswith(">"):
            if name:
                out.append((name, "".join(chunks)))
            name = line[1:].split()[0]; chunks = []
        else:
            chunks.append(line.strip())
    if name:
        out.append((name, "".join(chunks)))
    return out


def scan(proteome: Path, model: dict, top: int) -> list[dict]:
    rows = []
    for pid, seq in read_fasta(proteome):
        if len(seq) < 3:
            continue
        window = seq[-3:]
        rows.append({"protein_id": pid, "length": len(seq),
                     "cterm_window": window,
                     "start": len(seq) - 2,
                     "m20_cterm_score": round(score(window, model), 4)})
    rows.sort(key=lambda r: -r["m20_cterm_score"])
    return rows[:top]


def selftest() -> str:
    model = build_model(SITES)
    assert model["n"] > 10
    assert "P1" in model["positions"]
    return "M20 C-terminal model OK"


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--build-model", action="store_true")
    ap.add_argument("--model", type=Path, default=MODEL)
    ap.add_argument("--proteome", type=Path)
    ap.add_argument("--out", type=Path, default=ROOT / "data/sigma/structures")
    ap.add_argument("--tag", default="m20")
    ap.add_argument("--top", type=int, default=50)
    ap.add_argument("--selftest", action="store_true")
    args = ap.parse_args(argv)
    if args.selftest:
        print(selftest()); return 0
    if args.build_model:
        model = build_model(SITES)
        args.model.write_text(json.dumps(model, ensure_ascii=False, indent=2) + "\n",
                              encoding="utf-8")
        print(f"modelo {model['n']} sitios → {args.model}")
        return 0
    if not args.proteome or not args.model.exists():
        ap.error("--proteome y --model son obligatorios")
    model = json.loads(args.model.read_text(encoding="utf-8"))
    rows = scan(args.proteome, model, args.top)
    args.out.mkdir(parents=True, exist_ok=True)
    path = args.out / f"m20_cterm_scan_{args.tag}.tsv"
    with path.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t")
        w.writeheader(); w.writerows(rows)
    print(f"{len(rows)} candidatos → {path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
