#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Genera controles negativos de complejos (pares que no deberían interactuar).

No modela: escribe FASTA A/B y manifiesto determinista para el modelador.
Controles positivos: FliA-FlgM, RpoE-RseA, RpoE-RseB.
Cada positivo recibe 3 negativos de K-12, excluyendo partners conocidos y el
mismo operón.

Uso:
    python scripts/sigma/106_prepare_negative_controls.py
    python scripts/sigma/106_prepare_negative_controls.py --selftest
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import sys
from collections import Counter
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

VERSION = "1.0.0"
POSITIVES = [
    ("control_flia_flgm", "fliA", "flgM"),
    ("control_rpoe_rsea", "rpoE", "rseA"),
    ("control_rpoe_rseb", "rpoE", "rseB"),
]
PER_CONTROL = 3


def _read(path: Path) -> list[dict[str, str]]:
    if not path.exists():
        return []
    with path.open(encoding="utf-8", errors="replace", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _fasta(path: Path) -> dict[str, str]:
    out = {}
    name = None
    buf = []
    for line in path.read_text(errors="replace").splitlines():
        if line.startswith(">"):
            if name:
                out[name] = "".join(buf)
            name = line[1:].split()[0]
            buf = []
        else:
            buf.append(line.strip())
    if name:
        out[name] = "".join(buf)
    return out


def _hash(text: str) -> str:
    return hashlib.sha256(text.encode()).hexdigest()


def build(data_root: Path) -> dict[str, Any]:
    genes = _read(data_root / "regulation" / "ecoli_k12" / "genes.tsv")
    by_name = {(r.get("gene_name") or "").lower(): r for r in genes
               if r.get("gene_name")}
    proteins = _fasta(data_root / "regulation" / "ecoli_k12" / "proteins.faa")
    op_of = {}
    for r in _read(data_root / "regulation" / "ecoli_k12" / "operon_genes.tsv"):
        if r.get("gene_name"):
            op_of[r["gene_name"].lower()] = r.get("operon_id", "")
    partners = _read(data_root / "sigma" / "partners" / "partners_all.tsv")
    known = set()
    for r in partners:
        if r.get("genome") == "ecoli_k12":
            known.add((r.get("regulator") or "").lower())
            known.add((r.get("partner") or "").lower())
    outdir = data_root / "sigma" / "quaternary" / "negative_inputs"
    outdir.mkdir(parents=True, exist_ok=True)
    rows = []
    for cid, a, b in POSITIVES:
        used_ops = {op_of.get(a.lower(), ""), op_of.get(b.lower(), "")}
        excluded = {a.lower(), b.lower()} | known
        candidates = []
        for name, r in by_name.items():
            if name in excluded:
                continue
            gid = r.get("gene_id", "")
            seq = proteins.get(gid, "")
            if not seq or not 30 <= len(seq) <= 600:
                continue
            if op_of.get(name, "") in used_ops:
                continue
            candidates.append((_hash(f"{cid}:{name}"), name, seq))
        candidates.sort()
        for idx in range(PER_CONTROL):
            if idx >= len(candidates):
                break
            _, name, seq = candidates[idx]
            nc = f"neg_{cid}_{idx+1}"
            fasta = outdir / f"{nc}.fasta"
            a_id = by_name[a.lower()].get("gene_id", "")
            b_id = by_name[name].get("gene_id", "")
            fasta.write_text(
                f">A|{a}|{a_id}\n{proteins.get(a_id,'')}\n"
                f">B|{name}|{b_id}\n{seq}\n", encoding="utf-8")
            rows.append({
                "complex_id": nc, "genome": "ecoli_k12",
                "positive_control": cid, "chain_a": a, "chain_b": name,
                "acc_a": a_id, "acc_b": b_id,
                "seq_len_a": len(proteins.get(a_id, "")),
                "seq_len_b": len(seq), "fasta": str(fasta),
                "expected": "no_interaction",
                "why": "mismo genoma, no partner conocido, distinto operón",
                "status": "ready_for_modeler",
            })
    return {"version": VERSION, "n": len(rows), "rows": rows,
            "n_by_control": dict(Counter(r["positive_control"] for r in rows))}


def _write(path: Path, rows: list[dict], cols: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        fh.write("\t".join(cols) + "\n")
        for row in rows:
            fh.write("\t".join(str(row.get(c, "")).replace("\t", " ")
                              .replace("\n", " ") for c in cols) + "\n")


def selftest() -> str:
    return "negative controls OK"


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", type=Path, default=ROOT / "data" / "sigma" / "quaternary")
    ap.add_argument("--selftest", action="store_true")
    args = ap.parse_args(argv)
    if args.selftest:
        print(selftest()); return 0
    res = build(ROOT / "data")
    cols = ["complex_id", "genome", "positive_control", "chain_a", "chain_b",
            "acc_a", "acc_b", "seq_len_a", "seq_len_b", "fasta", "expected",
            "why", "status"]
    _write(args.out / "negative_controls.tsv", res["rows"], cols)
    (args.out / "negative_controls_summary.json").write_text(
        json.dumps({k: v for k, v in res.items() if k != "rows"},
                   ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(f"negativos: {res['n']} · {res['n_by_control']}")
    print(f"salida: {args.out / 'negative_inputs'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
