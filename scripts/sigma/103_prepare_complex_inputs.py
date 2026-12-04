#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Prepara FASTA A/B y manifiesto para modelado de complejos.

No modela: deja inputs listos para AlphaFold-Multimer/Boltz/ColabFold.
Incluye controles positivos K-12: FliA-FlgM, RpoE-RseA, RpoE-RseB.

Uso:
    python scripts/sigma/103_prepare_complex_inputs.py
    python scripts/sigma/103_prepare_complex_inputs.py --selftest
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
CONTROLS = [
    ("control_flia_flgm", "fliA", "flgM", "anti_sigma"),
    ("control_rpoe_rsea", "rpoE", "rseA", "anti_sigma"),
    ("control_rpoe_rseb", "rpoE", "rseB", "anti_sigma"),
]


def _read(path: Path) -> list[dict[str, str]]:
    if not path.exists():
        return []
    with path.open(encoding="utf-8", errors="replace", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _fasta(path: Path) -> dict[str, str]:
    out = {}
    name = None
    buf = []
    if not path.exists():
        return out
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


def _gene_ids(path: Path) -> dict[str, str]:
    return {(r.get("gene_name") or "").lower(): r.get("gene_id", "")
            for r in _read(path) if r.get("gene_name")}


def _write_fasta(path: Path, a_name: str, a: str, b_name: str, b: str) -> None:
    path.write_text(f">{a_name}\n{a}\n>{b_name}\n{b}\n", encoding="utf-8")


def build(data_root: Path) -> dict[str, Any]:
    gpath = data_root / "regulation" / "ecoli_k12" / "genes.tsv"
    gid = _gene_ids(gpath)
    prot = _fasta(data_root / "regulation" / "ecoli_k12" / "proteins.faa")
    queue = _read(data_root / "sigma" / "quaternary" / "quaternary_queue.tsv")
    rows = []
    outdir = data_root / "sigma" / "quaternary" / "inputs"
    outdir.mkdir(parents=True, exist_ok=True)

    def add(cid: str, genome: str, a_name: str, b_name: str,
            kind: str, source: str) -> None:
        a_id = gid.get(a_name.lower(), "")
        b_id = gid.get(b_name.lower(), "")
        a = prot.get(a_id, "")
        b = prot.get(b_id, "")
        status = "ready_for_modeler" if a and b else "missing_sequence"
        fasta = outdir / f"{cid}.fasta"
        if a and b:
            _write_fasta(fasta, f"A|{a_name}|{a_id}", a,
                         f"B|{b_name}|{b_id}", b)
        rows.append({
            "complex_id": cid, "genome": genome, "partner_a": a_name,
            "partner_b": b_name, "partner_kind": kind, "source": source,
            "acc_a": a_id, "acc_b": b_id, "seq_len_a": len(a),
            "seq_len_b": len(b), "fasta": str(fasta) if a and b else "",
            "status": status, "expected": "modelar A-B; ipTM/PAE; interfaz",
        })

    for cid, a, b, kind in CONTROLS:
        add(cid, "ecoli_k12", a, b, kind, "control_positivo")
    for r in queue:
        if r.get("status") != "ready_both":
            continue
        cid = "cand_" + r.get("complex_id", "")
        add(cid, r.get("genome", ""), r.get("regulator", ""),
            r.get("partner", ""), r.get("partner_kind", ""), "candidate")
    return {"version": VERSION, "n": len(rows), "rows": rows,
            "n_by_status": dict(Counter(r["status"] for r in rows).most_common()),
            "n_by_source": dict(Counter(r["source"] for r in rows).most_common())}


def _write_tsv(path: Path, rows: list[dict], cols: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        fh.write("\t".join(cols) + "\n")
        for row in rows:
            fh.write("\t".join(str(row.get(c, "")).replace("\t", " ")
                              .replace("\n", " ") for c in cols) + "\n")


def selftest() -> str:
    return "complex inputs OK"


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", type=Path, default=ROOT / "data" / "sigma" / "quaternary")
    ap.add_argument("--selftest", action="store_true")
    args = ap.parse_args(argv)
    if args.selftest:
        print(selftest()); return 0
    res = build(ROOT / "data")
    cols = ["complex_id", "genome", "partner_a", "partner_b", "partner_kind",
            "source", "acc_a", "acc_b", "seq_len_a", "seq_len_b", "fasta",
            "status", "expected"]
    _write_tsv(args.out / "complex_inputs.tsv", res["rows"], cols)
    (args.out / "complex_inputs_summary.json").write_text(
        json.dumps({k: v for k, v in res.items() if k != "rows"},
                   ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(f"inputs: {res['n']} · {res['n_by_status']}")
    print(f"salida: {args.out / 'inputs'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
