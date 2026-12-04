#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Tercera especie: benchmark de TF en Pseudomonas aeruginosa PAO1.

Positivos: TF únicos con aristas PRODORIC.
Negativos: enzimas/transportadores/ribosomales (producto GFF).
Difíciles: móviles, chaperonas, flagelares.
"""
from __future__ import annotations

import csv
import importlib.util
import json
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data"
OUT = DATA / "benchmark/tf_detection/pae"
GENES = DATA / "regulation/paeruginosa/genes.tsv"
PROT = DATA / "regulation/paeruginosa/proteins.faa"
EDGES = DATA / "regulatory/evidence_edges.tsv"

SPEC = importlib.util.spec_from_file_location(
    "tfbench", ROOT / "scripts/regulatory/05_benchmark_tf_detection.py")
B = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
SPEC.loader.exec_module(B)


def _read(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", errors="replace", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _fasta(path: Path) -> dict[str, str]:
    out, name, buf = {}, None, []
    for line in path.read_text(errors="ignore").splitlines():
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


def _tf_name(raw: str) -> str:
    return re.sub(r"\s*\(.*?\)\s*", "", raw or "").strip().lower()


def build() -> dict:
    genes = _read(GENES)
    prot = _fasta(PROT)
    tf_names = {_tf_name(r.get("tf_name", "")) for r in _read(EDGES)
                if r.get("genome") == "paeruginosa"}
    tf_names.discard("")
    pos, neg, hard = [], [], []
    for g in genes:
        pid = g.get("gene_id", "")
        if pid not in prot:
            continue
        product = g.get("product") or ""
        name = (g.get("gene_name") or "").strip().lower()
        rec = {"protein_id": pid, "gene_name": g.get("gene_name", ""),
               "locus_tag": g.get("locus_tag", ""), "product": product,
               "ec": g.get("ec", ""), "length": len(prot[pid])}
        if name in tf_names:
            pos.append({**rec, "label": "positive", "category": "PRODORIC_TF"})
        elif (not B.NON_TF.search(product) and
              (g.get("ec") or B.ENZYME.search(product)) and
              50 <= len(prot[pid]) <= 1500):
            neg.append({**rec, "label": "negative",
                        "category": "enzyme_transport_ribosomal"})
        elif B.HARD_NEG.search(product) and not B.TF_LIKE.search(product):
            hard.append({**rec, "label": "hard_negative",
                         "category": "non_tf_DBD_fold"})
    neg.sort(key=lambda r: (r["locus_tag"], r["protein_id"]))
    hard.sort(key=lambda r: (r["locus_tag"], r["protein_id"]))
    return {"positives": pos, "negatives": neg[:len(pos)],
            "hard": hard[:max(20, len(pos))], "seqs": prot}


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    sets = build()
    rows = sets["positives"] + sets["negatives"] + sets["hard"]
    ids = [r["protein_id"] for r in rows]
    B._write_fasta(OUT / "sets.faa", sets["seqs"], ids)
    with (OUT / "sets.tsv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    hmm = B.run_hmm(OUT / "sets.faa", OUT)
    dia = B.run_diamond(OUT / "sets.faa", OUT)
    arch = B.run_arch(OUT / "sets.faa", OUT)
    for r in rows:
        pid = r["protein_id"]
        r["hmm_tf"] = pid in hmm
        r["diamond_tf"] = pid in dia
        r["union_tf"] = r["hmm_tf"] or r["diamond_tf"]
        mobile = [d for d in arch.get(pid, []) if B.ARCH_NON_TF.search(d)]
        r["arch_union"] = (r["hmm_tf"] and not mobile) or r["diamond_tf"]
    result = {
        "genome": "paeruginosa",
        "n_positive": len(sets["positives"]),
        "n_negative": len(sets["negatives"]),
        "n_hard": len(sets["hard"]),
        "hmm": B.metrics(rows, "hmm_tf"),
        "diamond": B.metrics(rows, "diamond_tf"),
        "union": B.metrics(rows, "union_tf"),
        "arch_union": B.metrics(rows, "arch_union"),
    }
    (OUT / "results.json").write_text(json.dumps(result, ensure_ascii=False,
                                                  indent=2), encoding="utf-8")
    print(json.dumps(result, ensure_ascii=False, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
