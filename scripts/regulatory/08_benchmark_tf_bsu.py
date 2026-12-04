#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Benchmark TF en la segunda especie bien documentada: Bacillus subtilis.

Positivos: TFs con aristas curadas en PRODORIC (genoma `subtilis`).
Negativos: enzimas/transportadores/ribosomales no TF.
Negativos difíciles: integrasas, transposasas, recombinasas, ATPasas.

La proteína se obtiene de `data/regulation/subtilis/proteins.faa`, traducida
desde el GFF de BSGatlas; no se usa la anotación como entrada del detector.
"""
from __future__ import annotations

import csv
import importlib.util
import json
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data"
OUT = DATA / "benchmark" / "tf_detection" / "bsu"
GENES = DATA / "regulation" / "subtilis" / "genes.tsv"
PROTEINS = DATA / "regulation" / "subtilis" / "proteins.faa"
EDGES = DATA / "regulatory" / "evidence_edges.tsv"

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


def ensure_proteins() -> None:
    """Traduce los CDS de BSGatlas si falta el proteoma de trabajo."""
    if PROTEINS.exists():
        return
    import gzip
    from Bio import SeqIO
    from Bio.Seq import Seq
    gff = DATA / "annotations" / "subtilis.gff.gz"
    fna = DATA / "raw" / "subtilis_genomic.fna.gz"
    genes = {r.get("gene_id") for r in _read(GENES)}
    seqs = {rec.id: str(rec.seq).upper()
            for rec in SeqIO.parse(gzip.open(fna, "rt"), "fasta")}
    written = set()
    PROTEINS.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(gff, "rt") as fh, PROTEINS.open("w") as out:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) != 9 or f[2] != "CDS":
                continue
            attrs = dict(x.split("=", 1) for x in f[8].split(";") if "=" in x)
            gid = (attrs.get("ID") or "").replace("_transcribed", "")
            if not gid or gid in written or gid not in genes:
                continue
            seq = seqs.get(f[0], "")[int(f[3]) - 1:int(f[4])]
            if f[6] == "-":
                seq = str(Seq(seq).reverse_complement())
            aa = str(Seq(seq).translate(table=11)).rstrip("*")
            if aa:
                out.write(f">{gid}\n{aa}\n")
                written.add(gid)


def build() -> dict:
    genes = _read(GENES)
    prot = _fasta(PROTEINS)
    tf_names = {(r.get("tf_name") or "").strip().lower()
                for r in _read(EDGES) if r.get("genome") == "subtilis"}
    # B. subtilis no trae producto/EC descriptivo en genes.tsv; se usa la clase
    # por capas como etiqueta de evaluación (no como entrada del detector).
    classes = {}
    for r in _read(DATA / "labels" / "protein_class" / "subtilis.tsv"):
        for key in ("protein_id", "gene_id"):
            pid = (r.get(key) or "").replace("_transcribed", "")
            if pid:
                classes[pid] = (r.get("protein_class") or "").strip()
    neg_classes = {"enzyme_like", "transporter", "ribosomal"}
    pos, neg, hard = [], [], []
    for g in genes:
        pid = g.get("gene_id", "")
        if pid not in prot:
            continue
        name = (g.get("gene_name") or "").strip().lower()
        product = g.get("product") or ""
        rec = {"protein_id": pid, "gene_name": g.get("gene_name", ""),
               "locus_tag": g.get("locus_tag", ""), "product": product,
               "ec": g.get("ec", ""), "length": len(prot[pid])}
        cls = classes.get(pid, "")
        if name in tf_names:
            pos.append({**rec, "label": "positive", "category": "PRODORIC_TF"})
        elif cls in neg_classes:
            neg.append({**rec, "label": "negative",
                        "category": f"class:{cls}"})
        elif cls == "structural_accessory":
            hard.append({**rec, "label": "hard_negative",
                         "category": "structural_accessory"})
    neg.sort(key=lambda r: (r["locus_tag"], r["protein_id"]))
    hard.sort(key=lambda r: (r["locus_tag"], r["protein_id"]))
    return {"positives": pos, "negatives": neg[:len(pos)],
            "hard": hard[:max(40, len(pos))], "seqs": prot}


def main() -> int:
    ensure_proteins()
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
        r["hmm_domain"] = hmm.get(pid, {}).get("hmm", "")
        r["diamond_tf"] = pid in dia
        r["diamond_target"] = dia.get(pid, {}).get("target", "")
        r["union_tf"] = r["hmm_tf"] or r["diamond_tf"]
        mobile = [d for d in arch.get(pid, []) if B.ARCH_NON_TF.search(d)]
        r["mobile_domains"] = ";".join(sorted(set(mobile)))
        r["arch_tf"] = r["hmm_tf"] and not mobile
        r["arch_union"] = r["arch_tf"] or r["diamond_tf"]
    result = {
        "genome": "subtilis",
        "n_positive": len(sets["positives"]),
        "n_negative": len(sets["negatives"]),
        "n_hard": len(sets["hard"]),
        "hmm": B.metrics(rows, "hmm_tf"),
        "diamond": B.metrics(rows, "diamond_tf"),
        "union": B.metrics(rows, "union_tf"),
        "arch_union": B.metrics(rows, "arch_union"),
        "hard_fp_arch": [
            {"gene": r["gene_name"], "product": r["product"],
             "domain": r["hmm_domain"]}
            for r in sets["hard"] if r["arch_union"]][:20],
        "false_negatives": [
            {"gene": r["gene_name"], "product": r["product"]}
            for r in sets["positives"] if not r["arch_union"]][:20],
    }
    (OUT / "results.json").write_text(json.dumps(result, ensure_ascii=False,
                                                  indent=2), encoding="utf-8")
    print(json.dumps({k: result[k] for k in ("genome", "n_positive",
                                             "n_negative", "n_hard", "hmm",
                                             "diamond", "union",
                                             "arch_union")},
                     ensure_ascii=False, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
