#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Foldseek contra templates de TF: prueba de subconjunto con estructura.

No todos los candidatos tienen estructura. Este script:
  * busca PDB locales por accesión UniProt;
  * construye una DB Foldseek con los 35 modelos AF de TF de `allostery/work/af`;
  * consulta cada estructura candidata;
  * reporta cobertura y aciertos, sin inventar estructura para el resto.

El resultado NO se usa para reemplazar HMM/DIAMOND: es una capa estructural
disponible solo cuando hay modelo.
"""
from __future__ import annotations

import csv
import json
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data"
SETS = DATA / "benchmark" / "tf_detection" / "k12_sets.tsv"
GENES = DATA / "regulation" / "ecoli_k12" / "genes.tsv"
PDB = DATA / "sigma" / "structures" / "pdb"
OUT = DATA / "benchmark" / "tf_detection" / "foldseek"
TEMPLATES = OUT / "templates"
DB = OUT / "tf_db"
EVALUE = 1e-5


def _read(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", errors="replace", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def build_templates() -> int:
    TEMPLATES.mkdir(parents=True, exist_ok=True)
    src = DATA / "allostery" / "work" / "af"
    n = 0
    for p in sorted(src.glob("*.pdb")):
        dst = TEMPLATES / p.name
        if not dst.exists():
            dst.write_bytes(p.read_bytes())
        n += 1
    if n and not (DB.with_suffix(".dbtype")).exists():
        subprocess.run(["foldseek", "createdb", str(TEMPLATES), str(DB),
                        "--threads", "2"], check=True, capture_output=True,
                       text=True)
    return n


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    n_tpl = build_templates()
    genes = {g["gene_id"]: g for g in _read(GENES)}
    rows = _read(SETS)
    results = []
    for r in rows:
        g = genes.get(r["protein_id"], {})
        acc = (g.get("acc") or "").strip()
        pdb = PDB / f"{acc}.pdb" if acc else None
        if not pdb or not pdb.exists():
            continue
        m8 = OUT / f"{r['protein_id']}.m8"
        tmp = OUT / f"tmp_{r['protein_id']}"
        cmd = ["foldseek", "easy-search", str(pdb), str(DB), str(m8), str(tmp),
               "--max-seqs", "1", "--threads", "1", "--format-output",
               "query,target,fident,alnlen,evalue,bits"]
        subprocess.run(cmd, check=True, capture_output=True, text=True,
                       timeout=300)
        best = None
        if m8.exists() and m8.stat().st_size:
            line = m8.read_text().splitlines()[0]
            f = line.split("\t")
            if len(f) >= 6:
                best = {"target": f[1], "fident": float(f[2]),
                        "alnlen": int(f[3]), "evalue": float(f[4]),
                        "bits": float(f[5])}
        results.append({
            "protein_id": r["protein_id"], "gene": r["gene_name"],
            "label": r["label"], "acc": acc, "pdb": str(pdb),
            "foldseek_tf": bool(best and best["evalue"] <= EVALUE),
            "foldseek_target": best["target"] if best else "",
            "foldseek_evalue": best["evalue"] if best else "",
            "foldseek_fident": best["fident"] if best else "",
            "foldseek_bits": best["bits"] if best else "",
        })
    out_tsv = OUT / "results.tsv"
    cols = list(results[0]) if results else ["protein_id"]
    with out_tsv.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t")
        w.writeheader()
        w.writerows(results)
    def metrics(label: str) -> dict:
        sub = [r for r in results if r["label"] == label]
        tp = sum(1 for r in sub if r["foldseek_tf"])
        return {"n": len(sub), "foldseek_tf": tp,
                "recall": round(tp / len(sub), 3) if sub else 0.0}
    summary = {
        "templates": n_tpl,
        "threshold_evalue": EVALUE,
        "coverage": len(results),
        "sets_total": len(rows),
        "coverage_fraction": round(len(results) / len(rows), 4),
        "positive": metrics("positive"),
        "negative": metrics("negative"),
        "hard_negative": metrics("hard_negative"),
        "results": str(out_tsv),
        "note": "Subconjunto con PDB local; no hay estructura para el resto.",
    }
    (OUT / "summary.json").write_text(json.dumps(summary, ensure_ascii=False,
                                                 indent=2), encoding="utf-8")
    print(json.dumps(summary, ensure_ascii=False, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
