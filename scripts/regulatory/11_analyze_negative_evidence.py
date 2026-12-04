#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""¿Se pueden identificar los falsos positivos por descripción/homología?

Usa el mejor hit de Swiss-Prot (DIAMOND) para etiquetar clases negativas:
ribosomal, flagelar, esporulación, chaperona, septación, enzima, etc.

Muestra el límite: la misma descripción que identifica un FP también puede
identificar un TF verdadero (Spo0A, SpoIIID, antitoxinas). No es un filtro
automático; es evidencia para revisar.
"""
from __future__ import annotations

import csv
import json
import re
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data"
OUT = DATA / "benchmark/tf_detection/negative_hits"
SETS = {
    "ecoli_k12": DATA / "benchmark/tf_detection/k12_sets.tsv",
    "subtilis": DATA / "benchmark/tf_detection/bsu/sets.tsv",
}
FLAGS = {
    "ecoli_k12": DATA / "tf_candidates/ecoli_k12/tf_candidates.tsv",
    "subtilis": DATA / "tf_candidates/subtilis/tf_candidates.tsv",
}
NEG = re.compile(r"(ribosomal|flagellin|flagellar|sporulation|chaperone|"
                 r"septation|transmembrane|transporter|permease|kinase|"
                 r"synthase|dehydrogenase|reductase|hydrolase|protease|toxin|"
                 r"antitoxin|nuclease|phosphatase|isomerase|ligase|lyase|"
                 r"oxidoreductase)", re.I)
TF = re.compile(r"(transcription|DNA-binding|sigma|response regulator|"
                r"regulator|repressor|activator|HTH|helix-turn-helix)", re.I)


def _read(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", errors="replace", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _ensure_hits() -> dict[str, str]:
    OUT.mkdir(parents=True, exist_ok=True)
    faa = OUT / "all.faa"
    m8 = OUT / "swissprot.m8"
    if not faa.exists():
        with faa.open("w") as out:
            for p in (DATA / "benchmark/tf_detection/sets.faa",
                      DATA / "benchmark/tf_detection/bsu/sets.faa"):
                out.write(p.read_text())
    if not m8.exists():
        subprocess.run(["diamond", "blastp", "-q", str(faa),
                        "-d", str(DATA / "db/swissprot.dmnd"), "-o", str(m8),
                        "--outfmt", "6", "qseqid", "sseqid", "pident", "length",
                        "qlen", "evalue", "bitscore", "stitle",
                        "--max-target-seqs", "1", "--threads", "4", "--quiet"],
                       check=True)
    out = {}
    for line in m8.read_text(errors="ignore").splitlines():
        f = line.split("\t")
        if len(f) >= 8:
            out[f[0]] = f[7]
    return out


def main() -> int:
    hits = _ensure_hits()
    result = {}
    for genome, sets_path in SETS.items():
        labels = {r["protein_id"]: r for r in _read(sets_path)}
        flags = {r["protein_id"]: r for r in _read(FLAGS[genome])}
        base_yes = [pid for pid, r in flags.items()
                    if r.get("tf_candidate") == "yes"]
        removed_tp, removed_fp = [], []
        for pid in base_yes:
            r = labels.get(pid)
            if not r:
                continue
            desc = hits.get(pid, "")
            veto = bool(NEG.search(desc) and not TF.search(desc))
            if not veto:
                continue
            row = {"gene": r.get("gene_name", ""), "desc": desc,
                   "label": r["label"]}
            if r["label"] == "positive":
                removed_tp.append(row)
            else:
                removed_fp.append(row)
        result[genome] = {
            "base_yes": len(base_yes),
            "removed_true_positive": removed_tp,
            "removed_false_positive": removed_fp,
        }
    (OUT / "summary.json").write_text(json.dumps(result, ensure_ascii=False,
                                                 indent=2), encoding="utf-8")
    print(json.dumps(result, ensure_ascii=False, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
