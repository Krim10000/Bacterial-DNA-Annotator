#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Pipeline por familia: sigma, regulador de respuesta, antitoxina, arquitectónico.

No es un clasificador nuevo: es una capa de reglas sobre el baseline
`tf_candidates`, usando homología Swiss-Prot y excepciones curadas.

Prueba K-12 y B. subtilis, con métricas globales y por familia.
"""
from __future__ import annotations

import csv
import json
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data"
OUT = DATA / "benchmark/tf_detection/family"
HITS = DATA / "benchmark/tf_detection/negative_hits/swissprot.m8"

SETS = {
    "ecoli_k12": DATA / "benchmark/tf_detection/k12_sets.tsv",
    "subtilis": DATA / "benchmark/tf_detection/bsu/sets.tsv",
}
FLAGS = {
    "ecoli_k12": DATA / "tf_candidates/ecoli_k12/tf_candidates.tsv",
    "subtilis": DATA / "tf_candidates/subtilis/tf_candidates.tsv",
}

SIGMA = re.compile(r"(RNA polymerase sigma|sigma[- ]?[A-Z0-9]* factor|"
                   r"sigma factor)", re.I)
RR = re.compile(r"(response regulator|two-component)", re.I)
TA = re.compile(r"antitoxin", re.I)
REG_SIGMA = re.compile(r"(regulator of sigma|anti-sigma|sigma regulator)", re.I)
ARCH = re.compile(r"(H-NS|histone-like|Fis\b|IHF|HU\b|StpA)", re.I)
NEG = re.compile(r"(ribosomal|flagellin|flagellar|sporulation|chaperone|"
                 r"septation|transmembrane|transporter|permease|kinase|"
                 r"synthase|dehydrogenase|reductase|hydrolase|protease|"
                 r"(?<!anti)toxin|"
                 r"nuclease|phosphatase|isomerase|ligase|lyase|"
                 r"oxidoreductase)", re.I)
# Nota: `antitoxin` no está en NEG; una antitoxina puede ser TF (HicB, HipB,
# HigA, MqsA). Se trata como familia aparte, no como veto.
TF = re.compile(r"(transcription|DNA-binding|sigma|response regulator|"
                r"regulator|repressor|activator|HTH|helix-turn-helix)", re.I)
SIGMA_GENES = {"rpod", "rpos", "rpoh", "rpon", "rpoe", "flia", "feci"}


def _read(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", errors="replace", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _desc() -> dict[str, str]:
    out = {}
    for line in HITS.read_text(errors="ignore").splitlines():
        f = line.split("\t")
        if len(f) >= 8:
            out[f[0]] = f[7]
    return out


def _family(gene: str, desc: str) -> str:
    g = (gene or "").lower()
    if g in SIGMA_GENES or g.startswith("sig") or SIGMA.search(desc) or REG_SIGMA.search(desc):
        return "sigma"
    if RR.search(desc):
        return "response_regulator"
    if TA.search(desc):
        return "antitoxin"
    if ARCH.search(desc):
        return "architectural"
    return "other"


def _metrics(y, pred) -> dict:
    tp = sum(1 for a, b in zip(y, pred) if a and b)
    fn = sum(1 for a, b in zip(y, pred) if a and not b)
    fp = sum(1 for a, b in zip(y, pred) if not a and b)
    tn = sum(1 for a, b in zip(y, pred) if not a and not b)
    p = tp / (tp + fp) if tp + fp else 0.0
    r = tp / (tp + fn) if tp + fn else 0.0
    f1 = 2 * p * r / (p + r) if p + r else 0.0
    return {"tp": tp, "fn": fn, "fp": fp, "tn": tn,
            "precision": round(p, 4), "recall": round(r, 4), "f1": round(f1, 4)}


def main() -> int:
    descs = _desc()
    OUT.mkdir(parents=True, exist_ok=True)
    result = {}
    for genome, sets_path in SETS.items():
        labels = _read(sets_path)
        flags = {r["protein_id"]: r for r in _read(FLAGS[genome])}
        rows = []
        for r in labels:
            pid = r["protein_id"]
            d = descs.get(pid, "")
            base = flags.get(pid, {}).get("tf_candidate") == "yes"
            fam = _family(r.get("gene_name", ""), d)
            # Rescate por familia. Antitoxina no se rescata automáticamente:
            # muchas no son TF de secuencia específica (YafN, YafW, CbeA).
            rescue = bool((SIGMA.search(d) or REG_SIGMA.search(d) or RR.search(d))
                          and not NEG.search(d))
            pred = base or rescue
            # Veto negativo, con excepciones: sigma/RR y TF con descripción TF.
            exception = bool(SIGMA.search(d) or RR.search(d) or TF.search(d))
            veto = bool(NEG.search(d) and not exception)
            pred = pred and not veto
            rows.append({"protein_id": pid, "gene": r.get("gene_name", ""),
                         "label": r["label"], "family": fam,
                         "base": base, "rescue": rescue, "veto": veto,
                         "pred": pred, "desc": d})
        y = [r["label"] == "positive" for r in rows]
        result[genome] = {
            "base": _metrics(y, [r["base"] for r in rows]),
            "family": _metrics(y, [r["pred"] for r in rows]),
            "by_family": {},
            "rescued": [
                {"gene": r["gene"], "family": r["family"],
                 "desc": r["desc"][:120]}
                for r in rows if r["label"] == "positive"
                and r["pred"] and not r["base"]],
            "vetoed": [
                {"gene": r["gene"], "family": r["family"],
                 "desc": r["desc"][:120]}
                for r in rows if r["base"] and not r["pred"]],
            "new_fp": [
                {"gene": r["gene"], "family": r["family"],
                 "desc": r["desc"][:120]}
                for r in rows if r["label"] != "positive" and r["pred"]],
        }
        for fam in sorted({r["family"] for r in rows}):
            sub = [r for r in rows if r["family"] == fam]
            if not sub:
                continue
            result[genome]["by_family"][fam] = {
                "n": len(sub),
                "positives": sum(1 for r in sub if r["label"] == "positive"),
                "base_recall": _metrics(
                    [r["label"] == "positive" for r in sub],
                    [r["base"] for r in sub])["recall"],
                "family_recall": _metrics(
                    [r["label"] == "positive" for r in sub],
                    [r["pred"] for r in sub])["recall"],
            }
    (OUT / "results.json").write_text(json.dumps(result, ensure_ascii=False,
                                                  indent=2), encoding="utf-8")
    print(json.dumps({g: {"base": r["base"], "family": r["family"],
                          "by_family": r["by_family"]}
                      for g, r in result.items()}, ensure_ascii=False, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
