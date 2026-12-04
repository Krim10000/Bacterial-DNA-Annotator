#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""CASES posicionados desde TF-RISet (sitio curado + signo + sigma + diana).

Este es el segundo cruce: no promedia PWM+sigma+función; usa el sitio curado
como ancla y clasifica por signo y posición relativa al promotor.

Uso:
    python scripts/sigma/95_site_cases.py --genome ecoli_k12
    python scripts/sigma/95_site_cases.py --selftest
"""
from __future__ import annotations

import argparse
import csv
import json
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

VERSION = "1.0.0"


def _read(path: Path) -> list[dict[str, str]]:
    if not path.exists():
        return []
    with path.open(encoding="utf-8", errors="replace", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _f(v: Any, d: float = 0.0) -> float:
    try:
        return float(v)
    except (TypeError, ValueError):
        return d


def classify(sign: str, dist_pm: float) -> str:
    """Clase por signo y distancia al promotor (negativo = aguas arriba)."""
    s = (sign or "").lower()
    if s in {"activator", "activador", "+"}:
        if dist_pm <= -100:
            return "activator_class_I_candidate"
        if -100 < dist_pm <= -30:
            return "activator_class_II_candidate"
        return "activator_other_candidate"
    if s in {"repressor", "represor", "-"}:
        if dist_pm >= -60:
            return "repressor_steric_candidate"
        if dist_pm < -60:
            return "repressor_upstream_candidate"
        return "repressor_other_candidate"
    return "unknown_sign"


def _family(synonyms: str) -> str:
    s = (synonyms or "").upper()
    for fam, pat in [("LysR", "LYSR"), ("TetR", "TETR"), ("GntR", "GNTR"),
                     ("LacI/GalR", "LACI"), ("AraC", "ARAC"),
                     ("MarR", "MARR"), ("Fur", "FUR"), ("Crp/Fnr", "CRP"),
                     ("LuxR", "LUXR"), ("AsnC", "ASNC"), ("DeoR", "DEOR"),
                     ("PadR", "PADR"), ("ArsR", "ARSR"), ("MerR", "MERR")]:
        if re.search(pat, s):
            return fam
    return "not_available"


def build(data_root: Path, genome: str) -> dict[str, Any]:
    sites = _read(data_root / "regulondb" / "TF-RISet.tsv")
    genes = _read(data_root / "regulation" / genome / "genes.tsv")
    gene_by_name = {r.get("gene_name", "").lower(): r for r in genes}
    op_by_gene = {}
    for r in _read(data_root / "regulation" / genome / "operon_genes.tsv"):
        if r.get("gene_name"):
            op_by_gene[r["gene_name"].lower()] = r["operon_id"]
    regset = {r.get("2)name", ""): r for r in _read(
        data_root / "regulondb" / "RegulatorSet.tsv") if r.get("2)name")}
    tfset = {r.get("2)name", ""): r for r in _read(
        data_root / "regulondb" / "TFSet.tsv") if r.get("2)name")}
    # sigma -> gen/TU curado
    sigma_edges = set()
    for r in _read(data_root / "regulondb" / "NetworkSigmaGene.tsv"):
        sigma_edges.add((r.get("1)sigmaName", ""), r.get("2)regulatedGeneName", "").lower()))
    for r in _read(data_root / "regulondb" / "NetworkSigmaTU.tsv"):
        tu = r.get("2)regulatedTUName", "")
        first = re.split(r"[\[\(]", tu)[0]
        sigma_edges.add((r.get("1)sigmaName", ""), first.lower()))
    # pares curados TF->gen para marcar ancla
    curated = set()
    for r in _read(data_root / "regulondb" / "NetworkRegulatorGene.tsv"):
        tf = (r.get("3)RegulatorGeneName") or r.get("2)regulatorName", "")).lower()
        curated.add((tf, r.get("5)regulatedGeneName", "").lower()))

    rows = []
    for i, s in enumerate(sites, 1):
        tf = s.get("4)regulatorName", "")
        first = s.get("17)firstGene", "").lower()
        op = op_by_gene.get(first, "")
        sign = s.get("11)riFunction", "")
        dist_pm = _f(s.get("16)tfrsDistToPm"))
        sigma = s.get("15)sigmaF", "")
        meta = regset.get(tf, {})
        tfs = tfset.get(tf, {})
        effector = (meta.get("11)regulatorActiveConformationsEffector") or
                    meta.get("12)regulatorInactiveConformationsEffector") or
                    tfs.get("10)tfActiveConformationsEffector") or
                    tfs.get("11)tfInactiveConformationsEffector") or "not_available")
        products = []
        ecos = []
        g = gene_by_name.get(first, {})
        if g.get("product"):
            products.append(g["product"])
        if g.get("ec"):
            ecos.append(g["ec"])
        terms = products + ecos
        rows.append({
            "site_id": s.get("1)id", ""),
            "genome": genome,
            "tf": tf,
            "tf_family": _family(meta.get("3)synonyms", "")) or
                         _family(tfs.get("3)synonyms", "")),
            "sign": sign,
            "case_type": classify(sign, dist_pm),
            "target_gene": s.get("17)firstGene", ""),
            "target_operon": op,
            "target_tu": s.get("19)targetTuOrGene", ""),
            "sigma": sigma,
            "sigma_edge_support": "yes" if (sigma, first) in sigma_edges else "no",
            "tss": s.get("14)tss", ""),
            "dist_pm": dist_pm,
            "dist_gene": _f(s.get("18)tfrsDistTo1Gene")),
            "site_seq": s.get("10)tfrsSeq", ""),
            "confidence": s.get("20)confidenceLevel", ""),
            "effector": effector,
            "pathway_terms": "; ".join(t for t in terms if t) or "not_available",
            "curated_pair": "yes" if (tf.lower(), first) in curated else "no",
            "evidence": s.get("21)tfrsEvidence", ""),
            "status": "curated_site_positioned",
        })
    return {
        "version": VERSION,
        "genome": genome,
        "n_sites": len(sites),
        "n_mapped_operon": sum(1 for r in rows if r["target_operon"]),
        "n_with_sigma": sum(1 for r in rows if r["sigma"]),
        "n_sigma_edge_ok": sum(1 for r in rows if r["sigma_edge_support"] == "yes"),
        "n_by_case": dict(Counter(r["case_type"] for r in rows).most_common()),
        "n_by_sign": dict(Counter(r["sign"] for r in rows).most_common()),
        "n_by_sigma": dict(Counter(r["sigma"] for r in rows).most_common()),
        "rows": rows,
    }


COLS = ["site_id", "genome", "tf", "tf_family", "sign", "case_type",
        "target_gene", "target_operon", "target_tu", "sigma",
        "sigma_edge_support", "tss", "dist_pm", "dist_gene", "site_seq",
        "confidence", "effector", "pathway_terms", "curated_pair",
        "evidence", "status"]


def _write(path: Path, rows: list[dict], cols: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        fh.write("\t".join(cols) + "\n")
        for row in rows:
            fh.write("\t".join(str(row.get(c, "")).replace("\t", " ")
                              .replace("\n", " ") for c in cols) + "\n")


def _report(res: dict[str, Any]) -> str:
    lines = [f"# CASES posicionados — {res['genome']}", "",
             f"Sitios: {res['n_sites']} · con operón: {res['n_mapped_operon']} · "
             f"con sigma: {res['n_with_sigma']} · sigma edge ok: {res['n_sigma_edge_ok']}", "",
             "## Por CASE", "", "| CASE | n |", "|---|---:|"]
    for k, v in res["n_by_case"].items():
        lines.append(f"| {k} | {v} |")
    lines += ["", "## Por sigma", "", "| sigma | n |", "|---|---:|"]
    for k, v in res["n_by_sigma"].items():
        lines.append(f"| {k or 'sin sigma'} | {v} |")
    lines += ["", "## Límites", "",
              "La posición es curada en TF-RISet; no se infiere del PWM.",
              "La clase es heurística por distancia al promotor.",
              "No hay expresión/condición; el CASE es estructural.",
              "`sigma_edge_support` confirma que el sigma tiene esa diana en RegulonDB, no que el sitio sea su promotor.",
              ""]
    return "\n".join(lines)


def selftest() -> str:
    assert classify("activator", -150) == "activator_class_I_candidate"
    assert classify("activator", -50) == "activator_class_II_candidate"
    assert classify("repressor", -40) == "repressor_steric_candidate"
    assert classify("repressor", -120) == "repressor_upstream_candidate"
    return "CASES posicionados OK"


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--genome", default="ecoli_k12")
    ap.add_argument("--out", type=Path, default=ROOT / "data" / "sigma" / "site_cases")
    ap.add_argument("--selftest", action="store_true")
    args = ap.parse_args(argv)
    if args.selftest:
        print(selftest()); return 0
    res = build(ROOT / "data", args.genome)
    out = args.out / args.genome
    _write(out / "site_cases.tsv", res["rows"], COLS)
    (out / "site_cases_summary.json").write_text(
        json.dumps({k: v for k, v in res.items() if k != "rows"},
                   ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    (out / "site_cases_report.md").write_text(_report(res), encoding="utf-8")
    print(f"{args.genome}: {res['n_sites']} sitios, {res['n_by_case']}")
    print(f"salida: {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
