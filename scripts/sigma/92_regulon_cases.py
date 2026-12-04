#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""CASES curados desde el regulón completo de RegulonDB (K-12).

A diferencia de `91_annotate_cases.py` (que usa el regulón local de 8 TF),
este script usa `NetworkRegulatorGene.tsv`: 7.351 aristas curadas, 318 TF.
No tiene posición de sitio para todas las aristas: el CASE se clasifica por
signo (activador/represor/dual) y la arquitectura queda `not_available`.

Uso:
    python scripts/sigma/92_regulon_cases.py --genome ecoli_k12
    python scripts/sigma/92_regulon_cases.py --selftest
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


def _family(synonyms: str) -> str:
    s = (synonyms or "").upper()
    for fam, pat in [
        ("LysR", "LYSR"), ("TetR", "TETR"), ("GntR", "GNTR"),
        ("LacI/GalR", "LACI"), ("AraC", "ARAC"), ("MarR", "MARR"),
        ("Fur", "FUR"), ("Crp/Fnr", "CRP"), ("LuxR", "LUXR"),
        ("AsnC", "ASNC"), ("DeoR", "DEOR"), ("PadR", "PADR"),
        ("ArsR", "ARSR"), ("MerR", "MERR"),
    ]:
        if re.search(pat, s):
            return fam
    return "not_available"


def _sign(functions: set[str]) -> str:
    if functions == {"+"}:
        return "+"
    if functions == {"-"}:
        return "-"
    if functions == {"+", "-"}:
        return "dual"
    return "unknown"


def build(data_root: Path, genome: str) -> dict[str, Any]:
    genes_op = {}
    for r in _read(data_root / "regulation" / genome / "operon_genes.tsv"):
        if r.get("gene_name"):
            genes_op[r["gene_name"].lower()] = r["operon_id"]
    genes = {r.get("locus_tag", ""): r for r in _read(
        data_root / "regulation" / genome / "genes.tsv") if r.get("locus_tag")}
    promoters = {r.get("operon_id", ""): r for r in _read(
        data_root / "regulation" / genome / "promoters.tsv") if r.get("operon_id")}
    sigma = {r.get("operon_id", ""): r for r in _read(
        data_root / "sigma" / genome / "sigma_promoters.tsv") if r.get("operon_id")}
    rows = _read(data_root / "regulondb" / "NetworkRegulatorGene.tsv")
    tfset = {r.get("2)name", ""): r for r in _read(
        data_root / "regulondb" / "TFSet.tsv") if r.get("2)name")}
    agg: dict[tuple[str, str], set[str]] = defaultdict(set)
    for r in rows:
        tf = (r.get("3)RegulatorGeneName") or
              r.get("2)regulatorName", ""))
        target = r.get("5)regulatedGeneName", "").lower()
        op = genes_op.get(target)
        if not tf or not op:
            continue
        f = r.get("6)function", "")
        if f == "-+":
            agg[(tf, op)].update({"+", "-"})
        else:
            agg[(tf, op)].add(f)
    cases = []
    for i, ((tf, op), funcs) in enumerate(sorted(agg.items()), 1):
        sign = _sign(funcs)
        meta = tfset.get(tf, {})
        family = _family(meta.get("3)synonyms", ""))
        target_genes = [r.get("gene_name") for r in _read(
            data_root / "regulation" / genome / "operon_genes.tsv")
            if r.get("operon_id") == op and r.get("gene_name")]
        products = []
        ecos = []
        for g in target_genes:
            gr = next((x for x in genes.values()
                       if x.get("gene_name") == g), {})
            if gr.get("product"):
                products.append(gr["product"])
            if gr.get("ec"):
                ecos.append(gr["ec"])
        terms = []
        for x in products + ecos:
            if x and x not in terms:
                terms.append(x)
        ctype = {"+": "activator_candidate", "-": "repressor_candidate",
                 "dual": "dual_candidate"}.get(sign, "unknown_sign")
        sigma_row = sigma.get(op, {})
        cases.append({
            "case_id": f"{genome}:rdb{i:05d}",
            "genome": genome,
            "source": "RegulonDB_NetworkRegulatorGene",
            "tf": tf,
            "tf_label": meta.get("2)name", ""),
            "tf_family": family,
            "sign": sign,
            "case_type": ctype,
            "target_operon": op,
            "target_genes": ",".join(target_genes),
            "target_products": "; ".join(products[:4]),
            "target_ec": "; ".join(sorted(set(ecos))),
            "pathway_terms": "; ".join(terms[:6]) or "not_available",
            "pathway_status": "partial_gene_function" if terms else "not_available",
            "sigma_at_target": sigma_row.get("sigma", ""),
            "sigma_confidence": sigma_row.get("confidence_label", ""),
            "position_status": "not_available",
            "condition": meta.get("10)tfActiveConformationsEffector") or
                         meta.get("11)tfInactiveConformationsEffector") or "not_available",
            "condition_source": "regulondb_tfset" if meta else "not_available",
            "tf_confidence": meta.get("17)confidenceLevel", ""),
            "evidence": "RegulonDB NetworkRegulatorGene",
            "status": "curated_interaction_not_measured_here",
        })
    return {
        "version": VERSION,
        "genome": genome,
        "n_edges_raw": len(rows),
        "n_cases": len(cases),
        "n_by_type": dict(Counter(c["case_type"] for c in cases).most_common()),
        "n_by_family": dict(Counter(c["tf_family"] for c in cases).most_common()),
        "n_tfs": len({c["tf"] for c in cases}),
        "n_with_sigma": sum(1 for c in cases if c["sigma_at_target"]),
        "n_with_pathway": sum(1 for c in cases if c["pathway_status"] != "not_available"),
        "cases": cases,
    }


COLS = ["case_id", "genome", "source", "tf", "tf_label", "tf_family", "sign", "case_type",
        "target_operon", "target_genes", "target_products", "target_ec",
        "pathway_terms", "pathway_status", "sigma_at_target",
        "sigma_confidence", "position_status", "condition", "condition_source",
        "tf_confidence", "evidence", "status"]


def _write(path: Path, rows: list[dict], cols: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        fh.write("\t".join(cols) + "\n")
        for row in rows:
            fh.write("\t".join(str(row.get(c, "")).replace("\t", " ")
                              .replace("\n", " ") for c in cols) + "\n")


def _report(res: dict[str, Any]) -> str:
    lines = [f"# CASES curados RegulonDB — {res['genome']}", "",
             f"Aristas crudas: {res['n_edges_raw']} · CASES: {res['n_cases']} · "
             f"TF: {res['n_tfs']} · con sigma: {res['n_with_sigma']}", "",
             "## Por tipo", "", "| CASE | n |", "|---|---:|"]
    for k, v in res["n_by_type"].items():
        lines.append(f"| {k} | {v} |")
    lines += ["", "## Por familia", "", "| familia | n |", "|---|---:|"]
    for k, v in res["n_by_family"].items():
        lines.append(f"| {k} | {v} |")
    lines += ["", "## Límites", "",
              "Las aristas son curadas en RegulonDB, no medidas acá.",
              "No hay posición de sitio para todas: `position_status=not_available`.",
              "La condición viene de TFSet (efector), no de un experimento.",
              "Las rutas son productos/EC, no KEGG.",
              ""]
    return "\n".join(lines)


def selftest() -> str:
    assert _sign({"-"}) == "-"
    assert _sign({"+", "-"}) == "dual"
    assert _family("LYSR-type") == "LysR"
    return "CASES RegulonDB OK"


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--genome", default="ecoli_k12")
    ap.add_argument("--out", type=Path, default=ROOT / "data" / "sigma" / "cases")
    ap.add_argument("--selftest", action="store_true")
    args = ap.parse_args(argv)
    if args.selftest:
        print(selftest()); return 0
    res = build(ROOT / "data", args.genome)
    out = args.out / args.genome
    _write(out / "regulondb_cases.tsv", res["cases"], COLS)
    (out / "regulondb_summary.json").write_text(
        json.dumps({k: v for k, v in res.items() if k != "cases"},
                   ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    (out / "regulondb_report.md").write_text(_report(res), encoding="utf-8")
    print(f"{args.genome}: {res['n_cases']} CASES curados, {res['n_by_type']}")
    print(f"salida: {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
