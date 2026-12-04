#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Anota CASES regulatorios candidatos a partir de TF, signo, posición y diana.

Un CASE no es una confirmación: es una situación regulatoria inferida por
cruce de evidencia:

    regulador + signo + arquitectura del sitio + diana + condición + ruta

La arquitectura se clasifica por la posición del sitio TF relativa a la caja
-10 del promotor diana. Es una heurística, no una estructura resuelta.

Uso:
    python scripts/sigma/91_annotate_cases.py --genome ecoli_k12
    python scripts/sigma/91_annotate_cases.py --all
    python scripts/sigma/91_annotate_cases.py --selftest
"""
from __future__ import annotations

import argparse
import csv
import json
import sys
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

VERSION = "1.0.0"

#: Condiciones de literatura; se marcan como suposición, no como medición.
CONDITIONS = {
    "CRP": "glucosa baja / cAMP alto",
    "FNR": "anaerobiosis",
    "LexA": "daño al ADN / SOS",
    "ArcA": "redox / microaerobiosis",
    "TrpR": "triptófano",
    "LacI": "lactosa",
    "IHF": "arquitectura / fase de crecimiento",
    "Fur": "hierro",
    "CRP-FNR": "glucosa/oxígeno",
}

CASE_LABEL = {
    "activator_class_I_candidate": "CASE activador clase I (sitio aguas arriba)",
    "activator_class_II_candidate": "CASE activador clase II (sitio cercano a -35)",
    "activator_other_candidate": "CASE activador no clasificado",
    "repressor_steric_candidate": "CASE represor estérico (solapa promotor)",
    "repressor_upstream_candidate": "CASE represor aguas arriba (posible looping)",
    "repressor_other_candidate": "CASE represor no clasificado",
    "architectural_bend": "CASE arquitectónico (IHF/bend)",
    "unknown_sign": "CASE sin signo",
    "not_available": "CASE no clasificable",
}


def _read(path: Path) -> list[dict[str, str]]:
    if not path.exists():
        return []
    with path.open(encoding="utf-8", errors="replace", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _load_map(path: Path, key: str) -> dict[str, dict[str, str]]:
    return {r.get(key, ""): r for r in _read(path) if r.get(key)}


def _regulon(path: Path) -> list[dict[str, Any]]:
    if not path.exists():
        return []
    try:
        return list(json.loads(path.read_text(encoding="utf-8")).get("edges") or [])
    except (OSError, ValueError):
        return []


def _num(v: Any, default: float = 0.0) -> float:
    try:
        return float(v)
    except (TypeError, ValueError):
        return default


def classify(sign: str, tf_dist: float, prom_dist: float,
             has_promoter: bool) -> str:
    """Clasifica el CASE por signo y posición relativa al promotor."""
    sign = (sign or "").lower()
    if sign in {"bend", "architectural"}:
        return "architectural_bend"
    if sign not in {"+", "-"}:
        return "unknown_sign"
    if not has_promoter or tf_dist <= 0 or prom_dist <= 0:
        return "not_available"
    # prom_dist = distancia del final de -10 al inicio del gen.
    # El sitio TF se mide desde el inicio del gen.
    upstream_margin = tf_dist - prom_dist
    if sign == "+":
        if upstream_margin > 30:
            return "activator_class_I_candidate"
        if -10 <= upstream_margin <= 30:
            return "activator_class_II_candidate"
        return "activator_other_candidate"
    # represor
    if upstream_margin <= 20:
        return "repressor_steric_candidate"
    if upstream_margin > 30:
        return "repressor_upstream_candidate"
    return "repressor_other_candidate"


def _gene_products(data_root: Path, genome: str) -> dict[str, dict[str, str]]:
    rows = _read(data_root / "regulation" / genome / "genes.tsv")
    return {r.get("locus_tag", ""): r for r in rows if r.get("locus_tag")}


def build(data_root: Path, genome: str) -> dict[str, Any]:
    edges = _regulon(data_root / "regulation" / genome / "regulon.json")
    prom = _load_map(data_root / "regulation" / genome / "promoters.tsv", "operon_id")
    sigma = _load_map(data_root / "sigma" / genome / "sigma_promoters.tsv", "operon_id")
    genes = _gene_products(data_root, genome)
    cases = []
    for i, e in enumerate(edges, 1):
        tf = e.get("tf", "")
        target = e.get("target_operon", "")
        p = prom.get(target, {})
        pdist = _num(p.get("dist_10_to_start"))
        tfdist = _num(e.get("dist_to_start"))
        ctype = classify(e.get("sign", ""), tfdist, pdist, bool(pdist))
        target_genes = [g.strip() for g in str(e.get("target_genes", "")).split(",") if g.strip()]
        products = []
        ecos = []
        for g in target_genes:
            gr = genes.get(g, {})
            if gr.get("product"):
                products.append(gr["product"])
            if gr.get("ec"):
                ecos.append(gr["ec"])
        terms = []
        for x in products + ecos:
            if x and x not in terms:
                terms.append(x)
        sigma_row = sigma.get(target, {})
        cases.append({
            "case_id": f"{genome}:case{i:05d}",
            "genome": genome,
            "tf": tf,
            "sign": e.get("sign", "unknown"),
            "case_type": ctype,
            "case_label": CASE_LABEL.get(ctype, ctype),
            "target_operon": target,
            "target_label": e.get("target_label", ""),
            "target_genes": ",".join(target_genes),
            "target_products": "; ".join(products[:4]),
            "target_ec": "; ".join(sorted(set(ecos))),
            "pathway_terms": "; ".join(terms[:6]) or "not_available",
            "pathway_status": "partial_gene_function" if terms else "not_available",
            "sigma_at_target": sigma_row.get("sigma", ""),
            "sigma_confidence": sigma_row.get("confidence_label", ""),
            "promoter_dist_10": pdist,
            "tf_dist": tfdist,
            "tf_site": e.get("site", ""),
            "condition": CONDITIONS.get(tf, "not_available"),
            "condition_source": "assumption_textbook" if tf in CONDITIONS else "not_available",
            "confidence": e.get("confidence", "low"),
            "evidence": e.get("evidence", ""),
            "status": "case_hypothesis",
        })
    summary = {
        "version": VERSION,
        "genome": genome,
        "n_edges": len(edges),
        "n_cases": len(cases),
        "n_by_case": dict(Counter(c["case_type"] for c in cases).most_common()),
        "n_by_sign": dict(Counter(c["sign"] for c in cases).most_common()),
        "n_by_tf": dict(Counter(c["tf"] for c in cases).most_common()),
        "n_with_promoter": sum(1 for c in cases if c["promoter_dist_10"] > 0),
        "n_with_pathway": sum(1 for c in cases if c["pathway_status"] != "not_available"),
        "cases": cases,
    }
    return summary


COLS = ["case_id", "genome", "tf", "sign", "case_type", "case_label",
        "target_operon", "target_label", "target_genes", "target_products",
        "target_ec", "pathway_terms", "pathway_status", "sigma_at_target",
        "sigma_confidence", "promoter_dist_10", "tf_dist", "tf_site",
        "condition", "condition_source", "confidence", "evidence", "status"]


def _write(path: Path, rows: list[dict], cols: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        fh.write("\t".join(cols) + "\n")
        for row in rows:
            fh.write("\t".join(str(row.get(c, "")).replace("\t", " ")
                              .replace("\n", " ") for c in cols) + "\n")


def _report(res: dict[str, Any]) -> str:
    lines = [f"# CASES regulatorios candidatos — {res['genome']}", "",
             f"Aristas TF: {res['n_edges']} · CASES: {res['n_cases']} · "
             f"con promotor: {res['n_with_promoter']} · "
             f"con término funcional: {res['n_with_pathway']}", "",
             "## Por tipo", "",
             "| CASE | n |", "|---|---:|"]
    for k, v in res["n_by_case"].items():
        lines.append(f"| {CASE_LABEL.get(k, k)} | {v} |")
    lines += ["", "## Por TF", "", "| TF | n |", "|---|---:|"]
    for k, v in res["n_by_tf"].items():
        lines.append(f"| {k} | {v} |")
    lines += ["", "## Límites", "",
              "Un CASE es una hipótesis inferida por posición+signo, no una",
              "confirmación. `looping` y `anti-activación` no se detectan solo",
              "con secuencia. Las condiciones son supuestos de literatura, no",
              "mediciones. Las rutas son términos de producto/EC, no KEGG.",
              ""]
    return "\n".join(lines)


def selftest() -> str:
    assert classify("+", 100, 50, True) == "activator_class_I_candidate"
    assert classify("+", 60, 50, True) == "activator_class_II_candidate"
    assert classify("-", 40, 50, True) == "repressor_steric_candidate"
    assert classify("bend", 100, 50, True) == "architectural_bend"
    assert classify("+", 100, 0, False) == "not_available"
    return "CASES sigma OK"


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--genome")
    ap.add_argument("--all", action="store_true")
    ap.add_argument("--limit", type=int, default=0)
    ap.add_argument("--out", type=Path, default=ROOT / "data" / "sigma" / "cases")
    ap.add_argument("--selftest", action="store_true")
    args = ap.parse_args(argv)
    if args.selftest:
        print(selftest()); return 0
    data_root = ROOT / "data"
    genomes = []
    if args.all:
        for p in sorted((data_root / "regulation").glob("*/regulon.json")):
            genomes.append(p.parent.name)
    elif args.genome:
        genomes = [args.genome]
    else:
        ap.error("indica --genome, --all o --selftest")
    if args.limit:
        genomes = genomes[:args.limit]
    all_rows = []
    summary = []
    for g in genomes:
        res = build(data_root, g)
        if not res["cases"]:
            continue
        _write(args.out / g / "cases.tsv", res["cases"], COLS)
        (args.out / g / "cases_summary.json").write_text(
            json.dumps({k: v for k, v in res.items() if k != "cases"},
                       ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
        (args.out / g / "cases_report.md").write_text(_report(res), encoding="utf-8")
        all_rows.extend(res["cases"])
        summary.append({k: v for k, v in res.items() if k != "cases"})
        print(f"{g}: {res['n_cases']} CASES")
    if all_rows:
        _write(args.out / "cases_all.tsv", all_rows, COLS)
        (args.out / "cases_all_summary.json").write_text(
            json.dumps(summary, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(f"salida: {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
