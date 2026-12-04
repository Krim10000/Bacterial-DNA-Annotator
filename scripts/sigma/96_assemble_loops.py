#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Ensambla un lazo de lactosa a partir de piezas por rol, no por nombre.

Prueba de concepto:
  - detecta piezas por producto génico (lacZ, lacY, LacI, CRP, sigma70);
  - las asocia a operones;
  - arma aristas con evidencia y creencia;
  - reporta loop completo, parcial o ausente.

No es detección por dominio/interfaz todavía: usa producto génico como proxy.
Uso:
    python scripts/sigma/96_assemble_loops.py --genome ecoli_k12
    python scripts/sigma/96_assemble_loops.py --genome GCF_007990505.1_ASM799050v1
    python scripts/sigma/96_assemble_loops.py --selftest
"""
from __future__ import annotations

import argparse
import csv
import json
import re
import sys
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


def _matches(product: str, gene: str, patterns: list[str]) -> bool:
    txt = f"{product} {gene}".lower()
    return any(re.search(p, txt) for p in patterns)


PIECES = {
    "lacZ": {"role": "enzyme_beta_galactosidase",
             "patterns": [r"beta-galactosidase", r"β-galactosidase", r"\blacz\b"]},
    "lacY": {"role": "transporter_lactose",
             "patterns": [r"lactose permease", r"lactose-proton", r"lactose/proton", r"\blacy\b"]},
    "lacI": {"role": "repressor_laci_family",
             "patterns": [r"lactose operon repressor", r"lac repressor", r"laci family", r"\blaci\b"]},
    "crp": {"role": "activator_crp_camp",
            "patterns": [r"camp receptor", r"catabolite gene activator", r"\bcrp\b"]},
    "sigma70": {"role": "sigma70",
                "patterns": [r"sigma70", r"sigma-70", r"rpod"]},
}


def _find_pieces(genome: str, genes: list[dict[str, str]]) -> dict[str, list[dict[str, str]]]:
    out = {k: [] for k in PIECES}
    for g in genes:
        prod = g.get("product") or ""
        name = g.get("gene_name") or ""
        for key, spec in PIECES.items():
            if _matches(prod, name, spec["patterns"]):
                out[key].append(g)
    return out


def _operon_of(gene: dict[str, str], op_genes: list[dict[str, str]]) -> str:
    gid = gene.get("gene_id", "")
    name = (gene.get("gene_name") or "").lower()
    for r in op_genes:
        if (r.get("gene_id") == gid or
                (r.get("gene_name") or "").lower() == name):
            return r.get("operon_id", "")
    return ""


def build(data_root: Path, genome: str) -> dict[str, Any]:
    genes = _read(data_root / "regulation" / genome / "genes.tsv")
    op_genes = _read(data_root / "regulation" / genome / "operon_genes.tsv")
    ops = {r.get("operon_id", ""): r for r in _read(
        data_root / "regulation" / genome / "operons.tsv") if r.get("operon_id")}
    sigma = {r.get("operon_id", ""): r for r in _read(
        data_root / "sigma" / genome / "sigma_promoters.tsv") if r.get("operon_id")}
    found = _find_pieces(genome, genes)
    pieces = []
    for key, rows in found.items():
        for g in rows[:5]:
            op = _operon_of(g, op_genes)
            pieces.append({
                "piece": key,
                "role": PIECES[key]["role"],
                "gene_name": g.get("gene_name", ""),
                "gene_id": g.get("gene_id", ""),
                "product": g.get("product", ""),
                "operon_id": op,
                "operon_label": (ops.get(op, {}).get("label", "")),
                "evidence": "product/gene_name",
                "belief": "medium",
            })
    by_piece = {p["piece"]: p for p in pieces}
    # aristas por piezas; evidencia débíl si solo hay producto
    edges = []
    if "lacY" in by_piece:
        edges.append({"from": "lactose", "to": "lactose_internal",
                      "relation": "transported_by", "piece": "lacY",
                      "sign": "+", "belief": "medium", "source": "product"})
    if "lacZ" in by_piece:
        edges.append({"from": "lactose_internal", "to": "allolactose",
                      "relation": "produced_by", "piece": "lacZ",
                      "sign": "+", "belief": "low", "source": "textbook/product"})
    if "lacI" in by_piece:
        edges.append({"from": "allolactose", "to": "lacI_bound",
                      "relation": "releases", "piece": "lacI",
                      "sign": "-", "belief": "medium", "source": "textbook"})
        edges.append({"from": "lacI_bound", "to": "lacZYA",
                      "relation": "represses", "piece": "lacI",
                      "sign": "-", "belief": "medium", "source": "textbook"})
    if "crp" in by_piece:
        edges.append({"from": "crp_camp", "to": "lacZYA",
                      "relation": "activates", "piece": "crp",
                      "sign": "+", "belief": "medium", "source": "textbook"})
    if "sigma70" in by_piece:
        edges.append({"from": "sigma70", "to": "lacZYA",
                      "relation": "enables", "piece": "sigma70",
                      "sign": "+", "belief": "medium", "source": "inventory"})
    # operón diana: el de lacZ o lacY
    target = ""
    for key in ("lacZ", "lacY"):
        if key in by_piece:
            target = by_piece[key]["operon_id"]
            break
    if target and target in sigma:
        edges.append({"from": "sigma70", "to": f"promoter:{target}",
                      "relation": "recognizes", "piece": "sigma70",
                      "sign": "+", "belief": sigma[target].get("confidence_label", "low"),
                      "source": "sigma_promoters"})
    missing = [k for k in ("lacZ", "lacY", "lacI", "crp", "sigma70") if k not in by_piece]
    if missing:
        status = "partial_missing_" + "_".join(missing)
    elif not target:
        status = "pieces_without_operon"
    else:
        status = "complete_parts_candidate"
    return {
        "version": VERSION,
        "genome": genome,
        "pathway": "lactose_catabolism",
        "n_genes": len(genes),
        "pieces": pieces,
        "edges": edges,
        "target_operon": target,
        "missing": missing,
        "loop_status": status,
        "confidence": "low" if missing else "medium",
        "status": "candidate_not_confirmed",
    }


def _report(res: dict[str, Any]) -> str:
    lines = [f"# Ensamblaje de lazo — {res['genome']}", "",
             f"Ruta: {res['pathway']} · estado: **{res['loop_status']}** · "
             f"confianza: {res['confidence']}", "",
             "## Piezas", "", "| pieza | rol | gen | operón |", "|---|---|---|---|"]
    for p in res["pieces"]:
        lines.append(f"| {p['piece']} | {p['role']} | {p['gene_name']} | {p['operon_label']} |")
    lines += ["", "## Aristas", "", "| desde | relación | hacia | signo | creencia |", "|---|---|---|---|---|"]
    for e in res["edges"]:
        lines.append(f"| {e['from']} | {e['relation']} | {e['to']} | {e['sign']} | {e['belief']} |")
    lines += ["", "## Faltantes", "", ", ".join(res["missing"]) or "ninguno", "",
              "## Límite", "",
              "Detección por producto génico, no por dominio/interfaz. Un lazo completo",
              "de piezas no equivale a lazo activo ni confirmado.", ""]
    return "\n".join(lines)


def selftest() -> str:
    assert _matches("beta-galactosidase", "lacZ", PIECES["lacZ"]["patterns"])
    assert not _matches("kinase", "x", PIECES["lacZ"]["patterns"])
    return "ensamblaje de lazos OK"


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--genome", default="ecoli_k12")
    ap.add_argument("--out", type=Path, default=ROOT / "data" / "sigma" / "loops")
    ap.add_argument("--selftest", action="store_true")
    args = ap.parse_args(argv)
    if args.selftest:
        print(selftest()); return 0
    res = build(ROOT / "data", args.genome)
    out = args.out / args.genome
    out.mkdir(parents=True, exist_ok=True)
    (out / "loop_assembly.json").write_text(
        json.dumps(res, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    (out / "loop_report.md").write_text(_report(res), encoding="utf-8")
    with (out / "loop_pieces.tsv").open("w", encoding="utf-8", newline="") as fh:
        cols = ["piece", "role", "gene_name", "gene_id", "product", "operon_id",
                "operon_label", "evidence", "belief"]
        fh.write("\t".join(cols) + "\n")
        for p in res["pieces"]:
            fh.write("\t".join(str(p.get(c, "")).replace("\t", " ") for c in cols) + "\n")
    print(f"{args.genome}: {res['loop_status']} (missing={res['missing']})")
    print(f"salida: {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
