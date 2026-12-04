#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Ensambla lazos de varias rutas a partir de piezas por rol.

Generaliza el prototipo de lactosa: lee `loop_specs.json`, detecta piezas por
producto/nombre, las asocia a operones y arma aristas con evidencia y creencia.

No es detección por dominio/interfaz todavía: usa producto génico como proxy.
Uso:
    python scripts/sigma/97_assemble_pathways.py --genome ecoli_k12
    python scripts/sigma/97_assemble_pathways.py --genome GCF_007990505.1_ASM799050v1
    python scripts/sigma/97_assemble_pathways.py --selftest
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
SPECS = ROOT / "data" / "sigma" / "pathways" / "loop_specs.json"


def _read(path: Path) -> list[dict[str, str]]:
    if not path.exists():
        return []
    with path.open(encoding="utf-8", errors="replace", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _matches(product: str, gene: str, patterns: list[str]) -> bool:
    txt = f"{product} {gene}".lower()
    return any(re.search(p.lower(), txt) for p in patterns)


def _operon_of(gene: dict[str, str], op_genes: list[dict[str, str]]) -> str:
    gid = gene.get("gene_id", "")
    name = (gene.get("gene_name") or "").lower()
    for r in op_genes:
        if r.get("gene_id") == gid or (r.get("gene_name") or "").lower() == name:
            return r.get("operon_id", "")
    return ""


def _find_pieces(spec: dict[str, Any], genes: list[dict[str, str]],
                 op_genes: list[dict[str, str]]) -> dict[str, dict[str, str]]:
    out: dict[str, dict[str, str]] = {}
    for piece in spec.get("pieces", []):
        # Preferir coincidencia exacta de nombre de gen; el producto puede
        # mencionar al regulador en otra proteína (p. ej. Sxy menciona CRP).
        exact = [g for g in genes
                 if (g.get("gene_name") or "").lower() == piece["id"].lower()]
        candidates = exact + [g for g in genes if _matches(
            g.get("product") or "", g.get("gene_name") or "",
            piece.get("patterns", []))]
        for g in candidates:
            op = _operon_of(g, op_genes)
            out[piece["id"]] = {
                "id": piece["id"],
                "role": piece.get("role", ""),
                "gene_name": g.get("gene_name", ""),
                "gene_id": g.get("gene_id", ""),
                "product": g.get("product", ""),
                "operon_id": op,
                "required": bool(piece.get("required", True)),
                "effector": piece.get("effector", ""),
                "cofactor": piece.get("cofactor", ""),
                "product_metabolite": piece.get("product", ""),
            }
            break
    return out


def build_pathway(spec: dict[str, Any], genome: str,
                  genes: list[dict[str, str]], op_genes: list[dict[str, str]],
                  ops: dict[str, dict[str, str]],
                  sigma: dict[str, dict[str, str]]) -> dict[str, Any]:
    found = _find_pieces(spec, genes, op_genes)
    target = ""
    target_gene = ""
    for gname in spec.get("target_genes", []):
        for g in genes:
            if (g.get("gene_name") or "").lower() == gname.lower():
                op = _operon_of(g, op_genes)
                if op:
                    target, target_gene = op, g.get("gene_name", "")
                    break
        if target:
            break
    target_label = ops.get(target, {}).get("label", "")
    edges = []
    signal = spec.get("signal", "signal")
    pieces = list(found.values())

    def add(frm: str, rel: str, to: str, piece: str, sign: str,
            belief: str, source: str) -> None:
        edges.append({"from": frm, "relation": rel, "to": to, "piece": piece,
                      "sign": sign, "belief": belief, "source": source})

    for p in pieces:
        role = p["role"]
        if role == "transporter":
            add(signal, "transported_by", "signal_internal", p["id"], "+", "medium", "product")
        elif role == "enzyme":
            metab = p.get("product_metabolite") or "metabolite"
            add("signal_internal", "produced_by", metab, p["id"], "+", "low", "product")
        elif role == "repressor":
            eff = p.get("effector") or "effector"
            add(eff, "releases", "regulator_unbound", p["id"], "-", "medium", "textbook")
            add("regulator_bound", "represses", target or "target", p["id"], "-", "medium", "textbook")
        elif role == "activator":
            cof = p.get("cofactor") or signal
            add(cof, "activates", "regulator_active", p["id"], "+", "medium", "textbook")
            add("regulator_active", "activates", target or "target", p["id"], "+", "medium", "textbook")
        elif role == "dual":
            eff = p.get("effector") or signal
            add(eff, "activates", "regulator_active", p["id"], "+", "medium", "textbook")
            add("regulator_active", "activates", target or "target", p["id"], "+", "medium", "textbook")
            add("regulator_repressor", "represses", target or "target", p["id"], "-", "low", "textbook")
        elif role == "sigma":
            add(p["id"], "enables", target or "target", p["id"], "+", "medium", "inventory")
    if target and target in sigma:
        s = sigma[target]
        add("sigma70", "recognizes", f"promoter:{target}", "sigma70", "+",
            s.get("confidence_label", "low"), "sigma_promoters")

    required = [p for p in pieces if p["required"]]
    missing_req = [p["id"] for p in spec.get("pieces", [])
                   if p.get("required", True) and p["id"] not in found]
    missing_opt = [p["id"] for p in spec.get("pieces", [])
                   if not p.get("required", True) and p["id"] not in found]
    if missing_req:
        status = "partial_missing_" + "_".join(missing_req)
    elif not target:
        status = "pieces_without_operon"
    elif missing_opt:
        status = "complete_required_optional_missing_" + "_".join(missing_opt)
    else:
        status = "complete_parts_candidate"
    return {
        "pathway_id": spec["id"],
        "pathway_name": spec.get("name", spec["id"]),
        "genome": genome,
        "signal": signal,
        "target_operon": target,
        "target_gene": target_gene,
        "target_label": target_label,
        "default_state": spec.get("default_state", "unknown"),
        "pieces": pieces,
        "edges": edges,
        "missing_required": missing_req,
        "missing_optional": missing_opt,
        "loop_status": status,
        "confidence": "low" if missing_req else "medium",
        "status": "candidate_not_confirmed",
    }


def build(data_root: Path, genome: str, pathway: str = "all") -> dict[str, Any]:
    genes = _read(data_root / "regulation" / genome / "genes.tsv")
    op_genes = _read(data_root / "regulation" / genome / "operon_genes.tsv")
    ops = {r.get("operon_id", ""): r for r in _read(
        data_root / "regulation" / genome / "operons.tsv") if r.get("operon_id")}
    sigma = {r.get("operon_id", ""): r for r in _read(
        data_root / "sigma" / genome / "sigma_promoters.tsv") if r.get("operon_id")}
    specs = json.loads(SPECS.read_text(encoding="utf-8"))["pathways"]
    if pathway != "all":
        specs = [s for s in specs if s["id"] == pathway]
    results = [build_pathway(s, genome, genes, op_genes, ops, sigma) for s in specs]
    return {"version": VERSION, "genome": genome, "n_genes": len(genes),
            "pathways": results}


def _report(res: dict[str, Any]) -> str:
    lines = [f"# Ensamblaje de rutas — {res['genome']}", ""]
    for p in res["pathways"]:
        lines += [f"## {p['pathway_name']} (`{p['pathway_id']}`)", "",
                  f"Estado: **{p['loop_status']}** · default: `{p['default_state']}` · "
                  f"target: `{p['target_label']}`", "",
                  "| pieza | rol | gen | operón | requerida |", "|---|---|---|---|---|"]
        for x in p["pieces"]:
            lines.append(f"| {x['id']} | {x['role']} | {x['gene_name']} | "
                         f"{x['operon_id']} | {x['required']} |")
        lines += ["", f"Faltan requeridas: `{', '.join(p['missing_required']) or 'ninguna'}`", ""]
    lines += ["## Límite", "",
              "Detección por producto génico, no por dominio/interfaz.",
              "Un lazo completo de piezas no equivale a lazo activo ni confirmado.", ""]
    return "\n".join(lines)


def selftest() -> str:
    assert _matches("beta-galactosidase", "lacZ", ["beta-galactosidase"])
    assert not _matches("kinase", "x", ["beta-galactosidase"])
    return "ensamblaje multi-ruta OK"


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--genome", default="ecoli_k12")
    ap.add_argument("--pathway", default="all")
    ap.add_argument("--out", type=Path, default=ROOT / "data" / "sigma" / "loops")
    ap.add_argument("--selftest", action="store_true")
    args = ap.parse_args(argv)
    if args.selftest:
        print(selftest()); return 0
    res = build(ROOT / "data", args.genome, args.pathway)
    out = args.out / args.genome
    out.mkdir(parents=True, exist_ok=True)
    (out / "pathway_loops.json").write_text(
        json.dumps(res, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    (out / "pathway_loops.md").write_text(_report(res), encoding="utf-8")
    with (out / "pathway_pieces.tsv").open("w", encoding="utf-8", newline="") as fh:
        cols = ["pathway_id", "piece", "role", "gene_name", "operon_id", "required"]
        fh.write("\t".join(cols) + "\n")
        for p in res["pathways"]:
            for x in p["pieces"]:
                fh.write("\t".join(str(x.get(c, "")) if c != "piece" else x["id"]
                                   for c in ["pathway_id", "piece", "role", "gene_name",
                                             "operon_id", "required"]) + "\n")
    for p in res["pathways"]:
        print(f"{p['pathway_id']}: {p['loop_status']}")
    print(f"salida: {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
