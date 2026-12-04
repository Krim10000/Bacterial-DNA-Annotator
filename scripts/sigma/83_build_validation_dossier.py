#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Construye un dossier de validación con 5–10 candidatos sigma curados.

No rankea automáticamente: parte de una lista curada de módulos y resuelve
operones/coordenadas/genes para que el dossier sea auditable.

Uso:
    python scripts/sigma/83_build_validation_dossier.py --all
    python scripts/sigma/83_build_validation_dossier.py --selftest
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

#: Lista curada: módulo, rol y experimento. No se auto-selecciona.
CURATED = [
    {
        "genome": "ecoli_k12",
        "module_id": "ecoli_k12:sigma32:kw:chaperone",
        "role": "control_positivo",
        "experiment": "TSS mapping/5′RACE del operón ancla + reportero de dnaKJ/groSL/htpG",
        "readout": "Actividad del reportero y TSS en WT vs ΔrpoH",
        "caveat": "Regulón σ32 canónico; sirve para validar el ensayo, no para descubrir.",
    },
    {
        "genome": "ecoli_k12",
        "module_id": "ecoli_k12:sigma28:kw:flagellar",
        "role": "control_positivo",
        "experiment": "TSS mapping/5′RACE de flgBCDEFGHIJKL + reportero",
        "readout": "Actividad del reportero en WT vs ΔfliA",
        "caveat": "Regulón σ28 canónico; control positivo del ensayo.",
    },
    {
        "genome": "ecoli_k12",
        "module_id": "ecoli_k12:sigma38:kw:oxidative_stress",
        "role": "candidato_nuevo",
        "experiment": "RNA-seq en WT vs ΔrpoS + reportero de sodB/katE/ccp",
        "readout": "Cambio de expresión y actividad del reportero",
        "caveat": "Módulo nominal, sin FDR; FNR overlap sugiere regulación combinada.",
    },
    {
        "genome": "ecoli_k12",
        "module_id": "ecoli_k12:sigma54:kw:phosphorus",
        "role": "candidato_nuevo",
        "experiment": "RNA-seq en WT vs ΔrpoN + reportero de ppk-ppx/wecA-wzzE",
        "readout": "Expresión y actividad del reportero; control con IHF",
        "caveat": "Módulo nominal; σ54 requiere bEBP/IHF, no solo PWM.",
    },
    {
        "genome": "ecoli_k12",
        "module_id": "ecoli_k12:sigma32:kw:metabolism",
        "role": "candidato_nuevo",
        "experiment": "RNA-seq en WT vs ΔrpoH y ΔtrpR + reportero de trpLEDCBA",
        "readout": "Expresión diferencial y actividad del reportero",
        "caveat": "Solapamiento con TrpR; puede ser regulación combinada, no σ32 puro.",
    },
    {
        "genome": "ecoli_k12",
        "module_id": "ecoli_k12:sigma70:kw:dna_repair",
        "role": "control_tf",
        "experiment": "RNA-seq en WT vs ΔlexA + reportero de recAX/uvrB",
        "readout": "Inducción SOS y actividad del reportero",
        "caveat": "Control de TF overlap (LexA), no de especificidad σ70.",
    },
    {
        "genome": "ecoli_k12",
        "module_id": "ecoli_k12:sigma32:kw:virulence",
        "role": "candidato_nuevo",
        "experiment": "RNA-seq en WT vs ΔrpoH + reportero de ydhQ/yafX-ykfI",
        "readout": "Expresión diferencial y actividad del reportero",
        "caveat": "Módulo nominal y función de virulencia poco específica; revisar contexto.",
    },
    {
        "genome": "subtilis",
        "module_id": "subtilis:sigma28:kw:flagellar",
        "role": "control_positivo",
        "experiment": "TSS mapping/5′RACE + reportero de un operón flagelar",
        "readout": "Actividad del reportero en WT vs ΔsigD",
        "caveat": "Regulón σ28/flagelo canónico; control positivo.",
    },
    {
        "genome": "subtilis",
        "module_id": "subtilis:sigma54:ec:1.8.1.4",
        "role": "candidato_nuevo",
        "experiment": "RNA-seq en WT vs ΔsigL + reportero de bkdB/acoABC",
        "readout": "Expresión y actividad del reportero",
        "caveat": "Módulo FDR del gold auxiliar; no es regulón de predicción.",
    },
    {
        "genome": "subtilis",
        "module_id": "subtilis:sigma38:kw:oxidative_stress",
        "role": "candidato_nuevo",
        "experiment": "RNA-seq en WT vs ΔsigB + reportero de sodA/katX/katE",
        "readout": "Expresión y actividad del reportero",
        "caveat": "σ38 usa PWM de E. coli; el módulo es nominal, no FDR.",
    },
]


def _read(path: Path) -> list[dict[str, str]]:
    if not path.exists():
        return []
    with path.open(encoding="utf-8", errors="replace", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _operon_index(data_root: Path, genome: str) -> dict[str, dict[str, str]]:
    if genome == "subtilis":
        rows = _read(data_root / "dbtbs" / "gt_operons.tsv")
        idx = {}
        for r in rows:
            key = (r.get("operon_name") or r.get("operon_id") or "").strip()
            if key:
                idx[key] = {
                    "contig": "basu168", "start": r.get("start", ""),
                    "end": r.get("end", ""), "strand": r.get("strand", ""),
                    "genes": r.get("gene_names") or r.get("genes", ""),
                }
        return idx
    rows = _read(data_root / "regulation" / genome / "operons.tsv")
    return {r.get("label", "").strip(): r for r in rows if r.get("label")}


def _parse_examples(text: str) -> list[tuple[str, str]]:
    out = []
    for part in str(text or "").split(";"):
        part = part.strip()
        if not part:
            continue
        m = re.match(r"([^()]+)\(([^)]*)\)", part)
        if m:
            out.append((m.group(1).strip(), m.group(2).strip()))
        else:
            out.append((part, ""))
    return out


def build(data_root: Path, modules_root: Path) -> list[dict[str, Any]]:
    module_cache: dict[str, dict[str, dict[str, str]]] = {}
    operon_cache: dict[str, dict[str, dict[str, str]]] = {}
    out = []
    for order, item in enumerate(CURATED, 1):
        genome = item["genome"]
        if genome not in module_cache:
            module_cache[genome] = {
                r.get("module_id", ""): r for r in _read(
                    modules_root / genome / "sigma_modules.tsv")}
        if genome not in operon_cache:
            operon_cache[genome] = _operon_index(data_root, genome)
        mod = module_cache[genome].get(item["module_id"])
        if not mod:
            out.append({
                "priority": order, "role": item["role"], "genome": genome,
                "module_id": item["module_id"], "sigma": "",
                "term": "", "n_operons": "", "tf_names": "",
                "operons": "", "evidence": "module_not_found",
                "experiment": item["experiment"], "readout": item["readout"],
                "caveat": item["caveat"],
            })
            continue
        details = []
        for label, genes in _parse_examples(mod.get("examples", ""))[:3]:
            op = operon_cache[genome].get(label, {})
            if op:
                details.append(
                    f"{label}@{op.get('contig','?')}:{op.get('start','?')}-"
                    f"{op.get('end','?')}({op.get('strand','?')})"
                    f"[{op.get('genes') or genes}]")
            else:
                details.append(f"{label}[{genes}]")
        out.append({
            "priority": order,
            "role": item["role"],
            "genome": genome,
            "module_id": item["module_id"],
            "sigma": mod.get("sigma", ""),
            "sigma_class": mod.get("sigma_class", ""),
            "term_type": mod.get("term_type", ""),
            "term": mod.get("term", ""),
            "term_label": mod.get("term_label", ""),
            "n_operons": mod.get("n_operons", ""),
            "n_genes": mod.get("n_genes", ""),
            "confidence_tier": mod.get("confidence_tier", ""),
            "tf_names": mod.get("tf_names", ""),
            "enrich_direction": mod.get("enrich_direction", ""),
            "enrich_qvalue": mod.get("enrich_qvalue", ""),
            "operons": "; ".join(details),
            "evidence": mod.get("evidence", ""),
            "experiment": item["experiment"],
            "readout": item["readout"],
            "caveat": item["caveat"],
            "status": "hypothesis_prioritized",
        })
    return out


COLS = ["priority", "role", "genome", "module_id", "sigma", "sigma_class",
        "term_type", "term", "term_label", "n_operons", "n_genes",
        "confidence_tier", "tf_names", "enrich_direction", "enrich_qvalue",
        "operons", "evidence", "experiment", "readout", "caveat", "status"]


def _write(path: Path, rows: list[dict[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        fh.write("\t".join(COLS) + "\n")
        for row in rows:
            fh.write("\t".join(str(row.get(c, "")).replace("\t", " ")
                              .replace("\n", " ") for c in COLS) + "\n")


def _report(rows: list[dict[str, Any]]) -> str:
    lines = ["# Dossier de validación sigma", "",
             "10 candidatos curados. No son confirmaciones; son hipótesis con",
             "coordenadas, evidencia y experimento sugerido.", "",
             "| # | rol | sigma | término | operones | experimento |",
             "|---:|---|---|---|---:|---|"]
    for r in rows:
        lines.append(f"| {r['priority']} | {r['role']} | {r['sigma']} | "
                     f"{r['term_type']}:{r['term']} | {r['n_operons']} | "
                     f"{r['experiment']} |")
    lines += ["", "## Cómo leerlo", "",
              "- `control_positivo`: se espera señal; valida el ensayo.",
              "- `control_tf`: control de TF overlap, no de sigma.",
              "- `candidato_nuevo`: hipótesis a revisar; puede ser regulación combinada.",
              "- K-12 no alcanza FDR: los módulos son nominales.",
              "- Subtilis usa gold auxiliar, no regulón de predicción.",
              ""]
    return "\n".join(lines)


def selftest() -> str:
    assert _parse_examples("dnaKJ(dnaK,dnaJ); htpG(htpG)") == [
        ("dnaKJ", "dnaK,dnaJ"), ("htpG", "htpG")]
    assert len(CURATED) == 10
    return "dossier sigma OK"


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--all", action="store_true")
    ap.add_argument("--out", type=Path, default=ROOT / "data" / "sigma" / "validation")
    ap.add_argument("--modules-root", type=Path, default=ROOT / "data" / "sigma" / "modules")
    ap.add_argument("--selftest", action="store_true")
    args = ap.parse_args(argv)
    if args.selftest:
        print(selftest()); return 0
    if not args.all:
        ap.error("indica --all o --selftest")
    data_root = ROOT / "data"
    rows = build(data_root, args.modules_root)
    _write(args.out / "validation_dossier.tsv", rows)
    (args.out / "validation_dossier.md").write_text(_report(rows), encoding="utf-8")
    (args.out / "validation_dossier.json").write_text(
        json.dumps(rows, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(f"dossier: {len(rows)} candidatos -> {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
