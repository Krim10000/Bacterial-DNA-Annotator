#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Contexto genómico y funcional de los candidatos P1–P4.

Reutiliza, sin recalcular:
- ``pocket_multievidence_v3.tsv`` (candidatos),
- ``protein_context_evidence.tsv`` (operón, vecinos, sigma),
- ``kaggler_catalog.tsv`` (descripción UniProt),
- ``data/labels/protein_class/*.tsv`` (clase funcional),
- ``structure_features.tsv`` (features UniProt),
- ``coordination_conservation_p1p4.tsv`` (coordinación/conservación).

Clasifica por palabras clave (metal, transportador, regulador, almacenamiento,
Fe-S, hemo) y por contexto de operón. No es una anotación curada: es una
hipótesis priorizada.

Salidas:
    data/sigma/structures/candidate_context_p1p4.tsv
    data/sigma/structures/candidate_context_summary.json
    docs/POCKET_CANDIDATE_CONTEXT.md
"""
from __future__ import annotations

import argparse
import csv
import glob
import json
import re
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "data" / "sigma" / "structures"
VERSION = "candidate_context_v1_2026-11-28"
METAL_RE = re.compile(
    r"metal|zinc|iron|ferr|manganese|cobalt|nickel|copper|calcium|magnesium|"
    r"metall|ferritin|rubredoxin|ferredoxin|cytochrome|catalase|peroxidase|"
    r"superoxide dismutase|carbonic anhydrase|alkaline phosphatase|"
    r"alcohol dehydrogenase|zinc finger|hemerythrin|hemocyanin|nitrogenase|"
    r"urease|hydrogenase|Fe-S|iron-sulfur|heme", re.I)
TRANSPORT_RE = re.compile(
    r"transport|permease|efflux|uptake|ABC|ZIP|NRAMP|copA|zntA|cus|mer|ars|"
    r"nik|fec|fep|sit|mntH|tro|ybt|pump|channel", re.I)
REGULATOR_RE = re.compile(
    r"regulator|repressor|fur|zur|dtxr|arsR|merR|nikR|cadC|mntR|copY|csoR|"
    r"rcnR|sensor|transcription factor", re.I)
STORAGE_RE = re.compile(r"ferritin|bacterioferritin|dps|storage", re.I)
FES_RE = re.compile(r"Fe-S|iron-sulfur|ferredoxin|rubredoxin|cluster", re.I)
HEME_RE = re.compile(r"heme|cytochrome|hemerythrin|hemocyanin", re.I)
COLS = [
    "accession", "pocket_rank", "genome", "protein_id", "gene_name",
    "protein_class", "description", "uniprot_feature_types",
    "operon_id", "operon_size", "operon_position", "neighbor_left",
    "neighbor_right", "sigma_promoters", "metal_operon_members",
    "metal_neighbor_names", "functional_class", "context_class",
    "functional_priority", "hypothesis", "coordination_priority",
    "conservation_mean", "motifs", "reasons",
]


def cell(value: Any) -> str:
    return "" if value is None else str(value).strip()


def _text(*parts: Any) -> str:
    return " ".join(cell(p) for p in parts if cell(p))


def classify_function(description: Any, gene_name: Any, features: Any,
                      protein_class: Any) -> str:
    text = _text(description, gene_name, features)
    metal = bool(METAL_RE.search(text))
    transport = bool(TRANSPORT_RE.search(text))
    regulator = bool(REGULATOR_RE.search(text))
    storage = bool(STORAGE_RE.search(text))
    fes = bool(FES_RE.search(text))
    heme = bool(HEME_RE.search(text))
    if storage and metal:
        return "metal_storage"
    if metal and transport:
        return "metal_transporter"
    if metal and regulator:
        return "metal_regulator"
    if metal and fes:
        return "metal_FeS"
    if metal and heme:
        return "metal_heme"
    if metal:
        return "metal_enzyme"
    cls = cell(protein_class).lower()
    if cls == "transporter":
        return "transporter_other"
    if cls in ("other_regulator", "sigma_regulator"):
        return "regulator_other"
    if cls == "enzyme_like":
        return "enzyme_other"
    if cls in ("", "unknown"):
        return "hypothetical"
    return cls


def context_class(functional: str, metal_members: int, metal_neighbors: int,
                  operon_size: int, has_context: bool) -> str:
    if not has_context:
        return "no_context"
    if metal_members > 0:
        return "metal_homeostasis_cluster"
    if functional.startswith("metal_") and operon_size > 1:
        return "metal_gene_in_operon"
    if functional.startswith("metal_"):
        return "isolated_metal_gene"
    if metal_neighbors > 0:
        return "neighbor_metal"
    return "no_metal_context"


def priority(functional: str, context: str) -> str:
    if functional.startswith("metal_") and context in (
            "metal_homeostasis_cluster", "metal_gene_in_operon"):
        return "A"
    if functional.startswith("metal_") or context in (
            "metal_homeostasis_cluster", "neighbor_metal"):
        return "B"
    return "C"


def hypothesis(functional: str, context: str) -> str:
    if functional == "metal_transporter" and context == "metal_homeostasis_cluster":
        return "transportador de metal en clúster de homeostasis"
    if functional == "metal_regulator" and context == "metal_homeostasis_cluster":
        return "regulador de homeostasis junto a genes de metal"
    if functional.startswith("metal_") and context in (
            "metal_homeostasis_cluster", "metal_gene_in_operon"):
        return "gen metal-dependiente en operón con otros genes de metal"
    if functional.startswith("metal_"):
        return "posible proteína metal-dependiente aislada"
    if context == "metal_homeostasis_cluster":
        return "gen no metálico en clúster de homeostasis"
    return "sin contexto metálico claro"


def load_tsv(path: Path) -> list[dict]:
    with path.open(encoding="utf-8", errors="replace", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def load_protein_classes(genomes: set[str]) -> dict[tuple[str, str], dict]:
    lookup = {}
    for path in glob.glob(str(ROOT / "data" / "labels" / "protein_class" / "*.tsv")):
        try:
            with open(path, encoding="utf-8", errors="replace", newline="") as fh:
                for row in csv.DictReader(fh, delimiter="\t"):
                    if cell(row.get("genome")) not in genomes:
                        continue
                    key = (cell(row.get("genome")), cell(row.get("protein_id")))
                    if key[0] and key[1] and key not in lookup:
                        lookup[key] = row
        except OSError:
            continue
    return lookup


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--v3", type=Path, default=BASE / "pocket_multievidence_v3.tsv")
    ap.add_argument("--context", type=Path,
                    default=BASE / "protein_context_evidence.tsv")
    ap.add_argument("--catalog", type=Path, default=BASE / "kaggler_catalog.tsv")
    ap.add_argument("--features", type=Path, default=BASE / "structure_features.tsv")
    ap.add_argument("--coordination", type=Path,
                    default=BASE / "coordination_conservation_p1p4.tsv")
    ap.add_argument("--out", type=Path, default=BASE)
    ap.add_argument("--docs", type=Path, default=ROOT / "docs")
    ap.add_argument("--selftest", action="store_true")
    args = ap.parse_args(argv)
    if args.selftest:
        base = {"description": "zinc transporter", "gene_name": "zntA",
                "features": "Metal-binding", "protein_class": "transporter"}
        assert classify_function(**base) == "metal_transporter"
        assert classify_function(description="ferritin", gene_name="ftnA",
                                 features="", protein_class="enzyme_like") == "metal_storage"
        assert classify_function(description="kinase", gene_name="kin",
                                 features="", protein_class="enzyme_like") == "enzyme_other"
        assert context_class("metal_transporter", 2, 0, 5, True) == "metal_homeostasis_cluster"
        assert context_class("hypothetical", 0, 0, 5, True) == "no_metal_context"
        assert priority("metal_enzyme", "metal_gene_in_operon") == "A"
        print("candidate context OK")
        return 0

    v3 = [r for r in load_tsv(args.v3)
          if r.get("candidate_priority") in ("P1", "P2", "P3", "P4")]
    context = load_tsv(args.context)
    catalog = {r["accession"]: r for r in load_tsv(args.catalog)}
    features = {r["accession"]: r for r in load_tsv(args.features)}
    coord = {(r["accession"], r["pocket_rank"]): r
             for r in load_tsv(args.coordination)} if args.coordination.is_file() else {}
    ctx_by_key = {(r["genome"], r["protein_id"]): r for r in context}
    # miembros de operón + descripción por proteína
    members: dict[str, list[dict]] = defaultdict(list)
    for row in context:
        if row.get("operon_id"):
            members[row["operon_id"]].append(row)
    catalog_by_key = {(r["genome"], r["protein_id"]): r
                      for r in catalog.values()}
    genomes = {r["genome"] for r in v3 if r.get("genome")}
    pc_lookup = load_protein_classes(genomes)

    rows = []
    for row in v3:
        acc = row["accession"]
        rank = row["pocket_rank"]
        key = (row.get("genome", ""), row.get("protein_id", ""))
        ctx = ctx_by_key.get(key, {})
        cat = catalog.get(acc, {})
        feat = features.get(acc, {})
        pc = pc_lookup.get(key, {})
        cls = classify_function(cat.get("description"), ctx.get("gene_name"),
                                feat.get("uniprot_feature_types"),
                                pc.get("protein_class"))
        op_id = ctx.get("operon_id", "")
        op_size = int(float(ctx.get("operon_size") or 0)) if ctx.get("operon_size") else 0
        metal_members = []
        if op_id:
            for member in members.get(op_id, []):
                if member.get("protein_id") == ctx.get("protein_id"):
                    continue
                mcat = catalog_by_key.get((member.get("genome", ""),
                                           member.get("protein_id", "")), {})
                mpc = pc_lookup.get((member.get("genome", ""),
                                     member.get("protein_id", "")), {})
                text = _text(member.get("gene_name"), mcat.get("description"),
                             mpc.get("protein_class"))
                if METAL_RE.search(text):
                    metal_members.append(member.get("gene_name") or
                                         member.get("protein_id", "?"))
        neighbor_names = []
        for name in (ctx.get("neighbor_left"), ctx.get("neighbor_right")):
            if cell(name) and METAL_RE.search(cell(name)):
                neighbor_names.append(cell(name))
        has_context = bool(op_id or ctx.get("neighbor_left") or ctx.get("neighbor_right"))
        cclass = context_class(cls, len(metal_members), len(neighbor_names),
                               op_size, has_context)
        prio = priority(cls, cclass)
        coord_row = coord.get((acc, rank), {})
        reasons = []
        if cls.startswith("metal_"):
            reasons.append("función " + cls)
        if metal_members:
            reasons.append("operón con " + ",".join(metal_members[:5]))
        if neighbor_names:
            reasons.append("vecinos " + ",".join(neighbor_names[:5]))
        rows.append({
            "accession": acc, "pocket_rank": rank,
            "genome": row.get("genome", ""), "protein_id": row.get("protein_id", ""),
            "gene_name": ctx.get("gene_name", ""),
            "protein_class": pc.get("protein_class", ""),
            "description": cat.get("description", ""),
            "uniprot_feature_types": feat.get("uniprot_feature_types", ""),
            "operon_id": op_id, "operon_size": op_size,
            "operon_position": ctx.get("operon_position", ""),
            "neighbor_left": ctx.get("neighbor_left", ""),
            "neighbor_right": ctx.get("neighbor_right", ""),
            "sigma_promoters": ctx.get("sigma_promoters", ""),
            "metal_operon_members": ";".join(metal_members),
            "metal_neighbor_names": ";".join(neighbor_names),
            "functional_class": cls, "context_class": cclass,
            "functional_priority": prio, "hypothesis": hypothesis(cls, cclass),
            "coordination_priority": coord_row.get("coordination_priority", ""),
            "conservation_mean": coord_row.get("conservation_mean", ""),
            "motifs": coord_row.get("motifs", ""),
            "reasons": "; ".join(reasons) or "sin evidencia contextual",
        })
    order = {"A": 0, "B": 1, "C": 2}
    rows.sort(key=lambda r: (order.get(r["functional_priority"], 9),
                             -float(r["conservation_mean"] or 0),
                             r["accession"]))
    with (args.out / "candidate_context_p1p4.tsv").open(
            "w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=COLS, delimiter="\t",
                                extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)
    summary = {
        "version": VERSION,
        "n_pockets": len(rows),
        "n_proteins": len({r["accession"] for r in rows}),
        "n_genomes": len({r["genome"] for r in rows if r["genome"]}),
        "by_function": dict(Counter(r["functional_class"] for r in rows)),
        "by_context": dict(Counter(r["context_class"] for r in rows)),
        "by_priority": dict(Counter(r["functional_priority"] for r in rows)),
        "note": ("Clasificación por palabras clave y operón; hipótesis, no "
                 "anotación curada."),
    }
    (args.out / "candidate_context_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8")

    lines = [
        "# Contexto genómico y funcional de candidatos P1–P4",
        "",
        f"Versión {VERSION} · {summary['n_pockets']} pockets · "
        f"{summary['n_proteins']} proteínas · {summary['n_genomes']} genomas.",
        "",
        "> Clasificación por palabras clave y operón. Es una **hipótesis "
        "priorizada**, no una anotación curada.",
        "",
        "## Clases funcionales",
        "",
        "| clase | pockets |",
        "|---|---:|",
    ]
    for key, value in sorted(summary["by_function"].items(), key=lambda kv: -kv[1]):
        lines.append(f"| `{key}` | {value} |")
    lines += ["", "## Contexto", "", "| contexto | pockets |", "|---|---:|"]
    for key, value in sorted(summary["by_context"].items(), key=lambda kv: -kv[1]):
        lines.append(f"| `{key}` | {value} |")
    lines += ["", "## Prioridad", "", "| prioridad | pockets |", "|---|---:|"]
    for key in ("A", "B", "C"):
        lines.append(f"| {key} | {summary['by_priority'].get(key, 0)} |")
    lines += [
        "",
        "## Top A",
        "",
        "| accesión | pocket | función | contexto | hipótesis | operón |",
        "|---|---:|---|---|---|---:|",
    ]
    for row in [r for r in rows if r["functional_priority"] == "A"][:30]:
        lines.append(
            f"| {row['accession']} | {row['pocket_rank']} | "
            f"{row['functional_class']} | {row['context_class']} | "
            f"{row['hypothesis']} | {row['operon_size']} |")
    lines += [
        "",
        "## Límites",
        "",
        "1. Las clases salen de palabras clave en descripción/clase, no de "
        "anotación manual.",
        "2. `protein_class` falta para 188 de los 453 pockets; se usa "
        "`hypothetical`.",
        "3. El contexto de operón viene de `protein_context_evidence.tsv`; no "
        "se recalculó.",
        "4. Un clúster de homeostasis no prueba que el pocket una metal.",
        "",
    ]
    (args.docs / "POCKET_CANDIDATE_CONTEXT.md").write_text(
        "\n".join(lines), encoding="utf-8")
    print(f"pockets {len(rows)} · A {summary['by_priority'].get('A', 0)} · "
          f"B {summary['by_priority'].get('B', 0)} · "
          f"C {summary['by_priority'].get('C', 0)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
