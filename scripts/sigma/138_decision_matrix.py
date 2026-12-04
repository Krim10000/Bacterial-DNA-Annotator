#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Matriz de decisión 138: cruza candidatos, metal, coordinación, contexto,
ecología y bioseguridad para TODOS los P1–P4.

No elige 10–20: prepara una fila por candidato con toda la información, un
bucket de decisión y los desconocidos explícitos, para que el usuario filtre.

Salidas:
    data/sigma/structures/candidate_decision_matrix.tsv
    data/sigma/structures/candidate_decision_matrix_summary.json
    docs/POCKET_DECISION_MATRIX.md
"""
from __future__ import annotations

import argparse
import csv
import json
from collections import Counter
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "data" / "sigma" / "structures"
CUR = ROOT / "data" / "curation" / "organism_curation.tsv"
VERSION = "candidate_decision_v1_2026-11-28"
COLS = [
    "accession", "pocket_rank", "genome", "protein_id", "gene_name",
    "organism", "phylum", "candidate_priority", "metal_evidence_level",
    "candidate_class", "functional_class", "context_class",
    "coordination_priority", "conservation_mean", "motifs",
    "lifestyle_curated", "host", "culture_status", "risk_flag", "bsl",
    "risk_group", "culture_feasibility", "knowledge_status",
    "decision_bucket", "unknowns", "assay_options", "hypothesis",
    "sources", "curation_notes", "decision",
]


def cell(value: Any) -> str:
    return "" if value is None else str(value).strip()


def load(path: Path) -> list[dict]:
    with path.open(encoding="utf-8", errors="replace", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def knowledge(functional: str) -> str:
    if functional.startswith("metal_"):
        return "metal_annotation"
    if functional == "hypothetical":
        return "unknown_function"
    return "annotated_other"


def unknowns(row: dict) -> str:
    out = []
    if row["risk_flag"] == "review":
        out.append("risk/BSL")
    if row["culture_status"] == "unknown":
        out.append("culture")
    if row["lifestyle_curated"] == "unknown":
        out.append("lifestyle")
    if row["functional_class"] in ("hypothetical", "metal_enzyme"):
        out.append("substrate")
    out.append("metal_in_vivo")
    if row["functional_class"] == "hypothetical":
        out.append("function")
    return ";".join(dict.fromkeys(out))


def assay(functional: str) -> str:
    if functional == "metal_enzyme":
        return "ICP-MS; actividad enzimática; mutantes de coordinación; ITC"
    if functional == "metal_transporter":
        return "unión/transporte; ITC; mutantes"
    if functional == "metal_regulator":
        return "EMSA/ITC; mutantes"
    if functional == "metal_storage":
        return "ICP-MS; ITC; mutantes"
    if functional == "hypothetical":
        return "expresión; ICP-MS; mutantes; estructura"
    return "ensayo según clase funcional"


def bucket(row: dict) -> str:
    if row["risk_flag"] == "bsl_ge_2":
        return "exclude_risk"
    if row["risk_flag"] == "review":
        return "review_risk"
    if row["culture_status"] == "not_cultivable" or \
            row["culture_feasibility"] == "heterologous":
        return "heterologous"
    metal_func = row.get("functional_class", "").startswith("metal_")
    coord_ok = row.get("coordination_priority") in ("A", "B")
    context_ok = row.get("context_class") in ("metal_homeostasis_cluster",
                                              "metal_gene_in_operon")
    if row["risk_flag"] == "low" and row["culture_status"] == "cultivable" \
            and row["candidate_priority"] in ("P2", "P3") \
            and ((metal_func and coord_ok)
                 or (context_ok and (metal_func or row["candidate_priority"] == "P2"))):
        return "ready"
    return "exploratory"


def build(v3: list[dict], context: list[dict], curation: list[dict]) -> list[dict]:
    ctx = {(r["accession"], r["pocket_rank"]): r for r in context}
    cur = {r["genome"]: r for r in curation}
    rows = []
    for v in v3:
        key = (v["accession"], v["pocket_rank"])
        c = ctx.get(key, {})
        u = cur.get(v.get("genome", ""), {})
        row = {
            "accession": v["accession"], "pocket_rank": v["pocket_rank"],
            "genome": v.get("genome", ""), "protein_id": v.get("protein_id", ""),
            "gene_name": c.get("gene_name", ""),
            "organism": u.get("organism", "unknown"),
            "phylum": u.get("phylum", "unknown"),
            "candidate_priority": v.get("candidate_priority", ""),
            "metal_evidence_level": v.get("metal_evidence_level", ""),
            "candidate_class": v.get("candidate_class", ""),
            "functional_class": c.get("functional_class", "unknown"),
            "context_class": c.get("context_class", "unknown"),
            "coordination_priority": c.get("coordination_priority", ""),
            "conservation_mean": c.get("conservation_mean", ""),
            "motifs": c.get("motifs", ""),
            "lifestyle_curated": u.get("lifestyle_curated", "unknown"),
            "host": u.get("host", "unknown"),
            "culture_status": u.get("culture_status", "unknown"),
            "risk_flag": u.get("risk_flag", "review"),
            "bsl": u.get("bsl", "unknown"),
            "risk_group": u.get("risk_group", "unknown"),
            "culture_feasibility": u.get("culture_feasibility", "unknown"),
            "hypothesis": c.get("hypothesis", ""),
            "sources": ";".join(filter(None, [
                "v3", "coordination" if c else "", "context" if c else "",
                u.get("source", ""), u.get("source_url", ""),
            ])),
            "curation_notes": u.get("notes", ""),
            "decision": "",
        }
        row["knowledge_status"] = knowledge(row["functional_class"])
        row["decision_bucket"] = bucket(row)
        row["unknowns"] = unknowns(row)
        row["assay_options"] = assay(row["functional_class"])
        rows.append(row)
    order = {"ready": 0, "heterologous": 1, "review_risk": 2,
             "exclude_risk": 3, "exploratory": 4}
    rows.sort(key=lambda r: (order.get(r["decision_bucket"], 9),
                             -float(r["conservation_mean"] or 0),
                             r["accession"]))
    return rows


def write(path: Path, rows: list[dict]) -> None:
    with path.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=COLS, delimiter="\t",
                           extrasaction="ignore")
        w.writeheader(); w.writerows(rows)


def report(path: Path, rows: list[dict], summary: dict) -> None:
    lines = [
        "# Matriz de decisión de candidatos metálicos",
        "",
        f"Versión {VERSION} · {summary['n_rows']} candidatos P1–P4.",
        "",
        "> Esta matriz **no elige por ti**. Cruza toda la información, marca "
        "riesgos y desconocidos, y deja `decision` vacía para que el usuario "
        "decida. No se debe cultivar nada con `risk_flag != low`.",
        "",
        "## Buckets",
        "",
        "| bucket | filas |",
        "|---|---:|",
    ]
    for key, value in summary["by_bucket"].items():
        lines.append(f"| `{key}` | {value} |")
    lines += ["", "## Riesgo", "", "| risk_flag | filas |", "|---|---:|"]
    for key, value in summary["by_risk"].items():
        lines.append(f"| `{key}` | {value} |")
    lines += ["", "## Función", "", "| clase | filas |", "|---|---:|"]
    for key, value in summary["by_function"].items():
        lines.append(f"| `{key}` | {value} |")
    lines += [
        "",
        "## Top `ready`",
        "",
        "| accesión | pocket | organismo | función | coordinación | contexto | conservación |",
        "|---|---:|---|---|---|---|---:|",
    ]
    for row in [r for r in rows if r["decision_bucket"] == "ready"][:30]:
        lines.append(
            f"| {row['accession']} | {row['pocket_rank']} | "
            f"{row['organism']} | {row['functional_class']} | "
            f"{row['coordination_priority']} | {row['context_class']} | "
            f"{row['conservation_mean'] or '—'} |")
    lines += [
        "",
        "## Reglas",
        "",
        "- `exclude_risk`: BSL≥2. Solo metadatos.",
        "- `review_risk`: BSL/riesgo desconocido o discrepante. No asumir BSL-1.",
        "- `heterologous`: no cultivable; expresión heteróloga.",
        "- `ready`: riesgo bajo + cultivable + P2/P3 + coordinación/contexto.",
        "- `exploratory`: el resto; el usuario decide.",
        "",
        "## Seguridad",
        "",
        "`risk_flag != low` no es una autorización para cultivar. La decisión "
        "final requiere evaluación de bioseguridad local.",
        "",
    ]
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def selftest() -> str:
    base = {"risk_flag": "low", "culture_status": "cultivable",
            "culture_feasibility": "direct", "candidate_priority": "P2",
            "coordination_priority": "A", "functional_class": "metal_enzyme",
            "context_class": "metal_gene_in_operon"}
    assert bucket(base) == "ready"
    assert bucket({**base, "functional_class": "ribosomal",
                   "context_class": "no_metal_context"}) == "exploratory"
    assert bucket({**base, "risk_flag": "bsl_ge_2"}) == "exclude_risk"
    assert bucket({**base, "risk_flag": "review"}) == "review_risk"
    assert bucket({**base, "culture_status": "not_cultivable"}) == "heterologous"
    assert knowledge("metal_enzyme") == "metal_annotation"
    assert knowledge("hypothetical") == "unknown_function"
    assert "risk/BSL" in unknowns({**base, "risk_flag": "review",
                                   "lifestyle_curated": "unknown",
                                   "functional_class": "hypothetical"})
    return "candidate decision OK"


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--v3", type=Path, default=BASE / "pocket_multievidence_v3.tsv")
    ap.add_argument("--context", type=Path,
                    default=BASE / "candidate_context_p1p4.tsv")
    ap.add_argument("--curation", type=Path, default=CUR)
    ap.add_argument("--out", type=Path, default=BASE)
    ap.add_argument("--docs", type=Path, default=ROOT / "docs")
    ap.add_argument("--selftest", action="store_true")
    args = ap.parse_args(argv)
    if args.selftest:
        print(selftest())
        return 0
    v3 = [r for r in load(args.v3)
          if r.get("candidate_priority") in ("P1", "P2", "P3", "P4")]
    context = load(args.context)
    curation = load(args.curation)
    rows = build(v3, context, curation)
    write(args.out / "candidate_decision_matrix.tsv", rows)
    summary = {
        "version": VERSION,
        "n_rows": len(rows),
        "n_proteins": len({r["accession"] for r in rows}),
        "by_bucket": dict(Counter(r["decision_bucket"] for r in rows)),
        "by_risk": dict(Counter(r["risk_flag"] for r in rows)),
        "by_function": dict(Counter(r["functional_class"] for r in rows)),
        "by_knowledge": dict(Counter(r["knowledge_status"] for r in rows)),
        "note": ("Matriz de decisión; no selección automática. decision vacía "
                 "para el usuario."),
    }
    (args.out / "candidate_decision_matrix_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8")
    report(args.docs / "POCKET_DECISION_MATRIX.md", rows, summary)
    print(f"filas {len(rows)} · buckets {summary['by_bucket']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
