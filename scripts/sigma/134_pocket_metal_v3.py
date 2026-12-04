#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Pipeline de pockets metálicos v3: reglas ordinales, sin probabilidades.

Base: ``pocket_multievidence.tsv`` (12.371 pockets) + LMetalSite + catálisis +
alostería + metal curado + pLDDT local + AlphaFill.

Salidas:
    data/sigma/structures/pocket_multievidence_v3.tsv
    data/sigma/structures/metal_candidates_v3.tsv
    data/sigma/structures/pocket_multievidence_v3_summary.json
    docs/POCKET_CANDIDATES_V3.md

Reglas (ver ``docs/POCKET_PIPELINE_V3.md``):
- ``confirmed``: metal curado con identidad posicional.
- ``strong``: LMetalSite >=2 residuos y max_prob >= 0.90.
- ``moderate``: 1 residuo con prob >= 0.90, o >=2 con 0.70-0.90.
- ``weak``: LMetalSite débil, o solo BioMetAll/AlphaFill.
- MIB2 **no** entra como evidencia positiva.
"""
from __future__ import annotations

import argparse
import csv
import json
import re
from collections import Counter
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "data" / "sigma" / "structures"
VERSION = "pocket_metal_v3_2026-11-28"
METALS = {"CA", "MG", "ZN", "FE", "FE2", "MN", "CU", "NI", "CO", "NA", "K",
          "CD", "HG", "SR", "BA", "CS", "RB", "LI", "AL", "MO", "W", "V", "CR"}
COLS = [
    "accession", "tier", "genome", "protein_id", "pocket_rank", "pocket_type",
    "score", "n_pocket_residues", "local_plddt_mean", "catalytic_overlap",
    "catalytic_ecs", "catalytic_strength", "passer_prior", "passer_prob",
    "allopred_prior", "allopred_rank", "allosteric_consensus",
    "biometall_site", "biometall_n_sites", "lmetalsite_site",
    "lmetalsite_n_residues", "lmetalsite_metals", "lmetalsite_max_prob",
    "metal_curated_overlap", "metal_curated_ions", "metal_curated_sources",
    "metal_curated_confidence", "alpha_fill_metals", "metal_evidence_level",
    "functional_support", "candidate_class", "candidate_priority", "reasons",
    "evidence_tier",
]


def cell(value: Any) -> str:
    return "" if value is None else str(value).strip()


def num(value: Any) -> float | None:
    try:
        text = cell(value).replace(",", ".")
        return float(text) if text else None
    except ValueError:
        return None


def yes(value: Any) -> bool:
    return cell(value).lower() in ("true", "1", "yes")


def norm_rank(value: Any) -> str:
    try:
        return str(int(float(cell(value))))
    except (TypeError, ValueError):
        return cell(value)


def alpha_metals(ligand: Any) -> str:
    out = set()
    for token in cell(ligand).split(";"):
        code = token.split("(")[0].strip().upper()
        if code in METALS:
            out.add(code)
    return ";".join(sorted(out))


def evidence_level(row: dict) -> str:
    if num(row.get("metal_curated_overlap")) and num(row.get("metal_curated_overlap")) > 0 \
            and yes(row.get("curated_join_allowed")):
        return "confirmed"
    n = int(num(row.get("lmetalsite_n_residues")) or 0)
    prob = num(row.get("lmetalsite_max_prob"))
    if n >= 2 and prob is not None and prob >= 0.90:
        return "strong"
    if (n >= 1 and prob is not None and prob >= 0.90) or \
            (n >= 2 and prob is not None and 0.70 <= prob < 0.90):
        return "moderate"
    if n >= 1 or yes(row.get("biometall_site")) or cell(row.get("alpha_fill_metals")):
        return "weak"
    return "none"


def functional_support(row: dict) -> str:
    parts = []
    cat = int(num(row.get("catalytic_overlap")) or 0)
    if cat >= 2:
        parts.append("catalytic_strong")
    elif cat == 1:
        parts.append("catalytic_weak")
    if yes(row.get("allosteric_consensus")):
        parts.append("allosteric_consensus")
    elif cell(row.get("passer_prior")) == "high" or cell(row.get("allopred_prior")) == "high":
        parts.append("allosteric_candidate")
    return ";".join(parts) if parts else "none"


def classify(row: dict) -> tuple[str, str, str, str]:
    """Devuelve (nivel, soporte, clase, prioridad)."""
    level = evidence_level(row)
    support = functional_support(row)
    cat = int(num(row.get("catalytic_overlap")) or 0)
    allo = "allosteric" in support
    tier = cell(row.get("evidence_tier"))

    if level == "confirmed":
        return level, support, "metal_confirmed", "P1"
    if level in ("strong", "moderate"):
        if cat > 0 and allo:
            cls = "metal_both"
        elif cat > 0:
            cls = "metal_catalytic"
        elif allo:
            cls = "metal_allosteric"
        else:
            cls = "metal_only"
    elif level == "weak":
        cls = "metal_weak"
    else:
        cls = "none"

    if level == "strong":
        strong_func = cat >= 2 or "allosteric_consensus" in support
        weak_func = cat == 1 or "allosteric_candidate" in support
        if strong_func and tier in ("A", "B"):
            priority = "P2"
        elif strong_func or weak_func:
            priority = "P3"
        elif (num(row.get("lmetalsite_max_prob")) or 0) >= 0.95 and \
                int(num(row.get("lmetalsite_n_residues")) or 0) >= 3:
            priority = "P3"
        else:
            priority = "P4"
    elif level == "moderate":
        priority = "P4" if (cat > 0 or allo) else "P5"
    elif level == "weak":
        priority = "P5"
    else:
        priority = "none"
    return level, support, cls, priority


def reasons(row: dict, level: str, support: str) -> str:
    chunks = []
    if level == "confirmed":
        chunks.append("metal curado posicional")
    if level in ("strong", "moderate", "weak"):
        n = int(num(row.get("lmetalsite_n_residues")) or 0)
        prob = num(row.get("lmetalsite_max_prob"))
        chunks.append(f"LMetalSite {n} res" +
                      (f", prob {prob:.3f}" if prob is not None else ""))
    if support != "none":
        chunks.append(support)
    if cell(row.get("alpha_fill_metals")):
        chunks.append("AlphaFill " + cell(row.get("alpha_fill_metals")))
    return "; ".join(chunks) or "sin evidencia metálica"


def load(path: Path) -> list[dict]:
    with path.open(encoding="utf-8", errors="replace", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def build(mv: list[dict], cross: list[dict], plddt: list[dict],
          curated: list[dict]) -> list[dict]:
    cross_map = {(r["accession"], norm_rank(r["pocket_rank"])): r
                 for r in cross}
    plddt_map = {(r["accession"], norm_rank(r["pocket_rank"])): r
                 for r in plddt}
    cur_map = {(r["accession"], norm_rank(r["pocket_rank"])): r
               for r in curated}
    rows = []
    for row in mv:
        acc = cell(row.get("accession"))
        rank = norm_rank(row.get("pocket_rank"))
        key = (acc, rank)
        c = cross_map.get(key, {})
        p = plddt_map.get(key, {})
        cu = cur_map.get(key, {})
        merged = dict(row)
        merged["pocket_rank"] = rank
        merged["n_pocket_residues"] = cell(c.get("n_pocket_residues") or
                                           cu.get("n_residues_pocket"))
        merged["local_plddt_mean"] = cell(p.get("local_plddt_mean"))
        merged["alpha_fill_metals"] = alpha_metals(row.get("ligand"))
        merged["metal_curated_ions"] = cell(cu.get("ions"))
        merged["metal_curated_sources"] = cell(cu.get("sources"))
        merged["metal_curated_confidence"] = cell(cu.get("max_confidence"))
        level, support, cls, priority = classify(merged)
        merged["metal_evidence_level"] = level
        merged["functional_support"] = support
        merged["candidate_class"] = cls
        merged["candidate_priority"] = priority
        merged["reasons"] = reasons(merged, level, support)
        rows.append(merged)
    order = {"P1": 0, "P2": 1, "P3": 2, "P4": 3, "P5": 4, "none": 9}
    rows.sort(key=lambda r: (order.get(r["candidate_priority"], 9),
                             -float(num(r.get("lmetalsite_max_prob")) or 0),
                             -int(num(r.get("lmetalsite_n_residues")) or 0)))
    return rows


def write(path: Path, rows: list[dict]) -> None:
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=COLS, delimiter="\t",
                                extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow({k: cell(row.get(k)) for k in COLS})


def report(path: Path, rows: list[dict], summary: dict) -> None:
    lines = [
        "# Candidatos metálicos v3",
        "",
        f"Versión {VERSION} · {summary['n_pockets']} pockets · "
        f"{summary['n_candidates']} candidatos P1–P4.",
        "",
        "> Evidencia ordinal y trazable. **No** hay probabilidad compuesta. "
        "MIB2 no entra como evidencia positiva.",
        "",
        "## Niveles",
        "",
        "| nivel | pockets |",
        "|---|---:|",
    ]
    for level, count in summary["by_level"].items():
        lines.append(f"| `{level}` | {count} |")
    lines += ["", "## Prioridades", "", "| prioridad | pockets |", "|---|---:|"]
    for priority, count in summary["by_priority"].items():
        lines.append(f"| {priority} | {count} |")
    lines += ["", "## Clases", "", "| clase | pockets |", "|---|---:|"]
    for cls, count in summary["by_class"].items():
        lines.append(f"| `{cls}` | {count} |")
    lines += [
        "",
        "## Top P2",
        "",
        "| accesión | pocket | nivel | clase | metales | prob | catálisis | tier |",
        "|---|---:|---|---|---|---:|---:|---|",
    ]
    for row in [r for r in rows if r["candidate_priority"] == "P2"][:30]:
        lines.append(
            f"| {row['accession']} | {row['pocket_rank']} | "
            f"{row['metal_evidence_level']} | {row['candidate_class']} | "
            f"{row['lmetalsite_metals']} | {row['lmetalsite_max_prob']} | "
            f"{row['catalytic_overlap']} | {row['evidence_tier']} |")
    lines += [
        "",
        "## Reglas",
        "",
        "- `confirmed`: metal curado + identidad posicional.",
        "- `strong`: LMetalSite ≥2 residuos y max_prob ≥0,90.",
        "- `moderate`: 1 residuo con prob ≥0,90, o ≥2 con 0,70–0,90.",
        "- `weak`: LMetalSite débil, o solo BioMetAll/AlphaFill.",
        "- P2: strong + catálisis fuerte o consenso alostérico + tier A/B.",
        "- MIB2 se usa solo para validación; no sube prioridad.",
        "",
        "## Límites",
        "",
        "1. LMetalSite solo cubre Zn, Ca, Mg y Mn.",
        "2. El metal curado solo existe en 1 pocket (`P77539`).",
        "3. La categoría alostérica incluye candidatos de un solo método.",
        "4. Los umbrales se calibraron con 1 positivo y 9 negativos; son provisionales.",
        "",
    ]
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def selftest() -> str:
    base = {"curated_join_allowed": "True", "metal_curated_overlap": "0",
            "lmetalsite_n_residues": "2", "lmetalsite_max_prob": "0.95",
            "catalytic_overlap": "2", "allosteric_consensus": "True",
            "passer_prior": "low", "allopred_prior": "low",
            "evidence_tier": "A"}
    assert evidence_level(base) == "strong"
    assert classify(base)[3] == "P2"
    assert evidence_level({**base, "lmetalsite_n_residues": "1",
                           "lmetalsite_max_prob": "0.95"}) == "moderate"
    assert evidence_level({**base, "lmetalsite_max_prob": "0.80"}) == "moderate"
    assert evidence_level({**base, "lmetalsite_max_prob": "0.50"}) == "weak"
    assert classify({**base, "metal_curated_overlap": "3"})[3] == "P1"
    assert classify({**base, "catalytic_overlap": "1",
                     "allosteric_consensus": "False",
                     "passer_prior": "high"})[3] == "P3"
    assert classify({**base, "catalytic_overlap": "0",
                     "allosteric_consensus": "False",
                     "passer_prior": "low", "allopred_prior": "low"})[3] == "P4"
    return "pocket metal v3 OK"


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--mv", type=Path, default=BASE / "pocket_multievidence.tsv")
    ap.add_argument("--cross", type=Path,
                    default=BASE / "pocket_catalytic_cross.tsv")
    ap.add_argument("--plddt", type=Path, default=BASE / "pocket_local_plddt.tsv")
    ap.add_argument("--curated", type=Path,
                    default=BASE / "pocket_metal_curated.tsv")
    ap.add_argument("--out", type=Path, default=BASE)
    ap.add_argument("--docs", type=Path, default=ROOT / "docs")
    ap.add_argument("--selftest", action="store_true")
    args = ap.parse_args(argv)
    if args.selftest:
        print(selftest())
        return 0
    rows = build(load(args.mv), load(args.cross), load(args.plddt),
                 load(args.curated))
    write(args.out / "pocket_multievidence_v3.tsv", rows)
    candidates = [r for r in rows if r["candidate_priority"] in
                  ("P1", "P2", "P3", "P4")]
    write(args.out / "metal_candidates_v3.tsv", candidates)
    summary = {
        "version": VERSION,
        "n_pockets": len(rows),
        "n_candidates": len(candidates),
        "by_level": dict(Counter(r["metal_evidence_level"] for r in rows)),
        "by_priority": dict(Counter(r["candidate_priority"] for r in rows)),
        "by_class": dict(Counter(r["candidate_class"] for r in rows)),
        "n_p2": sum(1 for r in rows if r["candidate_priority"] == "P2"),
        "note": ("MIB2 no entra como evidencia positiva; niveles ordinales; "
                 "umbrales provisionales."),
    }
    (args.out / "pocket_multievidence_v3_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8")
    report(args.docs / "POCKET_CANDIDATES_V3.md", rows, summary)
    print(f"pockets {len(rows)} · candidatos {len(candidates)} · "
          f"P2 {summary['n_p2']} · niveles {summary['by_level']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
