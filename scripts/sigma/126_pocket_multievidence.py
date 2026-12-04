#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Integración multi-evidencia por pocket (P2Rank + capas disponibles).

Une, por ``(accession, pocket_rank)``:

- catálisis (117, EnzyMM/M-CSA);
- metal curado (MetalPDB/BioLiP/UniProt, con filtro de identidad 125);
- metal predicho (BioMetAll por pocket, evidencia débil);
- alostería (PASSer 118, AlloPred 119 y consenso 120);
- ligando AlphaFill (nivel proteína);
- identidad estructura↔UniProt (125).

No inventa una probabilidad única. Escribe ``pocket_class`` multi-label,
``primary_class`` y ``evidence_tier`` (A/B/C/D) con las fuentes que contribuyen.

Salidas:
    data/sigma/structures/pocket_multievidence.tsv
    data/sigma/structures/pocket_multievidence_summary.json
    data/sigma/structures/pocket_multievidence_report.md

Uso:
    python scripts/sigma/126_pocket_multievidence.py
    python scripts/sigma/126_pocket_multievidence.py --selftest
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

VERSION = "multievidence_v1_2026-11-27"
COLS = [
    "accession", "tier", "genome", "protein_id", "pocket_rank", "score",
    "local_class", "pocket_type", "catalytic_overlap", "catalytic_ecs",
    "catalytic_strength", "metal_curated_overlap", "metal_curated_ions",
    "metal_curated_sources", "metal_curated_confidence", "biometall_site",
    "biometall_n_sites", "biometall_n_site_residues", "biometall_confidence",
    "lmetalsite_site", "lmetalsite_n_residues", "lmetalsite_metals",
    "lmetalsite_max_prob",
    "passer_prior", "passer_prob", "allopred_prior", "allopred_rank",
    "allosteric_consensus", "ligand", "identity_class", "curated_join_allowed",
    "pocket_class", "primary_class", "evidence_tier", "sources", "notes",
]

PRIORITY = ("metal", "catalytic", "allosteric", "allosteric_candidate",
            "metal_weak", "ligand", "unknown")


def _cell(value: Any) -> str:
    return "" if value is None else str(value).strip()


def _norm_rank(value: Any) -> str:
    try:
        return str(int(float(str(value).strip())))
    except (TypeError, ValueError):
        return _cell(value)


def _yes(value: Any) -> bool:
    return _cell(value).lower() in ("true", "1", "yes", "y", "si", "sí")


def _to_int(value: Any, default: int = 0) -> int:
    try:
        return int(float(str(value).strip()))
    except (TypeError, ValueError):
        return default


def _load(path: Path, key: tuple[str, ...]) -> dict[tuple, dict]:
    out: dict[tuple, dict] = {}
    if not path.is_file():
        return out
    with path.open(encoding="utf-8", errors="replace", newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            parts = []
            for column in key:
                parts.append(_norm_rank(row.get(column))
                             if column == "pocket_rank"
                             else _cell(row.get(column)))
            out[tuple(parts)] = row
    return out


def integrate(cross_rows: list[dict], metal: dict, biometall: dict,
              passer: dict, allopred: dict, consensus: dict,
              identity: dict, lmetalsite: dict | None = None) -> list[dict]:
    """Combina las capas en una fila por pocket (función pura)."""
    rows = []
    for cross in cross_rows:
        acc = _cell(cross.get("accession"))
        rank = _norm_rank(cross.get("pocket_rank"))
        ident = identity.get((acc,), {})
        curated_ok = _yes(ident.get("curated_join_allowed"))

        classes: list[str] = []
        sources: set[str] = {"P2Rank"}
        notes: list[str] = []

        catalytic = _to_int(cross.get("catalytic_overlap"))
        strength = _cell(cross.get("evidence_strength"))
        if catalytic > 0:
            classes.append("catalytic")
            sources.add("EnzyMM/M-CSA")

        metal_row = metal.get((acc, rank), {})
        metal_overlap = _to_int(metal_row.get("n_metal_overlap"))
        metal_curated = False
        if metal_overlap > 0:
            if curated_ok:
                metal_curated = True
                classes.append("metal")
                sources.add("MetalPDB/BioLiP/UniProt")
            else:
                notes.append("metal curado no posicional: identidad no válida")

        bio = biometall.get((acc, rank), {})
        n_sites = _to_int(bio.get("n_sites"))
        if n_sites > 0:
            classes.append("metal_weak")
            sources.add("BioMetAll")

        lmeta = (lmetalsite or {}).get((acc, rank), {})
        lm_site = _yes(lmeta.get("has_lmetalsite_site"))
        if lm_site:
            classes.append("metal_weak")
            sources.add("LMetalSite")
            notes.append("LMetalSite: evidencia débil")

        pas = passer.get((acc, rank), {})
        allo = allopred.get((acc, rank), {})
        p_high = _cell(pas.get("allosteric_prior")) == "high"
        a_high = _cell(allo.get("allosteric_prior")) == "high"
        cons = consensus.get((acc,), {})
        consensus_flag = (
            _yes(cons.get("agreement_top"))
            and not _yes(cons.get("passer_top_overlaps_catalytic"))
            and not _yes(cons.get("allopred_top_overlaps_catalytic")))
        both_high = p_high and a_high
        if consensus_flag and both_high:
            classes.append("allosteric")
            sources.add("PASSer/AlloPred")
        elif p_high or a_high:
            classes.append("allosteric_candidate")
            sources.add("PASSer" if p_high else "AlloPred")

        ligand = _cell(cross.get("ligand"))
        if ligand and ligand != "not_available":
            classes.append("ligand")
            sources.add("AlphaFill")
            notes.append("ligando AlphaFill a nivel proteína")

        uniq = [c for c in dict.fromkeys(classes)]
        primary = next((c for c in PRIORITY if c in uniq), "unknown")

        if _cell(cross.get("local_class")) == "low":
            tier = "D"
            notes.append("pLDDT local bajo")
        elif metal_curated or catalytic >= 3 or (consensus_flag and both_high):
            tier = "A"
        elif catalytic in (1, 2) or p_high or a_high:
            tier = "B"
        else:
            tier = "C"

        rows.append({
            "accession": acc,
            "tier": _cell(cross.get("tier")),
            "genome": _cell(cross.get("genome")),
            "protein_id": _cell(cross.get("protein_id")),
            "pocket_rank": rank,
            "score": _cell(cross.get("score")),
            "local_class": _cell(cross.get("local_class")),
            "pocket_type": _cell(cross.get("pocket_type")),
            "catalytic_overlap": catalytic,
            "catalytic_ecs": _cell(cross.get("catalytic_ecs")),
            "catalytic_strength": strength,
            "metal_curated_overlap": metal_overlap,
            "metal_curated_ions": _cell(metal_row.get("ions")),
            "metal_curated_sources": _cell(metal_row.get("sources")),
            "metal_curated_confidence": _cell(metal_row.get("max_confidence")),
            "biometall_site": n_sites > 0,
            "biometall_n_sites": n_sites,
            "biometall_n_site_residues": _to_int(bio.get("n_site_residues")),
            "biometall_confidence": _cell(bio.get("confidence_rank")),
            "lmetalsite_site": lm_site,
            "lmetalsite_n_residues": _to_int(lmeta.get("n_lmetalsite_residues")),
            "lmetalsite_metals": _cell(lmeta.get("lmetalsite_metals")),
            "lmetalsite_max_prob": _cell(lmeta.get("lmetalsite_max_prob")),
            "passer_prior": _cell(pas.get("allosteric_prior")),
            "passer_prob": _cell(pas.get("passer_prob")),
            "allopred_prior": _cell(allo.get("allosteric_prior")),
            "allopred_rank": _cell(allo.get("allopred_rank")),
            "allosteric_consensus": ("yes" if consensus_flag and both_high
                                     else ""),
            "ligand": ligand,
            "identity_class": _cell(ident.get("identity_class")),
            "curated_join_allowed": curated_ok,
            "pocket_class": ";".join(uniq) if uniq else "unknown",
            "primary_class": primary,
            "evidence_tier": tier,
            "sources": ";".join(sorted(sources)),
            "notes": "; ".join(notes),
        })
    return rows


def summarize(rows: list[dict]) -> dict:
    by_tier = Counter(r["evidence_tier"] for r in rows)
    by_primary = Counter(r["primary_class"] for r in rows)
    class_counts: Counter = Counter()
    for row in rows:
        for name in row["pocket_class"].split(";"):
            class_counts[name] += 1
    metal_curated = [r for r in rows if r["metal_curated_overlap"] > 0
                     and r["curated_join_allowed"]]
    return {
        "version": VERSION,
        "n_pockets": len(rows),
        "n_structures": len({r["accession"] for r in rows}),
        "by_evidence_tier": dict(sorted(by_tier.items())),
        "by_primary_class": dict(sorted(by_primary.items())),
        "by_class": dict(sorted(class_counts.items())),
        "n_metal_curated": len(metal_curated),
        "n_metal_weak": class_counts.get("metal_weak", 0),
        "n_metal_lmetalsite": sum(1 for r in rows if r["lmetalsite_site"]),
        "n_catalytic": class_counts.get("catalytic", 0),
        "n_allosteric": class_counts.get("allosteric", 0),
        "n_allosteric_candidate": class_counts.get("allosteric_candidate", 0),
        "n_ligand": class_counts.get("ligand", 0),
        "coverage": {
            "biometall_pockets": sum(1 for r in rows if r["biometall_site"]),
            "lmetalsite_pockets": sum(1 for r in rows if r["lmetalsite_site"]),
            "passer_pockets": sum(1 for r in rows if r["passer_prior"]),
            "allopred_pockets": sum(1 for r in rows if r["allopred_prior"]),
        },
        "rule": ("metal = metal curado con identidad posicional; BioMetAll solo "
                 "entra como metal_weak y no sube el score; tier A = curado "
                 "posicional, catálisis fuerte o consenso alostérico; D = pLDDT "
                 "local bajo."),
    }


def write_report(path: Path, summary: dict) -> None:
    lines = [
        "# Integración multi-evidencia por pocket",
        "",
        f"Versión {summary['version']} · {summary['n_pockets']} pockets · "
        f"{summary['n_structures']} estructuras.",
        "",
        "> Cada fila conserva las fuentes que contribuyen. `evidence_tier` es "
        "ordinal y auditable; no es una probabilidad.",
        "",
        "## Pockets por tier",
        "",
        "| tier | pockets |",
        "|---|---:|",
    ]
    for tier in ("A", "B", "C", "D"):
        lines.append(f"| {tier} | {summary['by_evidence_tier'].get(tier, 0)} |")
    lines += [
        "",
        "## Clase primaria",
        "",
        "| clase | pockets |",
        "|---|---:|",
    ]
    for name, count in summary["by_primary_class"].items():
        lines.append(f"| `{name}` | {count} |")
    lines += [
        "",
        "## Evidencia por capa",
        "",
        "| capa | pockets |",
        "|---|---:|",
        f"| catálisis (M-CSA) | {summary['n_catalytic']} |",
        f"| metal curado (posicional) | {summary['n_metal_curated']} |",
        f"| metal BioMetAll (débil) | {summary['n_metal_weak']} |",
        f"| metal LMetalSite (débil) | {summary['n_metal_lmetalsite']} |",
        f"| alostería (consenso) | {summary['n_allosteric']} |",
        f"| alostería (un método) | {summary['n_allosteric_candidate']} |",
        f"| ligando AlphaFill | {summary['n_ligand']} |",
        "",
        "## Reglas",
        "",
        "1. `metal` exige metal curado **y** identidad posicional válida.",
        "2. BioMetAll solo produce `metal_weak`; **no** sube el score.",
        "3. `allosteric` exige consenso PASSer+AlloPred distinto del catalítico, "
        "o ambos métodos en `high`.",
        "4. `ligand` es a nivel proteína (AlphaFill), no prueba de que el ion "
        "esté en ese pocket.",
        "5. `tier D` = pLDDT local bajo: no interpretar la evidencia.",
        "",
        "## Límites",
        "",
        "- El test metal vs control de BioMetAll fue negativo (45,0 % vs 42,9 % "
        "de pockets con sitio); por eso no se usa como clase `metal`.",
        "- Los joins curados solo son válidos en 10 estructuras `positional`.",
        "- Los pockets sin evidencia quedan en `unknown`/tier C, no se borran.",
        "",
    ]
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def _write(path: Path, rows: list[dict], cols: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        fh.write("\t".join(cols) + "\n")
        for row in rows:
            fh.write("\t".join(
                str(row.get(col, "")).replace("\t", " ").replace("\n", " ")
                for col in cols) + "\n")


def selftest() -> str:
    cross = [
        {"accession": "P1", "pocket_rank": "1", "tier": "A", "genome": "g",
         "protein_id": "p", "score": "9", "local_class": "high",
         "pocket_type": "catalytic", "catalytic_overlap": "3",
         "catalytic_ecs": "1.1.1.1", "evidence_strength": "strong",
         "ligand": "not_available"},
        {"accession": "P2", "pocket_rank": "1", "tier": "A", "genome": "g",
         "protein_id": "p", "score": "9", "local_class": "high",
         "pocket_type": "unknown", "catalytic_overlap": "0",
         "catalytic_ecs": "", "evidence_strength": "none",
         "ligand": "ZN(1abc)"},
        {"accession": "P3", "pocket_rank": "1", "tier": "A", "genome": "g",
         "protein_id": "p", "score": "9", "local_class": "low",
         "pocket_type": "unknown", "catalytic_overlap": "0",
         "catalytic_ecs": "", "evidence_strength": "none",
         "ligand": "not_available"},
    ]
    identity = {("P1",): {"identity_class": "none", "curated_join_allowed": "False"},
                ("P2",): {"identity_class": "positional", "curated_join_allowed": "True"},
                ("P3",): {"identity_class": "none", "curated_join_allowed": "False"}}
    metal = {("P2", "1"): {"n_metal_overlap": "2", "ions": "Zn",
                           "sources": "uniprot", "max_confidence": ""}}
    biometall = {("P2", "1"): {"n_sites": "2", "n_site_residues": "6",
                               "confidence_rank": "high"}}
    passer = {("P2", "1"): {"allosteric_prior": "high", "passer_prob": "0.8"}}
    allopred = {("P2", "1"): {"allosteric_prior": "high", "allopred_rank": "0"}}
    consensus = {("P2",): {"agreement_top": "True",
                           "passer_top_overlaps_catalytic": "False",
                           "allopred_top_overlaps_catalytic": "False"}}
    rows = integrate(cross, metal, biometall, passer, allopred, consensus,
                     identity)
    by = {r["accession"]: r for r in rows}
    assert by["P1"]["primary_class"] == "catalytic"
    assert by["P1"]["evidence_tier"] == "A"
    assert by["P2"]["primary_class"] == "metal"
    assert "metal_weak" in by["P2"]["pocket_class"]
    assert "allosteric" in by["P2"]["pocket_class"]
    assert "ligand" in by["P2"]["pocket_class"]
    assert by["P3"]["evidence_tier"] == "D"
    # BioMetAll solo no crea metal
    rows2 = integrate(cross[:1], {}, {("P1", "1"): {"n_sites": "1"}},
                      {}, {}, {}, identity)
    assert "metal_weak" in rows2[0]["pocket_class"]
    assert rows2[0]["primary_class"] == "catalytic"
    return "pocket multievidence OK"


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--structures", type=Path,
                    default=ROOT / "data" / "sigma" / "structures")
    ap.add_argument("--out", type=Path,
                    default=ROOT / "data" / "sigma" / "structures")
    ap.add_argument("--selftest", action="store_true")
    args = ap.parse_args(argv)
    if args.selftest:
        print(selftest())
        return 0

    base = args.structures
    with (base / "pocket_catalytic_cross.tsv").open(
            encoding="utf-8", errors="replace", newline="") as fh:
        cross_rows = list(csv.DictReader(fh, delimiter="\t"))
    metal = _load(base / "pocket_metal_curated.tsv",
                  ("accession", "pocket_rank"))
    biometall = _load(base / "pocket_metal_predictions_by_pocket.tsv",
                      ("accession", "pocket_rank"))
    passer = _load(base / "pocket_allosteric_prior.tsv",
                   ("accession", "pocket_rank"))
    allopred = _load(base / "pocket_allosteric_allopred.tsv",
                     ("accession", "pocket_rank"))
    consensus = _load(base / "allosteric_consensus.tsv", ("accession",))
    identity = _load(base / "structure_identity.tsv", ("accession",))
    lmetalsite = _load(base / "pocket_lmetalsite.tsv",
                      ("accession", "pocket_rank"))

    rows = integrate(cross_rows, metal, biometall, passer, allopred,
                     consensus, identity, lmetalsite)
    _write(args.out / "pocket_multievidence.tsv", rows, COLS)
    summary = summarize(rows)
    (args.out / "pocket_multievidence_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8")
    write_report(args.out / "pocket_multievidence_report.md", summary)
    print(f"pockets: {summary['n_pockets']} · tiers: "
          f"{summary['by_evidence_tier']} · metal curado: "
          f"{summary['n_metal_curated']} · metal_weak: "
          f"{summary['n_metal_weak']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
