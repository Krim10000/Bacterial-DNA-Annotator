#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Tarjeta de identidad y evidencia por candidato.

No predice función. Resuelve:
- qué ORF local se está mirando;
- qué anotación UniProt se le transfirió;
- si el join es posicional, homología o remoto;
- qué evidencia de plegado/catálisis/metal existe;
- qué se puede y qué NO se puede afirmar.

Salida:
    data/sigma/structures/cards/<acc>_p<rank>_card.json
    data/sigma/structures/cards/<acc>_p<rank>_card.tsv
    docs/CANDIDATE_CARDS/<acc>_p<rank>.md
"""
from __future__ import annotations

import argparse
import csv
import json
import re
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "data" / "sigma" / "structures"
VERSION = "candidate_card_v1_2026-11-29"


def _cell(value: Any) -> str:
    return "" if value is None else str(value).strip()


def _read(path: Path) -> list[dict[str, str]]:
    if not path.exists():
        return []
    with path.open(encoding="utf-8", errors="replace", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _first(rows: list[dict], key: str = "", value: str = "") -> dict:
    if not rows:
        return {}
    if not key:
        return rows[0]
    return next((r for r in rows if _cell(r.get(key)) == value), {})


def build_card(accession: str, rank: str) -> dict:
    acc, rank = accession.strip(), str(rank).strip()
    matrix = [r for r in _read(BASE / "candidate_decision_matrix.tsv")
              if _cell(r.get("accession")) == acc
              and _cell(r.get("pocket_rank")) == rank]
    cross = _first([r for r in _read(BASE / "pocket_catalytic_cross.tsv")
                    if _cell(r.get("accession")) == acc
                    and _cell(r.get("pocket_rank")) == rank])
    if not matrix and not cross:
        raise SystemExit(f"Candidato {acc} p{rank} no está en la matriz ni en el cruce catalítico.")
    if matrix:
        m = matrix[0]
    else:
        m = {
            "accession": acc, "pocket_rank": rank,
            "genome": _cell(cross.get("genome")),
            "protein_id": _cell(cross.get("protein_id")),
            "organism": "", "candidate_priority": "not_in_matrix",
            "candidate_class": _cell(cross.get("pocket_type")),
            "functional_class": "protease_candidate",
            "context_class": "", "coordination_priority": "",
            "conservation_mean": "", "motifs": "",
            "risk_flag": "review", "metal_evidence_level": "",
        }
    context = _first([r for r in _read(BASE / "candidate_context_p1p4.tsv")
                      if _cell(r.get("accession")) == acc
                      and _cell(r.get("pocket_rank")) == rank])
    coord = _first([r for r in _read(BASE / "coordination_conservation_p1p4.tsv")
                    if _cell(r.get("accession")) == acc
                    and _cell(r.get("pocket_rank")) == rank])
    v3_rows = [r for r in _read(BASE / "pocket_multievidence_v3.tsv")
               if _cell(r.get("accession")) == acc
               and _cell(r.get("pocket_rank")) == rank]
    v3 = _first(v3_rows)
    ident = _first([r for r in _read(BASE / "structure_identity.tsv")
                    if _cell(r.get("accession")) == acc])
    identity = _cell(ident.get("identity"))
    coverage = _cell(ident.get("coverage"))
    identity_class = _cell(ident.get("identity_class")) or "unknown"
    description = _cell(context.get("description"))
    organism = _cell(m.get("organism"))
    match = re.search(r"OS=(.+?) OX=", description)
    annotation_organism = match.group(1).strip() if match else ""
    genome = _cell(m.get("genome"))
    protein_id = _cell(m.get("protein_id"))
    warnings = []
    if not matrix:
        warnings.append(
            "Candidato fuera de candidate_decision_matrix; tarjeta construida "
            "desde pocket_catalytic_cross. No tiene prioridad P1–P4.")
    if identity_class == "none":
        warnings.append(
            "La anotación UniProt es remota (identidad/cobertura insuficientes); "
            "no se puede transferir función ni sitios posicionales.")
    elif identity_class == "homology":
        warnings.append(
            "Join por homología, no posicional; los residuos son una hipótesis "
            "transferida, no una equivalencia verificada.")
    if not _cell(cross.get("catalytic_ecs")):
        warnings.append("Sin EC catalítica resuelta en el cruce M-CSA/EnzyMM.")
    if _cell(m.get("metal_evidence_level")) == "strong" and not _cell(ident.get("curated_join_allowed")) == "True":
        warnings.append(
            "La evidencia metálica fuerte no tiene join posicional a metal curado.")
    if not _cell(v3.get("lmetalsite_site")):
        warnings.append("Sin sitio LMetalSite para este pocket.")
    if _cell(m.get("risk_flag")) == "review":
        warnings.append("Riesgo/BSL en revisión; no autoriza cultivo ni protocolo.")
    can_claim = [
        f"Existe un ORF local {protein_id} en {genome}.",
        (f"El ORF está anotado por homología como {acc} "
         f"({annotation_organism or 'organismo no parseado'})."
         if description else
         "No hay anotación funcional transferida en las tablas locales."),
        f"El pocket {rank} tiene evidencia { _cell(v3.get('metal_evidence_level')) or 'no disponible' }.",
    ]
    if identity_class == "positional":
        can_claim.append("La identidad es posicional: se pueden usar residuos UniProt.")
    cannot_claim = [
        "No se puede afirmar que el ORF tenga la función de Q68XF0/RT0210.",
        "No se puede afirmar un sustrato ni una reacción.",
        "No se puede afirmar un ion unido sin estructura/experimento.",
        "No se puede afirmar localización sin predictor/experimento.",
    ]
    card = {
        "version": VERSION,
        "accession": acc,
        "pocket_rank": rank,
        "target_definition": {
            "local_orf": protein_id,
            "genome": genome,
            "organism": organism,
            "annotation": description,
            "annotation_organism": annotation_organism,
            "annotation_origin": ("transferida por homología" if identity_class != "positional"
                                  else "mapeo posicional"),
        },
        "identity": {
            "class": identity_class,
            "identity": identity,
            "coverage": coverage,
            "positional_join_allowed": _cell(ident.get("positional_join_allowed")),
            "homology_transfer_allowed": _cell(ident.get("homology_transfer_allowed")),
            "criterion": _cell(ident.get("criterion_version")),
        },
        "candidate": {
            "priority": _cell(m.get("candidate_priority")),
            "class": _cell(m.get("candidate_class")),
            "functional_class": _cell(m.get("functional_class")),
            "context_class": _cell(m.get("context_class")),
            "coordination_priority": _cell(m.get("coordination_priority")),
            "conservation_mean": _cell(m.get("conservation_mean")),
            "motifs": _cell(m.get("motifs")),
            "pocket_type": _cell(cross.get("pocket_type")),
            "catalytic_ecs": _cell(cross.get("catalytic_ecs")),
            "metal_evidence_level": _cell(v3.get("metal_evidence_level")),
            "lmetalsite_site": _cell(v3.get("lmetalsite_site")),
            "lmetalsite_metals": _cell(v3.get("lmetalsite_metals")),
            "lmetalsite_prob": _cell(v3.get("lmetalsite_max_prob")),
        },
        "coordination": {
            "class": _cell(coord.get("coordination_class")),
            "motifs": _cell(coord.get("motifs")),
            "residues": _cell(coord.get("coord_residues")),
            "conservation": _cell(coord.get("conservation_mean")),
            "support": _cell(coord.get("conservation_support")),
        },
        "status": ("exploratory_remote_annotation" if identity_class == "none"
                   else "exploratory_homology" if identity_class == "homology"
                   else "positional" if matrix else "exploratory_unmapped_candidate"),
        "can_claim": can_claim,
        "cannot_claim": cannot_claim,
        "warnings": warnings,
        "next_experiments": [
            "Confirmar que el ORF es una proteasa M16 activa.",
            "Probar actividad con sustratos M16 y dependencia de Zn.",
            "Mutantes H72A/E75A/H76A.",
            "Peptidómica con lisado de P. marina si hay actividad.",
        ],
    }
    return card


def write_card(card: dict, out: Path, docs: Path) -> tuple[Path, Path, Path]:
    out.mkdir(parents=True, exist_ok=True)
    docs.mkdir(parents=True, exist_ok=True)
    tag = f"{card['accession']}_p{card['pocket_rank']}"
    jpath = out / f"{tag}_card.json"
    tpath = out / f"{tag}_card.tsv"
    mpath = docs / f"{tag}.md"
    jpath.write_text(json.dumps(card, ensure_ascii=False, indent=2) + "\n",
                     encoding="utf-8")
    flat = {"accession": card["accession"], "pocket_rank": card["pocket_rank"],
            "local_orf": card["target_definition"]["local_orf"],
            "genome": card["target_definition"]["genome"],
            "organism": card["target_definition"]["organism"],
            "annotation": card["target_definition"]["annotation"],
            "identity_class": card["identity"]["class"],
            "identity": card["identity"]["identity"],
            "coverage": card["identity"]["coverage"],
            "status": card["status"],
            "metal_evidence_level": card["candidate"]["metal_evidence_level"],
            "catalytic_ecs": card["candidate"]["catalytic_ecs"],
            "warnings": " | ".join(card["warnings"])}
    with tpath.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(flat), delimiter="\t")
        w.writeheader(); w.writerow(flat)
    lines = [f"# Tarjeta {card['accession']} p{card['pocket_rank']}", "",
             f"**Estado:** `{card['status']}`", "",
             "## Definición del blanco", "",
             f"- ORF local: `{card['target_definition']['local_orf']}`",
             f"- Genoma: `{card['target_definition']['genome']}`",
             f"- Organismo: {card['target_definition']['organism']}",
             f"- Anotación: {card['target_definition']['annotation']}",
             f"- Organismo de la anotación: {card['target_definition'].get('annotation_organism', '')}", "",
             "## Identidad", "",
             f"- Clase: `{card['identity']['class']}`",
             f"- Identidad: {card['identity']['identity']}",
             f"- Cobertura: {card['identity']['coverage']}",
             f"- Join posicional: {card['identity']['positional_join_allowed']}", "",
             "## Evidencia", "",
             f"- EC: `{card['candidate']['catalytic_ecs']}`",
             f"- Metal: `{card['candidate']['metal_evidence_level']}`",
             f"- LMetalSite: `{card['candidate']['lmetalsite_site']}`",
             f"- Coordinación: `{card['coordination']['class']}`",
             f"- Conservación: {card['coordination']['conservation']}", "",
             "## Qué se puede afirmar", ""]
    lines += [f"- {x}" for x in card["can_claim"]]
    lines += ["", "## Qué NO se puede afirmar", ""]
    lines += [f"- {x}" for x in card["cannot_claim"]]
    lines += ["", "## Advertencias", ""]
    lines += [f"- {x}" for x in card["warnings"]] or ["- Ninguna."]
    mpath.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return jpath, tpath, mpath


def selftest() -> str:
    card = build_card("Q68XF0", "4")
    assert card["accession"] == "Q68XF0"
    assert card["identity"]["class"] in {"none", "homology", "positional"}
    return "candidate card OK"


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--accession", default="Q68XF0")
    ap.add_argument("--pocket-rank", default="4")
    ap.add_argument("--out", type=Path, default=BASE / "cards")
    ap.add_argument("--docs", type=Path, default=ROOT / "docs" / "CANDIDATE_CARDS")
    ap.add_argument("--selftest", action="store_true")
    args = ap.parse_args(argv)
    if args.selftest:
        print(selftest()); return 0
    card = build_card(args.accession, args.pocket_rank)
    paths = write_card(card, args.out, args.docs)
    print(json.dumps({"accession": card["accession"],
                      "status": card["status"],
                      "outputs": [str(p) for p in paths],
                      "warnings": card["warnings"]},
                     ensure_ascii=False, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
