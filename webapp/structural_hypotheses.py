"""Hipótesis estructurales revisables a partir de los 5 filtros.

No sustituyen la anotación base ni cierran brechas.
"""
from __future__ import annotations

import json
from typing import Any

from protein_class_router import route_record

SCHEMA = [
    "genome", "protein_id", "uniprot", "pdb", "hypothesis", "ec", "cofactor",
    "pocket", "template_mcsa", "foldseek_top", "f1_foldseek", "f2_enzymm",
    "f3_pocket", "f3_pocket_any", "f3_pocket_score",
    "f4_alphafill", "f5_active_site", "n_sources", "confidence",
    "review_decision", "limitation", "evidence_json",
    "db_evidence_sources", "predicted_evidence_sources", "provenance_class",
    "structure_origin", "structure_confidence", "annotation_confidence",
    "overall_confidence", "official_db_status", "experimental_data",
    "resolution_level", "resolution_warning",
    "protein_class", "class_confidence", "class_reason", "route",
    "label_status", "f2_status", "p2rank_score", "p2rank_threshold",
    "branch_confidence",
]


def _uniq(items) -> list[str]:
    out = []
    for x in items:
        x = str(x).strip()
        if x and x not in out:
            out.append(x)
    return out


def _structure_confidence(plddt: Any, ptm: Any) -> str:
    try:
        p = float(plddt)
        t = float(ptm)
    except (TypeError, ValueError):
        return "unknown"
    if p >= 0.80 and t >= 0.70:
        return "high"
    if p >= 0.70 and t >= 0.50:
        return "medium"
    return "low"


def _origin(meta: Mapping[str, Any], row: Mapping[str, Any]) -> str:
    origin = str(meta.get("structure_origin", "") or "").strip()
    if origin:
        return origin
    pdb = str(meta.get("pdb", row.get("pdb", "")) or "").lower()
    if "afdb" in pdb:
        return "AFDB"
    if "esmfold" in pdb:
        return "ESMFold"
    return "unknown"


def _provenance(row: Mapping[str, Any], meta: Mapping[str, Any],
                sources: list[str], confidence: str) -> dict[str, str]:
    db = []
    if meta.get("uniprot") or row.get("uniprot"):
        db.append("UniProt")
    if meta.get("genome") or row.get("genome"):
        db.append("RefSeq")
    pred = [s for s in sources if s in {"Foldseek", "EnzyMM/M-CSA",
                                        "P2Rank", "AlphaFill", "docking"}]
    if db and pred:
        provenance = "mixed"
    elif db:
        provenance = "database"
    elif pred:
        provenance = "prediction"
    else:
        provenance = "unknown"
    origin = _origin(meta, row)
    sconf = _structure_confidence(
        row.get("plddt", meta.get("plddt")),
        row.get("ptm", meta.get("ptm")),
    )
    official = str(meta.get("official_db_status", "unknown") or "unknown")
    experimental = str(meta.get("experimental_data", "none") or "none")
    if official in {"uncharacterized", "no_hit", "unknown"}:
        aconf = "low" if official == "uncharacterized" else "unknown"
    else:
        aconf = "medium"
    if confidence in {"supported_hypothesis", "high_priority"}:
        overall, level = "medium", "R3"
    elif confidence == "structural_only":
        overall, level = "low", "R2"
    elif confidence == "orientative":
        overall, level = "low", "R1"
    elif confidence == "conflict":
        overall, level = "low", "R1"
    else:
        overall, level = "unknown", "R0"
    warning = ""
    if experimental == "none":
        warning = ("Sin caracterización funcional oficial; "
                   "sin datos experimentales asociados.")
    return {
        "db_evidence_sources": ";".join(db),
        "predicted_evidence_sources": ";".join(pred),
        "provenance_class": provenance,
        "structure_origin": origin,
        "structure_confidence": sconf,
        "annotation_confidence": aconf,
        "overall_confidence": overall,
        "official_db_status": official,
        "experimental_data": experimental,
        "resolution_level": level,
        "resolution_warning": warning,
    }


def build(row: dict[str, Any], meta: dict[str, Any] | None = None) -> dict[str, Any]:
    meta = meta or {}
    fs = row.get("f2_enzymm")
    f3 = row.get("f3_pocket")
    f4 = row.get("f4_alphafill")
    f5 = row.get("f5_active_site")
    ecs = _uniq((row.get("enzymm_ecs") or "").split(";"))
    templates = _uniq(str(row.get("enzymm_templates") or "").split(";"))
    ligands = _uniq(str(row.get("alphafill_ligands") or "").split(";"))
    pockets = row.get("p2rank_pockets", "")
    if ecs:
        hypothesis = "posible EC " + ", ".join(ecs[:3])
    elif fs:
        hypothesis = "posible enzima (plantilla M-CSA " + ", ".join(templates[:3]) + ")"
    elif f4 and ligands:
        hypothesis = "posible unión a " + ", ".join(x.split("(")[0] for x in ligands[:3])
    else:
        hypothesis = "sin hipótesis estructural"
    if fs and f3 and f4:
        confidence = "supported_hypothesis"
    elif fs and f5:
        confidence = "high_priority"
    elif fs:
        confidence = "orientative"
    elif row.get("f1_foldseek") and (f3 or f4):
        confidence = "structural_only"
    else:
        confidence = "uncharacterized"
    sources = []
    if row.get("f1_foldseek"): sources.append("Foldseek")
    if fs: sources.append("EnzyMM/M-CSA")
    if f3: sources.append("P2Rank")
    if f4: sources.append("AlphaFill")
    if f5: sources.append("UniProt/estructura")
    cls = route_record({**dict(row), **dict(meta)})
    branch_confidence = (
        row.get("branch_confidence")
        or (confidence if cls.get("route") == "enzyme"
            else cls.get("class_confidence", "unknown"))
    )
    evidence = {k: row.get(k, "") for k in (
        "foldseek_top", "foldseek_bits", "enzymm_templates", "enzymm_ecs",
        "p2rank_pockets", "pocket_active_hits", "alphafill_ligands",
        "active_positions", "error", "source")}
    return {
        "genome": meta.get("genome", row.get("genome", "")),
        "protein_id": meta.get("protein_id", ""),
        "uniprot": meta.get("uniprot", row.get("uniprot", "")),
        "pdb": meta.get("pdb", row.get("pdb", "")),
        "hypothesis": hypothesis,
        "ec": ";".join(ecs),
        "cofactor": ";".join(ligands[:5]),
        "pocket": str(pockets),
        "template_mcsa": ";".join(templates[:5]),
        "foldseek_top": row.get("foldseek_top", ""),
        "f1_foldseek": row.get("f1_foldseek", ""),
        "f2_enzymm": row.get("f2_enzymm", ""),
        "f3_pocket": row.get("f3_pocket", ""),
        "f4_alphafill": row.get("f4_alphafill", ""),
        "f5_active_site": row.get("f5_active_site", ""),
        "f3_pocket_any": row.get("f3_pocket_any", row.get("f3_pocket", "")),
        "f3_pocket_score": row.get("f3_pocket_score", ""),
        "p2rank_score": row.get("p2rank_max_score", row.get("p2rank_score", "")),
        "p2rank_threshold": row.get("p2rank_threshold", ""),
        "f2_status": row.get("f2_status", "hit" if fs else "unknown"),
        "protein_class": cls.get("protein_class", "unknown"),
        "class_confidence": cls.get("class_confidence", "unknown"),
        "class_reason": cls.get("class_reason", ""),
        "route": cls.get("route", "unknown"),
        "branch_confidence": branch_confidence,
        "label_status": row.get("label_status", meta.get("label_status", "unknown")),
        "n_sources": row.get("n_sources", len(sources)),
        "confidence": confidence,
        "review_decision": "pending",
        "limitation": "Hipótesis computacional; no confirma función ni cierra brechas.",
        "evidence_json": json.dumps({"row": row, "sources": sources, "meta": meta},
                                    ensure_ascii=False)[:200000],
        **_provenance(row, meta, sources, confidence),
    }


def from_manifest(rows: list[dict], filters: list[dict]) -> list[dict]:
    """Une manifiesto y resultados de filtros por pdb."""
    by_pdb = {str(x.get("pdb", "")): x for x in filters}
    out = []
    for m in rows:
        f = by_pdb.get(str(m.get("pdb", "")))
        if not f:
            continue
        out.append(build(f, m))
    return out
