"""Contrato de evidencia para pockets (P2Rank/fpocket).

No asigna función. Declara fuente, evidencia, confianza y cobertura para que
cada pocket pueda consumirse sin confundir geometría con catálisis.
"""
from __future__ import annotations

OUTPUT_FIELDS = [
    "genome", "gene_id", "protein_id", "source", "evidence", "aspect",
    "term_id", "term_name", "confidence", "with_from", "coverage", "notes",
    "p2rank_score", "residues", "structure_origin", "plddt", "ptm",
]


def record(*, genome: str, gene_id: str, protein_id: str, pocket_id: str,
           source: str, evidence: str = "geometric", pocket_type: str = "unknown",
           confidence: str = "low", with_from: str = "",
           coverage: str = "partial", notes: str = "",
           p2rank_score: float | None = None, residues=None,
           structure_origin: str = "", plddt: float | None = None,
           ptm: float | None = None) -> dict:
    return {
        "genome": genome,
        "gene_id": gene_id,
        "protein_id": protein_id,
        "source": source,
        "evidence": evidence,
        "aspect": "structure",
        "term_id": pocket_id,
        "term_name": pocket_type,
        "confidence": confidence,
        "with_from": with_from,
        "coverage": coverage,
        "notes": notes or "pocket geométrico; no confirma función",
        "p2rank_score": p2rank_score,
        "residues": _residues(residues),
        "structure_origin": structure_origin,
        "plddt": plddt,
        "ptm": ptm,
    }


def from_p2rank(*, genome: str, gene_id: str, protein_id: str,
                pocket: dict, structure_origin: str = "PDB") -> dict:
    pid = str(pocket.get("name") or pocket.get("pocket_id") or "pocket")
    return record(
        genome=genome, gene_id=gene_id, protein_id=protein_id,
        pocket_id=f"p2rank:{pid}", source="p2rank", evidence="geometric",
        pocket_type="unknown", confidence="low", with_from="P2Rank",
        coverage="partial", p2rank_score=_num(pocket.get("score")),
        residues=pocket.get("residue_ids") or pocket.get("residues") or [],
        structure_origin=structure_origin,
    )


def from_fpocket(*, genome: str, gene_id: str, protein_id: str,
                 pocket: dict, structure_origin: str = "PDB") -> dict:
    return record(
        genome=genome, gene_id=gene_id, protein_id=protein_id,
        pocket_id=f"fpocket:{pocket.get('pocket_id')}", source="fpocket",
        evidence="geometric", pocket_type="unknown", confidence="low",
        with_from="fpocket", coverage="partial",
        p2rank_score=None, residues=pocket.get("residues") or [],
        structure_origin=structure_origin,
        notes="pocket fpocket; no confirma función",
    )


def _residues(value) -> str:
    if value is None:
        return ""
    if isinstance(value, str):
        return value
    return ";".join(str(x) for x in value)


def _num(v):
    try:
        return float(str(v).strip())
    except (TypeError, ValueError):
        return None
