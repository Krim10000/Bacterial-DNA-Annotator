"""Baseline por reglas para tipo de cavidad.

No confirma función. Solo asigna tipos compatibles con la evidencia disponible.
Un pocket puede ser multi-tipo; ``primary`` es la prioridad más alta.
"""
from __future__ import annotations

POCKET_TYPES = ("catalytic", "dna_binding", "effector", "interface", "unknown")


def classify_pocket(*, catalytic_overlap: int = 0, dna_contacts: int = 0,
                    effector_ligand: bool = False, interface_contacts: int = 0,
                    p2rank_score: float | None = None) -> dict:
    types = []
    reasons = []
    if catalytic_overlap > 0:
        types.append("catalytic")
        reasons.append(f"solapa {catalytic_overlap} residuos M-CSA")
    if dna_contacts > 0:
        types.append("dna_binding")
        reasons.append(f"{dna_contacts} contactos ADN")
    if effector_ligand:
        types.append("effector")
        reasons.append("ligando/efector anotado")
    if interface_contacts > 0:
        types.append("interface")
        reasons.append(f"{interface_contacts} contactos de interfaz")
    if not types:
        types = ["unknown"]
        reasons = ["sin evidencia de tipo"]
    primary = next((t for t in POCKET_TYPES if t in types), "unknown")
    return {
        "pocket_type": primary,
        "compatible_types": types,
        "reason": "; ".join(reasons),
        "confidence": "medium" if primary != "unknown" else "low",
        "p2rank_score": p2rank_score,
        "notes": "tipo compatible, no función confirmada",
    }
