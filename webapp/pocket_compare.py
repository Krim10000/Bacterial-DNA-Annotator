"""Comparación geométrica de pockets P2Rank y fpocket por residuos.

No asigna función. Solo mide solapamiento de residuos y devuelve el mejor
match entre detectores.
"""
from __future__ import annotations

import re

_P2 = re.compile(r"([A-Za-z0-9]+)_(\d+)")
_FP = re.compile(r"([A-Za-z]{3})(\d+):([^;,\s]+)")


def p2rank_residues(value) -> set[str]:
    if not value:
        return set()
    text = " ".join(value) if isinstance(value, (list, tuple)) else str(value)
    return {f"{c}:{n}" for c, n in _P2.findall(text)}


def fpocket_residues(value) -> set[str]:
    if not value:
        return set()
    items = value if isinstance(value, (list, tuple)) else str(value).split(";")
    out = set()
    for item in items:
        m = _FP.search(str(item))
        if m:
            out.add(f"{m.group(3)}:{m.group(2)}")
    return out


def jaccard(a: set[str], b: set[str]) -> float:
    if not a or not b:
        return 0.0
    return len(a & b) / len(a | b)


def best_match(p2_pocket: dict, fp_pockets: list[dict]) -> dict:
    p2 = p2rank_residues(p2_pocket.get("residue_ids") or p2_pocket.get("residues"))
    best = None
    for fp in fp_pockets:
        f = fpocket_residues(fp.get("residues"))
        score = jaccard(p2, f)
        cand = {"fpocket_id": fp.get("pocket_id"), "jaccard": round(score, 4),
                "shared": sorted(p2 & f)}
        if best is None or cand["jaccard"] > best["jaccard"]:
            best = cand
    return best or {"fpocket_id": None, "jaccard": 0.0, "shared": []}
