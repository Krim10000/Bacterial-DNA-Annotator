"""Consulta y caché de mecanismos curados de M-CSA.

M-CSA publica ~1.003 entradas; 734 con mecanismo detallado. EnzyMM devuelve
`template_mcsa_id`; aquí se recupera, bajo demanda, el mecanismo curado para
mostrarlo al usuario. Un hit geométrico no demuestra que la proteína consultada
siga ese mecanismo.
"""
from __future__ import annotations

import json
from pathlib import Path
from typing import Any

PROJECT_ROOT = Path(__file__).resolve().parents[1]
CACHE_DIR = PROJECT_ROOT / "out_fl" / "mcsa_cache"
API = "https://www.ebi.ac.uk/thornton-srv/m-csa/api/entries"


def _cache_path(mcsa_id: str | int) -> Path:
    return CACHE_DIR / f"{mcsa_id}.json"


def fetch(mcsa_id: str | int, timeout: int = 20) -> dict[str, Any]:
    """Descarga (o lee de caché) una entrada M-CSA. Nunca lanza."""
    key = str(mcsa_id or "").strip()
    if not key.isdigit():
        return {"ok": False, "error": "mcsa_id inválido"}
    path = _cache_path(key)
    if path.is_file():
        try:
            return {"ok": True, "entry": json.loads(path.read_text(encoding="utf-8")),
                    "cached": True}
        except (OSError, ValueError):
            pass
    try:
        import requests
        r = requests.get(f"{API}/{key}/", timeout=timeout)
        r.raise_for_status()
        entry = r.json()
    except Exception as exc:  # noqa: BLE001
        return {"ok": False, "error": f"{type(exc).__name__}: {exc}"}
    try:
        CACHE_DIR.mkdir(parents=True, exist_ok=True)
        path.write_text(json.dumps(entry, ensure_ascii=False, indent=1),
                        encoding="utf-8")
    except OSError:
        pass
    return {"ok": True, "entry": entry, "cached": False}


def summarize(entry: dict[str, Any]) -> dict[str, Any]:
    """Resumen estable para la GUI, sin prometer función."""
    reaction = entry.get("reaction") or {}
    mechanisms = reaction.get("mechanisms") or []
    detailed = [m for m in mechanisms if m.get("is_detailed") or m.get("steps")]
    steps = []
    for mech in detailed:
        for step in mech.get("steps") or []:
            description = str(step.get("description") or "").strip()
            if description:
                steps.append({
                    "mechanism_id": mech.get("mechanism_id", ""),
                    "step_id": step.get("step_id", ""),
                    "description": description,
                })
    compounds = reaction.get("compounds") or []
    return {
        "mcsa_id": entry.get("mcsa_id", ""),
        "enzyme_name": entry.get("enzyme_name", ""),
        "ec": reaction.get("ec", ""),
        "description": entry.get("description", ""),
        "n_mechanisms": len(mechanisms),
        "n_detailed": len(detailed),
        "mechanisms": [{
            "mechanism_id": m.get("mechanism_id", ""),
            "rating": m.get("rating", ""),
            "text": m.get("mechanism_text", ""),
            "n_steps": len(m.get("steps") or []),
        } for m in detailed],
        "steps": steps[:60],
        "compounds": [{
            "name": c.get("name", ""),
            "type": c.get("type", ""),
            "chebi_id": c.get("chebi_id", ""),
        } for c in compounds],
        "references": [
            {"title": r.get("title", ""), "doi": r.get("doi", ""),
             "pubmed_id": r.get("pubmed_id", "")}
            for r in (entry.get("reaction") or {}).get("mechanisms", [{}])[0].get("references", [])
            if isinstance(r, dict)
        ][:20] if detailed else [],
        "caveat": ("Mecanismo curado para una entrada M-CSA; el hit geométrico "
                   "de EnzyMM no demuestra que esta proteína use ese mecanismo."),
    }


def lookup(mcsa_id: str | int) -> dict[str, Any]:
    result = fetch(mcsa_id)
    if not result.get("ok"):
        return result
    try:
        return {"ok": True, "cached": result.get("cached", False),
                "summary": summarize(result["entry"] or {})}
    except Exception as exc:  # noqa: BLE001
        return {"ok": False, "error": f"{type(exc).__name__}: {exc}"}


__all__ = ["API", "CACHE_DIR", "fetch", "lookup", "summarize"]
