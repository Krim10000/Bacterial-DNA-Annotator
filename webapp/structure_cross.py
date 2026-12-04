"""Cruce de evidencia estructural para pliegues nuevos.

Une:
- hits geométricos de EnzyMM (plantillas M-CSA, residuos catalíticos),
- bolsillos P2Rank y fpocket,
- roles/cofactores M-CSA que ya vienen empaquetados con EnzyMM,
para responder si el mismo sitio catalítico aparece en proteínas distintas.

No convierte geometría en función: un solapamiento es una hipótesis.
"""
from __future__ import annotations

import csv
import json
from functools import lru_cache
from pathlib import Path
from typing import Any, Iterable

ROOT = Path(__file__).resolve().parents[1]


def parse_matched_residues(text: Any) -> set[tuple[str, int]]:
    """``HIS_A_422,ASP_A_117`` → ``{("A",422),("A",117)}``."""
    out: set[tuple[str, int]] = set()
    for token in str(text or "").replace(";", ",").split(","):
        parts = token.strip().split("_")
        if len(parts) < 2:
            continue
        try:
            number = int(parts[-1])
        except ValueError:
            continue
        out.add((parts[-2], number))
    return out


def parse_pocket_residues(text: Any) -> set[tuple[str, int]]:
    """``A_101 A_102`` o ``ALA12:A`` → ``{("A",101),...}``."""
    out: set[tuple[str, int]] = set()
    for token in str(text or "").replace(",", " ").split():
        if "_" in token:
            chain, _, number = token.partition("_")
            try:
                out.add((chain.strip() or "A", int(number)))
            except ValueError:
                continue
        elif ":" in token:
            residue, _, chain = token.partition(":")
            digits = "".join(ch for ch in residue if ch.isdigit())
            if digits:
                out.add((chain.strip() or "A", int(digits)))
    return out


def _p2rank_pockets(pockets: Iterable[dict[str, Any]]) -> list[dict[str, Any]]:
    out = []
    for pocket in pockets or []:
        out.append({
            "source": "P2Rank",
            "id": str(pocket.get("rank", pocket.get("pocket_rank", ""))),
            "score": pocket.get("score"),
            "residues": parse_pocket_residues(pocket.get("residues", "")),
        })
    return out


def _fpocket_pockets(pockets: Iterable[dict[str, Any]]) -> list[dict[str, Any]]:
    out = []
    for pocket in pockets or []:
        residues = pocket.get("residues") or []
        if isinstance(residues, str):
            parsed = parse_pocket_residues(residues)
        else:
            parsed = parse_pocket_residues(" ".join(map(str, residues)))
        out.append({
            "source": "fpocket",
            "id": str(pocket.get("pocket_id", "")),
            "score": pocket.get("score"),
            "druggability": pocket.get("druggability"),
            "volume": pocket.get("volume"),
            "residues": parsed,
        })
    return out


@lru_cache(maxsize=1)
def _mcsa_data() -> dict[str, Any]:
    """Datos M-CSA empaquetados en EnzyMM (roles y EC→cofactores)."""
    try:
        import enzymm
    except ImportError:
        import sys
        sys.path.insert(0, str(ROOT / "webapp"))
        import enzymm  # type: ignore
    data = Path(enzymm.__file__).parent / "data"
    info = json.loads((data / "catalytic_residue_homologs_information.json")
                      .read_text(encoding="utf-8"))
    ec_map = json.loads((data / "MCSA_EC_mapping.json").read_text(
        encoding="utf-8"))
    cofactors: dict[str, list[str]] = {}
    path = data / "EClist_cofactors_forRH.csv"
    if path.is_file():
        with path.open(encoding="utf-8", errors="replace") as fh:
            for row in csv.DictReader(fh):
                ec = row.get("EC", "").strip()
                cof = row.get("Cof_ID", "").strip()
                if ec and cof:
                    cofactors.setdefault(ec, [])
                    if cof not in cofactors[ec]:
                        cofactors[ec].append(cof)
    return {"info": info, "ec_map": ec_map, "cofactors": cofactors}


def enrich_hit(hit: dict[str, Any]) -> dict[str, Any]:
    """Añade roles de residuos catalíticos y cofactores M-CSA a un hit."""
    enriched = dict(hit)
    mcsa_id = str(hit.get("template_mcsa_id") or "")
    ec = str(hit.get("template_ec") or "")
    roles: list[str] = []
    if mcsa_id:
        try:
            data = _mcsa_data()
            entry = data["info"].get(mcsa_id, {})
            for chain in entry.values():
                for residue in (chain.get("residues") or {}).values():
                    for role in residue.get("roles_summary") or []:
                        if role not in roles:
                            roles.append(str(role))
            if not ec:
                ec = str(data["ec_map"].get(mcsa_id, ""))
        except Exception:  # noqa: BLE001
            pass
    cofactors: list[str] = []
    if ec:
        try:
            cofactors = list(_mcsa_data()["cofactors"].get(ec, []))
        except Exception:  # noqa: BLE001
            pass
    enriched["mcsa_roles"] = ";".join(roles)
    enriched["cofactors"] = ";".join(cofactors)
    enriched["ec"] = ec
    return enriched


def cross_hits(hits: Iterable[dict[str, Any]],
               p2rank: Iterable[dict[str, Any]] = (),
               fpocket: Iterable[dict[str, Any]] = ()) -> list[dict[str, Any]]:
    """Cruza cada hit de EnzyMM con el bolsillo de mayor solapamiento."""
    pockets = _p2rank_pockets(p2rank) + _fpocket_pockets(fpocket)
    rows: list[dict[str, Any]] = []
    for raw in hits or []:
        hit = enrich_hit(raw)
        catalytic = parse_matched_residues(hit.get("matched_residues", ""))
        best: dict[str, Any] | None = None
        best_overlap: set[tuple[str, int]] = set()
        for pocket in pockets:
            overlap = catalytic & pocket["residues"]
            if best is None or len(overlap) > len(best_overlap):
                best = pocket
                best_overlap = overlap
        overlap_n = len(best_overlap)
        pocket_n = len(best["residues"]) if best else 0
        rows.append({
            "template_mcsa_id": hit.get("template_mcsa_id", ""),
            "template_pdb_id": hit.get("template_pdb_id", ""),
            "template_ec": hit.get("ec", hit.get("template_ec", "")),
            "mcsa_roles": hit.get("mcsa_roles", ""),
            "cofactors": hit.get("cofactors", ""),
            "rmsd": hit.get("rmsd", ""),
            "matched_residues": hit.get("matched_residues", ""),
            "pocket_source": best["source"] if best else "",
            "pocket_id": best["id"] if best else "",
            "pocket_score": best.get("score") if best else None,
            "pocket_residues": pocket_n,
            "catalytic_overlap": overlap_n,
            "overlap_frac": round(overlap_n / max(1, len(catalytic)), 3),
            "overlap_pocket_frac": round(overlap_n / max(1, pocket_n), 3),
            "finding": ("hit M-CSA dentro de bolsillo" if overlap_n
                        else "hit M-CSA fuera de bolsillos detectados"),
        })
    rows.sort(key=lambda row: (-int(row["catalytic_overlap"]),
                               float(row.get("rmsd") or 99)))
    return rows


def shared_templates(results: Iterable[dict[str, Any]]) -> list[dict[str, Any]]:
    """Plantillas M-CSA/EC compartidas entre proteínas distintas del lote."""
    grouped: dict[tuple[str, str], dict[str, Any]] = {}
    for result in results or []:
        protein = result.get("protein_id", "")
        hits = ((result.get("tools") or {}).get("enzymm") or {}).get("hits") or []
        for hit in hits:
            hit = enrich_hit(hit)
            key = (str(hit.get("template_mcsa_id") or ""),
                   str(hit.get("ec") or hit.get("template_ec") or ""))
            if not key[0]:
                continue
            item = grouped.setdefault(key, {
                "template_mcsa_id": key[0], "ec": key[1],
                "proteins": [], "mcsa_roles": set(), "cofactors": set(),
                "rmsd": [], "overlaps": [],
            })
            if protein and protein not in item["proteins"]:
                item["proteins"].append(protein)
            for role in str(hit.get("mcsa_roles") or "").split(";"):
                if role:
                    item["mcsa_roles"].add(role)
            for cof in str(hit.get("cofactors") or "").split(";"):
                if cof:
                    item["cofactors"].add(cof)
            try:
                item["rmsd"].append(float(hit.get("rmsd")))
            except (TypeError, ValueError):
                pass
            for cross in result.get("cross") or []:
                if (str(cross.get("template_mcsa_id")) == key[0]
                        and str(cross.get("template_ec")) == key[1]):
                    item["overlaps"].append(cross.get("catalytic_overlap", 0))
    rows = []
    for item in grouped.values():
        if len(item["proteins"]) < 2:
            continue
        rmsds = item["rmsd"]
        rows.append({
            "template_mcsa_id": item["template_mcsa_id"],
            "ec": item["ec"],
            "n_proteins": len(item["proteins"]),
            "proteins": ";".join(item["proteins"][:20]),
            "mcsa_roles": ";".join(sorted(item["mcsa_roles"])),
            "cofactors": ";".join(sorted(item["cofactors"])),
            "best_rmsd": min(rmsds) if rmsds else "",
            "max_catalytic_overlap": max(item["overlaps"] or [0]),
            "finding": "misma plantilla M-CSA en proteínas distintas del lote",
        })
    rows.sort(key=lambda row: (-row["n_proteins"], row["best_rmsd"] or 99))
    return rows


def interesting_findings(results: Iterable[dict[str, Any]]) -> list[str]:
    """Frases cortas para la GUI, sin afirmar función."""
    results = list(results or [])
    shared = shared_templates(results)
    crossed = []
    for result in results:
        for cross in result.get("cross") or []:
            if int(cross.get("catalytic_overlap") or 0) > 0:
                crossed.append((result.get("protein_id", ""), cross))
    lines = []
    if shared:
        top = shared[0]
        lines.append(
            f"🔗 Plantilla M-CSA {top['template_mcsa_id']} (EC {top['ec'] or '—'}) "
            f"aparece en {top['n_proteins']} proteínas distintas del lote; "
            f"posible convergencia catalítica, no función confirmada.")
    if crossed:
        lines.append(
            f"🧩 {len(crossed)} hit(s) de EnzyMM caen dentro de un bolsillo "
            f"P2Rank/fpocket; revisa la tabla de cruce.")
    return lines


__all__ = ["cross_hits", "enrich_hit", "interesting_findings",
           "parse_matched_residues", "parse_pocket_residues",
           "shared_templates"]
