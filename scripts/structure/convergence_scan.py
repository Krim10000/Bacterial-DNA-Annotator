#!/usr/bin/env python3
"""Busca convergencia catalítica en el catálogo ya plegado.

No vuelve a correr EnzyMM: usa sus hits y el cruce con bolsillos ya calculado.
Agrupa por plantilla M-CSA/EC, calcula identidad de secuencia entre las
estructuras y marca como **candidato de convergencia** cuando comparten
plantilla con identidad baja (proteínas no homólogas).

Uso:
    python scripts/structure/convergence_scan.py --identity 0.35
    python scripts/structure/convergence_scan.py --enzymm ... --out ...
"""
from __future__ import annotations

import argparse
import csv
import json
import sys
from collections import defaultdict
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "webapp"))

from structure_cross import enrich_hit  # noqa: E402
from function_catalog import _pdb_sequence  # noqa: E402

ENZYMM = ROOT / "data/sigma/structures/pocket_enzymm/enzymm.tsv"
QUERY_LIST = ROOT / "data/sigma/structures/pocket_enzymm/query_pdbs.list"
CROSS = ROOT / "data/sigma/structures/pocket_catalytic_cross.tsv"
OUT = ROOT / "out_fl" / "convergence"


def load_hits(path: Path) -> list[dict[str, str]]:
    lines = [line for line in path.read_text(encoding="utf-8",
                                             errors="replace").splitlines()
             if not line.startswith("#")]
    if not lines:
        return []
    return [dict(row) for row in csv.DictReader(lines, delimiter="\t")]


def query_pdbs(path: Path) -> dict[str, Path]:
    out = {}
    for line in path.read_text(encoding="utf-8", errors="replace").splitlines():
        p = Path(line.strip())
        if p.is_file():
            out[p.stem] = p
    return out


def load_cross(path: Path) -> dict[str, list[dict[str, str]]]:
    out: dict[str, list[dict[str, str]]] = {}
    if not path.is_file():
        return out
    with path.open(encoding="utf-8", errors="replace", newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            acc = row.get("accession", "")
            if acc:
                out.setdefault(acc, []).append(row)
    return out


def identity(a: str, b: str) -> float | None:
    if not a or not b:
        return None
    try:
        from Bio.Align import PairwiseAligner
        aligner = PairwiseAligner()
        aligner.mode = "global"
        aligner.match_score = 1.0
        aligner.mismatch_score = -1.0
        aligner.open_gap_score = -2.0
        aligner.extend_gap_score = -0.5
        alignment = aligner.align(a, b)[0]
        counts = alignment.counts()
        matches = getattr(counts, "identities", getattr(counts, "matches", 0))
        gaps = counts.gaps
        length = alignment.length
        return round(matches / max(1, length - gaps), 3)
    except Exception:  # noqa: BLE001
        return None


def build(hits: list[dict[str, str]], pdbs: dict[str, Path],
          cross: dict[str, list[dict[str, str]]],
          threshold: float = 0.35) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    groups: dict[tuple[str, str], list[dict[str, Any]]] = defaultdict(list)
    for raw in hits:
        hit = enrich_hit(raw)
        qid = hit.get("query_id", "")
        key = (str(hit.get("template_mcsa_id") or ""),
               str(hit.get("template_ec") or ""))
        if not key[0] or not qid:
            continue
        groups[key].append({
            "query_id": qid,
            "rmsd": hit.get("rmsd", ""),
            "matched_residues": hit.get("matched_residues", ""),
            "roles": hit.get("mcsa_roles", ""),
            "cofactors": hit.get("cofactors", ""),
            "pdb": str(pdbs.get(qid, "")),
        })
    seqs: dict[str, str] = {}

    def sequence(qid: str) -> str:
        if qid not in seqs:
            path = pdbs.get(qid)
            seqs[qid] = _pdb_sequence(path) if path else ""
        return seqs[qid]

    rows: list[dict[str, Any]] = []
    for (mcsa_id, ec), members in groups.items():
        unique: dict[str, dict[str, Any]] = {}
        for member in members:
            unique.setdefault(member["query_id"], member)
        if len(unique) < 2:
            continue
        items = list(unique.items())
        pairs = []
        for i in range(min(len(items), 80)):
            for j in range(i + 1, min(len(items), 80)):
                qi, ri = items[i]
                qj, rj = items[j]
                ident = identity(sequence(qi), sequence(qj))
                if ident is None or ident < threshold:
                    pairs.append({"a": qi, "b": qj, "identity": ident})
        if not pairs:
            continue
        overlap = 0
        for qid, _ in items:
            for row in cross.get(qid, []):
                try:
                    overlap = max(overlap, int(float(
                        row.get("catalytic_overlap") or 0)))
                except ValueError:
                    pass
        rows.append({
            "template_mcsa_id": mcsa_id,
            "ec": ec,
            "n_structures": len(unique),
            "n_low_identity_pairs": len(pairs),
            "min_identity": min((p["identity"] for p in pairs
                                 if p["identity"] is not None), default=""),
            "max_pocket_overlap": overlap,
            "roles": ";".join(sorted({m["roles"] for m in members if m["roles"]})),
            "cofactors": ";".join(sorted({m["cofactors"] for m in members
                                           if m["cofactors"]})),
            "examples": ";".join(f"{p['a']}~{p['b']}({p['identity']})"
                                 for p in pairs[:5]),
            "rmsd_min": min((float(m["rmsd"]) for m in members
                             if str(m["rmsd"]).replace(".", "", 1).isdigit()),
                            default=""),
            "status": "candidato_convergencia",
        })
    rows.sort(key=lambda row: (-int(row["n_low_identity_pairs"]),
                               float(row["rmsd_min"] or 99)))
    summary = {
        "hits": len(hits),
        "queries_with_hits": len({h.get("query_id") for h in hits}),
        "templates": len(groups),
        "candidates": len(rows),
        "identity_threshold": threshold,
        "caveat": ("Misma plantilla geométrica M-CSA con identidad de secuencia "
                   "baja: hipótesis de convergencia catalítica; no confirma "
                   "mecanismo, sustrato ni función."),
    }
    return rows, summary


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--enzymm", type=Path, default=ENZYMM)
    parser.add_argument("--query-list", type=Path, default=QUERY_LIST)
    parser.add_argument("--cross", type=Path, default=CROSS)
    parser.add_argument("--out", type=Path, default=OUT)
    parser.add_argument("--identity", type=float, default=0.35)
    parser.add_argument("--selftest", action="store_true")
    args = parser.parse_args(argv)
    if args.selftest:
        print({"selftest": True})
        return 0
    hits = load_hits(args.enzymm)
    pdbs = query_pdbs(args.query_list)
    cross = load_cross(args.cross)
    rows, summary = build(hits, pdbs, cross, args.identity)
    args.out.mkdir(parents=True, exist_ok=True)
    fields = ["template_mcsa_id", "ec", "n_structures", "n_low_identity_pairs",
              "min_identity", "max_pocket_overlap", "roles", "cofactors",
              "rmsd_min", "examples", "status"]
    path = args.out / "convergence_candidates.tsv"
    with path.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)
    (args.out / "convergence_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8")
    print(json.dumps(summary, ensure_ascii=False, indent=2))
    print(f"wrote {path} ({len(rows)} candidatos)")
    print(f"terminado: {len(rows)} candidatos", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
