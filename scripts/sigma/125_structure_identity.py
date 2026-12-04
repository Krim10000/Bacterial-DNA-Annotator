#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Auditoría NO destructiva de identidad estructura ↔ secuencia ↔ UniProt.

No modifica ninguna tabla existente. Escribe una capa nueva:

    data/sigma/structures/structure_identity.tsv
    data/sigma/structures/structure_identity_summary.json

Criterio (v1, 2026-11-27), documentado en
``docs/STRUCTURE_IDENTITY_CRITERION.md``:

- ``positional``: identidad ≥ 0,95 y cobertura ≥ 0,90 → se permiten joins
  posicionales a UniProt (features, MetalPDB, BioLiP).
- ``homology``: identidad ≥ 0,30 y cobertura ≥ 0,50 → solo transferencia por
  homología, marcada ``predicted``; nunca join posicional.
- ``none``: identidad/cobertura insuficientes → solo métodos estructurales.
- ``mismatch``: el PDB no coincide con la secuencia Kaggler → investigar.
- ``unknown``: falta la identidad.

Uso:
    python scripts/sigma/125_structure_identity.py
    python scripts/sigma/125_structure_identity.py --selftest
"""
from __future__ import annotations

import argparse
import csv
import glob
import json
import sys
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

VERSION = "identity_v1_2026-11-27"
COLS = [
    "accession", "sequence_id", "genome", "origin", "pdb_len",
    "kaggler_available", "kaggler_len", "kaggler_exact",
    "uniprot_len", "identity", "coverage", "n_mapped",
    "identity_class", "positional_join_allowed", "homology_transfer_allowed",
    "curated_join_allowed", "criterion_version", "notes",
]

AA3 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q",
    "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K",
    "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
    "TYR": "Y", "VAL": "V", "SEC": "U", "PYL": "O",
}


def _cell(value: Any) -> str:
    return "" if value is None else str(value).strip()


def _num(value: Any) -> float | None:
    try:
        return float(str(value).strip())
    except (TypeError, ValueError):
        return None


def classify_identity(identity: float | None, coverage: float | None,
                      kaggler_exact: bool | None = None,
                      min_positional: float = 0.95,
                      min_positional_coverage: float = 0.90,
                      min_transfer: float = 0.30,
                      min_transfer_coverage: float = 0.50) -> dict:
    """Clasifica el nivel de identidad y qué joins permite (función pura).

    ``kaggler_exact=False`` fuerza ``mismatch``: si el PDB no es la secuencia
    que se plegó, ningún join posicional es admisible aunque la identidad
    frente a UniProt sea alta.
    """
    if identity is None or coverage is None:
        return {"identity_class": "unknown",
                "positional_join_allowed": False,
                "homology_transfer_allowed": False,
                "curated_join_allowed": False,
                "notes": "sin identidad/cobertura"}
    if kaggler_exact is False:
        return {"identity_class": "mismatch",
                "positional_join_allowed": False,
                "homology_transfer_allowed": False,
                "curated_join_allowed": False,
                "notes": "PDB no coincide con la secuencia Kaggler"}
    if identity >= min_positional and coverage >= min_positional_coverage:
        return {"identity_class": "positional",
                "positional_join_allowed": True,
                "homology_transfer_allowed": False,
                "curated_join_allowed": True,
                "notes": "identidad y cobertura suficientes para join posicional"}
    if identity >= min_transfer and coverage >= min_transfer_coverage:
        return {"identity_class": "homology",
                "positional_join_allowed": False,
                "homology_transfer_allowed": True,
                "curated_join_allowed": False,
                "notes": "solo transferencia por homología (marcar predicted)"}
    return {"identity_class": "none",
            "positional_join_allowed": False,
            "homology_transfer_allowed": False,
            "curated_join_allowed": False,
            "notes": "identidad/cobertura insuficientes; solo estructura"}


def pdb_sequence(path: Path, chain: str = "A") -> str:
    """Secuencia de una cadena a partir de los CA del PDB (1 letra)."""
    residues: dict[tuple[str, str], str] = {}
    order: list[tuple[str, str]] = []
    for line in path.read_text(errors="replace").splitlines():
        if not line.startswith("ATOM") or line[12:16].strip() != "CA":
            continue
        residue_chain = line[21]
        if chain and residue_chain != chain:
            continue
        key = (residue_chain, line[22:26])
        if key not in residues:
            residues[key] = AA3.get(line[17:20].strip(), "X")
            order.append(key)
    return "".join(residues[key] for key in order)


def kaggler_index(sets_glob: str) -> dict[str, dict]:
    """``uniprot -> {protein_id, sequence, length, set}`` desde los set_*.tsv."""
    index: dict[str, dict] = {}
    for path in sorted(glob.glob(sets_glob)):
        with open(path, encoding="utf-8", errors="replace", newline="") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                acc = _cell(row.get("uniprot"))
                if acc and acc not in index:
                    index[acc] = {
                        "protein_id": _cell(row.get("protein_id")),
                        "sequence": _cell(row.get("sequence")),
                        "length": _cell(row.get("length")),
                        "set": Path(path).name,
                    }
    return index


def _write(path: Path, rows: list[dict], cols: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        fh.write("\t".join(cols) + "\n")
        for row in rows:
            fh.write("\t".join(
                str(row.get(col, "")).replace("\t", " ").replace("\n", " ")
                for col in cols) + "\n")


def build(catalog_path: Path, map_path: Path, sets_glob: str,
          pdb_dir: Path) -> tuple[list[dict], dict]:
    catalog = {r["accession"]: r for r in csv.DictReader(
        catalog_path.open(encoding="utf-8", errors="replace"), delimiter="\t")}
    mapping = {r["accession"]: r for r in csv.DictReader(
        map_path.open(encoding="utf-8", errors="replace"), delimiter="\t")}
    kaggler = kaggler_index(sets_glob)

    rows: list[dict] = []
    for acc in sorted(mapping):
        if not acc or "_" in acc:
            continue
        cat = catalog.get(acc, {})
        mapped = mapping[acc]
        kag = kaggler.get(acc)
        pdb_path = pdb_dir / f"{acc}.pdb"
        seq = pdb_sequence(pdb_path) if pdb_path.is_file() else ""
        kaggler_available = kag is not None
        kaggler_exact = None
        if kaggler_available:
            kaggler_exact = (seq == kag["sequence"])
        identity = _num(mapped.get("identity"))
        uniprot_len = _num(mapped.get("uniprot_len"))
        n_mapped = _num(mapped.get("n_mapped"))
        coverage = (n_mapped / uniprot_len) if uniprot_len and n_mapped is not None else None
        verdict = classify_identity(identity, coverage, kaggler_exact)
        notes = verdict["notes"]
        if not kaggler_available:
            notes += "; sin secuencia Kaggler local"
        rows.append({
            "accession": acc,
            "sequence_id": _cell(cat.get("protein_id")),
            "genome": _cell(cat.get("genome")),
            "origin": _cell(cat.get("origin")),
            "pdb_len": len(seq),
            "kaggler_available": kaggler_available,
            "kaggler_len": (_cell(kag.get("length")) if kaggler_available else ""),
            "kaggler_exact": ("" if kaggler_exact is None else kaggler_exact),
            "uniprot_len": (int(uniprot_len) if uniprot_len is not None else ""),
            "identity": (f"{identity:.4f}" if identity is not None else ""),
            "coverage": (f"{coverage:.4f}" if coverage is not None else ""),
            "n_mapped": (int(n_mapped) if n_mapped is not None else ""),
            "identity_class": verdict["identity_class"],
            "positional_join_allowed": verdict["positional_join_allowed"],
            "homology_transfer_allowed": verdict["homology_transfer_allowed"],
            "curated_join_allowed": verdict["curated_join_allowed"],
            "criterion_version": VERSION,
            "notes": notes,
        })
    return rows, _summarize(rows)


def _summarize(rows: list[dict]) -> dict:
    by_class = Counter(r["identity_class"] for r in rows)
    exact = Counter(str(r["kaggler_exact"]) for r in rows)
    return {
        "version": VERSION,
        "n_structures": len(rows),
        "n_kaggler_available": sum(1 for r in rows if r["kaggler_available"]),
        "n_kaggler_exact": sum(1 for r in rows if r["kaggler_exact"] is True),
        "by_kaggler_exact": dict(exact),
        "by_identity_class": dict(by_class),
        "n_positional": by_class.get("positional", 0),
        "n_homology": by_class.get("homology", 0),
        "n_none": by_class.get("none", 0),
        "n_mismatch": by_class.get("mismatch", 0),
        "n_unknown": by_class.get("unknown", 0),
        "criterion": {
            "positional": "identity>=0.95 y coverage>=0.90",
            "homology": "identity>=0.30 y coverage>=0.50 (solo predicted)",
            "none": "resto",
            "mismatch": "PDB != secuencia Kaggler",
        },
        "note": ("No se modifica ninguna tabla existente; esta capa añade "
                 "claves y permisos de join."),
    }


def selftest() -> str:
    assert classify_identity(0.99, 0.95)["identity_class"] == "positional"
    assert classify_identity(0.80, 0.80)["identity_class"] == "homology"
    assert classify_identity(0.20, 0.90)["identity_class"] == "none"
    assert classify_identity(0.99, 0.95, kaggler_exact=False)["identity_class"] == "mismatch"
    assert classify_identity(None, None)["identity_class"] == "unknown"
    assert classify_identity(0.99, 0.80)["identity_class"] == "homology"
    return "structure identity OK"


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--catalog", type=Path,
                    default=ROOT / "data" / "sigma" / "structures"
                    / "kaggler_catalog.tsv")
    ap.add_argument("--map", type=Path,
                    default=ROOT / "data" / "sigma" / "literature"
                    / "local_uniprot_map.tsv")
    ap.add_argument("--sets", default=str(ROOT / "AUTO_20MIN_SETS"
                                          / "AUTO_20MIN" / "set_*.tsv"))
    ap.add_argument("--pdb-dir", type=Path,
                    default=ROOT / "data" / "sigma" / "structures" / "pdb")
    ap.add_argument("--out", type=Path,
                    default=ROOT / "data" / "sigma" / "structures")
    ap.add_argument("--selftest", action="store_true")
    args = ap.parse_args(argv)
    if args.selftest:
        print(selftest())
        return 0
    rows, summary = build(args.catalog, args.map, args.sets, args.pdb_dir)
    _write(args.out / "structure_identity.tsv", rows, COLS)
    (args.out / "structure_identity_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8")
    print(f"estructuras: {summary['n_structures']} · "
          f"Kaggler exacto: {summary['n_kaggler_exact']} · "
          f"positional: {summary['n_positional']} · "
          f"homology: {summary['n_homology']} · "
          f"none: {summary['n_none']} · "
          f"mismatch: {summary['n_mismatch']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
