#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Diccionario reusable de bolsillos: P2Rank + ligando + UniProt + Foldseek.

Cruza una tabla de pockets (una fila por pocket P2Rank) con:

- identidad Kaggler (`accession -> genome/protein_id`);
- ligandos AlphaFill/PDB (`FIVE_FILTERS`, `ALPHAFILL_HITS`, HETATM del PDB local);
- features UniProt (`uniprot_sites.json`, solapamiento por número de residuo);
- template Foldseek (`foldseek_top`) y plantillas enzimáticas (`enzymm_templates`).

No asigna función. No traduce un pocket a "peroxidasa" ni a ninguna actividad:
solo deja evidencia trazable y una confianza heurística. Los campos faltantes
se escriben como `not_available`.

Uso:
    python scripts/sigma/105_build_pocket_dictionary.py
    python scripts/sigma/105_build_pocket_dictionary.py --pockets RUTA.tsv
    python scripts/sigma/105_build_pocket_dictionary.py --selftest
"""
from __future__ import annotations

import argparse
import csv
import json
import sys
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any, Iterable

ROOT = Path(__file__).resolve().parents[2]

VERSION = "1.0.0"
NA = "not_available"
COLS = [
    "accession",
    "genome",
    "protein_id",
    "pocket_rank",
    "score",
    "probability",
    "residues",
    "ligand",
    "foldseek_top",
    "uniprot_feature_types",
    "evidence",
    "confidence",
    "status",
]

DEFAULT_POCKETS = ROOT / "data" / "sigma" / "structures" / "p2rank_tier_a" / "pockets.tsv"
DEFAULT_CATALOG = ROOT / "data" / "sigma" / "structures" / "kaggler_catalog.tsv"
DEFAULT_STRUCTURE_FEATURES = ROOT / "data" / "sigma" / "structures" / "structure_features.tsv"
DEFAULT_FIVE_FILTERS = ROOT / "data" / "metabolism" / "targets" / "FIVE_FILTERS_1000_REVIEW.tsv"
DEFAULT_ALPHAFILL_HITS = ROOT / "data" / "metabolism" / "targets" / "ALPHAFILL_HITS.tsv"
DEFAULT_UNIPROT_SITES = ROOT / "data" / "allostery" / "work" / "uniprot_sites.json"
DEFAULT_PDB_DIR = ROOT / "data" / "sigma" / "structures" / "pdb"
DEFAULT_OUT = ROOT / "data" / "sigma" / "structures"

WATER_RESNAMES = {"HOH", "WAT", "DOD", "H2O"}


# ---------------------------------------------------------------------------
# Utilidades de lectura y normalización
# ---------------------------------------------------------------------------

def _cell(value: Any) -> str:
    """Convierte cualquier celda a texto limpio (sin tabs ni saltos)."""
    if value is None:
        return ""
    return str(value).replace("\t", " ").replace("\n", " ").strip()


def _norm_acc(value: Any) -> str:
    return _cell(value).upper()


def _read_tsv(path: Path) -> list[dict[str, str]]:
    """Lee un TSV; devuelve [] si el archivo no existe."""
    if not path.exists():
        return []
    with path.open(encoding="utf-8", errors="replace", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _to_float(value: Any) -> float | None:
    try:
        return float(_cell(value))
    except (TypeError, ValueError):
        return None


def _to_int(value: Any) -> int | None:
    try:
        return int(float(_cell(value)))
    except (TypeError, ValueError):
        return None


def _rel(path: Path) -> str:
    """Ruta relativa al repo cuando sea posible; si no, absoluta."""
    try:
        return str(path.resolve().relative_to(ROOT))
    except (ValueError, OSError):
        return str(path)


# ---------------------------------------------------------------------------
# Funciones puras (testeables)
# ---------------------------------------------------------------------------

def parse_residue_ids(text: Any) -> list[tuple[str, int]]:
    """Parsea `A_107 A_108` a `[("A", 107), ("A", 108)]`.

    Ignora tokens sin `_` o con número no entero. Conserva el orden.
    """
    residues: list[tuple[str, int]] = []
    for token in _cell(text).replace(",", " ").split():
        if "_" not in token:
            continue
        chain, _, number = token.partition("_")
        pos = _to_int(number)
        if pos is None:
            continue
        residues.append((chain.strip(), pos))
    return residues


def feature_overlaps(residues: Iterable[tuple[str, int]],
                     features: Iterable[dict[str, Any]]) -> list[dict[str, Any]]:
    """Devuelve las features UniProt cuyo rango [start, end] toca algún residuo.

    El mapeo es posicional: asume que el número de residuo del PDB coincide con
    la posición UniProt. No hay alineamiento local en esta capa.
    """
    positions = {pos for _, pos in residues}
    hits: list[dict[str, Any]] = []
    for feature in features or []:
        start = _to_int(feature.get("start"))
        end = _to_int(feature.get("end"))
        if start is None:
            continue
        if end is None or end < start:
            end = start
        if any(start <= pos <= end for pos in positions):
            hits.append(feature)
    return hits


def feature_types(hits: Iterable[dict[str, Any]]) -> list[str]:
    """Tipos únicos y ordenados de las features que solapan el pocket."""
    types = {_cell(f.get("type")) for f in hits or []}
    return sorted(t for t in types if t)


def is_binding_feature(feature_type: str) -> bool:
    """True para `Binding site`/`Site`; una `Region` no es un sitio puntual."""
    text = _cell(feature_type).lower()
    return "binding" in text or text == "site"


def parse_ligand_field(text: Any) -> list[str]:
    """Parsea `MG(2VPQ);ATP(4I94)` a lista única y ordenada.

    Tolera comas y punto y coma como separadores. No interpreta el código.
    """
    parts: list[str] = []
    for chunk in _cell(text).replace(",", ";").split(";"):
        label = chunk.strip()
        if label and label not in parts:
            parts.append(label)
    return sorted(parts)


def parse_alphafill_hits(rows: Iterable[dict[str, Any]],
                         max_clash: float = 20.0) -> dict[str, list[str]]:
    """Agrupa ligandos AlphaFill por accesión UniProt.

    Aplica el mismo corte que el resto del repo: descarta clash > 20.
    Descarta filas con `error` no vacío. Etiqueta como `LIG(PDBID)`.
    """
    grouped: dict[str, list[str]] = defaultdict(list)
    for row in rows or []:
        acc = _norm_acc(row.get("uniprot"))
        ligand = _cell(row.get("ligand"))
        if not acc or not ligand:
            continue
        if _cell(row.get("error")):
            continue
        clash = _to_float(row.get("clash"))
        if clash is not None and clash > max_clash:
            continue
        pdb_id = _cell(row.get("pdb_id"))
        label = f"{ligand}({pdb_id})" if pdb_id else ligand
        if label not in grouped[acc]:
            grouped[acc].append(label)
    return {acc: sorted(labels) for acc, labels in grouped.items()}


def parse_pdb_hetatm(pdb_text: str) -> list[str]:
    """Extrae ligandos HETATM del PDB local, excluyendo agua.

    Devuelve etiquetas `RESN(chain_resseq)` únicas y ordenadas. Incluye iones y
    aditivos cristalográficos: son heteroátomos reales, no función confirmada.
    """
    labels: list[str] = []
    seen: set[str] = set()
    for line in (pdb_text or "").splitlines():
        if not line.startswith("HETATM"):
            continue
        resname = line[17:20].strip().upper()
        if not resname or resname in WATER_RESNAMES:
            continue
        chain = line[21].strip() or "?"
        resseq = line[22:26].strip()
        label = f"{resname}({chain}_{resseq})" if resseq else resname
        if label not in seen:
            seen.add(label)
            labels.append(label)
    return sorted(labels)


def classify_pocket(ligands: Iterable[str], site_types: Iterable[str]) -> tuple[str, str]:
    """Estado y confianza heurística a partir de evidencia localizada.

    - `pocket_ligand_and_site`: ligando (nivel proteína) + feature que solapa.
    - `pocket_ligand`: solo ligando; el ligando no está asignado a este pocket.
    - `pocket_site`: solo feature UniProt que solapa residuos del pocket.
    - `pocket_only`: solo geometría P2Rank.

    Confianza:
    - `high`: binding site/Site solapado + ligando.
    - `medium`: binding site/Site solapado, o Region solapada + ligando.
    - `low`: el resto (pocket solo, ligando solo, Foldseek solo).

    `high` no significa función confirmada: significa dos tipos de evidencia
    independientes, una de ellas todavía a nivel proteína.
    """
    ligand_list = [x for x in ligands or [] if x]
    type_list = [x for x in site_types or [] if x]
    binding = any(is_binding_feature(t) for t in type_list)
    if ligand_list and type_list:
        status = "pocket_ligand_and_site"
    elif ligand_list:
        status = "pocket_ligand"
    elif type_list:
        status = "pocket_site"
    else:
        status = "pocket_only"
    if binding and ligand_list:
        confidence = "high"
    elif binding or (type_list and ligand_list):
        confidence = "medium"
    else:
        confidence = "low"
    return status, confidence


def build_evidence(ligand_sources: Iterable[str], foldseek: str,
                   enzymm: str, site_types: Iterable[str],
                   has_protein_features: bool,
                   catalog_present: bool) -> str:
    """Construye una cadena de procedencia estable y legible."""
    parts = ["p2rank"]
    sources = sorted({s for s in ligand_sources or [] if s})
    if sources:
        parts.append("ligand:" + "+".join(sources))
    if _cell(foldseek) and _cell(foldseek) != NA:
        parts.append("foldseek_template")
    if _cell(enzymm) and _cell(enzymm) != NA:
        parts.append("enzymm_template")
    if list(site_types or []):
        parts.append("uniprot_site_pocket")
    elif has_protein_features:
        parts.append("uniprot_site_protein_no_overlap")
    if not catalog_present:
        parts.append("catalog_missing")
    return ";".join(parts)


# ---------------------------------------------------------------------------
# Carga de fuentes
# ---------------------------------------------------------------------------

def load_catalog(rows: Iterable[dict[str, Any]]) -> dict[str, dict[str, Any]]:
    out: dict[str, dict[str, Any]] = {}
    for row in rows or []:
        acc = _norm_acc(row.get("accession"))
        if acc and acc not in out:
            out[acc] = row
    return out


def load_structure_features(rows: Iterable[dict[str, Any]]) -> dict[str, dict[str, Any]]:
    return load_catalog(rows)


def load_five_filters(rows: Iterable[dict[str, Any]]) -> dict[str, dict[str, Any]]:
    out: dict[str, dict[str, Any]] = {}
    for row in rows or []:
        acc = _norm_acc(row.get("uniprot"))
        if not acc:
            continue
        current = out.setdefault(acc, {
            "foldseek_top": "",
            "enzymm_templates": "",
            "alphafill_ligands": [],
            "genome": "",
        })
        foldseek = _cell(row.get("foldseek_top")).lower()
        if foldseek and not current["foldseek_top"]:
            current["foldseek_top"] = foldseek
        enzymm = _cell(row.get("enzymm_templates"))
        if enzymm and not current["enzymm_templates"]:
            current["enzymm_templates"] = enzymm
        for ligand in parse_ligand_field(row.get("alphafill_ligands")):
            if ligand not in current["alphafill_ligands"]:
                current["alphafill_ligands"].append(ligand)
        genome = _cell(row.get("genome"))
        if genome and not current["genome"]:
            current["genome"] = genome
    for current in out.values():
        current["alphafill_ligands"] = sorted(current["alphafill_ligands"])
    return out


def load_uniprot_sites(data: Iterable[dict[str, Any]]) -> dict[str, dict[str, Any]]:
    out: dict[str, dict[str, Any]] = {}
    for row in data or []:
        acc = _norm_acc(row.get("acc"))
        if acc and acc not in out:
            out[acc] = row
    return out


def load_pdb_ligands(accessions: Iterable[str], pdb_dir: Path) -> tuple[dict[str, list[str]], int]:
    """Lee HETATM de cada PDB cacheado; devuelve (mapa, n_pdb_leidos)."""
    ligands: dict[str, list[str]] = {}
    n_read = 0
    for acc in accessions:
        path = pdb_dir / f"{acc}.pdb"
        if not path.exists():
            continue
        try:
            text = path.read_text(encoding="utf-8", errors="replace")
        except OSError:
            continue
        n_read += 1
        labels = parse_pdb_hetatm(text)
        if labels:
            ligands[acc] = labels
    return ligands, n_read


# ---------------------------------------------------------------------------
# Construcción de filas
# ---------------------------------------------------------------------------

def _identity(acc: str, catalog: dict[str, dict[str, Any]],
              structure_features: dict[str, dict[str, Any]]) -> tuple[str, str, bool]:
    row = catalog.get(acc) or structure_features.get(acc) or {}
    genome = _cell(row.get("genome")) or NA
    protein_id = _cell(row.get("protein_id")) or NA
    return genome, protein_id, bool(row)


def _ligands_for(acc: str, five_filters: dict[str, dict[str, Any]],
                 alphafill: dict[str, list[str]],
                 structure_features: dict[str, dict[str, Any]],
                 pdb_ligands: dict[str, list[str]]) -> tuple[list[str], list[str]]:
    labels: set[str] = set()
    sources: set[str] = set()

    filtered = five_filters.get(acc, {})
    ff_ligands = filtered.get("alphafill_ligands", []) or []
    if ff_ligands:
        labels.update(ff_ligands)
        sources.add("alphafill")

    hits = alphafill.get(acc, []) or []
    if hits:
        labels.update(hits)
        sources.add("alphafill")

    # structure_features puede traer el ligando cuando FIVE_FILTERS no lo tiene.
    if not ff_ligands:
        sf = structure_features.get(acc, {})
        sf_ligands = parse_ligand_field(sf.get("alpha_fill_ligands"))
        if sf_ligands:
            labels.update(sf_ligands)
            sources.add("alphafill")

    pdb = pdb_ligands.get(acc, []) or []
    if pdb:
        labels.update(pdb)
        sources.add("pdb_hetatm")

    return sorted(labels), sorted(sources)


def _foldseek_for(acc: str, five_filters: dict[str, dict[str, Any]],
                  structure_features: dict[str, dict[str, Any]]) -> str:
    candidate = _cell(five_filters.get(acc, {}).get("foldseek_top")).lower()
    if not candidate:
        candidate = _cell(structure_features.get(acc, {}).get("foldseek_top")).lower()
    return candidate or NA


def _enzymm_for(acc: str, five_filters: dict[str, dict[str, Any]],
                structure_features: dict[str, dict[str, Any]]) -> str:
    candidate = _cell(five_filters.get(acc, {}).get("enzymm_templates"))
    if not candidate:
        candidate = _cell(structure_features.get(acc, {}).get("enzymm_templates"))
    return candidate


def build_rows(pockets: Iterable[dict[str, Any]],
               catalog_rows: Iterable[dict[str, Any]],
               structure_feature_rows: Iterable[dict[str, Any]],
               five_filter_rows: Iterable[dict[str, Any]],
               alphafill_rows: Iterable[dict[str, Any]],
               sites_data: Iterable[dict[str, Any]],
               pdb_dir: Path,
               max_clash: float = 20.0,
               pdb_ligands: dict[str, list[str]] | None = None) -> list[dict[str, str]]:
    """Cruza una fila de pocket con todas las fuentes. No escribe archivos.

    `pdb_ligands` permite reutilizar una lectura previa del cache PDB; si se
    omite, se lee `pdb_dir`.
    """
    pocket_list = list(pockets or [])
    catalog = load_catalog(catalog_rows)
    structure_features = load_structure_features(structure_feature_rows)
    five_filters = load_five_filters(five_filter_rows)
    alphafill = parse_alphafill_hits(alphafill_rows, max_clash=max_clash)
    sites = load_uniprot_sites(sites_data)

    accessions = sorted({
        _norm_acc(row.get("accession")) for row in pocket_list
        if _norm_acc(row.get("accession"))
    })
    if pdb_ligands is None:
        pdb_ligands, _ = load_pdb_ligands(accessions, pdb_dir)

    rows: list[dict[str, str]] = []
    for pocket in pocket_list:
        acc = _norm_acc(pocket.get("accession"))
        genome, protein_id, catalog_present = _identity(
            acc, catalog, structure_features)
        ligands, ligand_sources = _ligands_for(
            acc, five_filters, alphafill, structure_features, pdb_ligands)
        foldseek = _foldseek_for(acc, five_filters, structure_features)
        enzymm = _enzymm_for(acc, five_filters, structure_features)
        residues = parse_residue_ids(pocket.get("residue_ids"))

        site_record = sites.get(acc, {})
        protein_features = site_record.get("features", []) or []
        overlaps = feature_overlaps(residues, protein_features)
        site_types = feature_types(overlaps)

        status, confidence = classify_pocket(ligands, site_types)
        evidence = build_evidence(
            ligand_sources, foldseek, enzymm, site_types,
            bool(protein_features), catalog_present)

        rows.append({
            "accession": acc or NA,
            "genome": genome,
            "protein_id": protein_id,
            "pocket_rank": _cell(pocket.get("pocket_rank")) or NA,
            "score": _cell(pocket.get("score")) or NA,
            "probability": _cell(pocket.get("probability")) or NA,
            "residues": _cell(pocket.get("residue_ids")) or NA,
            "ligand": ";".join(ligands) or NA,
            "foldseek_top": foldseek,
            "uniprot_feature_types": ";".join(site_types) or NA,
            "evidence": evidence,
            "confidence": confidence,
            "status": status,
        })

    rows.sort(key=lambda r: (r["accession"], _to_int(r["pocket_rank"]) or 10 ** 9))
    return rows


# ---------------------------------------------------------------------------
# Resumen y reporte
# ---------------------------------------------------------------------------

def _count_by(rows: Iterable[dict[str, str]], field: str) -> dict[str, int]:
    counts = Counter(row.get(field, NA) for row in rows)
    return dict(sorted(counts.items()))


def summarize(rows: list[dict[str, str]], *,
              pockets_path: Path, catalog_path: Path,
              structure_features_path: Path, five_filters_path: Path,
              alphafill_path: Path, sites_path: Path, pdb_dir: Path,
              source_counts: dict[str, int],
              max_clash: float) -> dict[str, Any]:
    """Resumen determinista de la tabla y de las fuentes usadas."""
    accessions = sorted({row["accession"] for row in rows})
    status_counts = _count_by(rows, "status")
    confidence_counts = _count_by(rows, "confidence")
    not_available = {
        col: sum(1 for row in rows if row.get(col) == NA)
        for col in COLS
    }
    with_ligand = [row for row in rows if row["ligand"] != NA]
    with_foldseek = [row for row in rows if row["foldseek_top"] != NA]
    with_site = [row for row in rows if row["uniprot_feature_types"] != NA]
    with_alphafill = [row for row in with_ligand if "alphafill" in row["evidence"]]
    with_pdb = [row for row in with_ligand if "pdb_hetatm" in row["evidence"]]

    def _accs(subset: list[dict[str, str]]) -> list[str]:
        return sorted({row["accession"] for row in subset})

    return {
        "version": VERSION,
        "n_rows": len(rows),
        "n_structures": len(accessions),
        "n_pockets_with_ligand": len(with_ligand),
        "n_pockets_with_foldseek": len(with_foldseek),
        "n_pockets_with_uniprot_site": len(with_site),
        "n_pockets_with_alphafill": len(with_alphafill),
        "n_pockets_with_pdb_hetatm": len(with_pdb),
        "n_structures_with_ligand": len(_accs(with_ligand)),
        "n_structures_with_foldseek": len(_accs(with_foldseek)),
        "n_structures_with_uniprot_site": len(_accs(with_site)),
        "n_structures_with_alphafill": len(_accs(with_alphafill)),
        "n_structures_with_pdb_hetatm": len(_accs(with_pdb)),
        "status_counts": status_counts,
        "confidence_counts": confidence_counts,
        "not_available_counts": not_available,
        "inputs": {
            "pockets": {
                "path": _rel(pockets_path),
                "n_rows": source_counts.get("pockets", 0),
                "n_structures": len(accessions),
            },
            "kaggler_catalog": {
                "path": _rel(catalog_path),
                "n_rows": source_counts.get("catalog_rows", 0),
                "n_matched": source_counts.get("catalog_matched", 0),
            },
            "structure_features": {
                "path": _rel(structure_features_path),
                "n_rows": source_counts.get("structure_feature_rows", 0),
                "n_matched": source_counts.get("structure_feature_matched", 0),
            },
            "five_filters": {
                "path": _rel(five_filters_path),
                "n_rows": source_counts.get("five_filter_rows", 0),
                "n_matched": source_counts.get("five_filter_matched", 0),
            },
            "alphafill_hits": {
                "path": _rel(alphafill_path),
                "n_rows": source_counts.get("alphafill_rows", 0),
                "n_matched": source_counts.get("alphafill_matched", 0),
                "max_clash": max_clash,
            },
            "uniprot_sites": {
                "path": _rel(sites_path),
                "n_rows": source_counts.get("sites_rows", 0),
                "n_matched": source_counts.get("sites_matched", 0),
            },
            "pdb_cache": {
                "path": _rel(pdb_dir),
                "n_pdb_read": source_counts.get("pdb_read", 0),
                "n_with_hetatm": source_counts.get("pdb_with_hetatm", 0),
            },
        },
        "notes": [
            "Un pocket es una cavidad geométrica de P2Rank, no una función.",
            "Los ligandos AlphaFill/PDB son a nivel proteína; no hay asignación "
            "ligando-pocket en estas fuentes.",
            "El solapamiento UniProt es posicional (residuo PDB = posición "
            "UniProt); no hay alineamiento local.",
            "confidence es una heurística de evidencia, no una probabilidad "
            "calibrada ni una confirmación funcional.",
        ],
    }


def render_report(summary: dict[str, Any]) -> str:
    """Reporte Markdown reproducible a partir del resumen."""
    inputs = summary["inputs"]
    lines = [
        "# Diccionario de bolsillos (pocket candidates)",
        "",
        f"Versión `{summary['version']}`. Una fila por pocket P2Rank.",
        "No asigna función: cruza evidencia existente.",
        "",
        "## Entrada",
        "",
        "| fuente | filas | estructuras de pockets |",
        "|---|---:|---:|",
    ]
    labels = [
        ("pockets", "pockets P2Rank"),
        ("kaggler_catalog", "Kaggler catalog"),
        ("structure_features", "structure_features"),
        ("five_filters", "FIVE_FILTERS"),
        ("alphafill_hits", "ALPHAFILL_HITS"),
        ("uniprot_sites", "uniprot_sites"),
        ("pdb_cache", "PDB cache"),
    ]
    for key, label in labels:
        item = inputs.get(key, {})
        rows = item.get("n_rows", item.get("n_pdb_read", 0))
        if key == "pockets":
            matched = item.get("n_structures", 0)
        elif key == "pdb_cache":
            matched = item.get("n_with_hetatm", 0)
        else:
            matched = item.get("n_matched", 0)
        lines.append(f"| {label} | {rows} | {matched} |")
    lines += [
        "",
        "## Cobertura",
        "",
        "| métrica | n |",
        "|---|---:|",
        f"| Pockets | {summary['n_rows']} |",
        f"| Estructuras | {summary['n_structures']} |",
        f"| Pockets con ligando | {summary['n_pockets_with_ligand']} |",
        f"| Pockets con Foldseek | {summary['n_pockets_with_foldseek']} |",
        f"| Pockets con feature UniProt solapada | "
        f"{summary['n_pockets_with_uniprot_site']} |",
        f"| Estructuras con ligando | {summary['n_structures_with_ligand']} |",
        f"| Estructuras con Foldseek | {summary['n_structures_with_foldseek']} |",
        f"| Estructuras con feature UniProt solapada | "
        f"{summary['n_structures_with_uniprot_site']} |",
        "",
        "## Estados",
        "",
        "| status | n |",
        "|---|---:|",
    ]
    for key, value in summary["status_counts"].items():
        lines.append(f"| {key} | {value} |")
    lines += [
        "",
        "## Confianza",
        "",
        "| confidence | n |",
        "|---|---:|",
    ]
    for key, value in summary["confidence_counts"].items():
        lines.append(f"| {key} | {value} |")
    lines += [
        "",
        "## Campos vacíos",
        "",
        "| campo | not_available |",
        "|---|---:|",
    ]
    for key, value in summary["not_available_counts"].items():
        lines.append(f"| {key} | {value} |")

    n_lig = summary["n_pockets_with_ligand"]
    n_fold = summary["n_pockets_with_foldseek"]
    n_site = summary["n_pockets_with_uniprot_site"]
    n_total = summary["n_rows"]
    lines += [
        "",
        "## Lectura",
        "",
        f"- {n_total} pockets de {summary['n_structures']} estructuras: "
        f"{n_lig} con ligando, {n_fold} con Foldseek, {n_site} con feature "
        "UniProt solapada.",
        "- Los ligandos son a nivel proteína: no se asigna un ligando concreto "
        "a un pocket.",
        "- Ningún pocket se etiqueta como enzima, familia o actividad.",
        "",
        "## Límites",
        "",
        "- P2Rank da cavidades geométricas; score/probability no son función.",
        "- AlphaFill/PDB pueden tener ligandos transplantados con clash; se "
        f"filtra clash > {inputs['alphafill_hits']['max_clash']}.",
        "- El mapeo UniProt usa número de residuo, sin alineamiento; puede "
        "fallar si el PDB está renumerado.",
        "- `confidence=high` solo significa dos tipos de evidencia, no "
        "actividad confirmada.",
        "- No hay gold negativo de pockets ni validación experimental.",
        "",
        "## Reutilización",
        "",
        "`build_rows`, `parse_residue_ids`, `feature_overlaps`, "
        "`parse_alphafill_hits` y `classify_pocket` son funciones puras. "
        "Cuando `pockets.tsv` crezca, se vuelve a correr el mismo comando y "
        "los consumidores leen las mismas columnas.",
        "",
    ]
    return "\n".join(lines)


# ---------------------------------------------------------------------------
# Escritura
# ---------------------------------------------------------------------------

def write_tsv(path: Path, rows: Iterable[dict[str, Any]], cols: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=cols, delimiter="\t",
                                lineterminator="\n", extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            clean = {}
            for col in cols:
                value = _cell(row.get(col))
                clean[col] = value or NA
            writer.writerow(clean)


def write_json(path: Path, data: dict[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(
        json.dumps(data, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8",
    )


# ---------------------------------------------------------------------------
# Orquestación
# ---------------------------------------------------------------------------

def build_dictionary(pockets_path: Path = DEFAULT_POCKETS,
                     catalog_path: Path = DEFAULT_CATALOG,
                     structure_features_path: Path = DEFAULT_STRUCTURE_FEATURES,
                     five_filters_path: Path = DEFAULT_FIVE_FILTERS,
                     alphafill_path: Path = DEFAULT_ALPHAFILL_HITS,
                     sites_path: Path = DEFAULT_UNIPROT_SITES,
                     pdb_dir: Path = DEFAULT_PDB_DIR,
                     max_clash: float = 20.0) -> dict[str, Any]:
    """Carga fuentes, construye filas y resumen. Solo lee el disco."""
    pocket_rows = _read_tsv(pockets_path)
    catalog_rows = _read_tsv(catalog_path)
    structure_feature_rows = _read_tsv(structure_features_path)
    five_filter_rows = _read_tsv(five_filters_path)
    alphafill_rows = _read_tsv(alphafill_path)

    sites_data: list[dict[str, Any]] = []
    if sites_path.exists():
        try:
            loaded = json.loads(sites_path.read_text(encoding="utf-8"))
            if isinstance(loaded, list):
                sites_data = [x for x in loaded if isinstance(x, dict)]
        except (OSError, ValueError):
            sites_data = []

    pocket_accs = sorted({
        _norm_acc(row.get("accession")) for row in pocket_rows
        if _norm_acc(row.get("accession"))
    })
    pdb_ligands, n_pdb_read = load_pdb_ligands(pocket_accs, pdb_dir)

    rows = build_rows(
        pocket_rows, catalog_rows, structure_feature_rows, five_filter_rows,
        alphafill_rows, sites_data, pdb_dir, max_clash=max_clash,
        pdb_ligands=pdb_ligands)

    catalog = load_catalog(catalog_rows)
    structure_features = load_structure_features(structure_feature_rows)
    five_filters = load_five_filters(five_filter_rows)
    alphafill = parse_alphafill_hits(alphafill_rows, max_clash=max_clash)
    sites = load_uniprot_sites(sites_data)

    source_counts = {
        "pockets": len(pocket_rows),
        "catalog_rows": len(catalog_rows),
        "catalog_matched": sum(1 for acc in pocket_accs if acc in catalog),
        "structure_feature_rows": len(structure_feature_rows),
        "structure_feature_matched": sum(
            1 for acc in pocket_accs if acc in structure_features),
        "five_filter_rows": len(five_filter_rows),
        "five_filter_matched": sum(
            1 for acc in pocket_accs if acc in five_filters),
        "alphafill_rows": len(alphafill_rows),
        "alphafill_matched": sum(1 for acc in pocket_accs if acc in alphafill),
        "sites_rows": len(sites_data),
        "sites_matched": sum(1 for acc in pocket_accs if acc in sites),
        "pdb_read": n_pdb_read,
        "pdb_with_hetatm": len(pdb_ligands),
    }

    summary = summarize(
        rows,
        pockets_path=pockets_path,
        catalog_path=catalog_path,
        structure_features_path=structure_features_path,
        five_filters_path=five_filters_path,
        alphafill_path=alphafill_path,
        sites_path=sites_path,
        pdb_dir=pdb_dir,
        source_counts=source_counts,
        max_clash=max_clash,
    )
    return {"rows": rows, "summary": summary}


def selftest() -> str:
    assert parse_residue_ids("A_1 A_107 A_12") == [("A", 1), ("A", 107), ("A", 12)]
    assert parse_residue_ids("") == []
    assert parse_residue_ids("A_x B_2") == [("B", 2)]

    features = [
        {"type": "Binding site", "start": 15, "end": 25},
        {"type": "Region", "start": 1, "end": 5},
    ]
    hits = feature_overlaps([("A", 10), ("A", 20)], features)
    assert [h["type"] for h in hits] == ["Binding site"]
    assert feature_types(hits) == ["Binding site"]

    assert parse_ligand_field("MG(2VPQ);ATP(4I94)") == ["ATP(4I94)", "MG(2VPQ)"]
    assert parse_ligand_field("") == []

    hits_rows = [
        {"uniprot": "p1", "ligand": "MG", "pdb_id": "1abc", "clash": "0",
         "error": ""},
        {"uniprot": "P1", "ligand": "ATP", "pdb_id": "2def", "clash": "25",
         "error": ""},
    ]
    parsed = parse_alphafill_hits(hits_rows, max_clash=20)
    assert parsed == {"P1": ["MG(1abc)"]}

    pdb = "\n".join([
        "ATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00  0.00           C",
        "HETATM    2  FE  HEM A 501       1.000   1.000   1.000  1.00  0.00          FE",
        "HETATM    3  O   HOH A 601       2.000   2.000   2.000  1.00  0.00           O",
    ])
    assert parse_pdb_hetatm(pdb) == ["HEM(A_501)"]

    status, confidence = classify_pocket(["MG(1abc)"], ["Binding site"])
    assert (status, confidence) == ("pocket_ligand_and_site", "high")
    status, confidence = classify_pocket(["MG(1abc)"], [])
    assert (status, confidence) == ("pocket_ligand", "low")
    status, confidence = classify_pocket([], ["Binding site"])
    assert (status, confidence) == ("pocket_site", "medium")
    status, confidence = classify_pocket([], ["Region"])
    assert (status, confidence) == ("pocket_site", "low")
    status, confidence = classify_pocket([], [])
    assert (status, confidence) == ("pocket_only", "low")

    evidence = build_evidence(["alphafill"], "1abc", "", ["Binding site"], True, True)
    assert evidence == "p2rank;ligand:alphafill;foldseek_template;uniprot_site_pocket"
    return "pocket dictionary OK"


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--pockets", type=Path, default=DEFAULT_POCKETS)
    ap.add_argument("--catalog", type=Path, default=DEFAULT_CATALOG)
    ap.add_argument("--structure-features", type=Path,
                    default=DEFAULT_STRUCTURE_FEATURES)
    ap.add_argument("--five-filters", type=Path, default=DEFAULT_FIVE_FILTERS)
    ap.add_argument("--alphafill", type=Path, default=DEFAULT_ALPHAFILL_HITS)
    ap.add_argument("--sites", type=Path, default=DEFAULT_UNIPROT_SITES)
    ap.add_argument("--pdb-dir", type=Path, default=DEFAULT_PDB_DIR)
    ap.add_argument("--out", type=Path, default=DEFAULT_OUT)
    ap.add_argument("--max-clash", type=float, default=20.0)
    ap.add_argument("--selftest", action="store_true")
    args = ap.parse_args(argv)

    if args.selftest:
        print(selftest())
        return 0

    result = build_dictionary(
        pockets_path=args.pockets,
        catalog_path=args.catalog,
        structure_features_path=args.structure_features,
        five_filters_path=args.five_filters,
        alphafill_path=args.alphafill,
        sites_path=args.sites,
        pdb_dir=args.pdb_dir,
        max_clash=args.max_clash,
    )
    rows = result["rows"]
    summary = result["summary"]

    write_tsv(args.out / "pocket_candidates.tsv", rows, COLS)
    write_json(args.out / "pocket_candidates_summary.json", summary)
    (args.out / "pocket_candidates_report.md").write_text(
        render_report(summary), encoding="utf-8")

    print(f"pocket candidates: {summary['n_rows']} pockets / "
          f"{summary['n_structures']} estructuras")
    print(f"ligando: {summary['n_pockets_with_ligand']} · "
          f"foldseek: {summary['n_pockets_with_foldseek']} · "
          f"uniprot solapado: {summary['n_pockets_with_uniprot_site']}")
    print(f"salida: {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
