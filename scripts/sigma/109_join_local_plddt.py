#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Une pLDDT local al diccionario de pockets por ``(accession, pocket_rank)``.

Toma las dos tablas ya calculadas (no vuelve a leer PDB ni corre P2Rank):

- ``pocket_candidates.tsv``: diccionario de evidencia por pocket (105);
- ``pocket_local_plddt.tsv``: pLDDT local de los residuos del pocket (108).

Agrega ``tier`` (si el diccionario no la trae), ``local_plddt_mean/min/max``,
``local_class`` y ``local_n_found``. Escribe tres archivos nuevos sin tocar el
diccionario original:

- ``pocket_candidates_enriched.tsv``
- ``pocket_candidates_enriched_summary.json``
- ``pocket_candidates_enriched_report.md``

Uso:
    python scripts/sigma/109_join_local_plddt.py
    python scripts/sigma/109_join_local_plddt.py --pockets RUTA --plddt RUTA
    python scripts/sigma/109_join_local_plddt.py --out DIR
    python scripts/sigma/109_join_local_plddt.py --selftest
"""
from __future__ import annotations

import argparse
import csv
import json
import sys
from collections import Counter
from pathlib import Path
from statistics import median
from typing import Any, Iterable

ROOT = Path(__file__).resolve().parents[2]

VERSION = "1.0.0"
NA = "not_available"
LOCAL_CLASSES = ("high", "medium", "low", "not_available")

#: Columnas que aporta el join y que no existen en ``pocket_candidates.tsv``.
LOCAL_COLS = [
    "local_plddt_mean",
    "local_plddt_min",
    "local_plddt_max",
    "local_class",
    "local_n_found",
]

#: Esquema de salida. Se conserva el orden de 105 y se inserta ``tier``
#: (ausente en el diccionario original, presente en la tabla de pLDDT) junto a
#: la accesión, más las columnas locales al final.
COLS = [
    "accession",
    "tier",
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
    *LOCAL_COLS,
]

DEFAULT_POCKETS = ROOT / "data" / "sigma" / "structures" / "pocket_candidates.tsv"
DEFAULT_PLDDT = ROOT / "data" / "sigma" / "structures" / "pocket_local_plddt.tsv"
DEFAULT_OUT = ROOT / "data" / "sigma" / "structures"
ENRICHED_NAME = "pocket_candidates_enriched"


# ---------------------------------------------------------------------------
# Utilidades
# ---------------------------------------------------------------------------

def _cell(value: Any) -> str:
    """Texto limpio (sin tabs ni saltos); ``None`` -> cadena vacía."""
    if value is None:
        return ""
    return str(value).replace("\t", " ").replace("\n", " ").strip()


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


def read_tsv(path: Path) -> list[dict[str, str]]:
    """Lee un TSV; devuelve ``[]`` si el archivo no existe."""
    if not path.exists():
        return []
    with path.open(encoding="utf-8", errors="replace", newline="") as fh:
        return [dict(row) for row in csv.DictReader(fh, delimiter="\t")]


def normalize_accession(value: Any) -> str:
    return _cell(value).upper()


def normalize_rank(value: Any) -> str:
    """Normaliza ``1``, ``1.0`` y ``" 1 "`` al mismo texto."""
    text = _cell(value)
    try:
        return str(int(float(text)))
    except (TypeError, ValueError):
        return text


def join_key(row: dict[str, Any]) -> tuple[str, str]:
    """Clave ``(accession, pocket_rank)`` normalizada."""
    return (normalize_accession(row.get("accession")),
            normalize_rank(row.get("pocket_rank")))


def normalize_class(value: Any) -> str:
    """Solo admite las clases de 108; cualquier otra cosa es ``not_available``."""
    text = _cell(value).lower()
    return text if text in LOCAL_CLASSES else NA


def _local_values(row: dict[str, str] | None) -> dict[str, Any]:
    """Columnas locales para una fila del join (o ``None`` si no matcheó)."""
    if row is None:
        return {
            "local_plddt_mean": NA,
            "local_plddt_min": NA,
            "local_plddt_max": NA,
            "local_class": NA,
            "local_n_found": 0,
        }
    return {
        "local_plddt_mean": _cell(row.get("local_plddt_mean")) or NA,
        "local_plddt_min": _cell(row.get("local_plddt_min")) or NA,
        "local_plddt_max": _cell(row.get("local_plddt_max")) or NA,
        "local_class": normalize_class(row.get("local_class")),
        "local_n_found": _to_int(
            row.get("n_found") if row.get("n_found") else
            row.get("local_n_found")) or 0,
    }


# ---------------------------------------------------------------------------
# Join puro
# ---------------------------------------------------------------------------

def index_plddt(rows: Iterable[dict[str, str]]) -> tuple[dict[tuple[str, str],
                                                          dict[str, str]], int]:
    """Índice por ``(accession, rank)``; la primera fila gana si hay duplicados.

    Devuelve ``(índice, n_duplicados)``.
    """
    index: dict[tuple[str, str], dict[str, str]] = {}
    duplicates = 0
    for row in rows:
        key = join_key(row)
        if not key[0]:
            continue
        if key in index:
            duplicates += 1
            continue
        index[key] = row
    return index, duplicates


def enrich_rows(candidate_rows: Iterable[dict[str, str]],
                plddt_rows: Iterable[dict[str, str]]) -> tuple[
                    list[dict[str, Any]], dict[str, Any]]:
    """Cruza las filas y devuelve ``(filas, metadatos del join)``.

    No modifica las filas de entrada. Un pocket sin contraparte en la tabla de
    pLDDT queda con ``local_class=not_available`` y valores locales vacíos:
    nunca se inventa un pLDDT.
    """
    plddt_list = list(plddt_rows)
    index, duplicates = index_plddt(plddt_list)
    rows: list[dict[str, Any]] = []
    for candidate in candidate_rows:
        key = join_key(candidate)
        local = index.get(key)
        row: dict[str, Any] = {
            column: _cell(candidate.get(column)) for column in COLS
            if column not in LOCAL_COLS
        }
        # ``tier`` no existe en pocket_candidates.tsv: viene de la tabla local.
        row["tier"] = _cell(local.get("tier")).upper() if local else NA
        if not row["tier"]:
            row["tier"] = NA
        row.update(_local_values(local))
        row["_matched"] = local is not None
        rows.append(row)

    matched = sum(1 for row in rows if row["_matched"])
    meta = {
        "n_matched": matched,
        "n_unmatched": len(rows) - matched,
        "n_plddt_rows": len(plddt_list),
        "n_duplicate_plddt_keys": duplicates,
    }
    return rows, meta


def build(pockets_path: Path = DEFAULT_POCKETS,
          plddt_path: Path = DEFAULT_PLDDT) -> dict[str, Any]:
    """Lee las dos tablas y devuelve filas enriquecidas + resumen."""
    candidate_rows = read_tsv(pockets_path)
    if not candidate_rows:
        raise FileNotFoundError(
            f"No hay filas en el diccionario de pockets: {pockets_path}")
    plddt_rows = read_tsv(plddt_path)
    rows, meta = enrich_rows(candidate_rows, plddt_rows)
    summary = summarize(
        rows, pockets_path=pockets_path, plddt_path=plddt_path,
        n_pockets_rows=len(candidate_rows), **meta)
    return {"rows": rows, "summary": summary}


# ---------------------------------------------------------------------------
# Resumen
# ---------------------------------------------------------------------------

def summarize(rows: list[dict[str, Any]], *, pockets_path: Path,
              plddt_path: Path, n_pockets_rows: int, n_matched: int,
              n_unmatched: int, n_plddt_rows: int,
              n_duplicate_plddt_keys: int) -> dict[str, Any]:
    """Resumen determinista: clases, cruce tier global × clase local y C alto."""
    accessions = sorted({row["accession"] for row in rows if row["accession"]})
    class_counts = Counter(row["local_class"] for row in rows)
    for name in LOCAL_CLASSES:
        class_counts.setdefault(name, 0)
    tier_counts = Counter(row["tier"] for row in rows)

    tiers = sorted(tier for tier in tier_counts if tier != NA)
    by_tier_class: dict[str, dict[str, int]] = {}
    for tier in tiers:
        subset = [row for row in rows if row["tier"] == tier]
        counts = Counter(row["local_class"] for row in subset)
        by_tier_class[tier] = {
            name: int(counts.get(name, 0))
            for name in ("high", "medium", "low", "not_available")
        }

    means = [value for value in (_to_float(row["local_plddt_mean"])
                                 for row in rows) if value is not None]
    c_rows = [row for row in rows if row["tier"] == "C"]
    c_local_alto = sum(1 for row in c_rows if row["local_class"] == "high")
    a_local_bajo = sum(1 for row in rows
                       if row["tier"] == "A"
                       and row["local_class"] == "low")

    by_confidence: dict[str, dict[str, int]] = {}
    for confidence in sorted({row["confidence"] for row in rows}):
        subset = [row for row in rows if row["confidence"] == confidence]
        counts = Counter(row["local_class"] for row in subset)
        by_confidence[confidence] = {
            name: int(counts.get(name, 0))
            for name in ("high", "medium", "low", "not_available")
        }

    return {
        "version": VERSION,
        "n_rows": len(rows),
        "n_structures": len(accessions),
        "n_matched": n_matched,
        "n_unmatched": n_unmatched,
        "local_class_counts": {
            name: int(class_counts.get(name, 0)) for name in LOCAL_CLASSES},
        "tier_counts": dict(sorted(tier_counts.items())),
        "by_tier_local_class": by_tier_class,
        "by_confidence_local_class": by_confidence,
        "c_local_alto": c_local_alto,
        "c_local_alto_pct": (round(100.0 * c_local_alto / len(c_rows), 1)
                             if c_rows else 0.0),
        "a_local_bajo": a_local_bajo,
        "local_plddt_mean_stats": {
            "n": len(means),
            "min": round(min(means), 2) if means else None,
            "median": round(median(means), 2) if means else None,
            "max": round(max(means), 2) if means else None,
        },
        "inputs": {
            "pockets": {
                "path": _rel(pockets_path),
                "n_rows": n_pockets_rows,
                "has_tier": False,
            },
            "local_plddt": {
                "path": _rel(plddt_path),
                "n_rows": n_plddt_rows,
                "n_duplicate_keys": n_duplicate_plddt_keys,
            },
        },
        "notes": [
            "El join es por (accession, pocket_rank); no se inventan filas.",
            "tier describe la estructura global (A/B/C) y se toma de la tabla "
            "de pLDDT local porque pocket_candidates.tsv no la incluye.",
            "local_class describe los residuos del pocket (high >= 0.80, "
            "medium 0.70-0.80, low < 0.70 en escala 0-1).",
            "pLDDT local alto no implica función, ligando ni sitio catalítico.",
        ],
    }


def _fmt(number: int) -> str:
    """Miles con punto (estilo es-CL) para los Markdown."""
    return f"{int(number):,}".replace(",", ".")


def _dec(value: Any) -> str:
    """Decimal con coma para los Markdown; ``None`` -> ``—``."""
    if value is None:
        return "—"
    return f"{float(value):.2f}".replace(".", ",")


def _pct(value: Any) -> str:
    """Porcentaje con un decimal y coma."""
    return f"{float(value):.1f}".replace(".", ",")


def render_report(summary: dict[str, Any]) -> str:
    """Reporte Markdown reproducible con los números del resumen."""
    classes = summary["local_class_counts"]
    by_tier = summary["by_tier_local_class"]
    mean_stats = summary["local_plddt_mean_stats"]
    lines = [
        "# pLDDT local en el diccionario de pockets",
        "",
        f"Versión `{summary['version']}`. Una fila por pocket P2Rank, unida por "
        "`(accession, pocket_rank)`.",
        "",
        "Cruza `pocket_candidates.tsv` (evidencia por pocket) con "
        "`pocket_local_plddt.tsv` (pLDDT de los residuos del pocket). "
        "**No asigna función.**",
        "",
        "## Entrada",
        "",
        "| fuente | filas |",
        "|---|---:|",
        f"| `{summary['inputs']['pockets']['path']}` | "
        f"{_fmt(summary['inputs']['pockets']['n_rows'])} |",
        f"| `{summary['inputs']['local_plddt']['path']}` | "
        f"{_fmt(summary['inputs']['local_plddt']['n_rows'])} |",
        "",
        "## Cobertura del join",
        "",
        "| métrica | n |",
        "|---|---:|",
        f"| Pockets enriquecidos | {_fmt(summary['n_rows'])} |",
        f"| Estructuras | {_fmt(summary['n_structures'])} |",
        f"| Con pLDDT local | {_fmt(summary['n_matched'])} |",
        f"| Sin contraparte (`not_available`) | {_fmt(summary['n_unmatched'])} |",
        f"| Claves duplicadas en pLDDT | "
        f"{_fmt(summary['inputs']['local_plddt']['n_duplicate_keys'])} |",
        "",
        "## Clase local",
        "",
        "| `local_class` | Pockets |",
        "|---|---:|",
        f"| `high` (≥0,80) | **{_fmt(classes['high'])}** |",
        f"| `medium` (0,70–0,80) | {_fmt(classes['medium'])} |",
        f"| `low` (<0,70) | {_fmt(classes['low'])} |",
        f"| `not_available` | {_fmt(classes['not_available'])} |",
        f"| **Total** | **{_fmt(summary['n_rows'])}** |",
        "",
        "## Tier global × clase local",
        "",
        "| Tier | high | medium | low | not_available |",
        "|---|---:|---:|---:|---:|",
    ]
    for tier in sorted(by_tier):
        counts = by_tier[tier]
        lines.append(
            f"| {tier} | {_fmt(counts['high'])} | {_fmt(counts['medium'])} "
            f"| {_fmt(counts['low'])} | {_fmt(counts['not_available'])} |")
    lines += [
        "",
        f"**C_local_alto:** {_fmt(summary['c_local_alto'])} pockets de tier C "
        f"con `local_class=high` "
        f"({_pct(summary['c_local_alto_pct'])}% de los C).",
        f"También hay {_fmt(summary['a_local_bajo'])} pockets de tier A con "
        "pLDDT local bajo: el tier global no garantiza residuo fino.",
        "",
        "## Lectura",
        "",
        "- `tier` es la confianza global del modelo (A/B/C); `local_class` es "
        "la confianza de los residuos del pocket.",
        "- Un pocket C con pLDDT local alto es una hipótesis acotada: la "
        "región local está mejor definida, pero sigue sin función asignada.",
        "- Un pocket A con pLDDT local bajo no debe usarse para residuo fino.",
        "- El pLDDT medio de los pockets con valor va de "
        f"{_dec(mean_stats['min'])} a {_dec(mean_stats['max'])} "
        f"(mediana {_dec(mean_stats['median'])}, "
        f"n={_fmt(mean_stats['n'])}), en escala 0–1.",
        "",
        "## Columnas agregadas",
        "",
        "`tier`, `local_plddt_mean`, `local_plddt_min`, `local_plddt_max`, "
        "`local_class`, `local_n_found`.",
        "",
        "`local_n_found` es cuántos residuos del pocket tenían B-factor en el "
        "PDB; si falta la tabla local, queda 0 y `local_class=not_available`.",
        "",
        "## Reproducir",
        "",
        "```bash",
        "python scripts/sigma/109_join_local_plddt.py",
        "```",
        "",
        "Salidas:",
        "",
        "```text",
        "data/sigma/structures/pocket_candidates_enriched.tsv",
        "data/sigma/structures/pocket_candidates_enriched_summary.json",
        "data/sigma/structures/pocket_candidates_enriched_report.md",
        "```",
        "",
        "El diccionario original `pocket_candidates.tsv` **no se modifica**.",
        "",
        "## Límites",
        "",
        "- El join es posicional por `(accession, pocket_rank)`; una tabla "
        "local regenerada con otro ranking dejaría de matchear.",
        "- pLDDT local alto ≠ función, ligando, sitio catalítico ni validación.",
        "- Usa el pLDDT del B-factor del PDB (ver `docs/LOCAL_PLDDT.md`); no "
        "corrige el modelo ni agrega evidencia experimental.",
        "- `not_available` es literal: no se rellena con 0 ni con una "
        "suposición.",
        "",
    ]
    return "\n".join(lines)


# ---------------------------------------------------------------------------
# Escritura
# ---------------------------------------------------------------------------

def _clean(value: Any) -> str:
    text = _cell(value)
    return text if text else NA


def write_tsv(path: Path, rows: Iterable[dict[str, Any]]) -> None:
    """Escribe el TSV enriquecido con columnas estables."""
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=COLS, delimiter="\t",
                                lineterminator="\n", extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow({column: _clean(row.get(column))
                             for column in COLS})


def write_outputs(rows: list[dict[str, Any]], summary: dict[str, Any],
                  out_dir: Path = DEFAULT_OUT) -> dict[str, Path]:
    """Escribe TSV + JSON + Markdown y devuelve sus rutas."""
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    paths = {
        "tsv": out_dir / f"{ENRICHED_NAME}.tsv",
        "summary": out_dir / f"{ENRICHED_NAME}_summary.json",
        "report": out_dir / f"{ENRICHED_NAME}_report.md",
    }
    write_tsv(paths["tsv"], rows)
    paths["summary"].write_text(
        json.dumps(summary, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8")
    paths["report"].write_text(render_report(summary), encoding="utf-8")
    return paths


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def selftest() -> str:
    """Prueba mínima del join, sin tocar el disco."""
    candidates = [
        {"accession": "P1", "pocket_rank": "1", "score": "9.0",
         "residues": "A_1"},
        {"accession": "P1", "pocket_rank": "2", "score": "1.0"},
        {"accession": "P2", "pocket_rank": "1", "score": "5.0"},
    ]
    plddt = [
        {"accession": "p1", "pocket_rank": "1.0", "tier": "c",
         "local_plddt_mean": "0.85", "local_plddt_min": "0.80",
         "local_plddt_max": "0.90", "local_class": "high", "n_found": "4"},
        {"accession": "P2", "pocket_rank": "1", "tier": "A",
         "local_plddt_mean": "0.65", "local_plddt_min": "0.50",
         "local_plddt_max": "0.75", "local_class": "low", "n_found": "3"},
    ]
    rows, meta = enrich_rows(candidates, plddt)
    assert len(rows) == 3
    assert meta["n_matched"] == 2 and meta["n_unmatched"] == 1
    assert rows[0]["tier"] == "C" and rows[0]["local_class"] == "high"
    assert rows[0]["local_n_found"] == 4
    assert rows[1]["local_class"] == NA
    assert rows[2]["local_class"] == "low"
    summary = summarize(
        rows, pockets_path=Path("x"), plddt_path=Path("y"),
        n_pockets_rows=3, **meta)
    assert summary["c_local_alto"] == 1
    assert summary["local_class_counts"]["high"] == 1
    assert summary["local_class_counts"]["low"] == 1
    return "pocket local join OK"


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Une pLDDT local al diccionario de pockets.")
    parser.add_argument("--pockets", type=Path, default=DEFAULT_POCKETS,
                        help="diccionario pocket_candidates.tsv")
    parser.add_argument("--plddt", type=Path, default=DEFAULT_PLDDT,
                        help="tabla pocket_local_plddt.tsv")
    parser.add_argument("--out", type=Path, default=DEFAULT_OUT,
                        help="directorio de salida")
    parser.add_argument("--selftest", action="store_true")
    args = parser.parse_args(argv)

    if args.selftest:
        print(selftest())
        return 0

    try:
        result = build(args.pockets, args.plddt)
    except FileNotFoundError as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
    paths = write_outputs(result["rows"], result["summary"], args.out)
    summary = result["summary"]
    print(
        f"pockets: {summary['n_rows']} · "
        f"con pLDDT: {summary['n_matched']} · "
        f"clases: {summary['local_class_counts']} · "
        f"C_local_alto: {summary['c_local_alto']}")
    print(f"salida: {paths['tsv']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
