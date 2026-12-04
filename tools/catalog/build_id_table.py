#!/usr/bin/env python3
"""Genera la tabla canónica ``genoma interno → organismo`` del catálogo.

Fuentes (todas del proyecto, sin red):

- ``data/reference_genomes.json``: 42 genomas de referencia clásicos con
  ``id``, ``species``, ``strain`` y ruta del FASTA.
- ``data/curation/organism_curation.tsv``: metadatos curados de los 400
  genomas del catálogo (organismo, cepa, filo, tamaño, GC, estilo de vida).
- ``data/curation/genomes_master.tsv``: respaldo si falta la tabla curada.

Salida: ``data/catalog/genome_ids.tsv``, una fila por directorio anotado en
``data/regulation/``. Las columnas son estables (contrato para la GUI y para
quien quiera cruzar ids):

    genome  kind  accession  organism  strain  phylum  size_mb  gc  lifestyle  source

``kind`` es ``catalog`` (400 GCF), ``reference`` (42 clásicos) o ``unknown``
(sin metadatos: no se inventan nombres). La GUI muestra organismo y filo; si
la tabla falta, ``webapp/catalog.py`` la deriva al vuelo de las mismas fuentes.

Uso::

    python3 tools/catalog/build_id_table.py --write
    python3 tools/catalog/build_id_table.py --check   # exit 1 si desactualizada
    python3 tools/catalog/build_id_table.py --json    # resumen de cobertura
"""
from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path
from typing import Any, Iterable

ROOT = Path(__file__).resolve().parents[2]
DEFAULT_DATA_ROOT = ROOT / "data"
ID_TABLE_REL = Path("catalog") / "genome_ids.tsv"
FIELDS = ("genome", "kind", "accession", "organism", "strain", "phylum",
          "size_mb", "gc", "lifestyle", "source")


def _read_tsv(path: Path) -> list[dict[str, str]]:
    try:
        with path.open(encoding="utf-8", newline="") as handle:
            return [dict(row) for row in csv.DictReader(handle, delimiter="\t")]
    except OSError:
        return []


def _clean(value: Any) -> str:
    text = str(value if value is not None else "").strip()
    return "" if text.lower() in {"unknown", "nan", "none"} else text


def reference_rows(data_root: Path) -> dict[str, dict[str, str]]:
    """``id -> fila`` de ``data/reference_genomes.json`` (42 genomas)."""
    path = data_root / "reference_genomes.json"
    try:
        entries = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return {}
    out: dict[str, dict[str, str]] = {}
    for entry in entries if isinstance(entries, list) else []:
        if not isinstance(entry, dict):
            continue
        genome = _clean(entry.get("id") or entry.get("genome"))
        if not genome:
            continue
        out[genome] = {
            "genome": genome,
            "kind": "reference",
            "accession": "",
            "organism": _clean(entry.get("species") or entry.get("organism")),
            "strain": _clean(entry.get("strain")),
            "phylum": "",
            "size_mb": "",
            "gc": "",
            "lifestyle": "",
            "source": "data/reference_genomes.json",
        }
    return out


def catalog_rows(data_root: Path) -> dict[str, dict[str, str]]:
    """``genome -> fila`` de los 400 GCF (curated o master)."""
    curated = _read_tsv(data_root / "curation" / "organism_curation.tsv")
    master = _read_tsv(data_root / "curation" / "genomes_master.tsv")
    by_genome: dict[str, dict[str, str]] = {}
    # Primero el master (base), luego la curación (más completa) lo sobrescribe.
    for row in master:
        genome = _clean(row.get("genome"))
        if not genome:
            continue
        by_genome[genome] = {
            "genome": genome,
            "kind": "catalog",
            "accession": genome,
            "organism": _clean(row.get("organism")),
            "strain": _clean(row.get("strain")),
            "phylum": _clean(row.get("phylum")),
            "size_mb": _clean(row.get("size_mb")),
            "gc": "",
            "lifestyle": _clean(row.get("lifestyle_expected")),
            "source": "data/curation/genomes_master.tsv",
        }
    for row in curated:
        genome = _clean(row.get("genome"))
        if not genome:
            continue
        by_genome[genome] = {
            "genome": genome,
            "kind": "catalog",
            "accession": genome,
            "organism": _clean(row.get("organism")),
            "strain": _clean(row.get("strain")),
            "phylum": _clean(row.get("phylum")),
            "size_mb": _clean(row.get("genome_size_mb") or row.get("size_mb")),
            "gc": _clean(row.get("gc")),
            "lifestyle": _clean(row.get("lifestyle_curated")
                                or row.get("lifestyle_expected")),
            "source": "data/curation/organism_curation.tsv",
        }
    return by_genome


def annotated_genomes(data_root: Path) -> list[str]:
    """Directorios de ``data/regulation`` con ``genes.tsv`` (los anotados)."""
    regulation = data_root / "regulation"
    if not regulation.is_dir():
        return []
    try:
        entries = list(regulation.iterdir())
    except OSError:
        return []
    return sorted(
        entry.name for entry in entries
        if entry.is_dir() and not entry.name.startswith(".")
        and (entry / "genes.tsv").is_file())


def build_rows(data_root: str | Path | None = None) -> list[dict[str, str]]:
    """Construye las filas de la tabla (una por genoma anotado)."""
    root = Path(data_root or DEFAULT_DATA_ROOT)
    references = reference_rows(root)
    catalogs = catalog_rows(root)
    rows: list[dict[str, str]] = []
    for genome in annotated_genomes(root):
        row = references.get(genome) or catalogs.get(genome)
        if row is None:
            row = {
                "genome": genome, "kind": "unknown", "accession": "",
                "organism": "", "strain": "", "phylum": "", "size_mb": "",
                "gc": "", "lifestyle": "", "source": "sin metadatos",
            }
        rows.append({field: str(row.get(field, "")) for field in FIELDS})
    return rows


def render_tsv(rows: Iterable[dict[str, str]]) -> str:
    """TSV con cabecera estable (sin traducir; es contrato de datos)."""
    lines = ["\t".join(FIELDS)]
    for row in rows:
        lines.append("\t".join(str(row.get(field, "")) for field in FIELDS))
    return "\n".join(lines) + "\n"


def coverage(rows: Iterable[dict[str, str]]) -> dict[str, int]:
    """Resumen de cobertura para ``--json`` y ``--check``."""
    rows = list(rows)
    return {
        "n_genomes": len(rows),
        "n_catalog": sum(1 for r in rows if r["kind"] == "catalog"),
        "n_reference": sum(1 for r in rows if r["kind"] == "reference"),
        "n_unknown": sum(1 for r in rows if r["kind"] == "unknown"),
        "with_organism": sum(1 for r in rows if r["organism"]),
        "with_phylum": sum(1 for r in rows if r["phylum"]),
    }


def table_path(data_root: str | Path | None = None) -> Path:
    return Path(data_root or DEFAULT_DATA_ROOT) / ID_TABLE_REL


def write_table(data_root: str | Path | None = None) -> Path:
    """Escribe la tabla; devuelve la ruta. Nunca toca otra cosa en ``data/``."""
    path = table_path(data_root)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(".tsv.tmp")
    tmp.write_text(render_tsv(build_rows(data_root)), encoding="utf-8")
    tmp.replace(path)
    return path


def check_table(data_root: str | Path | None = None) -> list[str]:
    """Problemas de la tabla frente a las fuentes (lista vacía = ok)."""
    path = table_path(data_root)
    expected = render_tsv(build_rows(data_root))
    if not path.is_file():
        return [f"falta {path}"]
    try:
        current = path.read_text(encoding="utf-8")
    except OSError as exc:
        return [f"no se pudo leer {path}: {exc}"]
    if current != expected:
        # Localiza una diferencia legible para no imprimir 442 líneas.
        current_rows = {line.split("\t", 1)[0]: line
                        for line in current.splitlines()[1:] if line}
        expected_rows = {line.split("\t", 1)[0]: line
                         for line in expected.splitlines()[1:] if line}
        changed = sorted(
            key for key in set(current_rows) | set(expected_rows)
            if current_rows.get(key) != expected_rows.get(key))
        return [f"tabla desactualizada ({len(changed)} filas; p. ej. "
                f"{changed[:5]})"]
    return []


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--data-root", type=Path, default=DEFAULT_DATA_ROOT)
    ap.add_argument("--write", action="store_true",
                    help="regenerar data/catalog/genome_ids.tsv")
    ap.add_argument("--check", action="store_true",
                    help="exit 1 si la tabla falta o no coincide")
    ap.add_argument("--json", action="store_true",
                    help="imprimir cobertura y ruta en JSON")
    args = ap.parse_args(argv)

    if args.write:
        path = write_table(args.data_root)
        rows = build_rows(args.data_root)
        print(f"escrito {path} ({len(rows)} filas)")
    problems = check_table(args.data_root) if args.check else []
    if args.json:
        print(json.dumps({"table": str(table_path(args.data_root)),
                          "coverage": coverage(build_rows(args.data_root))},
                         ensure_ascii=False, indent=2))
    if problems:
        for problem in problems:
            print(f"ERROR {problem}")
        return 1
    if args.check:
        print("tabla al día: " + json.dumps(coverage(build_rows(args.data_root)),
                                           ensure_ascii=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
