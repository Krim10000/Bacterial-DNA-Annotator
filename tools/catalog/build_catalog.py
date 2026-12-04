#!/usr/bin/env python3
"""Construye un catálogo SQLite derivado de las tablas de evidencia.

Los archivos TSV siguen siendo la fuente de verdad. Este catálogo solo indexa
las tablas que más se consultan (bolsillos, metales, alostería, brechas, coste
por especie) para evitar globs y lecturas repetidas.

Uso:
    python tools/catalog/build_catalog.py
    python tools/catalog/build_catalog.py --out data/catalog/catalog.sqlite
    python tools/catalog/build_catalog.py --benchmark
"""
from __future__ import annotations

import argparse
import csv
import sqlite3
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
DEFAULT_OUT = ROOT / "data" / "catalog" / "catalog.sqlite"

TABLES = {
    "pocket": ROOT / "data/sigma/structures/pocket_candidates_enriched.tsv",
    "pocket_metal": ROOT / "data/sigma/structures/pocket_metal_curated.tsv",
    "pocket_metal_pred": ROOT / "data/sigma/structures/pocket_metal_predictions_by_pocket.tsv",
    "pocket_allostery": ROOT / "data/sigma/structures/pocket_allosteric_prior.tsv",
    "gap_evidence": ROOT / "data/metabolism/evidence/gap_evidence.tsv",
    "protein_cost_species": ROOT / "data/sigma/protein_cost/protein_cost_by_species.tsv",
}
INDEXES = {
    "pocket": ["accession", "pocket_rank", "genome"],
    "pocket_metal": ["accession", "pocket_rank", "pocket_type"],
    "pocket_metal_pred": ["accession", "pocket_rank", "tool"],
    "pocket_allostery": ["accession", "pocket_rank", "allosteric_prior"],
    "gap_evidence": ["genome", "gap", "status"],
    "protein_cost_species": ["genome"],
}


def _quote(name: str) -> str:
    return '"' + name.replace('"', '""') + '"'


def load_tsv(conn: sqlite3.Connection, name: str, path: Path) -> int:
    if not path.exists():
        print(f"[skip] {name}: falta {path.relative_to(ROOT)}")
        return 0
    with path.open(newline="", encoding="utf-8", errors="replace") as fh:
        reader = csv.reader(fh, delimiter="\t")
        header = next(reader)
        cols = ", ".join(f"{_quote(c)} TEXT" for c in header)
        conn.execute(f"DROP TABLE IF EXISTS {_quote(name)}")
        conn.execute(f"CREATE TABLE {_quote(name)} ({cols})")
        placeholders = ", ".join("?" for _ in header)
        sql = (f"INSERT INTO {_quote(name)} VALUES ({placeholders})")
        n = 0
        batch = []
        for row in reader:
            if len(row) < len(header):
                row += [""] * (len(header) - len(row))
            batch.append(row[:len(header)])
            n += 1
            if len(batch) >= 5000:
                conn.executemany(sql, batch)
                batch.clear()
        if batch:
            conn.executemany(sql, batch)
    for col in INDEXES.get(name, []):
        if col in header:
            conn.execute(f"CREATE INDEX IF NOT EXISTS idx_{name}_{col} "
                         f"ON {_quote(name)}({_quote(col)})")
    conn.commit()
    print(f"[ok] {name}: {n} filas")
    return n


def build(out: Path) -> dict[str, int]:
    out.parent.mkdir(parents=True, exist_ok=True)
    if out.exists():
        out.unlink()
    conn = sqlite3.connect(out)
    counts: dict[str, int] = {}
    src = ROOT / "provenance" / "sources.tsv"
    if src.exists():
        counts["source"] = load_tsv(conn, "source", src)
    for name, path in TABLES.items():
        counts[name] = load_tsv(conn, name, path)
    conn.execute("VACUUM")
    conn.close()
    return counts


def benchmark(out: Path) -> None:
    conn = sqlite3.connect(out)
    queries = {
        "pocket por accession": "SELECT COUNT(*) FROM pocket WHERE accession=?",
        "metal por etiqueta": "SELECT pocket_type, COUNT(*) FROM pocket_metal GROUP BY pocket_type",
        "brechas por estado": "SELECT status, COUNT(*) FROM gap_evidence GROUP BY status",
        "coste por genoma": "SELECT genome, n_proteins, median_len FROM protein_cost_species LIMIT 5",
    }
    for label, sql in queries.items():
        t0 = time.perf_counter()
        rows = conn.execute(sql, ("A0A059WYP6",)).fetchall() if "?" in sql else conn.execute(sql).fetchall()
        ms = (time.perf_counter() - t0) * 1000
        print(f"{label}: {ms:.2f} ms, {len(rows)} filas")
    conn.close()


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", type=Path, default=DEFAULT_OUT)
    ap.add_argument("--benchmark", action="store_true")
    args = ap.parse_args()
    t0 = time.perf_counter()
    counts = build(args.out)
    print(f"catálogo: {args.out} ({time.perf_counter()-t0:.2f} s, "
          f"{args.out.stat().st_size/1024/1024:.1f} MB)")
    print("tablas:", counts)
    if args.benchmark:
        benchmark(args.out)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
