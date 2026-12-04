#!/usr/bin/env python3
"""Clasifica proteínas consumiendo ``gene_evidence.tsv`` en streaming.

Escribe un TSV por genoma en ``data/labels/protein_class/<genome>.tsv``. No
reanota GO, EC, ortología ni dominios: solo consume la evidencia existente y
delega la clase en ``webapp/protein_class_router.py``.

Ejemplos::

    # una corrida pequeña
    nice -n 19 python scripts/labels/23_classify_proteins.py --genomes ecoli_k12

    # todos los genomas del archivo
    nice -n 19 python scripts/labels/23_classify_proteins.py

El agrupamiento usa una SQLite temporal en disco: el archivo completo no se
carga en RAM. ``class_confidence`` es cualitativa, no una probabilidad.
"""
from __future__ import annotations

import argparse
import csv
import os
import re
import sys
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT / "webapp") not in sys.path:
    sys.path.insert(0, str(ROOT / "webapp"))

from gene_evidence_classifier import (  # noqa: E402
    NO_DATA,
    OUTPUT_FIELDS,
    aggregate_by_protein,
    classify_protein,
)


def _safe_genome_name(genome: str) -> str:
    """Nombre de archivo seguro, sin cambiar los genomas habituales."""
    cleaned = re.sub(r"[^A-Za-z0-9._-]+", "_", genome.strip())
    cleaned = cleaned.strip("._") or "unknown_genome"
    return cleaned


def _write_record(writer: csv.DictWriter, record: dict[str, str]) -> None:
    writer.writerow({field: record.get(field, "") for field in OUTPUT_FIELDS})


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument(
        "--evidence",
        type=Path,
        default=ROOT / "data/labels/gene_evidence.tsv",
        help="TSV de entrada (por defecto data/labels/gene_evidence.tsv)",
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=ROOT / "data/labels/protein_class",
        help="directorio de salida (por defecto data/labels/protein_class)",
    )
    parser.add_argument(
        "--genomes",
        nargs="*",
        default=None,
        help="genomas a procesar; sin este argumento se procesan todos",
    )
    parser.add_argument(
        "--tmp-dir",
        type=Path,
        default=None,
        help="directorio para la SQLite temporal (por defecto TMPDIR)",
    )
    parser.add_argument(
        "--nice",
        type=int,
        default=0,
        metavar="N",
        help="incremento de nice (prioridad CPU baja); 0 por defecto",
    )
    parser.add_argument(
        "--quiet",
        action="store_true",
        help="no imprimir progreso por genoma",
    )
    args = parser.parse_args(argv)

    if args.nice > 0:
        try:
            os.nice(args.nice)
        except (AttributeError, OSError):
            pass

    evidence = args.evidence
    if not evidence.exists():
        parser.error(f"no existe el archivo de evidencia: {evidence}")

    genomes = [g.strip() for g in (args.genomes or []) if g.strip()]
    if not genomes:
        genomes = None

    out_dir = args.out
    out_dir.mkdir(parents=True, exist_ok=True)
    if args.tmp_dir is not None:
        args.tmp_dir.mkdir(parents=True, exist_ok=True)

    counts: Counter[str] = Counter()
    written: set[str] = set()
    current_genome: str | None = None
    handle = None
    writer: csv.DictWriter | None = None
    current_path: Path | None = None

    try:
        for (genome, gene_id, protein_id), rows in aggregate_by_protein(
            evidence,
            genomes=genomes,
            tmp_dir=args.tmp_dir,
        ):
            if genome != current_genome:
                if handle is not None:
                    handle.close()
                current_genome = genome
                current_path = out_dir / f"{_safe_genome_name(genome)}.tsv"
                handle = current_path.open(
                    "w", encoding="utf-8", newline=""
                )
                writer = csv.DictWriter(
                    handle,
                    fieldnames=list(OUTPUT_FIELDS),
                    delimiter="\t",
                    lineterminator="\n",
                )
                writer.writeheader()
                written.add(genome)
                if not args.quiet:
                    print(f"[genoma] {genome} -> {current_path}", flush=True)

            record = classify_protein(rows, key=(genome, gene_id, protein_id))
            assert writer is not None  # el primer grupo abre el archivo
            _write_record(writer, record)
            counts[genome] += 1
    finally:
        if handle is not None:
            handle.close()

    if genomes is not None:
        missing = [g for g in genomes if g not in written]
        for genome in missing:
            print(
                f"[aviso] sin filas para el genoma solicitado: {genome}",
                file=sys.stderr,
            )

    total = sum(counts.values())
    print(
        f"listo: {total} proteínas en {len(counts)} genomas "
        f"-> {out_dir}",
        flush=True,
    )
    for genome in sorted(counts):
        print(f"  {genome}\t{counts[genome]}", flush=True)
    if total == 0:
        print(
            "[aviso] no se escribió ninguna proteína; revise --evidence/--genomes",
            file=sys.stderr,
        )
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
