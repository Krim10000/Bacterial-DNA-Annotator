#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Importa una salida cruda de Operon-mapper a ``external_operons.tsv``.

Operon-mapper (https://biocomputo.ibt.unam.mx/operon_mapper/) entrega, entre
otros, ``*_predicted_operons.txt`` / ``list_of_operons_*`` con este formato::

    Operon\tIdGene\tType\tCOGgene\tPosLeft\tpostRight\tStrand\tFunction
    1
    \tOFCEFJBC_00001\tCDS\tCOG0527\t337\t2799\t+\t[E] Aspartokinases
    \tOFCEFJBC_00002\tCDS\tCOG0083\t2801\t3733\t+\t[E] Homoserine kinase
    2
    \tOFCEFJBC_00004\tCDS\tROG2395\t5234\t5530\t+\tNA

Es decir: el número de operón va en una línea propia y las filas de genes
empiezan con tabulador.  Este importador agrega los genes de cada operón y
emite el esquema canónico:

    genome  source  kind  operon_id  genes  start  end  strand  status  evidence

No infiere operones ni completa genes: solo normaliza lo que Operon-mapper
escribió.  ``status`` queda en ``predicted`` y ``evidence`` identifica la
versión/ejecución, de modo que la procedencia sea auditable.

Uso::

    python scripts/validation/116_import_operon_mapper.py \\
        --input demo_predicted_operons.txt \\
        --genome demo \\
        --output external_operons.tsv

    # lote: todos los *_predicted_operons.txt de un directorio
    python scripts/validation/116_import_operon_mapper.py \\
        --input-dir resultados/ --genome-from-prefix \\
        --output external_operons.tsv
"""
from __future__ import annotations

import argparse
import csv
import re
import sys
from dataclasses import dataclass, field
from pathlib import Path

SOURCE = "operon_mapper"
KIND = "operon"
HEADER = ["genome", "source", "kind", "operon_id", "genes", "start", "end",
          "strand", "status", "evidence"]
_OPERON_LINE = re.compile(r"^\s*(\d+)\s*$")
_HEADER_START = "operon\tidgene"


@dataclass
class Operon:
    number: str
    genome: str
    genes: list[str] = field(default_factory=list)
    starts: list[int] = field(default_factory=list)
    ends: list[int] = field(default_factory=list)
    strands: list[str] = field(default_factory=list)

    def row(self, evidence: str, source: str = SOURCE) -> dict[str, str]:
        if not self.genes:
            raise ValueError(f"operón {self.number}: sin genes")
        strands = {s for s in self.strands if s}
        strand = strands.pop() if len(strands) == 1 else "mixed"
        return {
            "genome": self.genome,
            "source": source,
            "kind": KIND,
            "operon_id": f"{self.genome}:operon_{self.number}",
            "genes": ",".join(self.genes),
            "start": str(min(self.starts)),
            "end": str(max(self.ends)),
            "strand": strand,
            "status": "predicted",
            "evidence": evidence,
        }


def parse_operons(text: str, genome: str) -> list[Operon]:
    """Devuelve los operones en el orden en que aparecen en el fichero."""
    operons: list[Operon] = []
    current: Operon | None = None
    header_seen = False
    for raw in text.replace("\r\n", "\n").replace("\r", "\n").split("\n"):
        line = raw.lstrip("\ufeff")
        if not line.strip():
            continue
        stripped = line.lstrip("\t ")
        if stripped.lower().startswith(_HEADER_START):
            header_seen = True
            continue
        m = _OPERON_LINE.match(line)
        if m:
            current = Operon(number=m.group(1), genome=genome)
            operons.append(current)
            continue
        if not line.startswith(("\t", " ")):
            # Línea inesperada (p. ej. un aviso de Operon-mapper): no es gen.
            continue
        fields = stripped.split("\t")
        if len(fields) < 7:
            continue
        gene, _type, _cog, left, right, strand = fields[:6]
        try:
            start, end = int(left), int(right)
        except ValueError:
            continue
        if not gene or start <= 0 or end <= 0:
            continue
        if current is None:
            # Fichero sin cabecera de operón: se abre uno sintético.
            current = Operon(number=str(len(operons) + 1), genome=genome)
            operons.append(current)
        current.genes.append(gene)
        current.starts.append(min(start, end))
        current.ends.append(max(start, end))
        current.strands.append(strand)
    if not header_seen and not operons:
        raise ValueError("el fichero no parece una salida de Operon-mapper "
                         "(no hay cabecera 'Operon/IdGene' ni filas de operón)")
    return operons


def genome_from_name(path: Path) -> str:
    known = ("_predicted_operons", "_list_of_operons", "_Operons")
    stem = path.name
    for suffix in known:
        if stem.endswith(suffix):
            stem = stem[: -len(suffix)]
            break
    else:
        stem = path.stem
    return stem


def write_rows(rows: list[dict[str, str]], out_path: Path) -> None:
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with out_path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=HEADER, delimiter="\t",
                                lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    src = ap.add_mutually_exclusive_group(required=True)
    src.add_argument("--input", type=Path, help="*_predicted_operons.txt")
    src.add_argument("--input-dir", type=Path,
                     help="directorio con *_predicted_operons.txt")
    ap.add_argument("--genome", default=None,
                    help="id de genoma (obligatorio con --input)")
    ap.add_argument("--genome-from-prefix", action="store_true",
                    help="deriva el genoma del nombre del fichero")
    ap.add_argument("--source", default=SOURCE,
                    help=f"etiqueta de fuente (default: {SOURCE})")
    ap.add_argument("--evidence", default=None,
                    help="texto de evidencia; default: versión + fichero")
    ap.add_argument("--min-genes", type=int, default=1,
                    help="descarta operones con menos genes (default: 1)")
    ap.add_argument("--output", type=Path, required=True)
    args = ap.parse_args(argv)

    if args.input:
        if not args.genome and not args.genome_from_prefix:
            ap.error("--input requiere --genome o --genome-from-prefix")
        files = [args.input]
    else:
        files = sorted(args.input_dir.glob("*_predicted_operons.txt"))
        if not files:
            ap.error(f"no hay *_predicted_operons.txt en {args.input_dir}")

    rows: list[dict[str, str]] = []
    for path in files:
        genome = args.genome or genome_from_name(path)
        text = path.read_text(encoding="utf-8", errors="replace")
        evidence = args.evidence or f"Operon-mapper v1.04; {path.name}"
        operons = parse_operons(text, genome)
        kept = 0
        for op in operons:
            if len(op.genes) < args.min_genes:
                continue
            rows.append(op.row(evidence, args.source))
            kept += 1
        print(f"{path.name}: {len(operons)} operones, {kept} emitidos",
              file=sys.stderr)

    if not rows:
        print("ERROR: no se generó ninguna fila", file=sys.stderr)
        return 1
    write_rows(rows, args.output)
    print(f"escrito {args.output} ({len(rows)} filas)", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
