"""Lectura local de genoma, anotación, operones y proteoma candidato."""
from __future__ import annotations

import csv
import gzip
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any


def _read_gbk(path: Path) -> dict[str, str]:
    seqs: dict[str, str] = {}
    name = ""
    chunks: list[str] = []
    in_origin = False
    for line in path.read_text(encoding="utf-8", errors="replace").splitlines():
        if line.startswith("LOCUS"):
            if name and chunks:
                seqs[name] = "".join(chunks)
            parts = line.split()
            name = parts[1] if len(parts) > 1 else "contig"
            chunks = []
            in_origin = False
        elif line.startswith("ORIGIN"):
            in_origin = True
        elif in_origin:
            if line.startswith("//"):
                if name:
                    seqs[name] = "".join(chunks)
                name = ""
                chunks = []
                in_origin = False
            else:
                chunks.append("".join(ch for ch in line if ch.isalpha()))
    if name and chunks:
        seqs[name] = "".join(chunks)
    return {key: seq.upper() for key, seq in seqs.items() if seq}


def _read_fasta(path: Path) -> dict[str, str]:
    opener = gzip.open if path.suffix == ".gz" else open
    seqs: dict[str, str] = {}
    name = ""
    chunks: list[str] = []
    with opener(path, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith(">"):
                if name and chunks:
                    seqs[name] = "".join(chunks)
                name = line[1:].split()[0]
                chunks = []
            elif name:
                chunks.append(line.strip().upper())
    if name and chunks:
        seqs[name] = "".join(chunks)
    return seqs


def _read_tsv(path: Path) -> list[dict[str, str]]:
    if not path.exists():
        return []
    with path.open(encoding="utf-8", errors="replace", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def resolve_genome(data_root: Path, genome: str) -> Path:
    """Busca el genoma local; nunca descarga."""
    data_root = Path(data_root)
    candidates = [
        data_root / "annotations_ab_initio" / genome / "annotation.gbk",
        data_root / "raw" / f"{genome}_genomic.fna.gz",
        data_root / "reference_genomes" / genome / f"{genome}_genomic.fna.gz",
        data_root / "allostery" / "work" / f"{genome}.fna",
        data_root / "allostery" / "work" / f"{genome}_genomic.fna",
    ]
    if genome == "subtilis":
        candidates += [data_root / "dbtbs" / "genome.fna",
                       data_root / "raw" / "subtilis_genomic.fna.gz"]
    for path in candidates:
        if path.is_file() and path.stat().st_size > 0:
            return path
    raise FileNotFoundError(
        f"No hay genoma local para {genome!r}. Buscado en: "
        + ", ".join(str(p) for p in candidates))


@dataclass
class GenomeData:
    genome: str
    source: Path
    seqs: dict[str, str]
    operons: list[dict[str, str]] = field(default_factory=list)
    genes: list[dict[str, str]] = field(default_factory=list)
    tf_candidates: list[dict[str, str]] = field(default_factory=list)
    curated_sites: list[dict[str, str]] = field(default_factory=list)
    previous_pairs: list[dict[str, str]] = field(default_factory=list)
    warnings: list[str] = field(default_factory=list)


def load_genome_data(data_root: Path, genome: str) -> GenomeData:
    data_root = Path(data_root)
    source = resolve_genome(data_root, genome)
    seqs = _read_gbk(source) if source.suffix.lower() == ".gbk" else _read_fasta(source)
    if not seqs:
        raise ValueError(f"Genoma sin secuencia: {source}")
    reg = data_root / "regulation" / genome
    tf = data_root / "tf_candidates" / genome
    warnings: list[str] = []
    operons = _read_tsv(reg / "operons.tsv")
    genes = _read_tsv(reg / "genes.tsv")
    tf_candidates = _read_tsv(tf / "tf_candidates.tsv")
    curated = _read_tsv(reg / "dna_sites.tsv")
    if not operons:
        warnings.append("sin operons.tsv: no se pueden definir regiones")
    if not genes:
        warnings.append("sin genes.tsv: no hay fondo codificante")
    if not tf_candidates:
        warnings.append("sin tf_candidates.tsv: se omite el prior de proteoma")
    if not curated:
        warnings.append("sin dna_sites.tsv: no hay comparación con sitios previos")
    prev = _read_tsv(data_root / "out" / "dna_loop" / genome /
                     "loop_geometry.tsv")
    return GenomeData(genome, source, seqs, operons, genes, tf_candidates,
                      curated, prev, warnings)
