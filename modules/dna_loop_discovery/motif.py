"""PWM, escaneo y mapeo de hebras para descubrir sitios candidatos."""
from __future__ import annotations

import csv
import math
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable

BASES = "ACGT"


@dataclass(frozen=True)
class Hit:
    contig: str
    start: int
    end: int
    strand: str
    score: float
    sequence: str


def read_fasta(path: Path) -> tuple[str, str]:
    """Devuelve ``(contig, secuencia)`` del primer registro."""
    name = ""
    chunks: list[str] = []
    for line in Path(path).read_text(encoding="utf-8").splitlines():
        if line.startswith(">"):
            if name:
                break
            name = line[1:].split()[0]
        elif name:
            chunks.append(line.strip().upper())
    if not name or not chunks:
        raise ValueError(f"FASTA vacío o sin encabezado: {path}")
    return name, "".join(chunks)


def read_prodoric_sites(path: Path, tf: str) -> list[str]:
    """Lee las secuencias de unión de un TF desde el TSV de PRODORIC."""
    out: list[str] = []
    with Path(path).open(encoding="utf-8", errors="replace", newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            if (row.get("tf_name") or "").strip() != tf:
                continue
            seq = "".join(ch for ch in (row.get("binding_sequence") or "").upper()
                          if ch in BASES)
            if seq:
                out.append(seq)
    return out


def pwm_from_sequences(sequences: Iterable[str], name: str,
                       pseudocount: float = 0.5) -> dict:
    """PWM de probabilidades con pseudoconteo; no es una probabilidad de unión."""
    seqs = [str(seq).upper() for seq in sequences]
    if not seqs:
        raise ValueError("No hay secuencias para construir el PWM")
    length = len(seqs[0])
    if length < 4 or any(len(seq) != length for seq in seqs):
        raise ValueError("Las secuencias deben tener igual longitud >= 4")
    matrix = []
    for index in range(length):
        counts = {base: 0 for base in BASES}
        for seq in seqs:
            if seq[index] not in counts:
                raise ValueError(f"Base inválida en posición {index}: {seq[index]}")
            counts[seq[index]] += 1
        total = sum(counts.values())
        matrix.append({base: (counts[base] + pseudocount) /
                       (total + 4 * pseudocount) for base in BASES})
    return {"name": name, "matrix": matrix, "length": length,
            "n_sites": len(seqs)}


def _score(matrix: list[dict[str, float]], seq: str, pos: int) -> float | None:
    score = 0.0
    for offset, row in enumerate(matrix):
        base = seq[pos + offset]
        if base not in BASES:
            return None
        score += math.log2(max(row[base], 1e-9) / 0.25)
    return score


def _revcomp(seq: str) -> str:
    return seq.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def scan(pwm: dict, seq: str, contig: str, *, start: int, end: int,
         min_score: float = 10.0, max_hits: int = 1000) -> list[Hit]:
    """Escanea ambos hebras y devuelve hits con coordenadas genómicas 1-based.

    ``start``/``end`` son 1-based inclusivos. Deduplica por locus genómico,
    conservando el hit de mayor score (una hebra por locus).
    """
    start = max(1, int(start))
    end = min(len(seq), int(end))
    if end < start:
        return []
    chunk = seq[start - 1:end].upper()
    matrix = pwm["matrix"]
    length = len(matrix)
    raw: list[Hit] = []
    targets = (("+", chunk), ("-", _revcomp(chunk)))
    for strand, target in targets:
        for pos in range(0, len(target) - length + 1):
            score = _score(matrix, target, pos)
            if score is None or score < min_score:
                continue
            if strand == "+":
                gstart = start + pos
                gend = start + pos + length - 1
                motif_seq = target[pos:pos + length]
            else:
                gstart = start + (len(chunk) - (pos + length))
                gend = start + (len(chunk) - pos - 1)
                motif_seq = target[pos:pos + length]
            raw.append(Hit(contig, gstart, gend, strand, score, motif_seq))
    # Deduplicar por locus: el mismo intervalo en hebras opuestas es un locus.
    raw.sort(key=lambda hit: hit.score, reverse=True)
    accepted: list[Hit] = []
    for hit in raw:
        overlap = False
        for other in accepted:
            lo = max(hit.start, other.start)
            hi = min(hit.end, other.end)
            if hi >= lo:
                shared = hi - lo + 1
                if shared / min(hit.end - hit.start + 1,
                                other.end - other.start + 1) > 0.5:
                    overlap = True
                    break
        if not overlap:
            accepted.append(hit)
        if len(accepted) >= max_hits:
            break
    return sorted(accepted, key=lambda hit: (hit.start, hit.end, hit.strand))
