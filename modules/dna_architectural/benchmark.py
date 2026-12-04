"""Benchmark declarado de ``dna_architectural``: ``no_gold``.

No hay gold de unión de NAPs para estas regiones. Este archivo solo implementa
**controles negativos** y un reporte descriptivo:

- ventanas *shuffled* (misma composición, orden destruido);
- regiones codificantes (control de composición/estructura no regulatoria);
- tasa de una feature en cada conjunto.

No se calcula F1, accuracy, precision ni AUC: no hay gold y los controles no lo
sustituyen. K-12/DBTBS se declaran como referencia parcial, nunca como gold.
"""
from __future__ import annotations

import random
from typing import Any, Callable, Iterable, Sequence

BENCHMARK_STATUS = "no_gold"
REFERENCE_STATUS = "partial_reference"
FORBIDDEN_METRICS = ("f1", "accuracy", "precision", "recall", "auc", "roc_auc")

#: Recursos de referencia. No se descargan ni se usan para puntuar.
REFERENCE_RESOURCES = (
    {
        "name": "RegulonDB (K-12)",
        "role": "referencia parcial de anotación; no gold de NAPs",
        "used_for_scoring": False,
    },
    {
        "name": "DBTBS (B. subtilis)",
        "role": "referencia parcial de anotación; no gold de NAPs",
        "used_for_scoring": False,
    },
)

#: Contrato del benchmark, legible por la GUI o por un informe.
BENCHMARK = {
    "status": BENCHMARK_STATUS,
    "reference_status": REFERENCE_STATUS,
    "supports": ("feature_rate_by_control_set", "shuffled_control",
                 "coding_control"),
    "forbidden_metrics": FORBIDDEN_METRICS,
    "resources": REFERENCE_RESOURCES,
    "note": ("Sin gold no se reporta F1 ni accuracy. Los controles negativos "
             "solo muestran si una feature es inespecífica."),
}


def shuffle_sequence(seq: str, seed: int = 0) -> str:
    """Baraja una secuencia preservando la composición exacta."""
    letters = list(str(seq))
    rng = random.Random(int(seed))
    rng.shuffle(letters)
    return "".join(letters)


def shuffled_windows(seq: str, windows: Iterable[Sequence[int]],
                     seed: int = 0) -> list[dict[str, Any]]:
    """Baraja cada ventana por separado; mismas composiciones."""
    out: list[dict[str, Any]] = []
    for index, window in enumerate(windows):
        start, end = int(window[0]), int(window[1])
        chunk = str(seq)[max(0, start):max(0, end)]
        out.append({
            "name": f"shuffled:{index}",
            "start": start,
            "end": end,
            "seq": shuffle_sequence(chunk, seed + index),
            "control": "shuffled",
        })
    return out


def coding_windows(genes: Iterable[dict[str, Any]],
                   seqs: dict[str, str], *, window: int = 200,
                   max_n: int = 100) -> list[dict[str, Any]]:
    """Ventana central de cada CDS, como control no regulatorio."""
    out: list[dict[str, Any]] = []
    for gene in genes:
        if len(out) >= max_n:
            break
        contig = str(gene.get("contig") or gene.get("seqid") or "")
        start = gene.get("start")
        end = gene.get("end")
        if not contig or start is None or end is None:
            continue
        try:
            start_i, end_i = int(start), int(end)
        except (TypeError, ValueError):
            continue
        seq = seqs.get(contig) or seqs.get(str(contig))
        if not seq or start_i < 1 or end_i < start_i:
            continue
        length = end_i - start_i + 1
        take = min(int(window), length)
        center = (start_i - 1 + end_i) // 2
        start0 = max(0, center - take // 2)
        end0 = min(len(seq), start0 + take)
        chunk = seq[start0:end0]
        if not chunk:
            continue
        out.append({
            "name": str(gene.get("gene_id") or gene.get("locus_tag")
                        or f"coding:{contig}:{start_i}"),
            "contig": contig,
            "start": start0 + 1,
            "end": end0,
            "strand": str(gene.get("strand") or ""),
            "seq": chunk,
            "control": "coding",
        })
    return out


def candidate_rate(seqs: Iterable[str],
                   predicate: Callable[[str], bool]) -> dict[str, Any]:
    """Fracción de secuencias que cumplen un predicado descriptivo."""
    values = [bool(predicate(seq)) for seq in seqs]
    n = len(values)
    hits = sum(1 for value in values if value)
    return {
        "n": n,
        "hits": hits,
        "rate": (hits / n) if n else None,
    }


def negative_control_report(regulatory: Iterable[str],
                            shuffled: Iterable[str],
                            coding: Iterable[str],
                            predicate: Callable[[str], bool],
                            *, label: str = "feature") -> dict[str, Any]:
    """Reporte descriptivo; nunca F1/accuracy."""
    report = {
        "label": label,
        "status": BENCHMARK_STATUS,
        "regulatory": candidate_rate(regulatory, predicate),
        "shuffled": candidate_rate(shuffled, predicate),
        "coding": candidate_rate(coding, predicate),
        "forbidden_metrics": FORBIDDEN_METRICS,
        "note": ("Comparación descriptiva entre conjuntos; no es una "
                 "validación biológica ni un F1."),
    }
    return report


def describe() -> dict[str, Any]:
    return dict(BENCHMARK)
