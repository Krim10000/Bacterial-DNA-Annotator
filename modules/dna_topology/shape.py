"""Features extendidas de arquitectura del ADN.

Todo lo que devuelve este archivo es **descriptivo**. Los nombres que dependen
de una aproximación llevan ``_proxy``. Ninguna salida es una probabilidad, una
energía, un ángulo medido ni una medición de supercoiling.

Features:

- periodicidad/fase de A-tracts (coherencia circular con período 10.5 pb);
- pasos AA/TT (proxy de A-filicidad);
- carreras de G y motivos G4 (proxy de propensión a G-cuádruplex);
- repeticiones directas e invertidas de k-mers (proxy de potencial de
  apareamiento/loop, **no** evidencia de loop).

No usa red, ni Biopython, ni archivos del proyecto.
"""
from __future__ import annotations

import math
import re
from collections import Counter
from typing import Any

#: Período helicoidal de referencia para la fase de A-tracts.
PHASE_PERIOD_BP = 10.5
#: Mínimo de posiciones para calcular coherencia circular.
PHASE_MIN_POSITIONS = 3
#: k-mer usado para repeticiones directas/invertidas.
REPEAT_KMER = 6
#: Mínimo de G en una carrera para el proxy G4.
G_RUN_MIN = 3

_G4_RE = re.compile(
    r"(?=(G{3,}.{1,7}G{3,}.{1,7}G{3,}.{1,7}G{3,}))", re.IGNORECASE,
)
_ACGT = frozenset("ACGT")

#: Claves de features que produce ``extended_features``.
EXTENDED_FEATURE_KEYS = (
    "a_tract_count_ext",
    "a_tract_spacing_mean",
    "a_tract_spacing_cv",
    "a_tract_phase_coherence",
    "a_tract_phase_bp_ext",
    "aa_tt_step_frac",
    "g_run_count",
    "g_run_max",
    "g4_motif_count",
    "g4_proxy_per_kb",
    "direct_repeat_kmer_count",
    "direct_repeat_density",
    "inverted_repeat_pairs",
    "inverted_repeat_density",
    "repeat_density_proxy",
)

#: Umbrales descriptivos de la tabla extendida. No son probabilidades.
#: Cambiar un umbral cambia ``candidate``/``no_evidence``, no la biología.
EXTENDED_THRESHOLDS = {
    "a_tract_phase_coherence": 0.50,
    "g4_motif_count": 1.0,
    "inverted_repeat_pairs": 1.0,
}

#: Columnas completas del TSV extendido (metadatos + features).
EXTENDED_FIELDS = (
    "genome", "region_id", "contig", "start", "end", "strand",
    "window_bp", "window_len", "valid_bp", "status", "reason",
    "thresholds_met",
) + EXTENDED_FEATURE_KEYS


def _clean(seq: str) -> str:
    return "".join(ch for ch in str(seq).upper() if ch in "ACGTN")


def _revcomp(seq: str) -> str:
    return seq.translate(str.maketrans("ACGTN", "TGCAN"))[::-1]


def _tracts(seq: str, min_len: int) -> list[tuple[int, int, str]]:
    tracts: list[tuple[int, int, str]] = []
    index = 0
    length = len(seq)
    while index < length:
        base = seq[index]
        if base not in "AT":
            index += 1
            continue
        end = index + 1
        while end < length and seq[end] == base:
            end += 1
        if end - index >= min_len:
            tracts.append((index, end, base))
        index = end
    return tracts


def helical_phase(positions: list[float],
                  period: float = PHASE_PERIOD_BP) -> tuple[
                      float | None, float | None]:
    """Coherencia circular (0-1) y fase (pb) de posiciones.

    No es una medición de curvatura ni una probabilidad. Devuelve
    ``(None, None)`` con menos de tres posiciones.
    """
    if period <= 0:
        raise ValueError("period debe ser > 0")
    if len(positions) < PHASE_MIN_POSITIONS:
        return None, None
    angles = [2.0 * math.pi * float(pos) / period for pos in positions]
    cos_mean = sum(math.cos(angle) for angle in angles) / len(angles)
    sin_mean = sum(math.sin(angle) for angle in angles) / len(angles)
    coherence = math.hypot(cos_mean, sin_mean)
    phase_bp = (math.atan2(sin_mean, cos_mean) / (2.0 * math.pi)) * period
    return coherence, phase_bp % period


def _mean(values: list[float]) -> float | None:
    return (sum(values) / len(values)) if values else None


def _cv(values: list[float]) -> float | None:
    if len(values) < 2:
        return None
    mean = sum(values) / len(values)
    if mean <= 0:
        return None
    var = sum((value - mean) ** 2 for value in values) / len(values)
    return math.sqrt(var) / mean


def a_tract_periodicity(seq: str, min_len: int = 4) -> dict[str, Any]:
    """Periodicidad de tractos A/T; descriptiva, no un ángulo de curvatura."""
    seq = _clean(seq)
    tracts = _tracts(seq, min_len)
    centers = [((start + end) / 2.0) for start, end, _base in tracts]
    spacings = [centers[i + 1] - centers[i]
                for i in range(len(centers) - 1)]
    coherence, phase_bp = helical_phase(centers)
    return {
        "a_tract_count_ext": len(tracts),
        "a_tract_spacing_mean": _mean(spacings),
        "a_tract_spacing_cv": _cv(spacings),
        "a_tract_phase_coherence": coherence,
        "a_tract_phase_bp_ext": phase_bp,
        "a_tract_centers": centers,
    }


def aa_tt_step_fraction(seq: str) -> float | None:
    """Fracción de pasos AA/TT sobre pasos válidos; proxy de A-filicidad."""
    seq = _clean(seq)
    steps = [seq[i:i + 2] for i in range(max(0, len(seq) - 1))
             if seq[i] in _ACGT and seq[i + 1] in _ACGT]
    if not steps:
        return None
    return sum(1 for step in steps if step in {"AA", "TT"}) / len(steps)


def g4_features(seq: str) -> dict[str, Any]:
    """Carreras de G y motivos G4; la presencia de G-runs no es un G4."""
    seq = _clean(seq)
    runs: list[int] = []
    index = 0
    while index < len(seq):
        if seq[index] != "G":
            index += 1
            continue
        end = index + 1
        while end < len(seq) and seq[end] == "G":
            end += 1
        if end - index >= G_RUN_MIN:
            runs.append(end - index)
        index = end
    motifs = len(_G4_RE.findall(seq))
    valid = sum(1 for base in seq if base in _ACGT)
    per_kb = (motifs * 1000.0 / valid) if valid else None
    return {
        "g_run_count": len(runs),
        "g_run_max": max(runs, default=0),
        "g4_motif_count": motifs,
        "g4_proxy_per_kb": per_kb,
    }


def repeat_features(seq: str, k: int = REPEAT_KMER) -> dict[str, Any]:
    """Repeticiones de k-mers; no son evidencia de loop ni de apareamiento."""
    seq = _clean(seq)
    if k < 2:
        raise ValueError("k debe ser >= 2")
    kmers = [seq[i:i + k] for i in range(max(0, len(seq) - k + 1))
             if all(base in _ACGT for base in seq[i:i + k])]
    if not kmers:
        return {
            "direct_repeat_kmer_count": 0,
            "direct_repeat_density": None,
            "inverted_repeat_pairs": 0,
            "inverted_repeat_density": None,
            "repeat_density_proxy": None,
        }
    counts = Counter(kmers)
    direct_count = sum(1 for count in counts.values() if count >= 2)
    direct_density = sum(count - 1 for count in counts.values()
                         if count >= 2) / len(kmers)
    distinct = set(counts)
    pairs = 0
    for kmer in distinct:
        rc = _revcomp(kmer)
        if rc not in distinct:
            continue
        if kmer == rc:
            if counts[kmer] >= 2:
                pairs += 1
        elif kmer < rc:
            pairs += 1
    inverted_density = pairs / len(kmers)
    return {
        "direct_repeat_kmer_count": direct_count,
        "direct_repeat_density": direct_density,
        "inverted_repeat_pairs": pairs,
        "inverted_repeat_density": inverted_density,
        "repeat_density_proxy": (direct_density + inverted_density) / 2.0,
    }


def thresholds_met(values: dict[str, Any]) -> tuple[str, ...]:
    """Nombres de umbrales descriptivos superados; no son probabilidades."""
    met: list[str] = []
    for key, threshold in EXTENDED_THRESHOLDS.items():
        value = values.get(key)
        if value is None:
            continue
        try:
            if float(value) >= threshold:
                met.append(key)
        except (TypeError, ValueError):
            continue
    return tuple(met)


def extended_features(seq: str, *, min_a_tract: int = 4) -> dict[str, Any]:
    """Features extendidas de una ventana; sin probabilidades."""
    seq = _clean(seq)
    valid = sum(1 for base in seq if base in _ACGT)
    periodicity = a_tract_periodicity(seq, min_a_tract)
    g4 = g4_features(seq)
    repeats = repeat_features(seq)
    return {
        "valid_bp": valid,
        "a_tract_count_ext": periodicity["a_tract_count_ext"],
        "a_tract_spacing_mean": periodicity["a_tract_spacing_mean"],
        "a_tract_spacing_cv": periodicity["a_tract_spacing_cv"],
        "a_tract_phase_coherence": periodicity[
            "a_tract_phase_coherence"],
        "a_tract_phase_bp_ext": periodicity["a_tract_phase_bp_ext"],
        "aa_tt_step_frac": aa_tt_step_fraction(seq),
        "g_run_count": g4["g_run_count"],
        "g_run_max": g4["g_run_max"],
        "g4_motif_count": g4["g4_motif_count"],
        "g4_proxy_per_kb": g4["g4_proxy_per_kb"],
        "direct_repeat_kmer_count": repeats["direct_repeat_kmer_count"],
        "direct_repeat_density": repeats["direct_repeat_density"],
        "inverted_repeat_pairs": repeats["inverted_repeat_pairs"],
        "inverted_repeat_density": repeats["inverted_repeat_density"],
        "repeat_density_proxy": repeats["repeat_density_proxy"],
    }
