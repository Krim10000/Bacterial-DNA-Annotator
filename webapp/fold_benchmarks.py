"""Benchmark local de plegado: longitud de la proteína y tiempo real.

Cada plegado (manual o cola) deja una fila en ``out_fl/fold_benchmarks.tsv``.
La mediana de segundos/aa permite estimar después el coste en este equipo en
lugar de usar una constante genérica.
"""
from __future__ import annotations

import csv
import statistics
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Iterable

BENCHMARK_REL = "fold_benchmarks.tsv"
FIELDS = ("created_at", "protein_id", "genome", "length", "seconds",
          "minutes", "seconds_per_aa", "plddt", "ptm", "cached", "source",
          "model")


def path(out_root: str | Path) -> Path:
    return Path(out_root) / BENCHMARK_REL


def _num(value: Any) -> float | None:
    try:
        number = float(value)
    except (TypeError, ValueError):
        return None
    return number if number >= 0 else None


def record(out_root: str | Path, result: dict[str, Any], *,
           protein_id: str = "", genome: str = "",
           source: str = "manual") -> dict[str, Any] | None:
    """Añade una fila de benchmark si el resultado trae longitud y tiempo."""
    length = _num(result.get("length"))
    seconds = _num(result.get("seconds"))
    if not result.get("ok") or not length or seconds is None:
        return None
    target = path(out_root)
    target.parent.mkdir(parents=True, exist_ok=True)
    new_file = not target.is_file()
    row = {
        "created_at": datetime.now(timezone.utc).isoformat(),
        "protein_id": str(protein_id or result.get("name") or ""),
        "genome": str(genome or ""),
        "length": int(length),
        "seconds": round(seconds, 1),
        "minutes": round(seconds / 60, 2),
        "seconds_per_aa": round(seconds / length, 4),
        "plddt": result.get("plddt", ""),
        "ptm": result.get("ptm", ""),
        "cached": bool(result.get("cached")),
        "source": str(source or ""),
        "model": str(result.get("model") or "ESMFold1"),
    }
    with target.open("a", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=FIELDS, delimiter="\t")
        if new_file:
            writer.writeheader()
        writer.writerow(row)
    return row


def load(out_root: str | Path, *, limit: int = 0) -> list[dict[str, str]]:
    target = path(out_root)
    if not target.is_file():
        return []
    try:
        with target.open(encoding="utf-8", errors="replace", newline="") as fh:
            rows = [dict(row) for row in csv.DictReader(fh, delimiter="\t")]
    except OSError:
        return []
    return rows[-limit:] if limit > 0 else rows


def stats(rows: Iterable[dict[str, Any]] | None = None,
          out_root: str | Path | None = None) -> dict[str, Any]:
    rows = list(rows) if rows is not None else load(out_root or "")
    pairs = []
    for row in rows:
        length = _num(row.get("length"))
        seconds = _num(row.get("seconds"))
        if length and seconds is not None:
            pairs.append((length, seconds))
    if not pairs:
        return {"n": 0, "median_seconds_per_aa": None,
                "mean_seconds_per_aa": None}
    ratios = [seconds / length for length, seconds in pairs]
    return {
        "n": len(pairs),
        "median_seconds_per_aa": round(statistics.median(ratios), 4),
        "mean_seconds_per_aa": round(statistics.mean(ratios), 4),
        "lengths": [length for length, _ in pairs],
    }


def estimate_minutes(length: int, out_root: str | Path) -> float | None:
    """Estimación para este equipo según el benchmark local (si hay datos)."""
    data = stats(out_root=out_root)
    ratio = data.get("median_seconds_per_aa")
    if ratio is None or length <= 0:
        return None
    return round(ratio * int(length) / 60, 2)


__all__ = ["BENCHMARK_REL", "FIELDS", "estimate_minutes", "load", "path",
           "record", "stats"]
