"""Utilidades TSV compartidas por los componentes de topología.

Solo stdlib. No lee ni escribe fuera de las rutas que recibe. No usa red.
"""
from __future__ import annotations

import csv
from pathlib import Path
from typing import Any, Iterable, Sequence


def read_tsv(path: Path) -> list[dict[str, str]]:
    """Lee un TSV; devuelve ``[]`` si el archivo no existe."""
    if not path.exists():
        return []
    with path.open(encoding="utf-8", errors="replace", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def fmt(value: Any) -> str:
    """Formatea un valor para TSV sin notación científica sorprendente."""
    if value is None:
        return ""
    if isinstance(value, bool):
        return "yes" if value else "no"
    if isinstance(value, float):
        return f"{value:.6f}"
    return str(value)


def write_tsv(path: Path, rows: Iterable[dict[str, Any]],
              fields: Sequence[str]) -> None:
    """Escribe un TSV con columnas explícitas; crea el directorio padre."""
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(fields), delimiter="\t",
                                extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow({key: fmt(row.get(key)) for key in fields})


def to_int(value: Any) -> int | None:
    try:
        text = str(value).strip()
        if not text:
            return None
        return int(float(text))
    except (TypeError, ValueError):
        return None


def to_float(value: Any) -> float | None:
    try:
        text = str(value).strip()
        if not text:
            return None
        return float(text)
    except (TypeError, ValueError):
        return None


def norm_strand(value: Any) -> str:
    text = str(value or "").strip()
    if text in {"1", "+", "+1", "plus", "forward", "fwd"}:
        return "+"
    if text in {"-1", "-", "minus", "reverse", "rev"}:
        return "-"
    return ""
