#!/usr/bin/env python3
"""Mide la carga del navegador (antes/después de la caché de la Fase 4).

Uso::

    python3 tools/perf/browser_bench.py --genome ecoli_k12
    python3 tools/perf/browser_bench.py --genome demo --json

Mide ``browser.load_tables`` en frío (caché vacía) y en caliente (mismo
proceso, como un rerun de Streamlit). No es un benchmark científico: sirve
para detectar regresiones de rendimiento de la GUI.
"""
from __future__ import annotations

import argparse
import json
import sys
import time
import warnings
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
WEBAPP = ROOT / "webapp"
if str(WEBAPP) not in sys.path:
    sys.path.insert(0, str(WEBAPP))
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

warnings.filterwarnings("ignore")

import browser  # noqa: E402
import data_cache  # noqa: E402


def bench(data_root: Path, genome: str, repeats: int = 3) -> dict:
    """Devuelve tiempos en ms de carga fría y caliente."""
    data_cache.clear()
    t0 = time.perf_counter()
    tables = browser.load_tables(data_root, genome)
    cold_ms = (time.perf_counter() - t0) * 1000
    warm: list[float] = []
    for _ in range(max(1, repeats)):
        t = time.perf_counter()
        browser.load_tables(data_root, genome)
        warm.append((time.perf_counter() - t) * 1000)
    return {
        "genome": genome,
        "genes": int(len(tables.get("genes", []))),
        "operons": int(len(tables.get("operons", []))),
        "cold_ms": round(cold_ms, 1),
        "warm_ms": [round(value, 1) for value in warm],
        "warm_median_ms": round(sorted(warm)[len(warm) // 2], 1),
        "cache_hits": data_cache.stats()["hits"],
    }


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--data-root", type=Path, default=ROOT / "data")
    ap.add_argument("--genome", default="ecoli_k12")
    ap.add_argument("--repeat", type=int, default=3)
    ap.add_argument("--json", action="store_true")
    args = ap.parse_args(argv)
    result = bench(args.data_root, args.genome, args.repeat)
    if args.json:
        print(json.dumps(result, ensure_ascii=False, indent=2))
    else:
        print(f"Navegador · {result['genome']}: "
              f"{result['genes']} genes · {result['operons']} operones")
        print(f"  frío:  {result['cold_ms']:.1f} ms")
        print(f"  rerun: {result['warm_median_ms']:.1f} ms (mediana de "
              f"{args.repeat})")
        print(f"  caché: {result['cache_hits']} aciertos")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
