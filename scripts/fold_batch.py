#!/usr/bin/env python3
"""Pliega en cola varias proteínas seleccionadas desde la GUI.

Entrada: FASTA con las proteínas seleccionadas por la página de plegado local.
Reutiliza ``webapp.folding_everywhere`` (ESMFold1 CPU + Folding Everywhere) y
la caché por secuencia. No envía nada a internet: los pesos ya están locales.

Uso:
    .venv/bin/python scripts/fold_batch.py \
        --fasta out_fl/folding_queue/selection.faa \
        --out-root out_fl/folding_queue/results \
        --max-len 400
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "webapp"))

import folding_everywhere as FE  # noqa: E402
import fold_benchmarks as FB  # noqa: E402


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fasta", type=Path, required=True)
    parser.add_argument("--out-root", type=Path,
                        default=ROOT / "out_fl" / "folding_queue" / "results")
    parser.add_argument("--max-len", type=int, default=FE.MAX_LEN)
    parser.add_argument("--min-len", type=int, default=FE.MIN_LEN)
    parser.add_argument("--limit", type=int, default=0)
    parser.add_argument("--benchmark-root", type=Path, default=None)
    args = parser.parse_args(argv)
    state = FE.install_state()
    if not state.available:
        print("ERROR: ESMFold1 CPU no está instalado. "
              "Usa scripts/install_folding_everywhere.sh", file=sys.stderr)
        return 1
    bench_root = (args.benchmark_root if args.benchmark_root is not None
                  else args.out_root.parent.parent)
    records = FE.fasta_sequences(args.fasta.read_text(
        encoding="utf-8", errors="replace"))
    jobs = [(name, seq) for name, seq in records
            if args.min_len <= len(seq) <= args.max_len]
    if args.limit > 0:
        jobs = jobs[:args.limit]
    print(f"cola: {len(jobs)} proteínas ({args.min_len}–{args.max_len} aa)", flush=True)
    results = []
    args.out_root.mkdir(parents=True, exist_ok=True)
    for index, (name, sequence) in enumerate(jobs, 1):
        print(f"[{index}/{len(jobs)}] {name} ({len(sequence)} aa)…", flush=True)
        result = FE.fold_sequence(sequence, out_root=args.out_root, name=name)
        results.append(result)
        if result.get("ok"):
            cached = " (caché)" if result.get("cached") else ""
            seconds = result.get("seconds")
            bench = FB.record(bench_root, result, protein_id=name,
                              source="cola")
            timing = (f" · ⏱️ {float(seconds):.0f} s"
                      if seconds is not None else "")
            print(f"  ✅ {len(sequence)} aa · pLDDT {result.get('plddt')} · "
                  f"{result.get('pdb')}{timing}{cached}", flush=True)
            if bench:
                print(f"     benchmark: {bench['length']} aa · "
                      f"{bench['minutes']} min · "
                      f"{bench['seconds_per_aa']} s/aa", flush=True)
        else:
            print(f"  ❌ {result.get('error')}", flush=True)
        (args.out_root / "batch_summary.json").write_text(
            json.dumps({"n": len(jobs), "done": index,
                        "results": results}, ensure_ascii=False, indent=2),
            encoding="utf-8")
    ok = sum(1 for item in results if item.get("ok"))
    print(f"terminado: {ok}/{len(jobs)} plegadas", flush=True)
    return 0 if ok == len(jobs) else 1


if __name__ == "__main__":
    raise SystemExit(main())
