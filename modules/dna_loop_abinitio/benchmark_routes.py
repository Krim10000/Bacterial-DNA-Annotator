"""Benchmark de rutas contra distancias documentadas (solo evaluación)."""
from __future__ import annotations

import argparse
import csv
from pathlib import Path

from .io import load_genome_data
from .pipeline import AbInitioParams, _promoter, run_species
from .treemm import run_treemm
from .halfsites import halfsite_pairs


def _parse_known(text: str) -> dict[str, list[int]]:
    out: dict[str, list[int]] = {}
    for chunk in text.split(";"):
        chunk = chunk.strip()
        if not chunk:
            continue
        label, values = chunk.split(":", 1)
        out[label] = [int(x) for x in values.split(",") if x]
    return out


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--genome", default="ecoli_k12")
    parser.add_argument("--data-root", type=Path, default=Path("data"))
    parser.add_argument("--out", type=Path,
                        default=Path("docs/examples/dna_loop_abinitio/routes_benchmark.tsv"))
    parser.add_argument("--max-operons", type=int, default=500)
    parser.add_argument("--known", default="lacZYA:401,92;araBAD:211;galETKM:113")
    args = parser.parse_args(argv)
    known = _parse_known(args.known)
    params = AbInitioParams(max_operons=args.max_operons, top_motifs=6,
                            min_pwm_score=6.0, scan_radius=1000,
                            max_total_pairs=2000,
                            max_pairs_per_operon=10,
                            operon_labels=tuple(known.keys()))
    data = load_genome_data(args.data_root, args.genome)
    max_ops = len(data.operons) if args.max_operons <= 0 else args.max_operons
    proms = [p for p in (_promoter(op, data.seqs)[0]
                         for op in data.operons[:max_ops]) if p]
    treemm = run_treemm(proms, args.out.parent / "treemm_benchmark",
                        nmotifs=params.top_motifs)
    routes = {
        "kmer": run_species(args.data_root, args.genome, params),
        "treemm": run_species(args.data_root, args.genome, params,
                              motifs_override=treemm),
        "ensemble": run_species(args.data_root, args.genome, params,
                                motifs_extra=treemm),
    }
    # half-site no produce motifs; se evalúa como pares directos.
    routes["halfsite"] = {"pairs": halfsite_pairs(data, params, max_total=2000)}
    rows = []
    for route, result in routes.items():
        by_op = {}
        for row in result["pairs"]:
            by_op.setdefault(row["operon_label"], []).append(row)
        for label, distances in known.items():
            candidates = by_op.get(label, [])
            if not candidates:
                rows.append({"route": route, "operon": label,
                             "known_bp": ";".join(map(str, distances)),
                             "best_bp": "", "delta": "",
                             "phase": "", "tier": "", "tf": "",
                             "note": "sin par"})
                continue
            best = min(
                candidates,
                key=lambda r: min(abs(int(r["distance_bp"]) - d)
                                  for d in distances),
            )
            delta = min(abs(int(best["distance_bp"]) - d) for d in distances)
            rows.append({
                "route": route, "operon": label,
                "known_bp": ";".join(map(str, distances)),
                "best_bp": best["distance_bp"], "delta": delta,
                "phase": best["phase_class"], "tier": best["tier"],
                "tf": best["candidate_tf"],
                "note": "",
            })
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, delimiter="\t", fieldnames=[
            "route", "operon", "known_bp", "best_bp", "delta", "phase",
            "tier", "tf", "note"])
        writer.writeheader()
        writer.writerows(rows)
    for row in rows:
        print(row)
    print(f"escrito: {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
