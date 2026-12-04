from __future__ import annotations

import argparse
from pathlib import Path

from .halfsites import halfsite_pairs
from .io import load_genome_data
from .pipeline import AbInitioParams, _promoter, run_species, write_outputs
from .treemm import run_treemm


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Candidatos de loops de ADN mediados por proteínas, por especie "
                    "(solo datos locales; no descarga).")
    parser.add_argument("--genome", required=True,
                        help="ID de genoma, p. ej. ecoli_k12 o GCF_...")
    parser.add_argument("--data-root", type=Path, default=Path("data"))
    parser.add_argument("--out", type=Path, default=None)
    parser.add_argument("--max-operons", type=int, default=0,
                        help="0 = todos los operones; un número limita el escaneo")
    parser.add_argument("--top-motifs", type=int, default=4)
    parser.add_argument("--min-pwm-score", type=float, default=8.0)
    parser.add_argument("--scan-radius", type=int, default=1000)
    parser.add_argument("--min-loop-distance", type=int, default=40)
    parser.add_argument("--max-loop-distance", type=int, default=1000)
    parser.add_argument("--max-pairs-per-operon", type=int, default=2)
    parser.add_argument("--max-total-pairs", type=int, default=100)
    parser.add_argument("--operon", default="",
                        help="Filtro opcional por label/id de operón")
    parser.add_argument("--route", choices=("kmer", "treemm", "halfsite", "ensemble"),
                        default="kmer", help="Fuente de motivos a comparar")
    args = parser.parse_args(argv)
    params = AbInitioParams(
        max_operons=args.max_operons,
        top_motifs=args.top_motifs,
        min_pwm_score=args.min_pwm_score,
        scan_radius=args.scan_radius,
        min_loop_distance=args.min_loop_distance,
        max_loop_distance=args.max_loop_distance,
        max_pairs_per_operon=args.max_pairs_per_operon,
        max_total_pairs=args.max_total_pairs,
    )
    if args.route in {"treemm", "ensemble"}:
        data = load_genome_data(args.data_root, args.genome)
        max_ops = len(data.operons) if params.max_operons <= 0 else params.max_operons
        proms = [p for p in (_promoter(op, data.seqs)[0]
                             for op in data.operons[:max_ops]) if p]
        motifs = run_treemm(proms, args.out or (Path("out") / "dna_loop_abinitio" / args.genome / "treemm"),
                            nmotifs=params.top_motifs, seed=0)
        if args.route == "ensemble":
            result = run_species(args.data_root, args.genome, params,
                                 motifs_extra=motifs)
        else:
            result = run_species(args.data_root, args.genome, params,
                                 motifs_override=motifs)
    elif args.route == "halfsite":
        data = load_genome_data(args.data_root, args.genome)
        pairs = halfsite_pairs(data, params, max_total=params.max_total_pairs)
        seen = set()
        operon_top = []
        for row in pairs:
            if row["operon_id"] in seen:
                continue
            seen.add(row["operon_id"])
            operon_top.append(row)
        for rank, row in enumerate(operon_top, 1):
            row["rank_operon"] = rank
        result = {
            "motifs": [],
            "sites": [],
            "pairs": pairs,
            "operon_top": operon_top,
            "summary": {
                "genome": args.genome,
                "n_operons_scanned": min(
                    len(data.operons),
                    params.max_operons if params.max_operons > 0 else len(data.operons)),
                "n_motifs": 0,
                "n_sites": 0, "n_pairs": len(pairs),
                "n_operon_top": len(operon_top),
                "route": "halfsite",
                "status": "candidate",
                "claim_level": "halfsite_pair_hypothesis",
                "loop_demonstrated": "no",
                "warnings": ["half-site: k-mers parecidos; no unión demostrada"],
            },
        }
    elif args.operon:
        result = run_species(args.data_root, args.genome, params)
        needle = args.operon.lower()
        def _match(row: dict) -> bool:
            return needle in (row.get("operon_label", "") + " " +
                              row.get("operon_id", "")).lower()
        result["pairs"] = [row for row in result["pairs"] if _match(row)]
        result["operon_top"] = [row for row in result.get("operon_top", [])
                                if _match(row)]
        for rank, row in enumerate(result["pairs"], 1):
            row["rank"] = rank
        result["summary"]["n_pairs_after_filter"] = len(result["pairs"])
        result["summary"]["n_operon_top_after_filter"] = len(
            result.get("operon_top", []))
    else:
        result = run_species(args.data_root, args.genome, params)
    out = args.out or Path("out") / "dna_loop_abinitio" / args.genome
    paths = write_outputs(out, result)
    print(f"genoma: {args.genome}")
    print(f"operones escaneados: {result['summary']['n_operons_scanned']}")
    print(f"motivos: {result['summary']['n_motifs']} · sitios: "
          f"{result['summary']['n_sites']} · candidatos: "
          f"{result['summary']['n_pairs']}")
    shown = result["pairs"] or result.get("operon_top", [])
    for row in shown[:10]:
        print(f"  #{row.get('rank', row.get('rank_operon'))} "
              f"{row['operon_label']} · {row['distance_bp']} pb "
              f"· {row['phase_class']} · score {row['score']}"
              + (f" · TF {row['candidate_tf']}" if row["candidate_tf"] else ""))
    for name, path in paths.items():
        print(f"{name}: {path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
