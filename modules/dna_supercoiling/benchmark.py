"""Benchmark de casos documentados contra candidatos intergénicos.

No genera casos ni completa mediciones: solo cruza un TSV de casos (literatura)
con `supercoiling_intergenic_candidates.tsv`.
"""
from __future__ import annotations

import csv
from collections import Counter
from pathlib import Path
from typing import Any

CASE_FIELDS = (
    "case_id", "genome", "gene", "operon", "region_id", "condition",
    "direction", "measure", "value", "method", "pmid", "doi", "evidence",
)


def _read(path: Path) -> list[dict[str, str]]:
    with Path(path).open(encoding="utf-8", errors="replace", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _genes(row: dict[str, str]) -> set[str]:
    out: set[str] = set()
    for key in ("left_gene", "right_gene"):
        for value in str(row.get(key) or "").split(","):
            if value.strip():
                out.add(value.strip())
    return out


def _operons(row: dict[str, str]) -> set[str]:
    return {str(row.get(k) or "").strip()
            for k in ("operon_left", "operon_right")
            if str(row.get(k) or "").strip()}


def evaluate(cases_path: Path, candidates_path: Path,
             *, top_k: int = 10) -> dict[str, Any]:
    cases = _read(cases_path)
    candidates = _read(candidates_path)
    candidates.sort(key=lambda r: float(r.get("score") or 0), reverse=True)
    rows: list[dict[str, Any]] = []
    hits = 0
    for case in cases:
        region_id = (case.get("region_id") or "").strip()
        gene = (case.get("gene") or "").strip()
        operon = (case.get("operon") or "").strip()
        best = None
        for rank, cand in enumerate(candidates, 1):
            if region_id and cand.get("region_id") == region_id:
                best = (rank, cand)
                break
            if gene and gene in _genes(cand):
                best = (rank, cand)
                break
            if operon and operon in _operons(cand):
                best = (rank, cand)
                break
        if best:
            rank, cand = best
            hit = (rank <= top_k and cand.get("status") == "candidate")
            hits += int(hit)
            rows.append({
                "case_id": case.get("case_id", ""),
                "genome": case.get("genome", ""),
                "gene": gene, "operon": operon, "region_id": region_id,
                "matched_region": cand.get("region_id", ""),
                "rank": rank, "top_k": top_k, "hit": "yes" if hit else "no",
                "candidate_status": cand.get("status", ""),
                "tier": cand.get("tier", ""),
                "score": cand.get("score", ""),
                "measure": case.get("measure", ""),
                "pmid": case.get("pmid", ""),
            })
        else:
            rows.append({
                "case_id": case.get("case_id", ""),
                "genome": case.get("genome", ""),
                "gene": gene, "operon": operon, "region_id": region_id,
                "matched_region": "", "rank": "", "top_k": top_k,
                "hit": "no", "candidate_status": "", "tier": "",
                "score": "", "measure": case.get("measure", ""),
                "pmid": case.get("pmid", ""),
            })
    by_species = Counter(row["genome"] for row in rows)
    return {
        "cases": len(cases), "hits": hits,
        "hit_rate": round(hits / len(cases), 3) if cases else 0.0,
        "top_k": top_k,
        "by_species": dict(by_species),
        "rows": rows,
        "status": "benchmark_only",
        "warning": ("Casos de literatura usados solo para evaluación; "
                    "no se usaron para construir candidatos."),
    }


def write_report(path: Path, report: dict[str, Any]) -> Path:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    fields = ["case_id", "genome", "gene", "operon", "region_id",
              "matched_region", "rank", "top_k", "hit", "candidate_status",
              "tier", "score", "measure", "pmid"]
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, delimiter="\t", fieldnames=fields)
        writer.writeheader()
        writer.writerows(report["rows"])
    return path


def main(argv: list[str] | None = None) -> int:
    import argparse
    parser = argparse.ArgumentParser(
        description="Evalúa candidatos intergénicos contra casos documentados.")
    parser.add_argument("--cases", type=Path, required=True)
    parser.add_argument("--candidates", type=Path, required=True)
    parser.add_argument("--out", type=Path,
                        default=Path("supercoiling_benchmark.tsv"))
    parser.add_argument("--top-k", type=int, default=10)
    args = parser.parse_args(argv)
    report = evaluate(args.cases, args.candidates, top_k=args.top_k)
    write_report(args.out, report)
    print(f"casos={report['cases']} hits={report['hits']} "
          f"hit_rate={report['hit_rate']} top_k={report['top_k']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
