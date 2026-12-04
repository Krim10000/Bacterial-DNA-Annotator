#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Selecciona candidatos sigma–módulo para revisión/validación.

Lee `data/sigma/modules/<genoma>/sigma_modules.tsv` y produce un ranking
interpretable de módulos y experimentos sugeridos. No llama a nada
"confirmado": cada fila es una hipótesis priorizada.

Uso:
    python scripts/sigma/82_select_candidates.py --genome ecoli_k12 --top 15
    python scripts/sigma/82_select_candidates.py --all
    python scripts/sigma/82_select_candidates.py --selftest
"""
from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

VERSION = "1.0.0"
OUT_COLS = [
    "rank", "genome", "module_id", "sigma", "sigma_class", "term_type",
    "term", "term_label", "n_operons", "n_genes", "confidence_tier",
    "mean_confidence", "genomes_support", "tf_overlap", "tf_names",
    "enrich_direction", "enrich_pvalue", "enrich_qvalue",
    "examples", "rationale", "suggested_experiment", "status",
]


def _read(path: Path) -> list[dict[str, str]]:
    if not path.exists():
        return []
    with path.open(encoding="utf-8", errors="replace", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _f(value: Any, default: float = 0.0) -> float:
    try:
        return float(value)
    except (TypeError, ValueError):
        return default


def _score(row: dict[str, str]) -> float:
    """Score de prioridad, interpretable y acotado a 0-100."""
    score = 0.0
    tier = (row.get("confidence_tier") or "").lower()
    score += {"alta": 35, "media": 25, "baja": 8}.get(tier, 0)
    direction = (row.get("enrich_direction") or "").lower()
    score += {"enriched_fdr": 30, "enriched_nominal": 18}.get(direction, 0)
    n = int(_f(row.get("n_operons")))
    # Preferir módulos pequeños/medianos: un módulo de 200 operones es
    # housekeeping y no es un buen candidato experimental.
    score += 15 if 2 <= n <= 6 else 8 if n <= 12 else 2 if n <= 30 else 0
    if _f(row.get("tf_overlap")) > 0:
        score += 8
    if (row.get("genomes_support") or "1") not in {"", "1"}:
        score += 5
    score += min(7.0, max(0.0, _f(row.get("mean_confidence"))) * 7)
    # Un módulo housekeeping gigante no es un buen candidato experimental.
    if (row.get("sigma") or "") == "sigma70":
        score -= 10
    if n > 30:
        score -= 20
    elif n > 12:
        score -= 5
    return round(max(0.0, min(100.0, score)), 2)


def _experiment(row: dict[str, str]) -> str:
    tier = (row.get("confidence_tier") or "").lower()
    sigma = row.get("sigma") or "sigma"
    tf = row.get("tf_names") or ""
    n = int(_f(row.get("n_operons")))
    if tf and tf not in {"none", "not_available"}:
        return f"RNA-seq/mutant de {sigma} y de {tf}; reportero del operón ancla"
    if tier == "alta":
        return f"TSS mapping/5′RACE del operón ancla + reportero para {sigma}"
    if n > 12:
        return f"RNA-seq en mutante de {sigma}; validar un subconjunto de operones"
    return f"Reportero del operón ancla y EMSA con {sigma} si hay proteína"


def _rationale(row: dict[str, str]) -> str:
    bits = [f"sigma={row.get('sigma')}", f"term={row.get('term_type')}:{row.get('term')}"]
    if row.get("confidence_tier"):
        bits.append(f"tier={row.get('confidence_tier')}")
    if row.get("enrich_direction"):
        bits.append(f"enrich={row.get('enrich_direction')}")
    if row.get("tf_names") and row.get("tf_names") not in {"none", "not_available"}:
        bits.append(f"TF={row.get('tf_names')}")
    bits.append(f"operones={row.get('n_operons')}")
    return "; ".join(bits)


def select(genome: str, module_path: Path, top: int) -> list[dict[str, str]]:
    rows = _read(module_path)
    if not rows:
        return []
    ranked = []
    for row in rows:
        if (row.get("scope") or "core") != "core":
            continue
        n_ops = int(_f(row.get("n_operons")))
        if n_ops < 2 or n_ops > 30:
            continue
        if (row.get("sigma") or "") == "sigma70" and n_ops > 10:
            continue
        item = dict(row)
        item["_score"] = _score(row)
        ranked.append(item)
    ranked.sort(key=lambda r: (-r["_score"],
                               -_f(r.get("mean_confidence")),
                               r.get("module_id", "")))
    out = []
    for i, row in enumerate(ranked[:top], 1):
        out.append({
            "rank": str(i),
            "genome": genome,
            "module_id": row.get("module_id", ""),
            "sigma": row.get("sigma", ""),
            "sigma_class": row.get("sigma_class", ""),
            "term_type": row.get("term_type", ""),
            "term": row.get("term", ""),
            "term_label": row.get("term_label", ""),
            "n_operons": row.get("n_operons", ""),
            "n_genes": row.get("n_genes", ""),
            "confidence_tier": row.get("confidence_tier", ""),
            "mean_confidence": row.get("mean_confidence", ""),
            "genomes_support": row.get("genomes_support", ""),
            "tf_overlap": row.get("tf_overlap", ""),
            "tf_names": row.get("tf_names", ""),
            "enrich_direction": row.get("enrich_direction", ""),
            "enrich_pvalue": row.get("enrich_pvalue", ""),
            "enrich_qvalue": row.get("enrich_qvalue", ""),
            "examples": row.get("examples", ""),
            "rationale": _rationale(row),
            "suggested_experiment": _experiment(row),
            "status": "hypothesis_prioritized",
        })
    return out


def _write(path: Path, rows: list[dict[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        fh.write("\t".join(OUT_COLS) + "\n")
        for row in rows:
            fh.write("\t".join(str(row.get(c, "")).replace("\t", " ")
                              .replace("\n", " ") for c in OUT_COLS) + "\n")


def _report(genome: str, rows: list[dict[str, str]]) -> str:
    lines = [f"# Candidatos sigma — {genome}", "",
             "Hipótesis priorizadas para revisión/validación. No son confirmaciones.",
             "",
             "| # | sigma | término | operones | tier | TF | experimento |",
             "|---:|---|---|---:|---|---|---|"]
    for r in rows:
        lines.append(f"| {r['rank']} | {r['sigma']} | {r['term_type']}:{r['term']} | "
                     f"{r['n_operons']} | {r['confidence_tier']} | "
                     f"{r['tf_names'] or '—'} | {r['suggested_experiment']} |")
    lines += ["", "## Límites", "",
              "- Los módulos K-12 no alcanzan FDR; los candidatos son nominales.",
              "- `examples` está truncado a 3 operones; no es la lista completa.",
              "- La validación experimental no está hecha.",
              ""]
    return "\n".join(lines)


def selftest() -> str:
    rows = [
        {"scope": "core", "confidence_tier": "alta", "enrich_direction": "enriched_fdr",
         "n_operons": "3", "mean_confidence": "0.9", "tf_overlap": "1",
         "tf_names": "LexA", "sigma": "sigma32", "term_type": "kw",
         "term": "chaperone", "module_id": "m1"},
        {"scope": "core", "confidence_tier": "baja", "enrich_direction": "not_significant",
         "n_operons": "20", "mean_confidence": "0.2", "tf_overlap": "0",
         "tf_names": "none", "sigma": "sigma70", "term_type": "kw",
         "term": "transcription", "module_id": "m2"},
    ]
    out = []
    for r in rows:
        r = dict(r); r["_score"] = _score(r); out.append(r)
    out.sort(key=lambda r: -r["_score"])
    assert out[0]["module_id"] == "m1"
    assert "RNA-seq" in _experiment(rows[0]) or "reportero" in _experiment(rows[0])
    return "ranking y experimento sigma OK"


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--genome")
    ap.add_argument("--all", action="store_true")
    ap.add_argument("--top", type=int, default=15)
    ap.add_argument("--modules-root", type=Path,
                    default=ROOT / "data" / "sigma" / "modules")
    ap.add_argument("--out", type=Path,
                    default=ROOT / "data" / "sigma" / "candidates")
    ap.add_argument("--selftest", action="store_true")
    args = ap.parse_args(argv)
    if args.selftest:
        print(selftest())
        return 0
    if args.all:
        genomes = sorted(p.parent.name for p in args.modules_root.glob(
            "*/sigma_modules.tsv") if p.parent.name != "_sens_limit")
    elif args.genome:
        genomes = [args.genome]
    else:
        ap.error("indica --genome, --all o --selftest")
    all_rows = []
    for genome in genomes:
        path = args.modules_root / genome / "sigma_modules.tsv"
        rows = select(genome, path, args.top)
        if not rows:
            print(f"{genome}: sin módulos core", file=sys.stderr)
            continue
        _write(args.out / genome / "sigma_candidates.tsv", rows)
        (args.out / genome / "sigma_candidates.md").write_text(
            _report(genome, rows), encoding="utf-8")
        all_rows.extend(rows)
        print(f"{genome}: {len(rows)} candidatos")
    if all_rows:
        _write(args.out / "sigma_candidates_all.tsv", all_rows)
        (args.out / "sigma_candidates_all.md").write_text(
            _report("todos", all_rows), encoding="utf-8")
    print(f"salida: {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
