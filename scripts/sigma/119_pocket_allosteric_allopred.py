#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Prior alostérico por pocket con AlloPred local (port Python 3).

AlloPred (Greener & Sternberg, 2015) se ejecuta desde
``tools/allopred_py3``: fpocket 4 + ANM con perturbación del pocket +
SVM-light RBF en NumPy. El puerto reproduce los valores del ejemplo oficial
(``C_200``/``E_200``/``C_all``/``E_all`` y el ranking de ``1fx2.out``).

El sitio activo de entrada son los residuos catalíticos que EnzyMM/M-CSA
asignó a la estructura (unión de ``matched_residues``), de modo que AlloPred
puntúa cada pocket por su efecto sobre ese sitio.

Salidas:
    data/sigma/structures/allopred/<acc>.json
    data/sigma/structures/allopred_pockets.tsv
    data/sigma/structures/pocket_allosteric_allopred.tsv
    data/sigma/structures/allopred_structure_summary.tsv
    data/sigma/structures/allopred_summary.json
    data/sigma/structures/allopred_report.md

Uso:
    python scripts/sigma/119_pocket_allosteric_allopred.py --limit 3
    python scripts/sigma/119_pocket_allosteric_allopred.py --jobs 6
    python scripts/sigma/119_pocket_allosteric_allopred.py --selftest
"""
from __future__ import annotations

import os

# Un hilo BLAS por proceso: con varios workers, OpenBLAS por defecto abre
# tantos hilos como núcleos y el lote se ralentiza por sobre-suscripción.
for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
             "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_var] = "1"

import argparse
import csv
import json
import multiprocessing as mp
import sys
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed
from datetime import date
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from tools.allopred_py3.run_allopred import run_in_tempdir  # noqa: E402

VERSION = "1.0.0"
POCKET_COLS = [
    "accession", "fpocket_rank", "allopred_rank", "allopred_score",
    "pocket_size", "dist_to_active", "C_200", "E_200", "C_all", "E_all",
    "residues",
]
PRIOR_COLS = [
    "accession", "tier", "genome", "protein_id", "pocket_rank", "score",
    "local_class", "pocket_type", "catalytic_overlap", "allopred_rank",
    "allopred_score", "allopred_jaccard", "allopred_shared",
    "allopred_overlaps_catalytic", "allopred_distinct_from_catalytic",
    "allosteric_prior", "allopred_status",
]
STRUCT_COLS = [
    "accession", "tier", "genome", "protein_id", "n_catalytic_pockets",
    "n_allopred_pockets", "top_overlaps_catalytic", "top_p2rank_rank",
    "top_jaccard", "best_distinct_rank", "best_distinct_p2rank_rank",
    "best_distinct_jaccard", "allopred_status",
]


def _cell(value: Any) -> str:
    return "" if value is None else str(value).strip()


def _to_int(value: Any) -> int | None:
    try:
        return int(str(value).strip())
    except (TypeError, ValueError):
        return None


def _to_float(value: Any) -> float | None:
    try:
        return float(str(value).strip())
    except (TypeError, ValueError):
        return None


def parse_p2_residues(text: Any) -> set[tuple[str, int]]:
    out: set[tuple[str, int]] = set()
    for token in _cell(text).replace(",", " ").split():
        if "_" not in token:
            continue
        chain, _, number = token.partition("_")
        num = _to_int(number)
        if num is not None:
            out.add((chain.strip(), num))
    return out


def parse_allopred_residues(values) -> set[tuple[str, int]]:
    """``["14:A", "81:A"]`` → ``{("A", 14), ("A", 81)}``."""
    out: set[tuple[str, int]] = set()
    for item in values or []:
        text = _cell(item)
        if ":" not in text:
            continue
        number, _, chain = text.partition(":")
        num = _to_int(number)
        if num is not None:
            out.add((chain.strip(), num))
    return out


def jaccard(a: set, b: set) -> float:
    if not a or not b:
        return 0.0
    return len(a & b) / len(a | b)


def active_residues_from_enzymm(path: Path) -> dict[str, list[tuple[str, int]]]:
    """Accesión → unión de ``matched_residues`` (cadena, número)."""
    out: dict[str, set] = defaultdict(set)
    if not path.is_file():
        return {}
    lines = [line for line in path.read_text(errors="replace").splitlines()
             if not line.startswith("#")]
    if not lines:
        return {}
    for row in csv.DictReader(lines, delimiter="\t"):
        acc = _cell(row.get("query_id"))
        if not acc:
            continue
        for token in _cell(row.get("matched_residues")).split(","):
            if "_" not in token:
                continue
            parts = token.split("_")
            num = _to_int(parts[-1])
            if num is not None and len(parts) >= 2:
                out[acc].add((parts[-2], num))
    return {acc: sorted(values) for acc, values in out.items()}


def catalytic_accs(cross_rows: list[dict]) -> set[str]:
    return {_cell(r.get("accession")) for r in cross_rows
            if (_to_int(r.get("catalytic_overlap")) or 0) > 0
            and "_" not in _cell(r.get("accession"))}


def catalytic_universe(cross_rows: list[dict]) -> dict[str, set]:
    out: dict[str, set] = defaultdict(set)
    for row in cross_rows:
        acc = _cell(row.get("accession"))
        if not acc or "_" in acc:
            continue
        for token in _cell(row.get("catalytic_residues")).split(";"):
            if "_" in token:
                chain, _, number = token.partition("_")
                num = _to_int(number)
                if num is not None:
                    out[acc].add((chain, num))
    return dict(out)


def rank_prior(matched: bool, rank: int | None, status: str) -> str:
    """Prior por ranking de AlloPred (no es probabilidad)."""
    if status != "ok":
        return "no_prediction"
    if not matched or rank is None:
        return "none"
    if rank == 0:
        return "high"
    if rank <= 2:
        return "medium"
    return "low"


def _run_one(task: tuple) -> tuple[str, dict]:
    acc, pdb, active, max_pockets, max_modes = task
    try:
        result = run_in_tempdir(Path(pdb), active, max_pockets=max_pockets,
                                max_modes=max_modes)
    except Exception as exc:  # noqa: BLE001 - un fallo no debe tumbar el lote
        result = {"pdb": str(pdb), "error": f"{type(exc).__name__}: {exc}",
                  "pockets": []}
    return acc, result


def collect(tasks: list[tuple], cache_dir: Path, jobs: int,
            refresh: bool) -> dict[str, dict]:
    cache_dir.mkdir(parents=True, exist_ok=True)
    results: dict[str, dict] = {}
    pending = []
    for task in tasks:
        acc = task[0]
        cache = cache_dir / f"{acc}.json"
        if cache.is_file() and not refresh:
            try:
                results[acc] = json.loads(cache.read_text())
                continue
            except Exception:  # noqa: BLE001 - caché corrupta
                pass
        pending.append(task)
    if pending:
        context = mp.get_context("spawn")
        with ProcessPoolExecutor(max_workers=max(1, int(jobs)),
                                 mp_context=context) as pool:
            futures = [pool.submit(_run_one, task) for task in pending]
            for index, future in enumerate(as_completed(futures), 1):
                acc, result = future.result()
                results[acc] = result
                if not result.get("error"):
                    (cache_dir / f"{acc}.json").write_text(
                        json.dumps(result, ensure_ascii=False),
                        encoding="utf-8")
                if index % 5 == 0 or index == len(pending):
                    print(f"  AlloPred {index}/{len(pending)}", flush=True)
    return results


def _match(passer_residues: set, p2_rows: list[dict]) -> dict | None:
    best = None
    best_score = -1.0
    for row in p2_rows:
        score = jaccard(passer_residues, parse_p2_residues(row.get("residues")))
        if score > best_score:
            best, best_score = row, score
    if best is None:
        return None
    return {"rank": _cell(best.get("pocket_rank")), "jaccard": round(best_score, 4)}


def pocket_prior(p2_rows: list[dict], al_pockets: list[dict],
                 universe: set, status: str, min_jaccard: float) -> list[dict]:
    out = []
    for row in p2_rows:
        residues = parse_p2_residues(row.get("residues"))
        best = None
        best_score = -1.0
        for pocket in al_pockets:
            score = jaccard(residues, pocket["residues"])
            if score > best_score:
                best, best_score = pocket, score
        matched = bool(best and best_score >= min_jaccard)
        overlaps = bool(best and (best["residues"] & universe))
        out.append({
            "accession": _cell(row.get("accession")),
            "tier": _cell(row.get("tier")),
            "genome": _cell(row.get("genome")),
            "protein_id": _cell(row.get("protein_id")),
            "pocket_rank": _cell(row.get("pocket_rank")),
            "score": _cell(row.get("score")),
            "local_class": _cell(row.get("local_class")),
            "pocket_type": _cell(row.get("pocket_type")),
            "catalytic_overlap": _cell(row.get("catalytic_overlap")),
            "allopred_rank": (best["allopred_rank"] if matched else ""),
            "allopred_score": (f"{best['allopred_score']:.4f}"
                               if matched else ""),
            "allopred_jaccard": f"{best_score:.4f}" if best else "",
            "allopred_shared": len(residues & best["residues"]) if best else "",
            "allopred_overlaps_catalytic": overlaps if matched else "",
            "allopred_distinct_from_catalytic": (not overlaps) if matched else "",
            "allosteric_prior": rank_prior(matched,
                                           best["allopred_rank"] if matched else None,
                                           status),
            "allopred_status": status,
        })
    return out


def structure_summary(p2_rows: list[dict], al_pockets: list[dict],
                      universe: set, status: str, min_jaccard: float,
                      n_catalytic: int) -> dict:
    base = {
        "accession": _cell(p2_rows[0].get("accession")) if p2_rows else "",
        "tier": _cell(p2_rows[0].get("tier")) if p2_rows else "",
        "genome": _cell(p2_rows[0].get("genome")) if p2_rows else "",
        "protein_id": _cell(p2_rows[0].get("protein_id")) if p2_rows else "",
        "n_catalytic_pockets": n_catalytic,
        "n_allopred_pockets": len(al_pockets),
        "top_overlaps_catalytic": "",
        "top_p2rank_rank": "", "top_jaccard": "",
        "best_distinct_rank": "", "best_distinct_p2rank_rank": "",
        "best_distinct_jaccard": "",
        "allopred_status": status,
    }
    if status != "ok" or not al_pockets:
        return base
    top = min(al_pockets, key=lambda p: p["allopred_rank"])
    match = _match(top["residues"], p2_rows)
    base.update({
        "top_overlaps_catalytic": bool(top["residues"] & universe),
        "top_p2rank_rank": (match["rank"] if match and match["jaccard"] >= min_jaccard
                            else ""),
        "top_jaccard": f"{match['jaccard']:.4f}" if match else "",
    })
    distinct = [p for p in al_pockets if not (p["residues"] & universe)]
    if distinct:
        best = min(distinct, key=lambda p: p["allopred_rank"])
        match = _match(best["residues"], p2_rows)
        base.update({
            "best_distinct_rank": best["allopred_rank"],
            "best_distinct_p2rank_rank": (match["rank"]
                                          if match and match["jaccard"] >= min_jaccard
                                          else ""),
            "best_distinct_jaccard": f"{match['jaccard']:.4f}" if match else "",
        })
    return base


def build(cross_rows: list[dict], results: dict[str, dict],
          min_jaccard: float = 0.30) -> tuple[list, list, list, dict]:
    accs = catalytic_accs(cross_rows)
    universe = catalytic_universe(cross_rows)
    by_acc: dict[str, list[dict]] = defaultdict(list)
    catalytic_by_acc: dict[str, int] = defaultdict(int)
    for row in cross_rows:
        acc = _cell(row.get("accession"))
        if acc in accs:
            by_acc[acc].append(row)
            if (_to_int(row.get("catalytic_overlap")) or 0) > 0:
                catalytic_by_acc[acc] += 1

    pocket_rows: list[dict] = []
    prior_rows: list[dict] = []
    struct_rows: list[dict] = []
    for acc in sorted(by_acc):
        result = results.get(acc) or {"error": "no ejecutado", "pockets": []}
        status = "ok" if not result.get("error") else "error"
        al_pockets = []
        for pocket in result.get("pockets", []):
            al_pockets.append({
                "allopred_rank": int(pocket.get("allopred_rank", 0)),
                "allopred_score": float(pocket.get("allopred_score", 0.0)),
                "residues": parse_allopred_residues(pocket.get("residues")),
                "fpocket_rank": pocket.get("fpocket_rank"),
                "pocket_size": pocket.get("pocket_size"),
                "dist_to_active": pocket.get("dist_to_active"),
                "C_200": pocket.get("C_200"), "E_200": pocket.get("E_200"),
                "C_all": pocket.get("C_all"), "E_all": pocket.get("E_all"),
            })
        for pocket in al_pockets:
            pocket_rows.append({
                "accession": acc,
                "fpocket_rank": pocket["fpocket_rank"],
                "allopred_rank": pocket["allopred_rank"],
                "allopred_score": f"{pocket['allopred_score']:.4f}",
                "pocket_size": pocket["pocket_size"],
                "dist_to_active": pocket["dist_to_active"],
                "C_200": pocket["C_200"], "E_200": pocket["E_200"],
                "C_all": pocket["C_all"], "E_all": pocket["E_all"],
                "residues": ";".join(f"{c}_{n}" for c, n in
                                     sorted(pocket["residues"])),
            })
        prior_rows += pocket_prior(by_acc[acc], al_pockets,
                                   universe.get(acc, set()), status,
                                   min_jaccard)
        struct_rows.append(structure_summary(
            by_acc[acc], al_pockets, universe.get(acc, set()), status,
            min_jaccard, catalytic_by_acc.get(acc, 0)))

    summary = _summarize(struct_rows, prior_rows, pocket_rows, results)
    return pocket_rows, prior_rows, struct_rows, summary


def _summarize(struct_rows: list[dict], prior_rows: list[dict],
               pocket_rows: list[dict], results: dict[str, dict]) -> dict:
    by_prior = defaultdict(int)
    for row in prior_rows:
        by_prior[row["allosteric_prior"]] += 1
    ok = [r for r in struct_rows if r["allopred_status"] == "ok"]
    top_distinct = [r["accession"] for r in ok
                    if r["top_overlaps_catalytic"] is False]
    return {
        "version": VERSION,
        "tool": "AlloPred local (port Python 3, fpocket 4 + ANM + SVM RBF)",
        "date": date.today().isoformat(),
        "n_structures": len(struct_rows),
        "n_structures_ok": len(ok),
        "n_structures_error": len(struct_rows) - len(ok),
        "n_allopred_pockets": len(pocket_rows),
        "n_p2rank_pockets": len(prior_rows),
        "n_prior_by_tier": dict(sorted(by_prior.items())),
        "n_prior_high": by_prior.get("high", 0),
        "n_prior_high_distinct": sum(
            1 for r in prior_rows
            if r["allosteric_prior"] == "high"
            and r["allopred_distinct_from_catalytic"] is True),
        "structures_top_overlaps_catalytic": sum(
            1 for r in ok if r["top_overlaps_catalytic"] is True),
        "structures_top_distinct": len(top_distinct),
        "examples_top_distinct": top_distinct[:10],
        "errors": {acc: (res.get("error") or "")[:160]
                   for acc, res in results.items() if res.get("error")},
        "limit": ("AlloPred ordena pockets fpocket por efecto NMA sobre el "
                  "sitio activo; no es probabilidad ni prueba de alostería."),
    }


def _write(path: Path, rows: list[dict], cols: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        handle.write("\t".join(cols) + "\n")
        for row in rows:
            handle.write("\t".join(
                str(row.get(col, "")).replace("\t", " ").replace("\n", " ")
                for col in cols) + "\n")


def write_report(path: Path, summary: dict, struct_rows: list[dict]) -> None:
    lines = [
        "# Prior alostérico por pocket (AlloPred local)",
        "",
        f"Versión {summary['version']} · {summary['date']} · {summary['tool']}",
        "",
        "> AlloPred ordena pockets de fpocket por el efecto de perturbarlos "
        "sobre el sitio activo (ANM) y aplica su SVM. El ranking **no** es una "
        "probabilidad ni una prueba de alostería.",
        "",
        "## Implementación",
        "",
        "- Puerto Python 3 en `tools/allopred_py3/` (MIT, Greener & Sternberg).",
        "- fpocket 4 y ProDy 2.6; SVM-light RBF aplicado en NumPy.",
        "- Valida el ejemplo oficial: `C_200`, `E_200`, `C_all`, `E_all` y el "
        "ranking de `1fx2.out` (32/32 valores, orden exacto).",
        "- Sitio activo = unión de `matched_residues` de EnzyMM/M-CSA.",
        "",
        "## Cobertura",
        "",
        "| métrica | valor |",
        "|---|---:|",
        f"| Estructuras | {summary['n_structures']} |",
        f"| OK | {summary['n_structures_ok']} |",
        f"| Errores | {summary['n_structures_error']} |",
        f"| Pockets AlloPred | {summary['n_allopred_pockets']} |",
        f"| Pockets P2Rank evaluados | {summary['n_p2rank_pockets']} |",
        "",
        "## Prior por pocket P2Rank",
        "",
        "| prior | pockets |",
        "|---|---:|",
    ]
    for tier in ("high", "medium", "low", "none", "no_prediction"):
        lines.append(f"| `{tier}` | {summary['n_prior_by_tier'].get(tier, 0)} |")
    lines += [
        "",
        f"- Top-1 AlloPred distinto del pocket catalítico: "
        f"**{summary['structures_top_distinct']}** estructuras.",
        f"- Top-1 solapa el catalítico: "
        f"**{summary['structures_top_overlaps_catalytic']}**.",
        f"- `high` distintos del catalítico: "
        f"**{summary['n_prior_high_distinct']}**.",
        "",
        "## Ejemplos con top-1 distinto del catalítico",
        "",
        "| accesión | top solapa cat. | mejor distinto (rank) | P2Rank | "
        "Jaccard |",
        "|---|---|---:|---:|---:|",
    ]
    shown = 0
    for row in struct_rows:
        if shown >= 15:
            break
        if row["allopred_status"] != "ok":
            continue
        if row["top_overlaps_catalytic"] is not False:
            continue
        lines.append(
            f"| {row['accession']} | False | {row.get('best_distinct_rank') or '—'} | "
            f"{row.get('best_distinct_p2rank_rank') or '—'} | "
            f"{row.get('best_distinct_jaccard') or '—'} |")
        shown += 1
    lines += [
        "",
        "## Límites",
        "",
        "1. AlloPred se desarrolló con fpocket 2; aquí se usa fpocket 4 y se "
        "mapean los pockets por orden del `*_info.txt`.",
        "2. El ranking depende del conjunto de pockets de fpocket, no de los "
        "de P2Rank; el emparejamiento es Jaccard ≥ 0,30.",
        "3. El sitio activo de entrada es una predicción M-CSA, no una "
        "anotación experimental.",
        "4. `high` significa top-1 de AlloPred, no alostería demostrada.",
        "5. Estructuras >800 residuos o con fallo de fpocket/NMA quedan fuera "
        "(ver `errors` en el JSON).",
        "",
    ]
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def selftest() -> str:
    assert parse_p2_residues("A_1 A_2") == {("A", 1), ("A", 2)}
    assert parse_allopred_residues(["14:A", "81:A"]) == {("A", 14), ("A", 81)}
    assert rank_prior(True, 0, "ok") == "high"
    assert rank_prior(True, 1, "ok") == "medium"
    assert rank_prior(True, 5, "ok") == "low"
    assert rank_prior(False, None, "ok") == "none"
    assert rank_prior(True, 0, "error") == "no_prediction"
    assert jaccard({("A", 1)}, {("A", 1), ("A", 2)}) == 0.5

    cross = [
        {"accession": "P1", "pocket_rank": "1", "residues": "A_1 A_2 A_3",
         "catalytic_overlap": "2", "catalytic_residues": "A_1;A_2",
         "tier": "A", "genome": "g", "protein_id": "p", "score": "9",
         "local_class": "high", "pocket_type": "catalytic"},
        {"accession": "P1", "pocket_rank": "2", "residues": "A_50 A_51",
         "catalytic_overlap": "0", "catalytic_residues": "",
         "tier": "A", "genome": "g", "protein_id": "p", "score": "2",
         "local_class": "high", "pocket_type": "unknown"},
    ]
    results = {"P1": {"error": "", "pockets": [
        {"allopred_rank": 0, "allopred_score": -0.9, "residues": ["1:A", "2:A", "3:A"],
         "fpocket_rank": 0, "pocket_size": 3, "dist_to_active": 5.0,
         "C_200": 0.1, "E_200": 0.03, "C_all": 0.2, "E_all": 0.06},
        {"allopred_rank": 1, "allopred_score": -0.95, "residues": ["50:A", "51:A"],
         "fpocket_rank": 1, "pocket_size": 2, "dist_to_active": 20.0,
         "C_200": 0.05, "E_200": 0.02, "C_all": 0.1, "E_all": 0.05},
    ]}}
    pockets, prior, structs, summary = build(cross, results)
    assert len(pockets) == 2 and len(prior) == 2
    p1 = [r for r in prior if r["pocket_rank"] == "1"][0]
    assert p1["allosteric_prior"] == "high"
    assert p1["allopred_overlaps_catalytic"] is True
    assert structs[0]["top_overlaps_catalytic"] is True
    assert structs[0]["best_distinct_rank"] == 1
    assert summary["n_structures_ok"] == 1
    return "pocket allosteric AlloPred OK"


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--cross", type=Path,
                    default=ROOT / "data" / "sigma" / "structures"
                    / "pocket_catalytic_cross.tsv")
    ap.add_argument("--enzymm", type=Path,
                    default=ROOT / "data" / "sigma" / "structures"
                    / "pocket_enzymm" / "enzymm.tsv")
    ap.add_argument("--pdb-dir", type=Path,
                    default=ROOT / "data" / "sigma" / "structures" / "pdb")
    ap.add_argument("--cache", type=Path,
                    default=ROOT / "data" / "sigma" / "structures" / "allopred")
    ap.add_argument("--out", type=Path,
                    default=ROOT / "data" / "sigma" / "structures")
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--max-pockets", type=int, default=25)
    ap.add_argument("--max-modes", type=int, default=0,
                    help="0 = todos los modos (fiel a AlloPred)")
    ap.add_argument("--min-jaccard", type=float, default=0.30)
    ap.add_argument("--limit", type=int, default=0)
    ap.add_argument("--only", default="",
                    help="accesiones separadas por comas (piloto)")
    ap.add_argument("--refresh", action="store_true")
    ap.add_argument("--selftest", action="store_true")
    args = ap.parse_args(argv)
    if args.selftest:
        print(selftest())
        return 0

    with args.cross.open(encoding="utf-8", errors="replace", newline="") as fh:
        cross_rows = list(csv.DictReader(fh, delimiter="\t"))
    accs = sorted(catalytic_accs(cross_rows))
    if args.only:
        wanted_only = {item.strip().upper()
                       for item in args.only.split(",") if item.strip()}
        accs = [acc for acc in accs if acc.upper() in wanted_only]
    if args.limit and args.limit > 0:
        accs = accs[:args.limit]
    active = active_residues_from_enzymm(args.enzymm)
    tasks = []
    for acc in accs:
        residues = active.get(acc) or []
        if not residues:
            continue
        tasks.append((acc, str(args.pdb_dir / f"{acc}.pdb"), residues,
                      args.max_pockets, args.max_modes))
    print(f"estructuras con pocket catalítico: {len(accs)} · "
          f"con sitio activo M-CSA: {len(tasks)}")
    results = collect(tasks, args.cache, args.jobs, args.refresh)
    wanted = {task[0] for task in tasks}
    subset = [row for row in cross_rows if _cell(row.get("accession")) in wanted]
    pocket_rows, prior_rows, struct_rows, summary = build(
        subset, results, args.min_jaccard)
    _write(args.out / "allopred_pockets.tsv", pocket_rows, POCKET_COLS)
    _write(args.out / "pocket_allosteric_allopred.tsv", prior_rows, PRIOR_COLS)
    _write(args.out / "allopred_structure_summary.tsv", struct_rows, STRUCT_COLS)
    (args.out / "allopred_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8")
    write_report(args.out / "allopred_report.md", summary, struct_rows)
    print(f"AlloPred OK: {summary['n_structures_ok']}/{summary['n_structures']} · "
          f"pockets: {summary['n_allopred_pockets']} · "
          f"prior high: {summary['n_prior_high']} "
          f"(distintos: {summary['n_prior_high_distinct']})")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
