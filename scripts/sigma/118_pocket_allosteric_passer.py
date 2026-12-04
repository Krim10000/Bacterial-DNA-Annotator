#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Prior alostérico por pocket con PASSer (API documentada).

AlloSite y AlloPred se verificaron antes de escribir esto: AlloPred responde
404 (retirada) y AlloSite responde 200 pero es una app ExtJS sin API pública;
no se automatiza el envío de estructuras. Ver ``webapp/allosteric_adapter.py``.

PASSer (https://passer.smu.edu) sí documenta una API con carga de PDB y salida
por pocket (fpocket + modelos de ML). Este script:

1. toma las estructuras con al menos un pocket ``catalytic`` del cruce 117;
2. envía cada PDB local a PASSer (modelo ``ensemble`` por defecto) y cachea el
   JSON en ``data/sigma/structures/passer/<acc>.json``;
3. empareja cada pocket PASSer/fpocket con los pockets P2Rank por Jaccard de
   residuos;
4. escribe un prior por pocket P2Rank y un resumen por estructura.

Un prior alto **no confirma alostería**: PASSer puntúa propensión de bolsillo y
su top-1 puede coincidir con el sitio catalítico. Por eso se marca
``passer_overlaps_catalytic`` y se calcula aparte el mejor pocket *distinto* del
catalítico.

Salidas:
    data/sigma/structures/passer/<acc>.json
    data/sigma/structures/passer_pockets.tsv
    data/sigma/structures/pocket_allosteric_prior.tsv
    data/sigma/structures/passer_structure_summary.tsv
    data/sigma/structures/passer_summary.json
    data/sigma/structures/passer_report.md

Uso:
    python scripts/sigma/118_pocket_allosteric_passer.py
    python scripts/sigma/118_pocket_allosteric_passer.py --limit 5
    python scripts/sigma/118_pocket_allosteric_passer.py --selftest
"""
from __future__ import annotations

import argparse
import csv
import json
import re
import sys
import time
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from datetime import date
from pathlib import Path
from typing import Any, Iterable

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from webapp.allosteric_adapter import (  # noqa: E402
    ALLOPRED_URL, ALLOSITE_URL, PASSER_API, check_availability)

VERSION = "1.0.0"
NOT_AVAILABLE = "not_available"

PASSER_COLS = ["accession", "rank", "prob", "n_residues", "residues"]
PRIOR_COLS = [
    "accession", "tier", "genome", "protein_id", "pocket_rank", "score",
    "local_class", "pocket_type", "catalytic_overlap", "passer_rank",
    "passer_prob", "passer_jaccard", "passer_shared",
    "passer_overlaps_catalytic", "passer_distinct_from_catalytic",
    "allosteric_prior", "passer_status",
]
STRUCT_COLS = [
    "accession", "tier", "genome", "protein_id", "n_catalytic_pockets",
    "n_passer_pockets", "top_passer_rank", "top_passer_prob",
    "top_overlaps_catalytic", "top_p2rank_rank", "top_jaccard",
    "best_distinct_prob", "best_distinct_rank",
    "best_distinct_p2rank_rank", "best_distinct_jaccard", "passer_status",
]

_CHAIN_BLOCK = re.compile(
    r"chain\s+([A-Za-z0-9]+)\s+and\s+resid\s+([0-9\s]+)", re.I)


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
    """``A_11 A_20`` → ``{("A", 11), ("A", 20)}``."""
    out: set[tuple[str, int]] = set()
    for token in _cell(text).replace(",", " ").split():
        if "_" not in token:
            continue
        chain, _, number = token.partition("_")
        num = _to_int(number)
        if num is not None:
            out.add((chain.strip(), num))
    return out


def parse_prob(value: Any) -> float | None:
    """``"42.84%"`` → ``0.4284``."""
    text = _cell(value).replace("%", "")
    number = _to_float(text)
    if number is None:
        return None
    return round(number / 100.0, 4)


def parse_passer_payload(payload: Any) -> list[dict]:
    """Convierte la respuesta de PASSer en pockets ordenados por rank.

    Cada item: ``{"rank": int, "prob": float|None, "residues": set}``.
    Tolera claves no numéricas y bloques de varias cadenas.
    """
    if not isinstance(payload, dict):
        return []
    out: list[dict] = []
    for key, item in payload.items():
        rank = _to_int(key)
        if rank is None or not isinstance(item, dict):
            continue
        residues: set[tuple[str, int]] = set()
        for chain, numbers in _CHAIN_BLOCK.findall(
                _cell(item.get("residues"))):
            for token in numbers.split():
                num = _to_int(token)
                if num is not None:
                    residues.add((chain, num))
        out.append({"rank": rank, "prob": parse_prob(item.get("prob")),
                    "residues": residues})
    return sorted(out, key=lambda row: row["rank"])


def jaccard(a: set, b: set) -> float:
    if not a or not b:
        return 0.0
    return len(a & b) / len(a | b)


def best_match(p2_residues: set, passer_pockets: list[dict]) -> dict | None:
    """Pocket PASSer con mayor Jaccard frente a un pocket P2Rank."""
    best = None
    best_score = -1.0
    for pocket in passer_pockets:
        score = jaccard(p2_residues, pocket["residues"])
        if score > best_score:
            best, best_score = pocket, score
    if best is None:
        return None
    return {**best, "jaccard": round(best_score, 4),
            "shared": sorted(p2_residues & best["residues"])}


def prob_tier(prob: float | None) -> str:
    if prob is None:
        return "none"
    if prob >= 0.50:
        return "high"
    if prob >= 0.25:
        return "medium"
    if prob > 0:
        return "low"
    return "none"


def catalytic_rows(cross_rows: Iterable[dict]) -> list[dict]:
    """Filas del cruce 117 con al menos un residuo catalítico solapado."""
    out = []
    for row in cross_rows:
        acc = _cell(row.get("accession"))
        if not acc or "_" in acc:
            continue
        if (_to_int(row.get("catalytic_overlap")) or 0) > 0:
            out.append(row)
    return out


def catalytic_universe(cross_rows: Iterable[dict]) -> dict[str, set]:
    """Accesión → unión de sus residuos catalíticos solapados (``cadena_número``)."""
    universe: dict[str, set] = defaultdict(set)
    for row in cross_rows:
        acc = _cell(row.get("accession"))
        if not acc or "_" in acc:
            continue
        for token in _cell(row.get("catalytic_residues")).split(";"):
            if "_" not in token:
                continue
            chain, _, number = token.partition("_")
            num = _to_int(number)
            if num is not None:
                universe[acc].add((chain, num))
    return dict(universe)


def pocket_prior(p2_rows: list[dict], passer_pockets: list[dict],
                 universe: set, status: str,
                 min_jaccard: float = 0.30) -> list[dict]:
    """Una fila por pocket P2Rank con su mejor match PASSer (puro)."""
    out = []
    for row in p2_rows:
        p2_residues = parse_p2_residues(row.get("residues"))
        match = best_match(p2_residues, passer_pockets) if passer_pockets else None
        matched = bool(match and match["jaccard"] >= min_jaccard)
        overlaps = bool(match and (match["residues"] & universe))
        if status != "ok":
            prior = "no_prediction"
        elif not matched:
            prior = "none"
        else:
            prior = prob_tier(match["prob"])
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
            "passer_rank": (match["rank"] if matched else ""),
            "passer_prob": (f"{match['prob']:.4f}"
                            if matched and match["prob"] is not None else ""),
            "passer_jaccard": f"{match['jaccard']:.4f}" if match else "",
            "passer_shared": (f"{len(match['shared'])}" if match else ""),
            "passer_overlaps_catalytic": overlaps,
            "passer_distinct_from_catalytic": (not overlaps
                                               if matched else ""),
            "allosteric_prior": prior,
            "passer_status": status,
        })
    return out


def structure_summary(p2_rows: list[dict], passer_pockets: list[dict],
                      universe: set, status: str,
                      min_jaccard: float = 0.30,
                      n_catalytic: int | None = None) -> dict:
    """Resumen por estructura: top PASSer y mejor pocket distinto del catalítico."""
    catalytic_count = (n_catalytic if n_catalytic is not None
                       else sum(1 for r in p2_rows
                                if (_to_int(r.get("catalytic_overlap")) or 0) > 0))
    base = {
        "accession": _cell(p2_rows[0].get("accession")) if p2_rows else "",
        "tier": _cell(p2_rows[0].get("tier")) if p2_rows else "",
        "genome": _cell(p2_rows[0].get("genome")) if p2_rows else "",
        "protein_id": _cell(p2_rows[0].get("protein_id")) if p2_rows else "",
        "n_catalytic_pockets": catalytic_count,
        "n_passer_pockets": len(passer_pockets),
        "top_passer_rank": "", "top_passer_prob": "",
        "top_overlaps_catalytic": "", "top_p2rank_rank": "",
        "top_jaccard": "",
        "best_distinct_prob": "", "best_distinct_rank": "",
        "best_distinct_p2rank_rank": "", "best_distinct_jaccard": "",
        "passer_status": status,
    }
    if not passer_pockets or status != "ok":
        return base
    top = max(passer_pockets,
              key=lambda p: (p["prob"] if p["prob"] is not None else -1,
                             -p["rank"]))
    top_match = _best_p2rank(top["residues"], p2_rows)
    base.update({
        "top_passer_rank": top["rank"],
        "top_passer_prob": (f"{top['prob']:.4f}"
                            if top["prob"] is not None else ""),
        "top_overlaps_catalytic": bool(top["residues"] & universe),
        "top_p2rank_rank": (top_match["rank"]
                            if top_match and top_match["jaccard"] >= min_jaccard
                            else ""),
        "top_jaccard": f"{top_match['jaccard']:.4f}" if top_match else "",
    })
    distinct = [p for p in passer_pockets if not (p["residues"] & universe)]
    if distinct:
        best = max(distinct,
                   key=lambda p: (p["prob"] if p["prob"] is not None else -1,
                                  -p["rank"]))
        best_match_p2 = _best_p2rank(best["residues"], p2_rows)
        base.update({
            "best_distinct_prob": (f"{best['prob']:.4f}"
                                   if best["prob"] is not None else ""),
            "best_distinct_rank": best["rank"],
            "best_distinct_p2rank_rank": (
                best_match_p2["rank"]
                if best_match_p2 and best_match_p2["jaccard"] >= min_jaccard
                else ""),
            "best_distinct_jaccard": (f"{best_match_p2['jaccard']:.4f}"
                                      if best_match_p2 else ""),
        })
    return base


def _best_p2rank(passer_residues: set, p2_rows: list[dict]) -> dict | None:
    best = None
    best_score = -1.0
    for row in p2_rows:
        score = jaccard(passer_residues, parse_p2_residues(row.get("residues")))
        if score > best_score:
            best, best_score = row, score
    if best is None:
        return None
    return {"rank": _cell(best.get("pocket_rank")),
            "jaccard": round(best_score, 4)}


def fetch_passer(pdb: Path, model: str = "ensemble", timeout: int = 180,
                 retries: int = 2) -> dict:
    """POST a PASSer con el PDB local. Devuelve ``{status, payload, error}``."""
    import requests

    for attempt in range(retries + 1):
        try:
            with open(pdb, "rb") as handle:
                response = requests.post(
                    PASSER_API,
                    files={"pdbFile": (pdb.name, handle, "chemical/x-pdb")},
                    data={"model": model, "top": "all"},
                    timeout=timeout)
            if response.status_code == 200:
                try:
                    return {"status": "ok", "payload": response.json(),
                            "error": ""}
                except ValueError:
                    return {"status": "error", "payload": None,
                            "error": f"JSON inválido: {response.text[:120]}"}
            if response.status_code in (429, 500, 502, 503, 504) \
                    and attempt < retries:
                time.sleep(2 * (attempt + 1))
                continue
            return {"status": "error", "payload": None,
                    "error": f"HTTP {response.status_code}: "
                             f"{response.text[:160]}"}
        except Exception as exc:  # noqa: BLE001 - red/servicio
            if attempt < retries:
                time.sleep(2 * (attempt + 1))
                continue
            return {"status": "error", "payload": None,
                    "error": f"{type(exc).__name__}: {exc}"}
    return {"status": "error", "payload": None, "error": "sin respuesta"}


def collect(accessions: list[str], pdb_dir: Path, cache_dir: Path,
            model: str, jobs: int, refresh: bool,
            fetcher=None) -> dict[str, dict]:
    """Descarga (o lee de caché) el JSON de PASSer por accesión."""
    cache_dir.mkdir(parents=True, exist_ok=True)
    results: dict[str, dict] = {}
    pending: list[tuple[str, Path]] = []
    for acc in accessions:
        cache = cache_dir / f"{acc}.json"
        if cache.is_file() and not refresh:
            try:
                results[acc] = {"status": "ok",
                                "payload": json.loads(cache.read_text()),
                                "error": ""}
                continue
            except Exception:  # noqa: BLE001 - caché corrupta
                pass
        pending.append((acc, pdb_dir / f"{acc}.pdb"))

    def work(item: tuple[str, Path]) -> tuple[str, dict]:
        acc, pdb = item
        if not pdb.is_file():
            return acc, {"status": "error", "payload": None,
                         "error": "sin PDB local"}
        if fetcher is not None:
            return acc, fetcher(pdb)
        return acc, fetch_passer(pdb, model=model)

    if pending:
        with ThreadPoolExecutor(max_workers=max(1, int(jobs))) as pool:
            for index, (acc, result) in enumerate(pool.map(work, pending), 1):
                results[acc] = result
                if result["status"] == "ok":
                    (cache_dir / f"{acc}.json").write_text(
                        json.dumps(result["payload"], ensure_ascii=False),
                        encoding="utf-8")
                if index % 10 == 0 or index == len(pending):
                    print(f"  PASSer {index}/{len(pending)}", flush=True)
    return results


def build_outputs(cross_rows: list[dict], payloads: dict[str, dict],
                  min_jaccard: float = 0.30) -> tuple[list, list, list, dict]:
    """Construye (passer_rows, prior_rows, struct_rows, resumen)."""
    catalytic = catalytic_rows(cross_rows)
    universe = catalytic_universe(cross_rows)
    catalytic_accs = {_cell(r.get("accession")) for r in catalytic}
    by_acc: dict[str, list[dict]] = defaultdict(list)
    for row in cross_rows:
        acc = _cell(row.get("accession"))
        if acc and "_" not in acc and acc in catalytic_accs:
            by_acc[acc].append(row)
    catalytic_by_acc: dict[str, int] = defaultdict(int)
    for row in catalytic:
        catalytic_by_acc[_cell(row.get("accession"))] += 1

    passer_rows: list[dict] = []
    prior_rows: list[dict] = []
    struct_rows: list[dict] = []
    for acc in sorted(by_acc):
        result = payloads.get(acc) or {"status": "error", "payload": None,
                                       "error": "no consultado"}
        status = "ok" if result.get("status") == "ok" else "error"
        pockets = parse_passer_payload(result.get("payload"))
        for pocket in pockets:
            passer_rows.append({
                "accession": acc, "rank": pocket["rank"],
                "prob": (f"{pocket['prob']:.4f}"
                         if pocket["prob"] is not None else ""),
                "n_residues": len(pocket["residues"]),
                "residues": ";".join(f"{c}_{n}" for c, n in
                                     sorted(pocket["residues"])),
            })
        prior_rows += pocket_prior(by_acc[acc], pockets, universe.get(acc, set()),
                                   status, min_jaccard)
        struct_rows.append(structure_summary(
            by_acc[acc], pockets, universe.get(acc, set()), status,
            min_jaccard, catalytic_by_acc.get(acc, 0)))

    summary = _summarize(struct_rows, prior_rows, passer_rows, payloads)
    return passer_rows, prior_rows, struct_rows, summary


def _summarize(struct_rows: list[dict], prior_rows: list[dict],
               passer_rows: list[dict], payloads: dict[str, dict]) -> dict:
    by_prior = defaultdict(int)
    for row in prior_rows:
        by_prior[row["allosteric_prior"]] += 1
    ok = [r for r in struct_rows if r["passer_status"] == "ok"]
    distinct_50 = []
    for row in ok:
        prob = _to_float(row.get("best_distinct_prob"))
        if prob is not None and prob >= 0.5:
            distinct_50.append(row["accession"])
    return {
        "version": VERSION,
        "tool": "PASSer (https://passer.smu.edu)",
        "date": date.today().isoformat(),
        "n_structures": len(struct_rows),
        "n_structures_ok": len(ok),
        "n_structures_error": len(struct_rows) - len(ok),
        "n_passer_pockets": len(passer_rows),
        "n_p2rank_pockets": len(prior_rows),
        "n_prior_by_tier": dict(sorted(by_prior.items())),
        "n_prior_high": by_prior.get("high", 0),
        "n_prior_high_distinct": sum(
            1 for r in prior_rows
            if r["allosteric_prior"] == "high"
            and r["passer_distinct_from_catalytic"] is True),
        "structures_top_overlaps_catalytic": sum(
            1 for r in ok if r["top_overlaps_catalytic"] is True),
        "structures_with_distinct_prob_ge_0_5": len(distinct_50),
        "examples_distinct_ge_0_5": distinct_50[:10],
        "errors": {acc: (res.get("error") or "")[:120]
                   for acc, res in payloads.items()
                   if res.get("status") != "ok"},
        "limit": ("PASSer puntúa propensión de bolsillo, no alostería "
                  "demostrada; el top-1 puede ser el sitio catalítico."),
    }


def _write(path: Path, rows: list[dict], cols: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        handle.write("\t".join(cols) + "\n")
        for row in rows:
            handle.write("\t".join(
                str(row.get(col, "")).replace("\t", " ").replace("\n", " ")
                for col in cols) + "\n")


def write_report(path: Path, summary: dict, struct_rows: list[dict],
                 services: dict) -> None:
    lines = [
        "# Prior alostérico por pocket (PASSer)",
        "",
        f"Versión {summary['version']} · {summary['date']} · "
        f"{summary['tool']}",
        "",
        "> PASSer puntúa la propensión de un bolsillo a ser alostérico. No es "
        "una demostración de alostería y su top-1 puede coincidir con el sitio "
        "catalítico. El cruce con P2Rank es geométrico (Jaccard de residuos).",
        "",
        "## Estado de AlloSite y AlloPred",
        "",
        "| servicio | estado | HTTP | detalle |",
        "|---|---|---:|---|",
    ]
    for name, status in services.items():
        item = status.as_dict() if hasattr(status, "as_dict") else status
        lines.append(
            f"| {item.get('service', name)} | `{item.get('status', '')}` | "
            f"{item.get('http_code', '')} | {item.get('detail', '')} |")
    lines += [
        "",
        f"AlloPred: {ALLOPRED_URL} · AlloSite: {ALLOSITE_URL}",
        "",
        "AlloPred web no es operativa (404); su código local se portó y se "
        "ejecutó aparte con 119. AlloSite solo ofrece formulario web sin API "
        "pública, así que no se le enviaron estructuras. La predicción web de "
        "este informe es PASSer, que documenta API.",
        "",
        "## Cobertura",
        "",
        "| métrica | valor |",
        "|---|---:|",
        f"| Estructuras con pocket catalítico | {summary['n_structures']} |",
        f"| PASSer OK | {summary['n_structures_ok']} |",
        f"| Errores | {summary['n_structures_error']} |",
        f"| Pockets PASSer | {summary['n_passer_pockets']} |",
        f"| Pockets P2Rank evaluados | {summary['n_p2rank_pockets']} |",
        "",
        "## Prior por pocket P2Rank",
        "",
        "| prior | pockets |",
        "|---|---:|",
    ]
    for tier in ("high", "medium", "low", "none", "no_prediction"):
        lines.append(f"| `{tier}` | "
                     f"{summary['n_prior_by_tier'].get(tier, 0)} |")
    lines += [
        "",
        f"- `high` distintos del pocket catalítico: "
        f"**{summary['n_prior_high_distinct']}**.",
        f"- Estructuras cuyo top PASSer solapa residuos catalíticos: "
        f"**{summary['structures_top_overlaps_catalytic']}** de "
        f"{summary['n_structures_ok']}.",
        f"- Estructuras con un pocket distinto del catalítico y prob ≥ 0,50: "
        f"**{summary['structures_with_distinct_prob_ge_0_5']}**.",
        "",
        "## Estructuras con mejor pocket distinto del catalítico",
        "",
        "| accesión | top prob | top solapa cat. | mejor distinto | rank P2Rank | "
        "Jaccard |",
        "|---|---:|---|---:|---:|---:|",
    ]
    ranked = sorted(
        [r for r in struct_rows if r["passer_status"] == "ok"],
        key=lambda r: -(_to_float(r.get("best_distinct_prob")) or -1))[:15]
    for row in ranked:
        lines.append(
            f"| {row['accession']} | {row.get('top_passer_prob') or '—'} | "
            f"{row.get('top_overlaps_catalytic')} | "
            f"{row.get('best_distinct_prob') or '—'} | "
            f"{row.get('best_distinct_p2rank_rank') or '—'} | "
            f"{row.get('best_distinct_jaccard') or '—'} |")
    lines += [
        "",
        "## Límites",
        "",
        "1. PASSer usa fpocket; los pockets no son idénticos a los de P2Rank. "
        "El emparejamiento es Jaccard ≥ 0,30 y puede fallar en cavidades "
        "fronterizas.",
        "2. Un `high` no confirma alostería ni acoplamiento; es un prior para "
        "priorizar revisión.",
        "3. Que el top-1 solape el sitio catalítico es un resultado esperado y "
        "documentado en la literatura: no toda predicción alostérica es un "
        "sitio distinto del activo.",
        "4. Solo se predijo sobre estructuras con pocket catalítico (117), no "
        "sobre las 2.187 estructuras.",
        "",
    ]
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def selftest() -> str:
    payload = {
        "1": {"prob": "89.65%",
              "residues": "chain A and resid 333 329 303 346 290"},
        "2": {"prob": "20.22%",
              "residues": "chain A and resid 270 321 352 269 250"},
    }
    pockets = parse_passer_payload(payload)
    assert len(pockets) == 2
    assert pockets[0]["rank"] == 1
    assert abs(pockets[0]["prob"] - 0.8965) < 1e-9
    assert pockets[0]["residues"] == {("A", 333), ("A", 329), ("A", 303),
                                      ("A", 346), ("A", 290)}
    assert parse_passer_payload({}) == []
    assert parse_prob("0%") == 0.0
    assert parse_prob("100%") == 1.0
    assert prob_tier(0.6) == "high"
    assert prob_tier(0.3) == "medium"
    assert prob_tier(0.01) == "low"
    assert prob_tier(None) == "none"
    assert parse_p2_residues("A_1 A_2") == {("A", 1), ("A", 2)}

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
    payloads = {"P1": {"status": "ok", "payload": payload, "error": ""}}
    passer, prior, structs, summary = build_outputs(cross, payloads)
    assert len(passer) == 2
    assert len(prior) == 2
    # pocket 1 no solapa ningún residuo de PASSer; pocket 2 tampoco
    assert all(row["allosteric_prior"] == "none" for row in prior)
    assert structs[0]["top_overlaps_catalytic"] is False
    assert summary["n_structures"] == 1

    # Match real: PASSer pocket1 con residuos 1,2,3
    payload2 = {"1": {"prob": "90%", "residues": "chain A and resid 1 2 3"}}
    _, prior2, structs2, _ = build_outputs(
        cross, {"P1": {"status": "ok", "payload": payload2, "error": ""}})
    p1 = [r for r in prior2 if r["pocket_rank"] == "1"][0]
    assert p1["passer_jaccard"] == "1.0000"
    assert p1["allosteric_prior"] == "high"
    assert p1["passer_overlaps_catalytic"] is True
    assert p1["passer_distinct_from_catalytic"] is False
    assert structs2[0]["top_overlaps_catalytic"] is True
    assert structs2[0]["best_distinct_prob"] == ""

    # Sin predicción no se inventa prior
    _, prior3, structs3, summary3 = build_outputs(
        cross, {"P1": {"status": "error", "payload": None, "error": "boom"}})
    assert all(r["allosteric_prior"] == "no_prediction" for r in prior3)
    assert summary3["n_structures_error"] == 1
    return "pocket allosteric PASSer OK"


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--cross", type=Path,
                    default=ROOT / "data" / "sigma" / "structures"
                    / "pocket_catalytic_cross.tsv")
    ap.add_argument("--pdb-dir", type=Path,
                    default=ROOT / "data" / "sigma" / "structures" / "pdb")
    ap.add_argument("--cache", type=Path,
                    default=ROOT / "data" / "sigma" / "structures" / "passer")
    ap.add_argument("--out", type=Path,
                    default=ROOT / "data" / "sigma" / "structures")
    ap.add_argument("--model", default="ensemble",
                    choices=("ensemble", "automl", "rank"))
    ap.add_argument("--jobs", type=int, default=3)
    ap.add_argument("--min-jaccard", type=float, default=0.30)
    ap.add_argument("--limit", type=int, default=0,
                    help="solo las primeras N estructuras (prueba)")
    ap.add_argument("--refresh", action="store_true")
    ap.add_argument("--selftest", action="store_true")
    args = ap.parse_args(argv)
    if args.selftest:
        print(selftest())
        return 0

    with args.cross.open(encoding="utf-8", errors="replace", newline="") as fh:
        cross_rows = list(csv.DictReader(fh, delimiter="\t"))
    structures = sorted({_cell(r.get("accession"))
                         for r in catalytic_rows(cross_rows)})
    if args.limit and args.limit > 0:
        structures = structures[:args.limit]
    print(f"estructuras con pocket catalítico: {len(structures)}")
    wanted = set(structures)
    subset = [row for row in cross_rows
              if _cell(row.get("accession")) in wanted]
    payloads = collect(structures, args.pdb_dir, args.cache, args.model,
                       args.jobs, args.refresh)
    passer_rows, prior_rows, struct_rows, summary = build_outputs(
        subset, payloads, args.min_jaccard)
    _write(args.out / "passer_pockets.tsv", passer_rows, PASSER_COLS)
    _write(args.out / "pocket_allosteric_prior.tsv", prior_rows, PRIOR_COLS)
    _write(args.out / "passer_structure_summary.tsv", struct_rows, STRUCT_COLS)
    try:
        services = check_availability(timeout=10)
    except Exception as exc:  # noqa: BLE001 - no bloquear el resultado
        services = {"error": {"status": "unknown", "detail": str(exc)}}
    summary["services"] = {k: (v.as_dict() if hasattr(v, "as_dict") else v)
                           for k, v in services.items()}
    (args.out / "passer_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8")
    write_report(args.out / "passer_report.md", summary, struct_rows, services)
    print(f"PASSer OK: {summary['n_structures_ok']}/{summary['n_structures']} · "
          f"pockets PASSer: {summary['n_passer_pockets']} · "
          f"prior high: {summary['n_prior_high']} "
          f"(distintos: {summary['n_prior_high_distinct']})")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
