#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Cruza pockets P2Rank con residuos catalíticos de EnzyMM/M-CSA.

Una fila por pocket. ``catalytic_overlap`` es la intersección (cadena, número)
entre los residuos del pocket y los ``matched_residues`` de EnzyMM. El tipo se
asigna con ``webapp/pocket_type_rules.classify_pocket``. Un solapamiento es una
hipótesis de sitio catalítico: no confirma reacción, sustrato ni función.

Entradas:
    data/sigma/structures/pocket_candidates_enriched.tsv
    data/sigma/structures/pocket_enzymm/enzymm.tsv

Salidas:
    data/sigma/structures/pocket_catalytic_cross.tsv
    data/sigma/structures/pocket_catalytic_candidates.tsv
    data/sigma/structures/pocket_catalytic_cross_summary.json
    data/sigma/structures/pocket_catalytic_cross_report.md

Uso:
    python scripts/sigma/117_pocket_catalytic_cross.py
    python scripts/sigma/117_pocket_catalytic_cross.py --selftest
"""
from __future__ import annotations

import argparse
import csv
import json
import sys
from collections import defaultdict
from pathlib import Path
from typing import Any, Iterable

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from webapp.pocket_type_rules import classify_pocket  # noqa: E402

VERSION = "1.0.0"
NOT_AVAILABLE = "not_available"
COLS = [
    "accession", "tier", "genome", "protein_id", "pocket_rank", "score",
    "local_class", "ligand", "n_pocket_residues", "residues",
    "catalytic_overlap", "overlap_frac", "catalytic_residues",
    "catalytic_ecs", "catalytic_templates", "best_rmsd", "best_log_evalue",
    "predicted_correct", "pocket_type", "compatible_types",
    "evidence_strength", "type_confidence", "enzymm_status", "reason", "notes",
]
NOTE = "solapamiento con residuos catalíticos de plantilla M-CSA; no confirma función"


def _cell(value: Any) -> str:
    return "" if value is None else str(value).strip()


def parse_pocket_residues(text: Any) -> set[tuple[str, int]]:
    """``A_107 A_108`` → ``{("A", 107), ("A", 108)}``.

    Tokens sin ``_`` o con número no entero se ignoran (incluye la fila
    malformada ``A_250 A_253 ...`` que aparece como accesión en el TSV).
    """
    out: set[tuple[str, int]] = set()
    for token in _cell(text).replace(",", " ").split():
        if "_" not in token:
            continue
        chain, _, number = token.partition("_")
        try:
            num = int(number)
        except (TypeError, ValueError):
            continue
        out.add((chain.strip(), num))
    return out


def parse_matched_residues(text: Any) -> set[tuple[str, int]]:
    """``HIS_A_422,ASP_A_117`` → ``{("A", 422), ("A", 117)}``.

    El prefijo (nombre de residuo) se ignora para comparar con P2Rank, que solo
    emite ``cadena_número``.
    """
    out: set[tuple[str, int]] = set()
    for token in _cell(text).replace(";", ",").split(","):
        token = token.strip()
        if not token or "_" not in token:
            continue
        parts = token.split("_")
        try:
            num = int(parts[-1])
        except (TypeError, ValueError):
            continue
        chain = parts[-2] if len(parts) >= 2 else ""
        out.add((chain, num))
    return out


def _to_float(value: Any) -> float | None:
    try:
        return float(str(value).strip())
    except (TypeError, ValueError):
        return None


def _is_true(value: Any) -> bool:
    return _cell(value).lower() in ("true", "1", "yes")


def parse_enzymm_tsv(path: Path) -> tuple[dict[str, list[dict]], list[str]]:
    """Lee el TSV de EnzyMM y agrupa hits por ``query_id``.

    Ignora líneas ``#`` (comando/versión). Devuelve ``(índice, accesiones)``.
    """
    if not path.exists():
        return {}, []
    with path.open(encoding="utf-8", errors="replace") as fh:
        lines = [line for line in fh if not line.startswith("#")]
    index: dict[str, list[dict]] = defaultdict(list)
    if not lines:
        return {}, []
    for row in csv.DictReader(lines, delimiter="\t"):
        query_id = _cell(row.get("query_id"))
        if not query_id:
            continue
        residues = parse_matched_residues(row.get("matched_residues"))
        index[query_id].append({
            "residues": residues,
            "template": _cell(row.get("template_pdb_id")),
            "mcsa_id": _cell(row.get("template_mcsa_id")),
            "ec": _cell(row.get("template_ec")),
            "rmsd": _to_float(row.get("rmsd")),
            "log_evalue": _to_float(row.get("log_evalue")),
            "predicted_correct": _is_true(row.get("predicted_correct")),
        })
    return dict(index), sorted(index)


def scanned_accessions(list_path: Path) -> set[str]:
    """Accesiones presentes en el ``query_pdbs.list`` del barrido EnzyMM."""
    if not list_path.exists():
        return set()
    out: set[str] = set()
    for line in list_path.read_text(encoding="utf-8", errors="replace").splitlines():
        line = line.strip()
        if line:
            out.add(Path(line).stem)
    return out


def overlap_strength(overlap: int, predicted_correct: bool) -> str:
    """Heurística de fuerza del solapamiento (no calibrada).

    - ``strong``: ≥3 residuos y la plantilla predice correcto;
    - ``medium``: ≥2 residuos, o ≥3 sin ``predicted_correct``;
    - ``weak``: 1 residuo;
    - ``none``: sin solapamiento.
    """
    if overlap <= 0:
        return "none"
    if overlap >= 3 and predicted_correct:
        return "strong"
    if overlap >= 2:
        return "medium"
    return "weak"


def cross_pocket(row: dict[str, str], hits: list[dict] | None) -> dict[str, Any]:
    """Cruza un pocket con los hits EnzyMM de su accesión.

    ``hits is None`` significa que la accesión no está en el barrido; una lista
    vacía significa que se barrió y no hubo plantilla.
    """
    pocket = parse_pocket_residues(row.get("residues"))
    base = {
        "accession": _cell(row.get("accession")),
        "tier": _cell(row.get("tier")),
        "genome": _cell(row.get("genome")),
        "protein_id": _cell(row.get("protein_id")),
        "pocket_rank": _cell(row.get("pocket_rank")),
        "score": _cell(row.get("score")),
        "local_class": _cell(row.get("local_class")) or NOT_AVAILABLE,
        "ligand": _cell(row.get("ligand")) or NOT_AVAILABLE,
        "n_pocket_residues": len(pocket),
        "residues": _cell(row.get("residues")),
        "notes": NOTE,
    }
    if hits is None:
        base.update({
            "catalytic_overlap": 0, "overlap_frac": "", "catalytic_residues": "",
            "catalytic_ecs": "", "catalytic_templates": "", "best_rmsd": "",
            "best_log_evalue": "", "predicted_correct": "",
            "pocket_type": "unknown", "compatible_types": "unknown",
            "evidence_strength": "none", "type_confidence": "low",
            "enzymm_status": "no_scan",
            "reason": "accesión sin barrido EnzyMM en este corte",
        })
        return base
    if not hits:
        base.update({
            "catalytic_overlap": 0, "overlap_frac": "", "catalytic_residues": "",
            "catalytic_ecs": "", "catalytic_templates": "", "best_rmsd": "",
            "best_log_evalue": "", "predicted_correct": "",
            "pocket_type": "unknown", "compatible_types": "unknown",
            "evidence_strength": "none", "type_confidence": "low",
            "enzymm_status": "no_hits",
            "reason": "EnzyMM barrió la estructura sin plantilla M-CSA",
        })
        return base

    union: set[tuple[str, int]] = set()
    for hit in hits:
        union |= hit["residues"]
    shared = pocket & union
    # Atribución de EC/plantilla por hit que toca el pocket.
    touching = []
    for hit in hits:
        n = len(pocket & hit["residues"])
        if n:
            touching.append((n, hit))
    touching.sort(key=lambda x: (-x[0], x[1]["rmsd"] if x[1]["rmsd"] is not None else 1e9))
    best = touching[0][1] if touching else None
    ecs = sorted({e.strip() for _, h in touching if h["ec"]
                  for e in h["ec"].replace(",", ";").split(";") if e.strip()})
    templates = sorted({h["template"] for _, h in touching if h["template"]})
    typed = classify_pocket(
        catalytic_overlap=len(shared),
        p2rank_score=_to_float(row.get("score")),
    )
    frac = (len(shared) / len(pocket)) if pocket else 0.0
    base.update({
        "catalytic_overlap": len(shared),
        "overlap_frac": f"{frac:.3f}",
        "catalytic_residues": ";".join(f"{c}_{n}" for c, n in sorted(shared)),
        "catalytic_ecs": ";".join(ecs),
        "catalytic_templates": ";".join(templates),
        "best_rmsd": "" if not best or best["rmsd"] is None else f"{best['rmsd']:.5f}",
        "best_log_evalue": ("" if not best or best["log_evalue"] is None
                            else f"{best['log_evalue']:.4f}"),
        "predicted_correct": (bool(best and best["predicted_correct"]) if best else ""),
        "pocket_type": typed["pocket_type"],
        "compatible_types": ";".join(typed["compatible_types"]),
        "evidence_strength": overlap_strength(len(shared), bool(best and best["predicted_correct"])),
        "type_confidence": typed["confidence"],
        "enzymm_status": "hits",
        "reason": (typed["reason"] if shared else
                   "EnzyMM encontró plantilla M-CSA, pero ningún residuo "
                   "catalítico cae en el pocket"),
    })
    return base


def build(pockets: Iterable[dict[str, str]], index: dict[str, list[dict]]) -> list[dict]:
    rows = []
    for row in pockets:
        acc = _cell(row.get("accession"))
        if not acc or "_" in acc:
            # Fila malformada del TSV (accesión = lista de residuos): se omite
            # del cruce y se contabiliza aparte.
            continue
        rows.append(cross_pocket(row, index.get(acc)))
    return rows


def summarize(rows: list[dict], n_pockets_input: int,
              n_scanned: int = 0) -> dict:
    by_type = defaultdict(int)
    by_strength = defaultdict(int)
    by_status = defaultdict(int)
    for r in rows:
        by_type[r["pocket_type"]] += 1
        by_strength[r["evidence_strength"]] += 1
        by_status[r["enzymm_status"]] += 1
    catalytic = [r for r in rows if r["catalytic_overlap"]]
    ligand = [r for r in rows if r["ligand"] not in ("", NOT_AVAILABLE)]
    return {
        "version": VERSION,
        "units": "pocket",
        "pockets_input": n_pockets_input,
        "pockets_crossed": len(rows),
        "pockets_skipped_malformed": n_pockets_input - len(rows),
        "n_structures": len({r["accession"] for r in rows}),
        "n_structures_scanned": n_scanned,
        "n_structures_with_hits": len({r["accession"] for r in rows
                                       if r["enzymm_status"] == "hits"}),
        "pockets_catalytic": len(catalytic),
        "pockets_catalytic_pct": round(100 * len(catalytic) / len(rows), 2) if rows else 0.0,
        "pockets_unknown": by_type.get("unknown", 0),
        "by_type": dict(sorted(by_type.items())),
        "catalytic_by_tier": dict(sorted(
            {t: sum(1 for r in catalytic if r["tier"] == t)
             for t in {r["tier"] for r in catalytic}}.items())),
        "pockets_ligand": len(ligand),
        "pockets_ligand_catalytic": sum(1 for r in ligand if r["catalytic_overlap"]),
        "by_evidence_strength": dict(sorted(by_strength.items())),
        "by_enzymm_status": dict(sorted(by_status.items())),
        "overlap_stats": {
            "max": max((r["catalytic_overlap"] for r in rows), default=0),
            "mean": round(sum(r["catalytic_overlap"] for r in rows) / len(rows), 3) if rows else 0.0,
        },
        "top_catalytic_ecs": _top_ecs(rows, 10),
        "rule": ("catalytic = solapa ≥1 residuo matched_residues de EnzyMM/M-CSA; "
                 "no confirma función"),
    }


def _top_ecs(rows: list[dict], limit: int) -> list[dict]:
    counts: dict[str, int] = defaultdict(int)
    for r in rows:
        for ec in str(r.get("catalytic_ecs") or "").split(";"):
            if ec:
                counts[ec] += 1
    return [{"ec": ec, "pockets": n}
            for ec, n in sorted(counts.items(), key=lambda x: (-x[1], x[0]))[:limit]]


def _write(path: Path, rows: list[dict], cols: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        fh.write("\t".join(cols) + "\n")
        for row in rows:
            fh.write("\t".join(str(row.get(c, "")).replace("\t", " ")
                               .replace("\n", " ") for c in cols) + "\n")


def write_report(path: Path, summary: dict, rows: list[dict]) -> None:
    top = sorted([r for r in rows if r["catalytic_overlap"]],
                 key=lambda r: (-int(r["catalytic_overlap"]), r["accession"]))[:15]
    lines = [
        "# Cruce pocket × residuos catalíticos (EnzyMM/M-CSA)",
        "",
        f"Versión {summary['version']} · unidad: pocket · regla: "
        "solapamiento de al menos un residuo con `matched_residues`.",
        "",
        "> Un solapamiento es **hipótesis de sitio catalítico**: la plantilla "
        "M-CSA indica arreglo geométrico de residuos catalíticos, no reacción, "
        "sustrato ni función confirmada.",
        "",
        "## Cobertura",
        "",
        "| métrica | valor |",
        "|---|---:|",
        f"| Pockets de entrada | {summary['pockets_input']} |",
        f"| Pockets cruzados | {summary['pockets_crossed']} |",
        f"| Filas malformadas omitidas | {summary['pockets_skipped_malformed']} |",
        f"| Estructuras | {summary['n_structures']} |",
        f"| Estructuras barridas por EnzyMM | {summary['n_structures_scanned']} |",
        f"| Estructuras con hits EnzyMM | {summary['n_structures_with_hits']} |",
        "",
        "## Resultado",
        "",
        "| clase | pockets |",
        "|---|---:|",
        f"| `catalytic` (solapa M-CSA) | {summary['pockets_catalytic']} "
        f"({summary['pockets_catalytic_pct']}%) |",
        f"| `unknown` (sin solapamiento) | {summary['pockets_unknown']} |",
        "",
        "### Lectura rápida",
        "",
        "- `catalytic` = el pocket contiene al menos un residuo que EnzyMM alineó "
        "con un residuo catalítico de una plantilla M-CSA.",
        "- `strong` = ≥3 residuos solapados y la plantilla marcada como "
        "`predicted_correct`; `medium` = ≥2 residuos; `weak` = 1 residuo.",
        f"- De los {summary['pockets_ligand']} pockets con ligando (a nivel de "
        f"proteína), {summary['pockets_ligand_catalytic']} son catalíticos.",
        "",
        "## Pockets catalíticos por tier", "",
        "| tier | pockets catalíticos |", "|---|---:|",
    ]
    for tier, n in summary["catalytic_by_tier"].items():
        lines.append(f"| {tier} | {n} |")
    lines += [
        "",
        "## Fuerza del solapamiento (heurística, no calibrada)",
        "",
        "| fuerza | pockets |",
        "|---|---:|",
    ]
    for strength in ("strong", "medium", "weak", "none"):
        lines.append(f"| {strength} | {summary['by_evidence_strength'].get(strength, 0)} |")
    lines += ["", "## Estado EnzyMM por accesión", "",
              "| estado | pockets |", "|---|---:|"]
    for status, n in summary["by_enzymm_status"].items():
        lines.append(f"| `{status}` | {n} |")
    lines += ["", "## EC más frecuentes en pockets catalíticos", "",
              "| EC | pockets |", "|---|---:|"]
    for item in summary["top_catalytic_ecs"]:
        lines.append(f"| {item['ec']} | {item['pockets']} |")
    lines += ["", "## Top pockets por solapamiento", "",
              "| accesión | pocket | score | solape | frac | EC | fuerza |",
              "|---|---:|---:|---:|---:|---|---|"]
    for r in top:
        lines.append(
            f"| {r['accession']} | {r['pocket_rank']} | {r['score']} | "
            f"{r['catalytic_overlap']} | {r['overlap_frac']} | "
            f"{r['catalytic_ecs'] or '—'} | {r['evidence_strength']} |")
    lines += [
        "",
        "## Límites",
        "",
        "1. El cruce es posicional: mismos números de residuo y cadena que el PDB "
        "usado por EnzyMM y P2Rank. No hay alineamiento.",
        "2. Un residuo catalítico compartido puede ser coincidencia (His/Asp/Cys "
        "abundan). `evidence_strength` ordena la revisión, no la valida.",
        "3. EnzyMM solo cubre familias con plantilla en M-CSA; `no_hits` no "
        "significa que la proteína no sea enzima.",
        "4. `no_scan` queda solo si la accesión no está en el barrido.",
        "5. La capacidad enzimática plena sigue a nivel de proteína (F2 + EC); "
        "este cruce no la replica.",
        "6. Este cruce **no evalúa alostería**: no hay predictor de sitio "
        "alostérico en el pipeline (AlloSite/AlloPred/ALLO solo catalogados). "
        "Un pocket catalítico puede además ser alostérico; esta tabla no lo dice.",
        "",
    ]
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def selftest() -> str:
    assert parse_pocket_residues("A_107 A_108") == {("A", 107), ("A", 108)}
    assert parse_pocket_residues("A_250 A_bad") == {("A", 250)}
    assert parse_matched_residues("HIS_A_422,ASP_A_117") == {("A", 422), ("A", 117)}
    assert parse_matched_residues("") == set()
    # cadena distinta no solapa
    hits = [{"residues": {("B", 107)}, "template": "1abc", "mcsa_id": "1",
             "ec": "1.1.1.1", "rmsd": 0.5, "log_evalue": -3.0,
             "predicted_correct": True}]
    row = {"accession": "P1", "residues": "A_107 A_108", "score": "5.0",
           "pocket_rank": "1", "tier": "A", "genome": "g", "protein_id": "p"}
    assert cross_pocket(row, hits)["catalytic_overlap"] == 0
    hits[0]["residues"] = {("A", 107)}
    got = cross_pocket(row, hits)
    assert got["catalytic_overlap"] == 1
    assert got["pocket_type"] == "catalytic"
    assert got["catalytic_ecs"] == "1.1.1.1"
    assert cross_pocket(row, None)["enzymm_status"] == "no_scan"
    assert cross_pocket(row, [])["enzymm_status"] == "no_hits"
    assert overlap_strength(3, True) == "strong"
    assert overlap_strength(3, False) == "medium"
    assert overlap_strength(1, True) == "weak"
    # fila malformada omitida
    bad = {"accession": "A_250 A_253", "residues": "None"}
    assert build([bad], {}) == []
    return "pocket catalytic cross OK"


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--pockets", type=Path,
                    default=ROOT / "data" / "sigma" / "structures"
                    / "pocket_candidates_enriched.tsv")
    ap.add_argument("--enzymm", type=Path,
                    default=ROOT / "data" / "sigma" / "structures"
                    / "pocket_enzymm" / "enzymm.tsv")
    ap.add_argument("--out", type=Path,
                    default=ROOT / "data" / "sigma" / "structures")
    ap.add_argument("--selftest", action="store_true")
    args = ap.parse_args(argv)
    if args.selftest:
        print(selftest())
        return 0
    with args.pockets.open(encoding="utf-8", errors="replace", newline="") as fh:
        pockets = list(csv.DictReader(fh, delimiter="\t"))
    index, _ = parse_enzymm_tsv(args.enzymm)
    scanned = scanned_accessions(args.enzymm.parent / "query_pdbs.list")
    for acc in scanned:
        index.setdefault(acc, [])
    rows = build(pockets, index)
    _write(args.out / "pocket_catalytic_cross.tsv", rows, COLS)
    candidates = sorted(
        [r for r in rows if r["catalytic_overlap"]],
        key=lambda r: (-int(r["catalytic_overlap"]), r["accession"],
                       int(r["pocket_rank"]) if r["pocket_rank"].isdigit() else 0))
    _write(args.out / "pocket_catalytic_candidates.tsv", candidates, COLS)
    summary = summarize(rows, len(pockets), len(scanned))
    (args.out / "pocket_catalytic_cross_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    write_report(args.out / "pocket_catalytic_cross_report.md", summary, rows)
    print(f"pockets: {summary['pockets_crossed']} · "
          f"catalytic: {summary['pockets_catalytic']} "
          f"({summary['pockets_catalytic_pct']}%) · "
          f"estructuras con hits: {summary['n_structures_with_hits']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
