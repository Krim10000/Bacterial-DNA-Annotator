#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Analiza la validación de LMetalSite: metales vs controles.

Entradas:
    predictions CSV de LMetalSite (ID, *_pred)
    roles.tsv (accession, role = metal | control_no_metal)
    pocket_catalytic_cross.tsv (residuos P2Rank)
    metal_reference.tsv (residuos metálicos curados)

Salidas:
    data/sigma/structures/lmetalsite_validation57_pockets.tsv
    data/sigma/structures/lmetalsite_validation57_summary.json
    data/sigma/structures/lmetalsite_validation57_report.md

Uso:
    python scripts/sigma/127_lmetalsite_validate.py
    python scripts/sigma/127_lmetalsite_validate.py --selftest
"""
from __future__ import annotations

import argparse
import csv
import json
import sys
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[2]
VERSION = "lmetalsite_validation_v1_2026-11-27"
METALS = ("ZN", "CA", "MG", "MN")
COLS = ["accession", "role", "pocket_rank", "n_residues",
        "n_pred_residues", "pred_residues", "has_site", "metals"]


def _cell(value: Any) -> str:
    return "" if value is None else str(value).strip()


def parse_preds(value: Any) -> set[int]:
    """``"0,1,0,1"`` → ``{2, 4}`` (posiciones 1-based)."""
    out = set()
    for index, token in enumerate(_cell(value).split(","), 1):
        if token.strip() in ("1", "1.0", "True", "true"):
            out.add(index)
    return out


def pocket_positions(value: Any) -> set[int]:
    """``A_12 A_14`` → ``{12, 14}`` (solo cadena A o sin cadena)."""
    out = set()
    for token in _cell(value).replace(",", " ").split():
        if "_" not in token:
            continue
        chain, _, number = token.partition("_")
        try:
            out.add(int(number))
        except ValueError:
            continue
    return out


def _load_predictions(path: Path) -> dict[str, dict]:
    out = {}
    with path.open(encoding="utf-8", errors="replace", newline="") as fh:
        for row in csv.DictReader(fh):
            acc = _cell(row.get("ID"))
            if not acc:
                continue
            by_metal = {metal: parse_preds(row.get(f"{metal}_pred"))
                        for metal in METALS}
            union = set().union(*by_metal.values()) if by_metal else set()
            out[acc] = {"length": len(_cell(row.get("Sequence"))),
                        "by_metal": by_metal, "positions": union}
    return out


def _load_roles(path: Path) -> dict[str, str]:
    with path.open(encoding="utf-8", errors="replace", newline="") as fh:
        return {r["accession"]: r["role"] for r in csv.DictReader(fh, delimiter="\t")}


def _load_cross(path: Path) -> dict[str, list[dict]]:
    out: dict[str, list[dict]] = defaultdict(list)
    with path.open(encoding="utf-8", errors="replace", newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            acc = _cell(row.get("accession"))
            if acc:
                out[acc].append(row)
    return dict(out)


def _load_reference(path: Path) -> dict[str, set[int]]:
    out: dict[str, set[int]] = defaultdict(set)
    if not path.is_file():
        return {}
    with path.open(encoding="utf-8", errors="replace", newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            acc = _cell(row.get("accession"))
            try:
                out[acc].add(int(_cell(row.get("resnum"))))
            except ValueError:
                continue
    return dict(out)


def _fisher(a: int, b: int, c: int, d: int) -> float | None:
    try:
        from scipy.stats import fisher_exact
        return float(fisher_exact([[a, b], [c, d]])[1])
    except Exception:  # noqa: BLE001 - scipy opcional
        return None


def summarize(preds: dict[str, dict], roles: dict[str, str],
              cross: dict[str, list[dict]],
              reference: dict[str, set[int]],
              allowed_ref: set[str] | None = None) -> tuple[list[dict], dict]:
    rows: list[dict] = []
    pocket_counts: dict[tuple[str, bool], int] = Counter()
    struct_counts: dict[tuple[str, bool], int] = Counter()
    for acc, role in roles.items():
        pred = preds.get(acc)
        if not pred:
            continue
        picked = pred["positions"]
        any_struct = False
        for pocket in cross.get(acc, []):
            positions = pocket_positions(pocket.get("residues"))
            hit = sorted(positions & picked)
            metals = sorted({m for m, s in pred["by_metal"].items() if s & positions})
            has = bool(hit)
            any_struct = any_struct or has
            pocket_counts[(role, has)] += 1
            rows.append({
                "accession": acc, "role": role,
                "pocket_rank": _cell(pocket.get("pocket_rank")),
                "n_residues": len(positions),
                "n_pred_residues": len(hit),
                "pred_residues": ";".join(f"A_{i}" for i in hit),
                "has_site": has, "metals": ";".join(metals),
            })
        struct_counts[(role, any_struct)] += 1

    metal_p = pocket_counts[("metal", True)]
    metal_n = pocket_counts[("metal", False)]
    ctrl_p = pocket_counts[("control_no_metal", True)]
    ctrl_n = pocket_counts[("control_no_metal", False)]
    p_pocket = _fisher(metal_p, metal_n, ctrl_p, ctrl_n)

    sm_p = struct_counts[("metal", True)]
    sm_n = struct_counts[("metal", False)]
    sc_p = struct_counts[("control_no_metal", True)]
    sc_n = struct_counts[("control_no_metal", False)]
    p_struct = _fisher(sm_p, sm_n, sc_p, sc_n)

    refs = {acc: ref for acc, ref in reference.items()
            if allowed_ref is None or acc in allowed_ref}
    excluded = sorted(set(reference) - set(refs))
    tp = ref_total = pred_total = 0
    expected = 0.0
    per_acc = []
    for acc, ref in refs.items():
        pred = preds.get(acc)
        if not pred:
            continue
        hit = len(ref & pred["positions"])
        tp += hit
        ref_total += len(ref)
        pred_total += len(pred["positions"])
        expected += len(ref) * len(pred["positions"]) / max(pred["length"], 1)
        per_acc.append({"accession": acc, "ref": len(ref),
                        "pred": len(pred["positions"]), "tp": hit})
    summary = {
        "version": VERSION,
        "n_structures": len([a for a in roles if a in preds]),
        "by_role": dict(Counter(roles[a] for a in roles if a in preds)),
        "pockets": {
            "metal_with_site": metal_p, "metal_without": metal_n,
            "control_with_site": ctrl_p, "control_without": ctrl_n,
            "metal_pct": round(100 * metal_p / max(metal_p + metal_n, 1), 1),
            "control_pct": round(100 * ctrl_p / max(ctrl_p + ctrl_n, 1), 1),
            "fisher_p": p_pocket,
        },
        "structures": {
            "metal_with_site": sm_p, "metal_without": sm_n,
            "control_with_site": sc_p, "control_without": sc_n,
            "metal_pct": round(100 * sm_p / max(sm_p + sm_n, 1), 1),
            "control_pct": round(100 * sc_p / max(sc_p + sc_n, 1), 1),
            "fisher_p": p_struct,
        },
        "residues_vs_curated": {
            "n_reference_before_filter": len(reference),
            "n_excluded_not_positional": len(excluded),
            "excluded_accessions": excluded,
            "n_structures_with_ref": len(per_acc),
            "ref_residues": ref_total,
            "pred_residues": pred_total,
            "tp": tp,
            "recall": round(tp / ref_total, 4) if ref_total else None,
            "precision": round(tp / pred_total, 4) if pred_total else None,
            "random_expected_tp": round(expected, 2),
            "enrichment": round(tp / expected, 2) if expected else None,
            "per_accession": per_acc,
            "note": ("" if ref_total else
                     "sin referencia posicional: no se puede evaluar recall"),
        },
        "limit": ("LMetalSite predice unión de ion desde secuencia; el test "
                  "metal vs control se hace a nivel de pocket P2Rank."),
    }
    return rows, summary


def write_report(path: Path, summary: dict) -> None:
    p = summary["pockets"]
    s = summary["structures"]
    r = summary["residues_vs_curated"]
    lines = [
        "# Validación LMetalSite: metales vs controles",
        "",
        f"Versión {summary['version']} · {summary['n_structures']} estructuras "
        f"({summary['by_role'].get('metal', 0)} metal, "
        f"{summary['by_role'].get('control_no_metal', 0)} controles).",
        "",
        "> Predicción sequence-based; el pocket se marca con sitio si ≥1 residuo "
        "predicho cae en él. No es validación experimental.",
        "",
        "## Pockets",
        "",
        "| grupo | con sitio | sin sitio | % con sitio |",
        "|---|---:|---:|---:|",
        f"| metal | {p['metal_with_site']} | {p['metal_without']} | "
        f"{p['metal_pct']} |",
        f"| control | {p['control_with_site']} | {p['control_without']} | "
        f"{p['control_pct']} |",
        "",
        f"Fisher (pocket): **p = {p['fisher_p']}**",
        "",
        "## Estructuras",
        "",
        "| grupo | con sitio | sin sitio | % |",
        "|---|---:|---:|---:|",
        f"| metal | {s['metal_with_site']} | {s['metal_without']} | "
        f"{s['metal_pct']} |",
        f"| control | {s['control_with_site']} | {s['control_without']} | "
        f"{s['control_pct']} |",
        "",
        f"Fisher (estructura): **p = {s['fisher_p']}**",
        "",
        "## Residuos vs referencia curada",
        "",
        f"- Estructuras con referencia: {r['n_structures_with_ref']}",
        f"- Residuos curados: {r['ref_residues']} · predichos: {r['pred_residues']}",
        f"- TP: {r['tp']} · recall **{r['recall']}** · precision "
        f"**{r['precision']}**",
        f"- Esperado al azar: {r['random_expected_tp']} · enriquecimiento "
        f"**{r['enrichment']}×**",
        "",
        "## Comparación con BioMetAll",
        "",
        "| método | pocket metal | pocket control | test |",
        "|---|---:|---:|---|",
        "| BioMetAll | 45,0 % | 42,9 % | nulo |",
        f"| LMetalSite | {p['metal_pct']} % | {p['control_pct']} % | "
        f"p={p['fisher_p']} |",
        "",
    ]
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def _write(path: Path, rows: list[dict], cols: list[str]) -> None:
    with path.open("w", encoding="utf-8", newline="") as fh:
        fh.write("\t".join(cols) + "\n")
        for row in rows:
            fh.write("\t".join(
                str(row.get(c, "")).replace("\t", " ").replace("\n", " ")
                for c in cols) + "\n")


def selftest() -> str:
    assert parse_preds("0,1,0,1") == {2, 4}
    assert parse_preds("") == set()
    assert pocket_positions("A_12 B_3") == {12, 3}
    preds = {
        "P1": {"length": 10, "positions": {2, 4},
               "by_metal": {"ZN": {2}, "CA": set(), "MG": set(), "MN": set()}},
        "P2": {"length": 10, "positions": set(),
               "by_metal": {m: set() for m in METALS}},
    }
    roles = {"P1": "metal", "P2": "control_no_metal"}
    cross = {"P1": [{"pocket_rank": "1", "residues": "A_1 A_2 A_3"}],
             "P2": [{"pocket_rank": "1", "residues": "A_1 A_2 A_3"}]}
    ref = {"P1": {2, 4}}
    rows, summary = summarize(preds, roles, cross, ref)
    assert len(rows) == 2
    assert summary["pockets"]["metal_with_site"] == 1
    assert summary["pockets"]["control_with_site"] == 0
    assert summary["residues_vs_curated"]["tp"] == 2
    assert summary["residues_vs_curated"]["recall"] == 1.0
    return "lmetalsite validation OK"


def _load_allowed_reference(path: Path) -> set[str]:
    if not path.is_file():
        return set()
    with path.open(encoding="utf-8", errors="replace", newline="") as fh:
        return {r["accession"] for r in csv.DictReader(fh, delimiter="\t")
                if _cell(r.get("curated_join_allowed")).lower() == "true"}


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--predictions", type=Path,
                    default=ROOT / ".scratch" / "lmetalsite_validation" / "out"
                    / "validation57_predictions.csv")
    ap.add_argument("--roles", type=Path,
                    default=ROOT / ".scratch" / "lmetalsite_validation" / "roles.tsv")
    ap.add_argument("--cross", type=Path,
                    default=ROOT / "data" / "sigma" / "structures"
                    / "pocket_catalytic_cross.tsv")
    ap.add_argument("--reference", type=Path,
                    default=ROOT / "data" / "sigma" / "structures"
                    / "metal_reference.tsv")
    ap.add_argument("--identity", type=Path,
                    default=ROOT / "data" / "sigma" / "structures"
                    / "structure_identity.tsv")
    ap.add_argument("--prefix", default="lmetalsite_validation57")
    ap.add_argument("--out", type=Path,
                    default=ROOT / "data" / "sigma" / "structures")
    ap.add_argument("--selftest", action="store_true")
    args = ap.parse_args(argv)
    if args.selftest:
        print(selftest())
        return 0
    preds = _load_predictions(args.predictions)
    roles = _load_roles(args.roles)
    cross = _load_cross(args.cross)
    reference = _load_reference(args.reference)
    allowed = _load_allowed_reference(args.identity)
    rows, summary = summarize(preds, roles, cross, reference, allowed)
    _write(args.out / f"{args.prefix}_pockets.tsv", rows, COLS)
    (args.out / f"{args.prefix}_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8")
    write_report(args.out / f"{args.prefix}_report.md", summary)
    p = summary["pockets"]
    print(f"pockets metal {p['metal_pct']}% vs control {p['control_pct']}% "
          f"(p={p['fisher_p']}); residuos recall "
          f"{summary['residues_vs_curated']['recall']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
