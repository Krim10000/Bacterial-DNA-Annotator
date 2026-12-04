#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Ingesta incremental de bloques ESMFold/Kaggler.

No extrae PDBs: indexa cada zip, lee metrics.tsv, mapea accesión -> proteína
desconocida y calcula tiers de calidad/cobertura. Se puede rerun cuando llegue
un bloque nuevo; el catálogo se reconstruye desde los zips + manifest.

Uso:
    python scripts/sigma/99_ingest_kaggler.py
    python scripts/sigma/99_ingest_kaggler.py --extract
    python scripts/sigma/99_ingest_kaggler.py --selftest
"""
from __future__ import annotations

import argparse
import csv
import io
import json
import sys
import zipfile
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

VERSION = "1.0.0"


def _read(path: Path) -> list[dict[str, str]]:
    if not path.exists():
        return []
    with path.open(encoding="utf-8", errors="replace", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def tier(plddt: float, ptm: float) -> str:
    if plddt >= 0.80 and ptm >= 0.70:
        return "A"
    if plddt >= 0.70:
        return "B"
    return "C"


def _float(v: Any, d: float = 0.0) -> float:
    try:
        return float(v)
    except (TypeError, ValueError):
        return d


def scan_zips(kaggler_dir: Path) -> tuple[list[dict[str, Any]], list[str]]:
    rows = []
    errors = []
    for z in sorted(kaggler_dir.glob("*.zip")):
        try:
            with zipfile.ZipFile(z) as zf:
                names = zf.namelist()
                metrics = [n for n in names if n.endswith("metrics.tsv")]
                for m in metrics:
                    txt = zf.read(m).decode("utf-8", "replace")
                    for r in csv.DictReader(io.StringIO(txt), delimiter="\t"):
                        acc = (r.get("uniprot") or "").strip()
                        if not acc:
                            continue
                        pdb = next((n for n in names if n.endswith(f"/{acc}.pdb")), "")
                        rows.append({
                            "accession": acc,
                            "block": z.name,
                            "metrics_member": m,
                            "pdb_member": pdb,
                            "status": r.get("status", ""),
                            "length": int(_float(r.get("length"))),
                            "plddt": _float(r.get("plddt")),
                            "ptm": _float(r.get("ptm")),
                            "seconds": _float(r.get("seconds")),
                            "error": r.get("error", ""),
                        })
        except (OSError, zipfile.BadZipFile) as exc:
            errors.append(f"{z.name}: {exc}")
    return rows, errors


def build(data_root: Path, kaggler_dir: Path) -> dict[str, Any]:
    rows, errors = scan_zips(kaggler_dir)
    unknown = _read(data_root / "metabolism" / "targets" / "UNCHAR_UNIQUE_3931.tsv")
    by_acc: dict[str, list[dict[str, str]]] = defaultdict(list)
    for r in unknown:
        if r.get("uniprot"):
            by_acc[r["uniprot"]].append(r)
    af = {r["uniprot"] for r in unknown
          if r.get("pdb") and Path(r["pdb"]).exists()}
    # elegir la mejor estructura por accesión
    best: dict[str, dict[str, Any]] = {}
    for r in rows:
        prev = best.get(r["accession"])
        if prev is None or r["plddt"] > prev["plddt"]:
            best[r["accession"]] = r
    catalog = []
    for acc, r in sorted(best.items()):
        meta = by_acc.get(acc, [{}])
        g = meta[0]
        catalog.append({
            **r,
            "tier": tier(r["plddt"], r["ptm"]),
            "origin": "self_folded_kaggle",
            "tier_reason": "plddt<0.70" if r["plddt"] < 0.70 else "plddt>=0.70",
            "genome": g.get("genome", ""),
            "protein_id": g.get("protein_id", ""),
            "description": g.get("description", ""),
            "n_genomes": len(meta),
            "afdb_exists": "yes" if acc in af else "no",
        })
    kag = set(best)
    targets = set(by_acc)
    # Relleno de procedencia: un acceso plegado desde el universo de proteomas
    # no está en el panel UNCHAR, así que by_acc no le da genoma/proteína. Sin
    # eso, 146 no puede reconstruir su secuencia para LMetalSite.
    faltan = [r for r in catalog if not r.get("genome")]
    if faltan:
        idx: dict[str, tuple[str, str]] = {}
        for paths in sorted((Path(data_root) / "annotations_ab_initio").glob("*/protein_paths.tsv")):
            genome = paths.parent.name
            for row in _read(paths):
                acc = (row.get("uniprot") or "").strip()
                pid = (row.get("protein_id") or "").strip()
                if acc and pid and acc not in idx:
                    idx[acc] = (genome, pid)
        for row in faltan:
            hit = idx.get(row["accession"])
            if hit:
                row["genome"], row["protein_id"] = hit
                row["n_genomes"] = row.get("n_genomes") or 1
    union = kag | af
    per_genome = defaultdict(lambda: {"targets": 0, "kaggler": 0, "afdb": 0, "union": 0})
    for acc, meta in by_acc.items():
        for m in meta:
            g = m.get("genome", "")
            if not g:
                continue
            per_genome[g]["targets"] += 1
            per_genome[g]["kaggler"] += acc in kag
            per_genome[g]["afdb"] += acc in af
            per_genome[g]["union"] += acc in union
    return {
        "version": VERSION,
        "n_blocks": len(list(kaggler_dir.glob("*.zip"))),
        "n_rows": len(rows),
        "n_unique": len(best),
        "n_unknown_targets": len(targets),
        "n_afdb": len(af),
        "n_kaggler": len(kag),
        "n_union": len(union),
        "n_missing": len(targets - union),
        "n_tiers": dict(Counter(r["tier"] for r in catalog).most_common()),
        "errors": errors,
        "catalog": catalog,
        "genomes": dict(per_genome),
    }


COLS = ["accession", "block", "pdb_member", "metrics_member", "status",
        "length", "plddt", "ptm", "seconds", "tier", "origin",
        "tier_reason", "genome", "protein_id", "description", "n_genomes",
        "afdb_exists"]


def _write(path: Path, rows: list[dict], cols: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        fh.write("\t".join(cols) + "\n")
        for row in rows:
            fh.write("\t".join(str(row.get(c, "")).replace("\t", " ")
                              .replace("\n", " ") for c in cols) + "\n")


def _report(res: dict[str, Any]) -> str:
    lines = ["# Kaggler: catálogo y cobertura", "",
             f"Bloques: {res['n_blocks']} · filas: {res['n_rows']} · "
             f"únicas: {res['n_unique']}", "",
             "| métrica | valor |", "|---|---:|",
             f"| Blancos desconocidos | {res['n_unknown_targets']} |",
             f"| AFDB | {res['n_afdb']} |",
             f"| Kaggler | {res['n_kaggler']} |",
             f"| Unión | {res['n_union']} |",
             f"| Sin estructura | {res['n_missing']} |",
             f"| Tier A | {res['n_tiers'].get('A', 0)} |",
             f"| Tier B | {res['n_tiers'].get('B', 0)} |",
             f"| Tier C | {res['n_tiers'].get('C', 0)} |", "",
             "## Límites", "",
             "Kaggler está en construcción por bloques; el catálogo se reconstruye.",
             "No se extraen PDBs: se indexan zip/member.",
             "pLDDT/pTM no prueban función ni sitio.",
             ""]
    return "\n".join(lines)


def selftest() -> str:
    assert tier(0.85, 0.8) == "A"
    assert tier(0.72, 0.5) == "B"
    assert tier(0.5, 0.9) == "C"
    return "ingesta Kaggler OK"


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--kaggler-dir", type=Path, default=ROOT / "data" / "Kaggler")
    ap.add_argument("--out", type=Path, default=ROOT / "data" / "sigma" / "structures")
    ap.add_argument("--selftest", action="store_true")
    args = ap.parse_args(argv)
    if args.selftest:
        print(selftest()); return 0
    res = build(ROOT / "data", args.kaggler_dir)
    args.out.mkdir(parents=True, exist_ok=True)
    _write(args.out / "kaggler_catalog.tsv", res["catalog"], COLS)
    (args.out / "kaggler_summary.json").write_text(
        json.dumps({k: v for k, v in res.items() if k not in {"catalog", "genomes"}},
                   ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    (args.out / "kaggler_report.md").write_text(_report(res), encoding="utf-8")
    with (args.out / "genome_coverage.tsv").open("w", encoding="utf-8", newline="") as fh:
        fh.write("genome\ttargets\tkaggler\tafdb\tunion\tmissing\n")
        for g, v in sorted(res["genomes"].items()):
            fh.write(f"{g}\t{v['targets']}\t{v['kaggler']}\t{v['afdb']}\t"
                     f"{v['union']}\t{v['targets']-v['union']}\n")
    print(f"Kaggler: {res['n_unique']} únicas, cobertura {res['n_union']}/"
          f"{res['n_unknown_targets']}, faltan {res['n_missing']}")
    print(f"tiers: {res['n_tiers']}")
    print(f"salida: {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
