#!/usr/bin/env python3
"""Agrega las predicciones P2Rank de p2rank_lowcpu en una tabla.

Cuenta como ``without_pocket`` las estructuras cuyo ``*_predictions.csv`` sólo
tiene cabecera: P2Rank las procesó pero no encontró ninguna cavidad. Contarlas
como ``with_pocket`` (lo que hacía la versión anterior) inflaba el resumen.
"""
from __future__ import annotations
import argparse, csv, json
from collections import Counter
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]

#: Columnas de ``*_predictions.csv`` tal y como las escribe P2Rank 2.x.
PRED_COLS = ("name", "rank", "score", "probability", "sas_points", "surf_atoms",
             "center_x", "center_y", "center_z", "residue_ids", "surf_atom_ids")


def parse_predictions(path: Path) -> list[list[str]]:
    """Devuelve las filas de pocket de un ``*_predictions.csv`` (sin cabecera)."""
    rows: list[list[str]] = []
    with path.open(newline="", encoding="utf-8", errors="replace") as fh:
        for fields in csv.reader(fh, skipinitialspace=True):
            fields = [f.strip() for f in fields]
            if not any(fields):
                continue
            if fields[0].lower() == "name":
                continue
            rows.append(fields)
    return rows


def aggregate(root: Path) -> dict:
    """Recorre ``root/<acc>/*_predictions.csv`` y reconstruye tabla + resumen."""
    queue = {r["accession"]: r
             for r in csv.DictReader((root / "queue.tsv").open(), delimiter="\t")}
    rows: list[dict] = []
    with_pocket: list[str] = []
    without_pocket: list[str] = []
    missing: list[str] = []
    malformed: list[str] = []
    for d in sorted(p for p in root.iterdir() if p.is_dir()):
        acc = d.name
        preds = sorted(d.glob("*_predictions.csv"))
        if not preds:
            missing.append(acc)
            continue
        try:
            pockets = parse_predictions(preds[0])
        except Exception:  # noqa: BLE001 - se reporta, no se aborta
            malformed.append(acc)
            continue
        if not pockets:
            without_pocket.append(acc)
            continue
        with_pocket.append(acc)
        for f in pockets:
            if len(f) < len(PRED_COLS):
                malformed.append(acc)
                continue
            rows.append({"accession": acc,
                         "origin": queue.get(acc, {}).get("origin", ""),
                         "pdb": queue.get(acc, {}).get("pdb", ""),
                         "pocket_id": f[0], "pocket_rank": f[1], "score": f[2],
                         "probability": f[3], "sas_points": f[4],
                         "surf_atoms": f[5], "residues": f[9]})
    per_struct = Counter(r["accession"] for r in rows)
    return {
        "rows": rows,
        "with_pocket": with_pocket,
        "without_pocket": without_pocket,
        "missing_prediction": missing,
        "malformed": malformed,
        "summary": {
            "structures_done": len(with_pocket) + len(without_pocket),
            "with_pocket": len(with_pocket),
            "without_pocket": len(without_pocket),
            "missing_prediction": len(missing),
            "malformed": len(malformed),
            "pocket_rows": len(rows),
            "pockets_per_structure": {
                "min": min(per_struct.values()) if per_struct else 0,
                "max": max(per_struct.values()) if per_struct else 0,
                "mean": round(len(rows) / len(per_struct), 2) if per_struct else 0.0,
            },
            "origins": dict(Counter(r["origin"] for r in rows)),
        },
    }


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--root", type=Path,
                    default=ROOT / "data/sigma/structures/p2rank_lowcpu")
    a = ap.parse_args()
    root = a.root
    res = aggregate(root)
    rows = res["rows"]
    out = root / "p2rank_lowcpu_pockets.tsv"
    with out.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["accession", "origin", "pdb", "pocket_id",
                                           "pocket_rank", "score", "probability",
                                           "sas_points", "surf_atoms", "residues"],
                           delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    summary = dict(res["summary"])
    summary["out"] = str(out)
    (root / "p2rank_lowcpu_summary.json").write_text(
        json.dumps(summary, indent=1, ensure_ascii=False), encoding="utf-8")
    print(json.dumps(summary, indent=1))


if __name__ == "__main__":
    main()
