#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Valida recuperación de sitios publicados por P2Rank.

Casos: LacI/IPTG y PurR/hipoxantina. El sitio real se define por distancia
ligando-proteína, no por ID de cadena. No usa UniProt/PDB como feature.

Uso:
    python scripts/allostery/115_validate_pocket_literature.py
    python scripts/allostery/115_validate_pocket_literature.py --selftest
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import shutil
import subprocess
import sys
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[2]
CASES = [
    {
        "case": "LacI_IPTG", "tf": "LacI", "ligand": "IPTG",
        "receptor": "data/allostery/pilot/LacI_IPTG/receptor_preparado.pdb",
        "ligand_pdb": "data/allostery/pilot/LacI_IPTG/ligand_hetatm.pdb",
        "pred_dir": "data/allostery/p2r_test/LacI",
    },
    {
        "case": "PurR_HPA", "tf": "PurR", "ligand": "hipoxantina",
        "receptor": "data/allostery/pilot/PurR_hipoxantina/receptor_preparado.pdb",
        "ligand_pdb": "data/allostery/pilot/PurR_hipoxantina/ligand_hetatm.pdb",
        "pred_dir": "data/allostery/p2r_test/PurR",
    },
]
COLS = ["case", "tf", "ligand", "n_site_residues", "n_pockets",
        "best_rank", "best_overlap", "top1_overlap", "best_score",
        "site_residues", "best_pocket_residues", "status"]


def parse_pdb(text: str) -> tuple[list[tuple[str, int, float, float, float]],
                                   list[tuple[float, float, float]]]:
    """Atoms protein (chain, resi, x, y, z) y ligand atoms."""
    protein = []
    ligand = []
    for line in text.splitlines():
        rec = line[:6]
        if rec not in ("ATOM  ", "HETATM"):
            continue
        try:
            x = float(line[30:38]); y = float(line[38:46]); z = float(line[46:54])
        except (ValueError, IndexError):
            continue
        if rec == "ATOM  ":
            try:
                chain = line[21].strip() or "A"
                resi = int(line[22:26])
            except (ValueError, IndexError):
                continue
            protein.append((chain, resi, x, y, z))
        else:
            ligand.append((x, y, z))
    return protein, ligand


def site_residues(protein, ligand, radius: float = 5.0) -> list[str]:
    out = set()
    r2 = radius * radius
    for chain, resi, x, y, z in protein:
        for lx, ly, lz in ligand:
            if (x-lx)**2 + (y-ly)**2 + (z-lz)**2 <= r2:
                out.add(f"{chain}_{resi}")
                break
    return sorted(out)


def load_pockets(path: Path) -> list[dict[str, Any]]:
    if not path.exists():
        return []
    rows = []
    with path.open(encoding="utf-8", errors="replace", newline="") as fh:
        reader = csv.DictReader(fh, delimiter=",")
        for raw in reader:
            r = { (k or "").strip(): (v or "").strip()
                  for k, v in raw.items() }
            res = set(r.get("residue_ids", "").split())
            try:
                rank = int(r.get("rank", "0"))
            except ValueError:
                rank = 0
            try:
                score = float(r.get("score", "0"))
            except ValueError:
                score = 0.0
            if res:
                rows.append({"rank": rank, "score": score, "residues": res,
                             "name": r.get("name", "")})
    return sorted(rows, key=lambda x: x["rank"])


def run_p2rank(case: dict[str, Any], root: Path) -> Path:
    pred_dir = root / case["pred_dir"]
    receptor = root / case["receptor"]
    existing = sorted(pred_dir.glob("*_predictions.csv"))
    if existing:
        return existing[0]
    exe = shutil.which("p2rank")
    if not exe:
        raise RuntimeError("p2rank no está instalado")
    pred_dir.mkdir(parents=True, exist_ok=True)
    cmd = [exe, "predict", "-f", str(receptor.resolve()),
           "-o", str(pred_dir.resolve())]
    subprocess.run(["nice", "-n", "19", *cmd], check=True,
                   stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL,
                   timeout=180)
    existing = sorted(pred_dir.glob("*_predictions.csv"))
    if not existing:
        raise RuntimeError(f"P2Rank no generó predictions en {pred_dir}")
    return existing[0]


def evaluate_case(case: dict[str, Any], root: Path) -> dict[str, Any]:
    receptor = (root / case["receptor"]).read_text(errors="replace")
    lig = (root / case["ligand_pdb"]).read_text(errors="replace")
    protein, ligand = parse_pdb(receptor + "\n" + lig)
    site = set(site_residues(protein, ligand))
    pockets = load_pockets(run_p2rank(case, root))
    if not pockets:
        return {"case": case["case"], "tf": case["tf"],
                "ligand": case["ligand"], "n_site_residues": len(site),
                "n_pockets": 0, "status": "no_pockets",
                "site_residues": " ".join(sorted(site))}
    best = max(pockets, key=lambda p: (len(p["residues"] & site),
                                       -p["rank"]))
    top1 = pockets[0]
    ov = len(best["residues"] & site)
    status = "recovered" if ov >= 2 else "not_recovered"
    return {
        "case": case["case"], "tf": case["tf"], "ligand": case["ligand"],
        "n_site_residues": len(site), "n_pockets": len(pockets),
        "best_rank": best["rank"], "best_overlap": ov,
        "top1_overlap": len(top1["residues"] & site),
        "best_score": best["score"],
        "site_residues": " ".join(sorted(site)),
        "best_pocket_residues": " ".join(sorted(best["residues"] & site)),
        "status": status,
    }


def selftest() -> str:
    pdb = ("ATOM      1  CA  ALA A   1      0.000   0.000   0.000\n"
           "HETATM    2  C1  LIG A 100      1.000   0.000   0.000\n")
    protein, ligand = parse_pdb(pdb)
    assert site_residues(protein, ligand) == ["A_1"]
    assert math.isclose(ligand[0][0], 1.0)
    return "literature pocket validation OK"


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--selftest", action="store_true")
    args = ap.parse_args(argv)
    if args.selftest:
        print(selftest()); return 0
    rows = [evaluate_case(c, ROOT) for c in CASES]
    out = ROOT / "data" / "allostery" / "literature_validation.tsv"
    out.parent.mkdir(parents=True, exist_ok=True)
    with out.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=COLS, delimiter="\t")
        w.writeheader(); w.writerows(rows)
    summary = {"cases": rows,
               "recovered": sum(1 for r in rows if r.get("status") == "recovered"),
               "total": len(rows)}
    (out.parent / "literature_validation_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8")
    for r in rows:
        print(r["case"], r.get("status"), "best_rank", r.get("best_rank"),
              "overlap", r.get("best_overlap"), "site", r.get("n_site_residues"))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
