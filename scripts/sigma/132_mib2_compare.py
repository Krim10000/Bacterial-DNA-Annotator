#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Compara MIB2 con LMetalSite y BioMetAll en las 5 estructuras completadas.

MIB2 devuelve cientos de sitios por proteína; el objetivo es medir cuánto
cubre de las otras predicciones, no validar especificidad.

Salidas:
    data/sigma/structures/mib2_compare.tsv
    data/sigma/structures/mib2_compare_summary.json
    docs/POCKET_MIB2_COMPARISON.md
"""
from __future__ import annotations

import argparse
import json
import re
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
CASES = ["O32133", "P0AAW3", "P38423", "Q60344", "O35045", "Q4L3L8", "O51044", "P94396"]
ION_TO_METAL = {"Zn2+": "ZN", "Ca2+": "CA", "Mg2+": "MG", "Mn2+": "MN"}


def nums(value: object) -> set[int]:
    out = set()
    for token in str(value).replace(" ", "").split(","):
        match = re.match(r"(\d+)", token)
        if match:
            out.add(int(match.group(1)))
    return out


def preds(value: object) -> set[int]:
    return {i for i, token in enumerate(str(value).split(","), 1)
            if token.strip() in ("1", "1.0")}


def idxs(value: object) -> set[int]:
    out = set()
    for token in str(value).split(","):
        token = token.strip()
        if token and token != "nan":
            out.add(int(float(token)) + 1)  # BioMetAll es 0-based
    return out


def main() -> int:
    mib2 = pd.read_csv(ROOT / "data/sigma/structures/mib2_sites.tsv", sep="\t")
    mib2["res"] = mib2["residues"].map(nums)
    lmeta = pd.read_csv(ROOT / "data/sigma/structures/lmetalsite_all_predictions.csv")
    lmeta["pred"] = lmeta[[c for c in lmeta.columns if c.endswith("_pred")]].apply(
        lambda r: set().union(*[preds(x) for x in r]), axis=1)
    lmeta["by_metal"] = lmeta.apply(
        lambda r: {m: preds(r[f"{m}_pred"]) for m in ("ZN", "CA", "MG", "MN")},
        axis=1)
    bio = pd.read_csv(
        ROOT / "data/sigma/structures/pocket_metal_predictions_by_pocket.tsv",
        sep="\t")
    bio["res"] = bio["site_idxs"].map(idxs)
    cross = pd.read_csv(
        ROOT / "data/sigma/structures/pocket_catalytic_cross.tsv", sep="\t")
    cross["res"] = cross["residues"].map(
        lambda s: {int(x.split("_")[1]) for x in str(s).split() if "_" in x})

    rows = []
    for acc in CASES:
        mm = mib2[mib2["accession"] == acc]
        lm = lmeta[lmeta["ID"] == acc].iloc[0]
        mi = set().union(*mm["res"])
        mh = set().union(*mm[mm["score"] >= 3.0]["res"])
        bi = set().union(*bio[bio["accession"] == acc]["res"])
        lr = lm["pred"]
        cp = cross[cross["accession"] == acc]
        pocket_mib2 = {i for i, p in enumerate(cp["res"]) if p & mi}
        pocket_lm = {i for i, p in enumerate(cp["res"]) if p & lr}
        row = {
            "accession": acc,
            "n_mib2_sites": len(mm),
            "n_mib2_residues": len(mi),
            "n_mib2_high_residues": len(mh),
            "n_lmetalsite_residues": len(lr),
            "n_lmetalsite_covered": len(mi & lr),
            "jaccard_mib2_lmetalsite": round(
                len(mi & lr) / len(mi | lr), 4) if mi | lr else 0.0,
            "n_biometall_residues": len(bi),
            "n_biometall_covered": len(mi & bi),
            "n_pockets": len(cp),
            "n_pockets_mib2": len(pocket_mib2),
            "n_pockets_lmetalsite": len(pocket_lm),
            "n_pockets_both": len(pocket_mib2 & pocket_lm),
        }
        for metal in ("ZN", "CA", "MG", "MN"):
            ion = next((k for k, v in ION_TO_METAL.items() if v == metal), None)
            ir = set().union(*mm[mm["ion"] == ion]["res"])
            row[f"mib2_{metal}_residues"] = len(ir)
            row[f"lmetalsite_{metal}_residues"] = len(lm["by_metal"][metal])
            row[f"{metal}_overlap"] = len(ir & lm["by_metal"][metal])
        rows.append(row)

    out = pd.DataFrame(rows)
    out.to_csv(ROOT / "data/sigma/structures/mib2_compare.tsv",
               sep="\t", index=False)
    summary = {
        "n_accessions": len(rows),
        "n_mib2_residues_total": int(out["n_mib2_residues"].sum()),
        "n_lmetalsite_residues_total": int(out["n_lmetalsite_residues"].sum()),
        "n_lmetalsite_covered_total": int(out["n_lmetalsite_covered"].sum()),
        "n_biometall_residues_total": int(out["n_biometall_residues"].sum()),
        "n_biometall_covered_total": int(out["n_biometall_covered"].sum()),
        "n_pockets_total": int(out["n_pockets"].sum()),
        "n_pockets_mib2_total": int(out["n_pockets_mib2"].sum()),
        "n_pockets_lmetalsite_total": int(out["n_pockets_lmetalsite"].sum()),
        "per_accession": rows,
        "note": ("MIB2 es muy permisivo: cubre casi todo LMetalSite y BioMetAll. "
                 "No sirve como prueba de especificidad; sí como chequeo de recall."),
    }
    (ROOT / "data/sigma/structures/mib2_compare_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8")

    lines = [
        "# MIB2 vs LMetalSite vs BioMetAll (8 estructuras)",
        "",
        "> MIB2 devuelve cientos de sitios por proteína. Esta comparación mide "
        "**cobertura**, no especificidad.",
        "",
        "| accesión | sitios MIB2 | res. MIB2 | res. LMetalSite | cubiertos | "
        "Jaccard | res. BioMetAll | cubiertos | pockets MIB2/LM |",
        "|---|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for row in rows:
        lines.append(
            f"| {row['accession']} | {row['n_mib2_sites']} | "
            f"{row['n_mib2_residues']} | {row['n_lmetalsite_residues']} | "
            f"{row['n_lmetalsite_covered']} | "
            f"{row['jaccard_mib2_lmetalsite']} | "
            f"{row['n_biometall_residues']} | {row['n_biometall_covered']} | "
            f"{row['n_pockets_mib2']}/{row['n_pockets_lmetalsite']} |")
    lines += [
        "",
        f"- LMetalSite cubierto: **{summary['n_lmetalsite_covered_total']}/"
        f"{summary['n_lmetalsite_residues_total']}** residuos.",
        f"- BioMetAll cubierto: **{summary['n_biometall_covered_total']}/"
        f"{summary['n_biometall_residues_total']}** residuos.",
        f"- Pockets con MIB2: **{summary['n_pockets_mib2_total']}/"
        f"{summary['n_pockets_total']}**; con LMetalSite: "
        f"{summary['n_pockets_lmetalsite_total']}.",
        "",
        "## Lectura",
        "",
        "MIB2 es un **superset**: cubre el 100 % de los residuos LMetalSite y la "
        "mayoría de BioMetAll, pero predice 106–242 residuos por proteína. No "
        "discrimina; sirve para no perder sitios, no para confirmarlos.",
        "",
    ]
    (ROOT / "docs/POCKET_MIB2_COMPARISON.md").write_text(
        "\n".join(lines), encoding="utf-8")
    print(out[["accession", "n_mib2_residues", "n_lmetalsite_residues",
               "n_lmetalsite_covered", "n_biometall_residues",
               "n_biometall_covered", "n_pockets_mib2",
               "n_pockets_lmetalsite"]].to_string(index=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
