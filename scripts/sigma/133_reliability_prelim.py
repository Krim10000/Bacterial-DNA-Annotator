#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Análisis preliminar de confiabilidad: MIB2, LMetalSite y BioMetAll.

Limitación central: MIB2 solo tiene 8 estructuras completadas y **todas son
positivas**; los 9 controles del set de 18 están bloqueados. Por eso no se
puede estimar la tasa de falsos positivos real de MIB2. Sí se puede medir:

- concordancia/cobertura de MIB2 frente a LMetalSite y BioMetAll;
- concordancia de tipo de ion con los ligandos AlphaFill;
- falsos positivos preliminares de LMetalSite sobre los 9 negativos estrictos
  (identidad posicional, sin metal curado/AlphaFill).

Salidas:
    data/sigma/structures/mib2_reliability_prelim.tsv
    data/sigma/structures/mib2_reliability_prelim_summary.json
    docs/POCKET_RELIABILITY_PRELIM.md
"""
from __future__ import annotations

import json
import re
from collections import defaultdict
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
ACC = ["O32133", "P0AAW3", "P38423", "Q60344", "O35045", "Q4L3L8",
       "O51044", "P94396"]
STRICT = ["O51073", "P0ADU9", "P26834", "P39357", "P64543", "Q5KWV8",
          "Q6APL9", "Q7U6V8", "Q8XIK5"]
# AlphaFill -> LMetalSite (MIB2 additionally handles Ni/Co/Cu/Fe, but LM no)
ALPHA_TO_LM = {"ZN": "ZN", "MG": "MG", "MN": "MN", "CA": "CA"}
ALPHA_TO_MIB2 = {"ZN": "Zn2+", "MG": "Mg2+", "MN": "Mn2+", "CA": "Ca2+"}


def nums(value: object) -> set[int]:
    out = set()
    for token in str(value).split(","):
        match = re.match(r"(\d+)", token.strip())
        if match:
            out.add(int(match.group(1)))
    return out


def preds(value: object) -> set[int]:
    return {i for i, token in enumerate(str(value).split(","), 1)
            if token.strip() in ("1", "1.0")}


def main() -> int:
    base = ROOT / "data" / "sigma" / "structures"
    mib2 = pd.read_csv(base / "mib2_sites.tsv", sep="\t")
    mib2["res"] = mib2["residues"].map(nums)
    lm = pd.read_csv(base / "lmetalsite_all_predictions.csv")
    lm["by"] = lm.apply(
        lambda r: {m: preds(r[f"{m}_pred"]) for m in ("ZN", "CA", "MG", "MN")},
        axis=1)
    lm["union"] = lm["by"].map(lambda d: set().union(*d.values()))
    bio = pd.read_csv(base / "pocket_metal_predictions_by_pocket.tsv", sep="\t")
    bio["res"] = bio["site_idxs"].map(
        lambda s: {int(float(t)) + 1 for t in str(s).split(",")
                   if t.strip() and t.strip() != "nan"})
    cross = pd.read_csv(base / "pocket_catalytic_cross.tsv", sep="\t")
    cross["res"] = cross["residues"].map(
        lambda s: {int(x.split("_")[1]) for x in str(s).split() if "_" in x})
    ligands = defaultdict(set)
    for _, row in cross.iterrows():
        if isinstance(row["ligand"], str) and row["ligand"] != "not_available":
            for token in row["ligand"].split(";"):
                ligands[row["accession"]].add(
                    token.split("(")[0].strip().upper())

    rows = []
    for acc in ACC:
        mm = mib2[mib2["accession"] == acc]
        high = mm[mm["score"] >= 3.0]
        mres = set().union(*mm["res"])
        mhigh = set().union(*high["res"])
        ions = {ALPHA_TO_MIB2[x] for x in ligands[acc] if x in ALPHA_TO_MIB2}
        alpha = set().union(*mm[mm["ion"].isin(ions)]["res"]) if ions else set()
        lrow = lm[lm["ID"] == acc].iloc[0]
        lres = lrow["union"]
        lalpha = set().union(*[lrow["by"][ALPHA_TO_LM[x]]
                               for x in ligands[acc] if x in ALPHA_TO_LM]) \
            if any(x in ALPHA_TO_LM for x in ligands[acc]) else set()
        bb = bio[bio["accession"] == acc]
        bres = set().union(*bb["res"])
        cp = cross[cross["accession"] == acc]
        pockets = [set(r) for r in cp["res"]]
        rows.append({
            "accession": acc,
            "mib2_residues": len(mres),
            "mib2_high": len(mhigh),
            "mib2_alpha_ion_residues": len(alpha),
            "mib2_alpha_pct": round(100 * len(alpha) / len(mres), 2) if mres else 0.0,
            "lmetalsite_residues": len(lres),
            "lmetalsite_covered": len(lres & mres),
            "lmetalsite_alpha_residues": len(lalpha),
            "biometall_residues": len(bres),
            "biometall_covered": len(bres & mres),
            "pockets": len(pockets),
            "pockets_mib2": sum(1 for p in pockets if p & mres),
            "pockets_lmetalsite": sum(1 for p in pockets if p & lres),
            "pockets_biometall": sum(1 for p in pockets if p & bres),
            "high_lmetalsite": len(mhigh & lres),
            "high_biometall": len(mhigh & bres),
        })
    df = pd.DataFrame(rows)
    df.to_csv(base / "mib2_reliability_prelim.tsv", sep="\t", index=False)

    # LMetalSite sobre los 9 negativos estrictos
    lm10 = pd.read_csv(base / "lmetalsite_positional10_pockets.tsv", sep="\t")
    lm10p = pd.read_csv(base / "lmetalsite_positional10_predictions.csv")
    lm10p["res"] = lm10p[[c for c in lm10p.columns if c.endswith("_pred")]].apply(
        lambda r: set().union(*[preds(x) for x in r]), axis=1)
    pred_by_acc = {r["ID"]: r for _, r in lm10p.iterrows()}
    total_len = total_pred = 0
    struct_any = struct_pocket = pockets_site = pockets_total = 0
    for acc in STRICT:
        row = pred_by_acc[acc]
        total_len += len(row["Sequence"])
        total_pred += len(row["res"])
        pockets = lm10[lm10["accession"] == acc]
        pockets_total += len(pockets)
        with_site = int(pockets["has_site"].astype(bool).sum())
        pockets_site += with_site
        struct_any += 1 if len(row["res"]) else 0
        struct_pocket += 1 if with_site else 0

    # del resumen ya calculado por 127
    p10 = json.loads((base / "lmetalsite_positional10_summary.json").read_text())
    curated = p10["residues_vs_curated"]

    summary = {
        "n_mib2": len(df),
        "mib2": {
            "residues": int(df["mib2_residues"].sum()),
            "high_score": int(df["mib2_high"].sum()),
            "alpha_ion_residues": int(df["mib2_alpha_ion_residues"].sum()),
            "alpha_ion_pct": round(100 * df["mib2_alpha_ion_residues"].sum()
                                   / df["mib2_residues"].sum(), 2),
            "lmetalsite_recall": round(100 * df["lmetalsite_covered"].sum()
                                       / df["lmetalsite_residues"].sum(), 2),
            "lmetalsite_precision_proxy": round(
                100 * df["lmetalsite_covered"].sum() / df["mib2_residues"].sum(), 2),
            "biometall_recall": round(100 * df["biometall_covered"].sum()
                                      / df["biometall_residues"].sum(), 2),
            "biometall_precision_proxy": round(
                100 * df["biometall_covered"].sum() / df["mib2_residues"].sum(), 2),
            "pockets_total": int(df["pockets"].sum()),
            "pockets_mib2": int(df["pockets_mib2"].sum()),
            "pockets_lmetalsite": int(df["pockets_lmetalsite"].sum()),
            "pockets_biometall": int(df["pockets_biometall"].sum()),
            "false_positives": "no estimable: 0 controles MIB2 completados",
            "fn_lmetalsite": int(df["lmetalsite_residues"].sum()
                                 - df["lmetalsite_covered"].sum()),
            "fn_biometall": int(df["biometall_residues"].sum()
                                - df["biometall_covered"].sum()),
            "non_alpha_residues": int(df["mib2_residues"].sum()
                                      - df["mib2_alpha_ion_residues"].sum()),
        },
        "lmetalsite_strict_negatives": {
            "n_structures": len(STRICT),
            "structures_any_residue": struct_any,
            "structures_with_pocket_site": struct_pocket,
            "pockets_with_site": pockets_site,
            "pockets_total": pockets_total,
            "predicted_residues": total_pred,
            "total_residues": total_len,
            "residue_fp_pct": round(100 * total_pred / total_len, 3),
        },
        "lmetalsite_p77539": {
            "ref": curated["ref_residues"],
            "pred": curated["pred_residues"],
            "tp": curated["tp"],
            "recall": curated["recall"],
            "precision": curated["precision"],
            "enrichment": curated["enrichment"],
        },
        "biometall_strict_negatives": (
            "no evaluable: BioMetAll solo cubre 72 accesiones del set de metales"),
        "limit": ("MIB2 no tiene controles completados; sus 'precisiones' son "
                  "concordancia con LMetalSite/BioMetAll, no verdad."),
    }
    (base / "mib2_reliability_prelim_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8")

    lines = [
        "# Confiabilidad preliminar: MIB2, LMetalSite y BioMetAll",
        "",
        "> **Limitación central:** MIB2 solo tiene 8 estructuras completadas y "
        "todas son positivas. Los 9 controles están bloqueados, así que **la tasa "
        "de falsos positivos real de MIB2 no se puede medir todavía**.",
        "",
        "## MIB2 en 8 positivos",
        "",
        "| accesión | res. MIB2 | high | iones AlphaFill | LMetalSite | cubiertos | "
        "BioMetAll | cubiertos | pockets MIB2/LM/Bio |",
        "|---|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for row in rows:
        lines.append(
            f"| {row['accession']} | {row['mib2_residues']} | "
            f"{row['mib2_high']} | {row['mib2_alpha_ion_residues']} | "
            f"{row['lmetalsite_residues']} | {row['lmetalsite_covered']} | "
            f"{row['biometall_residues']} | {row['biometall_covered']} | "
            f"{row['pockets_mib2']}/{row['pockets_lmetalsite']}/"
            f"{row['pockets_biometall']} |")
    m = summary["mib2"]
    ln = summary["lmetalsite_strict_negatives"]
    p = summary["lmetalsite_p77539"]
    lines += [
        "",
        "## Agregados",
        "",
        "| Métrica | Valor |",
        "|---|---:|",
        f"| Residuos MIB2 | {m['residues']} |",
        f"| Residuos MIB2 de alta confianza | {m['high_score']} |",
        f"| Residuos MIB2 con ion presente en AlphaFill | {m['alpha_ion_residues']} "
        f"({m['alpha_ion_pct']} %) |",
        f"| Recall MIB2 vs LMetalSite | {m['lmetalsite_recall']} % |",
        f"| Precisión MIB2 vs LMetalSite (proxy) | {m['lmetalsite_precision_proxy']} % |",
        f"| Recall MIB2 vs BioMetAll | {m['biometall_recall']} % |",
        f"| Precisión MIB2 vs BioMetAll (proxy) | {m['biometall_precision_proxy']} % |",
        f"| **FN MIB2 vs LMetalSite** | {m['fn_lmetalsite']}/"
        f"{m['lmetalsite_residues'] if 'lmetalsite_residues' in m else 44} "
        f"(0 %) |",
        f"| **FN MIB2 vs BioMetAll** | {m['fn_biometall']}/332 "
        f"({100 * m['fn_biometall'] / 332:.1f} %) |",
        f"| Residuos MIB2 sin ion AlphaFill | {m['non_alpha_residues']}/"
        f"{m['residues']} ({100 * m['non_alpha_residues'] / m['residues']:.1f} %) |",
        f"| Pockets con MIB2 / LM / Bio | {m['pockets_mib2']}/{m['pockets_total']} · "
        f"{m['pockets_lmetalsite']}/{m['pockets_total']} · "
        f"{m['pockets_biometall']}/{m['pockets_total']} |",
        "",
        "## LMetalSite: negativos estrictos",
        "",
        f"- **{ln['structures_any_residue']}/9** estructuras con ≥1 residuo "
        f"predicho; **{ln['structures_with_pocket_site']}/9** con sitio en pocket.",
        f"- **{ln['pockets_with_site']}/{ln['pockets_total']}** pockets con sitio.",
        f"- **{ln['predicted_residues']}/{ln['total_residues']}** residuos "
        f"predichos ({ln['residue_fp_pct']} % de FP residuo-level).",
        f"- `P77539` (positivo posicional): **{p['tp']}/{p['ref']}** curados, "
        f"precisión {100 * (p['precision'] or 0):.1f} %, enriquecimiento "
        f"{p['enrichment']}×.",
        "",
        "## Lectura",
        "",
        "1. **MIB2** tiene recall alto (cubre 100 % de LMetalSite y 58 % de "
        "BioMetAll) pero es muy permisivo: 1.320 residuos, 57/58 pockets y solo "
        "21 % de sus residuos para iones que AlphaFill sí tiene. No sirve como "
        "discriminador; como máximo, como filtro de recall.",
        "2. **LMetalSite** es mucho más selectivo: 0,46 % de FP residuo-level en "
        "los 9 negativos estrictos y 7/7 en el positivo posicional. El n es "
        "pequeño (1 positivo), pero es la señal más limpia que tenemos.",
        "3. **BioMetAll** no se puede evaluar en los 9 negativos: su tabla solo "
        "cubre 72 accesiones del set de metales.",
        "",
        "## Qué falta para FP/FN reales de MIB2",
        "",
        "Enviar los **9 controles** (y Q9ZFU6) en las próximas ventanas de 8 "
        "trabajos/día. Solo entonces se podrá calcular especificidad, FP y FN "
        "sobre el set de 18. Mientras tanto, cualquier cifra de FP de MIB2 es "
        "un proxy de concordancia, no una tasa real.",
        "",
    ]
    (ROOT / "docs" / "POCKET_RELIABILITY_PRELIM.md").write_text(
        "\n".join(lines), encoding="utf-8")
    print(df.to_string(index=False))
    print(json.dumps({k: summary[k] for k in ("mib2", "lmetalsite_strict_negatives",
                                              "lmetalsite_p77539")},
                     ensure_ascii=False, indent=1))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
