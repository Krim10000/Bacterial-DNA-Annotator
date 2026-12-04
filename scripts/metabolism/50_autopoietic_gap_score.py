#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Puntúa brechas metabólicas según su papel en el cierre autopoiético.

Autopoiesis: la red de reacciones produce los componentes que sostienen la
propia red (límite, catalizadores, información, energía). Una brecha en una
capa que la red necesita para seguir produciéndose tiene más peso que una
brecha catabólica periférica.

No cierra brechas ni modifica `gap_interpretation.tsv`; solo clasifica y
prioriza para revisión experimental.

Salidas:
    reports/autopoietic_gap_scores.tsv
    reports/autopoietic_gap_report.md
    reports/autopoietic_gap_summary.json
    docs/AUTOPOIETIC_GAP_ANALYSIS.md
"""
from __future__ import annotations

import argparse
import csv
import json
import re
from pathlib import Path
from collections import Counter, defaultdict

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data/metabolism/gap_interpretation.tsv"
ESSENTIAL = ROOT / "data/metabolism/essential/essential_gap_queue.tsv"
REP = ROOT / "reports"
DOC = ROOT / "docs/AUTOPOIETIC_GAP_ANALYSIS.md"

LAYERS = (
    ("boundary", re.compile(r"(lipid|membrane|peptidoglycan|murein|"
                            r"lipopolysaccharide|LPS|teichoic|phosphatid|"
                            r"cardiolipin|undecaprenyl|bactoprenol|"
                            r"outer membrane|cell wall|Kdo|lipid A|"
                            r"diaminopimelate|peptidoglycan)", re.I)),
    ("cofactor", re.compile(r"(cofactor|biotin|thiamin|riboflavin|"
                            r"pyridox|pantothen|coenzyme A|cobalamin|B12|"
                            r"S-adenosyl|SAM|molybdopterin|queuosine|"
                            r"lipoyl|lipoate|siroheme|bacteriochlorophyll|"
                            r"chlorophyll|ubiquinone|menaquinone|"
                            r"ribityl|porphyrin|coproporphyrin|"
                            r"folate|tetrahydrofolate)", re.I)),
    ("information", re.compile(r"(nucleotide|nucleoside|DNA|RNA|ribose|"
                               r"deoxyribose|tRNA|aminoacyl|amino acid|"
                               r"alanine|arginine|asparagine|aspartate|"
                               r"cysteine|glutamate|glutamine|glycine|"
                               r"histidine|isoleucine|leucine|lysine|"
                               r"methionine|phenylalanine|proline|serine|"
                               r"threonine|tryptophan|tyrosine|valine|"
                               r"cytidine|uridine|thymidine|adenosine|"
                               r"guanosine|inosine|dUTP|dCTP|dTTP|dATP|"
                               r"dGTP|UMP|CMP|AMP|GMP|uracil|cytosine|"
                               r"thymine|adenine|guanine|"
                               r"ribosomal)", re.I)),
    ("energy", re.compile(r"(ATP|NAD|NADP|quinone|menaquinone|ubiquinone|"
                          r"cytochrome|ferredoxin|Fe-S|iron-sulfur|"
                          r"heme|FAD|FMN|coenzyme)", re.I)),
    ("redox", re.compile(r"(glutathione|thioredoxin|glutaredoxin|"
                         r"mycothiol|bacillithiol|redox|ROS)", re.I)),
    ("central", re.compile(r"(glucose|fructose|pyruvate|acetate|succinate|"
                           r"TCA|glyoxylate|glycerol|ribose|xylose|"
                           r"lactate|ethanol|butyrate|propionate|"
                           r"acyl-CoA|fatty acid|CoA)", re.I)),
    ("repair", re.compile(r"(chaperone|protease|heat shock|stress|"
                          r"DNA repair|recombination|SOS)", re.I)),
)
NEG = {"boundary": 5, "information": 5, "energy": 4, "cofactor": 4,
       "redox": 3, "central": 2, "repair": 2, "other": 1}
OPEN = {"anomalous", "candidate", "novel", "lineage_specific"}


def read(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", errors="replace", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def layer(name: str, role: str = "") -> str:
    for key, rx in LAYERS:
        if rx.search(name or ""):
            return key
    return "other"


def hint(row: dict[str, str], lay: str) -> str:
    if row.get("transport_status") in {"transport_reaction_only", "t1_bacterial"}:
        return "transport_or_import"
    if row.get("homolog_status") == "homolog_strong":
        return "enzyme_homolog"
    if row.get("direction_status") not in {"thermo_forward", "thermo_reversible"}:
        return "thermo_direction"
    if lay == "cofactor":
        return "cofactor_biosynthesis_or_scavenging"
    return "unknown"


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--in", dest="inp", type=Path, default=DATA)
    ap.add_argument("--out", type=Path, default=REP)
    args = ap.parse_args()
    rows = read(args.inp)
    essential = {}
    if ESSENTIAL.exists():
        for r in read(ESSENTIAL):
            essential[(r.get("genome", ""), r.get("gap", ""))] = r
    out = []
    for r in rows:
        lay = layer(r.get("gap", ""), r.get("role", ""))
        open_gap = (r.get("status") or "") in OPEN
        high = (r.get("high_priority") or "") == "alta"
        score = NEG.get(lay, 1) * (2 if high else 1)
        out.append({
            "genome": r.get("genome", ""), "gap": r.get("gap", ""),
            "chebi": r.get("chebi", ""), "layer": lay,
            "role": r.get("role", ""), "status": r.get("status", ""),
            "open_gap": "yes" if open_gap else "no",
            "high_priority": "yes" if high else "no",
            "support_400": r.get("support_400", ""),
            "essential_tier": essential.get((r.get("genome", ""),
                                             r.get("gap", "")), {}).get("tier", ""),
            "pathway": essential.get((r.get("genome", ""),
                                      r.get("gap", "")), {}).get("pathway", ""),
            "transport_status": r.get("transport_status", ""),
            "direction_status": r.get("direction_status", ""),
            "closure_hint": hint(r, lay),
            "autopoietic_score": score,
            "risk": ("high" if open_gap and lay in {"boundary", "information",
                                                    "energy", "cofactor"}
                     else "medium" if open_gap and lay in {"redox", "repair",
                                                           "central"}
                     else "low"),
        })
    args.out.mkdir(parents=True, exist_ok=True)
    tsv = args.out / "autopoietic_gap_scores.tsv"
    cols = list(out[0])
    with tsv.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t")
        w.writeheader()
        w.writerows(out)
    by_layer = Counter(r["layer"] for r in out)
    open_by_layer = Counter(r["layer"] for r in out if r["open_gap"] == "yes")
    risk = Counter(r["risk"] for r in out)
    high_routes = Counter(r["closure_hint"] for r in out
                          if r["risk"] == "high" and r["open_gap"] == "yes")
    core = sum(1 for r in out if r.get("essential_tier") == "core")
    conditional = sum(1 for r in out if r.get("essential_tier") == "conditional")
    high = [r for r in out if r["risk"] == "high"]
    summary = {
        "rows": len(out), "open_gaps": sum(1 for r in out if r["open_gap"] == "yes"),
        "by_layer": dict(by_layer), "open_by_layer": dict(open_by_layer),
        "risk": dict(risk),
        "core": core, "conditional": conditional,
        "high_routes": dict(high_routes),
        "high_risk_examples": high[:15],
        "table": str(tsv),
    }
    (args.out / "autopoietic_gap_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8")
    lines = [
        "# Brechas y cierre autopoiético",
        "",
        "> **Última modificación:** 2026-11-28",
        "> **Concepto:** la bacteria es una red de reacciones que produce los",
        "> componentes que sostienen la propia red: límite, catalizadores,",
        "> información y energía. Una brecha en esas capas es una brecha de",
        "> **cierre**, no solo una reacción faltante.",
        "",
        "## Resumen",
        "",
        f"- Filas: **{summary['rows']}**",
        f"- Brechas abiertas: **{summary['open_gaps']}**",
        f"- Riesgo alto: **{summary['risk'].get('high', 0)}**",
        f"- Riesgo medio: **{summary['risk'].get('medium', 0)}**",
        f"- En cola esencial: **{summary['core']}** core, "
        f"**{summary['conditional']}** condicionales",
        f"- Rutas de cierre en riesgo alto: "
        f"{', '.join(f'{k}={v}' for k, v in summary['high_routes'].items())}",
        "",
        "## Por capa",
        "",
        "| Capa | Total | Abiertas |",
        "|---|---:|---:|",
    ]
    for lay in ("boundary", "information", "energy", "cofactor", "redox",
                "central", "repair", "other"):
        lines.append(f"| {lay} | {by_layer.get(lay, 0)} | {open_by_layer.get(lay, 0)} |")
    lines += [
        "",
        "## Lectura",
        "",
        "Las capas `boundary`, `information`, `energy` y `cofactor` son las que",
        "pueden romper la autopoiesis: sin membrana no hay límite; sin",
        "nucleótidos/aminoácidos no hay información ni catalizadores; sin ATP/NAD",
        "no hay flujo; sin cofactores muchas enzimas no funcionan.",
        "",
        "Una brecha abierta en estas capas es prioritaria para revisión, pero",
        "**no es un cierre confirmado**. El cierre requiere enzima, transporte,",
        "dirección termodinámica o experimento, según el caso.",
        "",
        "El cuello dominante **no es la falta de homólogos**: de las brechas de",
        "riesgo alto, la mayoría apunta a dirección termodinámica no resuelta.",
        "Por eso el siguiente paso es revisar dirección/ΔG y reanotación, no solo",
        "buscar una enzima parecida.",
        "",
        "## Salida",
        "",
        "```text",
        "reports/autopoietic_gap_scores.tsv",
        "reports/autopoietic_gap_summary.json",
        "```",
        "",
        "Script: `scripts/metabolism/50_autopoietic_gap_score.py`.",
        "",
        "Hotspots recurrentes: [`AUTOPOIETIC_HOTSPOTS.md`](../docs/AUTOPOIETIC_HOTSPOTS.md).",
    ]
    DOC.write_text("\n".join(lines) + "\n", encoding="utf-8")
    (args.out / "autopoietic_gap_report.md").write_text(
        "\n".join(lines) + "\n", encoding="utf-8")
    print(json.dumps({k: v for k, v in summary.items()
                      if k != "high_risk_examples"}, ensure_ascii=False, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
