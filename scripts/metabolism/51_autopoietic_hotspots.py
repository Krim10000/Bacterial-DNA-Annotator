#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Agrupa las brechas autopoiéticas de riesgo alto por metabolito.

Un gap que aparece en muchos genomas es un hotspot de cierre: puede reflejar
una ruta central mal modelada, una dependencia ecológica o un gen no detectado.
No confirma nada; ordena la revisión.

Salidas:
    reports/autopoietic_gap_hotspots.tsv
    docs/AUTOPOIETIC_HOTSPOTS.md
"""
from __future__ import annotations

import csv
import statistics
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SRC = ROOT / "reports/autopoietic_gap_scores.tsv"
OUT = ROOT / "reports/autopoietic_gap_hotspots.tsv"
DOC = ROOT / "docs/AUTOPOIETIC_HOTSPOTS.md"


def main() -> int:
    rows = [r for r in csv.DictReader(SRC.open(encoding="utf-8"),
                                      delimiter="\t")
            if r["risk"] == "high" and r["open_gap"] == "yes"]
    by = defaultdict(list)
    for r in rows:
        by[r["gap"]].append(r)
    out = []
    for gap, rs in by.items():
        support = []
        for r in rs:
            try:
                support.append(float(r.get("support_400") or 0))
            except ValueError:
                pass
        out.append({
            "gap": gap,
            "n_genomes": len(rs),
            "layers": ";".join(sorted(set(r["layer"] for r in rs))),
            "closure_hints": ";".join(sorted(set(r["closure_hint"] for r in rs))),
            "statuses": ";".join(sorted(set(r["status"] for r in rs))),
            "high_priority": sum(1 for r in rs if r["high_priority"] == "yes"),
            "core": sum(1 for r in rs if r.get("essential_tier") == "core"),
            "conditional": sum(1 for r in rs
                               if r.get("essential_tier") == "conditional"),
            "median_support_400": (round(statistics.median(support), 1)
                                   if support else ""),
            "example_genome": rs[0]["genome"],
        })
    out.sort(key=lambda r: (-r["n_genomes"], r["gap"]))
    with OUT.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out[0]), delimiter="\t")
        w.writeheader()
        w.writerows(out)
    lines = [
        "# Hotspots de brechas autopoiéticas",
        "",
        "> **Última modificación:** 2026-11-28",
        "> **Qué es:** agrupación de brechas de riesgo alto que aparecen en varios",
        "> genomas. No es un cierre; es una lista de revisión.",
        "",
        "## Top 25 por número de genomas",
        "",
        "| Gap | Genomas | Capa | Pista | Core | Cond. | Soporte mediano |",
        "|---|---:|---|---|---:|---:|---:|",
    ]
    for r in out[:25]:
        lines.append(f"| {r['gap']} | {r['n_genomes']} | {r['layers']} | "
                     f"{r['closure_hints']} | {r['core']} | {r['conditional']} | "
                     f"{r['median_support_400']} |")
    priority = [
        ("5-amino-6-(5-phospho-D-ribitylamino)uracil",
         "cofactor", "riboflavina: buscar ribA/ribB/ribD/ribH y transporte"),
        ("ADP-D-ribose", "information",
         "salvamento de NAD: ADP-ribosa pirofosfatasa o importación"),
        ("dUTP", "information",
         "nucleótido: dUTPasa/kinasa o transporte; revisar dirección"),
        ("O-phospho-L-serine", "information",
         "serina: fosfatasa/transporte; no asumir biosíntesis completa"),
        ("N-succinyl-(2S,6S)-2,6-diaminopimelate", "boundary",
         "pared: ruta del DAP y aciltransferasas; cruzar con peptidoglicano"),
    ]
    lines += ["", "## Hotspots que priorizaría", "",
              "Hipótesis de revisión, no cierres:", ""]
    for gap, lay, action in priority:
        hit = next((r for r in out if r["gap"] == gap), None)
        if hit:
            lines.append(f"- **{gap}** ({hit['n_genomes']} genomas, {lay}): {action}.")
    lines += [
        "",
        "## Cómo leerlo",
        "",
        "- `n_genomes` alto: el gap es recurrente; puede ser una ruta central",
        "  mal modelada o una dependencia ecológica.",
        "- `closure_hints` indica la primera vía a revisar: enzima, transporte,",
        "  dirección o cofactor.",
        "- `median_support_400` alto: muchos genomas de referencia tienen",
        "  productor; el gap puede ser específico de un linaje.",
        "- Un gap recurrente **no** es automáticamente esencial.",
        "",
        "## Salida",
        "",
        "```text",
        "reports/autopoietic_gap_hotspots.tsv",
        "```",
        "",
        "Script: `scripts/metabolism/51_autopoietic_hotspots.py`.",
    ]
    DOC.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"{len(out)} hotspots; {OUT}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
