#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Une y valida la curación de los 400+ genomas (lotes A y B).

- Lee `genomes_master.tsv` y los TSV de los agentes.
- Rellena columnas ausentes con `unknown` (nunca inventa).
- Añade `risk_flag`, `culture_feasibility` y `lifestyle_expected`.
- Comprueba que no haya `bsl >= 2` con `culture_feasibility=direct`.

Salidas:
    data/curation/organism_curation.tsv
    data/curation/organism_curation_summary.json
    docs/ORGANISM_CURATION.md
"""
from __future__ import annotations

import argparse
import csv
import json
import re
from collections import Counter
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[2]
CUR = ROOT / "data" / "curation"
FIELDS = [
    "genome", "organism", "strain", "phylum", "lifestyle_curated", "host",
    "isolation_source", "environment", "oxygen", "temperature", "ph",
    "salinity", "gram", "motility", "sporulation", "genome_size_mb", "gc",
    "culture_status", "culture_collection", "medium", "growth_temperature",
    "risk_group", "bsl", "risk_source", "source", "source_url",
    "field_sources", "retrieved_at", "confidence", "notes",
]
OUT_FIELDS = FIELDS + ["batch", "candidate", "lifestyle_expected",
                       "risk_flag", "culture_feasibility"]


def cell(value: Any) -> str:
    return "" if value is None else str(value).strip()


def load(path: Path) -> list[dict]:
    if not path.is_file():
        return []
    with path.open(encoding="utf-8", errors="replace", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def valid_accession(genome: str) -> bool:
    return bool(re.match(r"^GC[AF]_\d+(\.\d+)?", cell(genome)))


def _level(value: str) -> int | None:
    try:
        return int(float(value))
    except (TypeError, ValueError):
        return None


def risk_flag(bsl: str, risk_group: str = "", notes: str = "") -> str:
    b = _level(bsl)
    r = _level(risk_group)
    if (b is not None and b >= 2) or (r is not None and r >= 2):
        return "bsl_ge_2"
    if "risk_flag=review" in cell(notes):
        return "review"
    if b == 1 and r in (None, 1):
        return "low"
    return "review"


def feasibility(culture: str, risk: str) -> str:
    culture = culture.lower()
    if culture == "not_cultivable":
        return "heterologous"
    if risk == "bsl_ge_2":
        return "bsl_required"
    if risk == "review":
        return "review"
    if culture == "cultivable":
        return "direct"
    return "unknown"


def merge(master: list[dict], *batches: list[dict]) -> tuple[list[dict], dict]:
    by_genome: dict[str, dict] = {}
    for batch in batches:
        for row in batch:
            genome = cell(row.get("genome"))
            if genome:
                by_genome[genome] = row
    rows = []
    for m in master:
        genome = cell(m.get("genome"))
        row = {field: "unknown" for field in FIELDS}
        row.update({k: cell(v) for k, v in m.items()
                    if k in FIELDS and cell(v)})
        row["genome"] = genome
        row["organism"] = cell(m.get("organism")) or "unknown"
        row["phylum"] = cell(m.get("phylum")) or "unknown"
        source = by_genome.get(genome, {})
        for field in FIELDS:
            value = cell(source.get(field))
            if value and value.lower() not in ("", "nan", "none"):
                row[field] = value
        row["risk_flag"] = risk_flag(row["bsl"], row["risk_group"],
                                         row["notes"])
        row["culture_feasibility"] = feasibility(row["culture_status"],
                                                 row["risk_flag"])
        if not valid_accession(genome):
            row["notes"] = (f"species_level=yes (sin accesión de genoma); "
                            + row["notes"].replace(
                                "accesión inválida en la maestra",
                                "especie sin accesión de genoma")).strip("; ")
        row["batch"] = cell(m.get("batch"))
        row["candidate"] = cell(m.get("candidate"))
        row["lifestyle_expected"] = cell(m.get("lifestyle_expected")) or "unknown"
        rows.append(row)
    unsafe = [r for r in rows if r["risk_flag"] == "bsl_ge_2"
              and r["culture_feasibility"] == "direct"]
    summary = {
        "n_rows": len(rows),
        "n_batches": len(batches),
        "by_candidate": dict(Counter(r["candidate"] for r in rows)),
        "by_lifestyle": dict(Counter(r["lifestyle_curated"] for r in rows)),
        "by_culture": dict(Counter(r["culture_status"] for r in rows)),
        "by_risk": dict(Counter(r["risk_flag"] for r in rows)),
        "by_feasibility": dict(Counter(r["culture_feasibility"] for r in rows)),
        "n_with_source": sum(1 for r in rows if r["source"] != "unknown"),
        "n_with_url": sum(1 for r in rows if r["source_url"] != "unknown"),
        "n_species_only": sum(1 for r in rows
                              if not valid_accession(r["genome"])),
        "unsafe_direct_bsl2": len(unsafe),
        "unsafe_genomes": [r["genome"] for r in unsafe][:20],
        "note": ("unknown no es ausencia de riesgo; bsl unknown = review. "
                 "No se dan protocolos de cultivo para BSL>=2."),
    }
    return rows, summary


def write(path: Path, rows: list[dict]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=OUT_FIELDS, delimiter="\t",
                                extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def report(path: Path, summary: dict) -> None:
    lines = [
        "# Curación de ecología, cultivo y bioseguridad",
        "",
        f"{summary['n_rows']} genomas · {summary['n_batches']} lotes.",
        "",
        "> `unknown` no significa ausencia de riesgo. Si `bsl=unknown`, "
        "`risk_flag=review`; no se proponen cultivos para BSL≥2.",
        "",
        "## Cobertura",
        "",
        "| campo | valor |",
        "|---|---:|",
        f"| Filas | {summary['n_rows']} |",
        f"| Con fuente | {summary['n_with_source']} |",
        f"| Con URL | {summary['n_with_url']} |",
        f"| Filas de especie sin accesión de genoma | {summary['n_species_only']} |",
        f"| `lifestyle_curated` conocido | "
        f"{summary['n_rows'] - summary['by_lifestyle'].get('unknown', 0)} |",
        f"| `culture_status` conocido | "
        f"{summary['n_rows'] - summary['by_culture'].get('unknown', 0)} |",
        f"| `risk_flag` distinto de review | "
        f"{summary['by_risk'].get('low', 0) + summary['by_risk'].get('bsl_ge_2', 0)} |",
        f"| BSL≥2 con cultivo directo (debe ser 0) | "
        f"{summary['unsafe_direct_bsl2']} |",
        "",
        "## Distribuciones",
        "",
        "```json",
        json.dumps({k: summary[k] for k in ("by_lifestyle", "by_culture",
                                            "by_risk", "by_feasibility")},
                   ensure_ascii=False, indent=2),
        "```",
        "",
        "## Reglas",
        "",
        "- `bsl >= 2` → `risk_flag=bsl_ge_2`; nunca `culture_feasibility=direct`.",
        "- `bsl` desconocido → `review`; no asumir BSL-1.",
        "- `culture_status=not_cultivable` → `heterologous`.",
        "- Cada dato debe tener `source`, `source_url` y `retrieved_at`.",
        "",
    ]
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def selftest() -> str:
    master = [{"genome": "G1", "organism": "X", "phylum": "P",
               "batch": "A", "candidate": "yes",
               "lifestyle_expected": "free_living"}]
    batch = [{"genome": "G1", "lifestyle_curated": "pathogen",
              "culture_status": "cultivable", "bsl": "2",
              "source": "ABSA", "source_url": "https://example.org"}]
    rows, summary = merge(master, batch)
    assert rows[0]["risk_flag"] == "bsl_ge_2"
    assert rows[0]["culture_feasibility"] == "bsl_required"
    assert summary["unsafe_direct_bsl2"] == 0
    assert valid_accession("GCF_000006685.1_ASM668v1")
    assert not valid_accession("subtilis")
    return "curation merge OK"


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--master", type=Path, default=CUR / "genomes_master.tsv")
    ap.add_argument("--batch-a", type=Path, default=CUR / "curation_batch_A.tsv")
    ap.add_argument("--batch-b", type=Path, default=CUR / "curation_batch_B.tsv")
    ap.add_argument("--out", type=Path, default=CUR / "organism_curation.tsv")
    ap.add_argument("--docs", type=Path, default=ROOT / "docs")
    ap.add_argument("--selftest", action="store_true")
    args = ap.parse_args(argv)
    if args.selftest:
        print(selftest())
        return 0
    master = load(args.master)
    a = load(args.batch_a)
    b = load(args.batch_b)
    if not a and not b:
        raise SystemExit("No hay lotes A/B; ejecuta primero los agentes.")
    rows, summary = merge(master, a, b)
    write(args.out, rows)
    (CUR / "organism_curation_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8")
    report(args.docs / "ORGANISM_CURATION.md", summary)
    print(f"genomas {len(rows)} · con fuente {summary['n_with_source']} · "
          f"BSL≥2 directos {summary['unsafe_direct_bsl2']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
