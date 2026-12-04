"""Benchmark de casos documentados de supercoiling."""
from __future__ import annotations

import csv
from pathlib import Path

from modules.dna_supercoiling.benchmark import evaluate, write_report


def _write(path: Path, fields: list[str], rows: list[dict[str, str]]) -> None:
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, delimiter="\t", fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def test_evaluate_matches_gene_and_top_k(tmp_path: Path):
    candidates = tmp_path / "candidates.tsv"
    _write(candidates, [
        "region_id", "left_gene", "right_gene", "operon_left", "operon_right",
        "status", "tier", "score",
    ], [
        {"region_id": "i1", "left_gene": "gyrA", "right_gene": "x",
         "operon_left": "op1", "operon_right": "", "status": "candidate",
         "tier": "A_twin_domain", "score": "4.0"},
        {"region_id": "i2", "left_gene": "y", "right_gene": "z",
         "operon_left": "", "operon_right": "", "status": "no_evidence",
         "tier": "B_context", "score": "1.0"},
    ])
    cases = tmp_path / "cases.tsv"
    _write(cases, [
        "case_id", "genome", "gene", "operon", "region_id", "condition",
        "direction", "measure", "value", "method", "pmid", "doi", "evidence",
    ], [
        {"case_id": "c1", "genome": "k12", "gene": "gyrA", "operon": "",
         "region_id": "", "condition": "", "direction": "", "measure": "",
         "value": "", "method": "", "pmid": "", "doi": "", "evidence": ""},
        {"case_id": "c2", "genome": "k12", "gene": "missing", "operon": "",
         "region_id": "", "condition": "", "direction": "", "measure": "",
         "value": "", "method": "", "pmid": "", "doi": "", "evidence": ""},
    ])
    report = evaluate(cases, candidates, top_k=1)
    assert report["cases"] == 2
    assert report["hits"] == 1
    assert report["rows"][0]["hit"] == "yes"
    assert report["rows"][1]["hit"] == "no"
    out = write_report(tmp_path / "report.tsv", report)
    assert out.exists()
