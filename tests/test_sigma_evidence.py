"""Pruebas de evidencia sigma."""
from __future__ import annotations

import importlib.util
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location(
    "sigma_evidence", ROOT / "scripts" / "sigma" / "117_sigma_evidence.py")
MOD = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
SPEC.loader.exec_module(MOD)


def test_selftest():
    assert MOD.main(["--selftest"]) == 0


def test_counts():
    import csv
    pockets = list(csv.DictReader(
        open(ROOT / "data/sigma/structures/sigma_pockets_enriched.tsv"),
        delimiter="\t"))
    domains = list(csv.DictReader(
        open(ROOT / "data/sigma/structures/sigma_hmmer_domains.tsv"),
        delimiter="\t"))
    assert len(pockets) == 7895
    assert len({r["accession"] for r in pockets}) == 163
    assert len(domains) == 667
    assert sum(1 for r in domains if r["domain"] != "no_hit") == 639
