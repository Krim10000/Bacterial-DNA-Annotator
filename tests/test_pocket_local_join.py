"""Pruebas del join de pLDDT local al diccionario (109)."""
from __future__ import annotations

import importlib.util
import json
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location(
    "join_local_plddt",
    ROOT / "scripts" / "sigma" / "109_join_local_plddt.py")
MOD = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
SPEC.loader.exec_module(MOD)

CANDIDATES = ROOT / "data" / "sigma" / "structures" / "pocket_candidates.tsv"
PLDDT = ROOT / "data" / "sigma" / "structures" / "pocket_local_plddt.tsv"

CANDIDATE_COLUMNS = (
    "accession", "genome", "protein_id", "pocket_rank", "score",
    "probability", "residues", "ligand", "foldseek_top",
    "uniprot_feature_types", "evidence", "confidence", "status",
)
PLDDT_COLUMNS = (
    "accession", "tier", "pocket_rank", "score", "n_residues", "n_found",
    "local_plddt_mean", "local_plddt_min", "local_plddt_max", "local_class",
    "status",
)


def _write_tsv(path: Path, rows: list[dict], columns) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    lines = ["\t".join(columns)]
    for row in rows:
        lines.append("\t".join(str(row.get(column, ""))
                               for column in columns))
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def _candidates() -> list[dict]:
    return [
        {"accession": "P1", "genome": "G1", "protein_id": "prot_1",
         "pocket_rank": "1", "score": "9.5", "probability": "0.9",
         "residues": "A_1 A_2 A_3", "ligand": "not_available",
         "foldseek_top": "1abc", "uniprot_feature_types": "Binding site",
         "evidence": "p2rank;foldseek_template", "confidence": "low",
         "status": "pocket_only"},
        {"accession": "P1", "genome": "G1", "protein_id": "prot_1",
         "pocket_rank": "2", "score": "2.0", "probability": "0.2",
         "residues": "A_9", "ligand": "not_available",
         "foldseek_top": "not_available",
         "uniprot_feature_types": "not_available", "evidence": "p2rank",
         "confidence": "low", "status": "pocket_only"},
        {"accession": "P2", "genome": "G2", "protein_id": "prot_2",
         "pocket_rank": "1", "score": "5.0", "probability": "0.5",
         "residues": "B_5", "ligand": "MG(1abc)",
         "foldseek_top": "1abc", "uniprot_feature_types": "Region",
         "evidence": "p2rank;ligand:alphafill", "confidence": "low",
         "status": "pocket_ligand"},
    ]


def _plddt() -> list[dict]:
    return [
        {"accession": "P1", "tier": "C", "pocket_rank": "1",
         "score": "9.5", "n_residues": "3", "n_found": "3",
         "local_plddt_mean": "0.86", "local_plddt_min": "0.80",
         "local_plddt_max": "0.92", "local_class": "high",
         "status": "local_plddt_ok"},
        {"accession": "P2", "tier": "A", "pocket_rank": "1",
         "score": "5.0", "n_residues": "1", "n_found": "1",
         "local_plddt_mean": "0.62", "local_plddt_min": "0.62",
         "local_plddt_max": "0.62", "local_class": "low",
         "status": "local_plddt_ok"},
    ]


def test_selftest():
    assert "OK" in MOD.selftest()


def test_join_key_normalizes_accession_and_rank():
    assert MOD.join_key({"accession": " p1 ", "pocket_rank": "1.0"}) == (
        "P1", "1")
    assert MOD.join_key({"accession": "P1", "pocket_rank": "x"}) == ("P1", "x")
    assert MOD.normalize_class("HIGH") == "high"
    assert MOD.normalize_class("raro") == MOD.NA


def test_enrich_rows_adds_local_fields_and_keeps_original():
    rows, meta = MOD.enrich_rows(_candidates(), _plddt())
    assert meta["n_matched"] == 2
    assert meta["n_unmatched"] == 1
    assert meta["n_plddt_rows"] == 2

    first = rows[0]
    assert first["accession"] == "P1"
    assert first["pocket_rank"] == "1"
    assert first["score"] == "9.5"
    assert first["tier"] == "C"
    assert first["local_class"] == "high"
    assert first["local_plddt_mean"] == "0.86"
    assert first["local_n_found"] == 3
    # La fila de entrada no se muta.
    assert "tier" not in _candidates()[0]

    unmatched = rows[1]
    assert unmatched["tier"] == MOD.NA
    assert unmatched["local_class"] == MOD.NA
    assert unmatched["local_n_found"] == 0

    third = rows[2]
    assert third["tier"] == "A"
    assert third["local_class"] == "low"


def test_duplicate_plddt_keys_first_wins():
    duplicated = _plddt() + [{
        "accession": "p1", "tier": "A", "pocket_rank": "1",
        "n_found": "1", "local_plddt_mean": "0.1", "local_class": "low",
    }]
    rows, meta = MOD.enrich_rows(_candidates(), duplicated)
    assert meta["n_duplicate_plddt_keys"] == 1
    assert rows[0]["local_class"] == "high"


def test_missing_plddt_table_marks_not_available(tmp_path: Path):
    pockets = tmp_path / "candidates.tsv"
    _write_tsv(pockets, _candidates(), CANDIDATE_COLUMNS)
    result = MOD.build(pockets, tmp_path / "no_existe.tsv")
    summary = result["summary"]
    assert summary["n_matched"] == 0
    assert summary["n_unmatched"] == 3
    assert summary["local_class_counts"][MOD.NA] == 3
    assert all(row["local_class"] == MOD.NA for row in result["rows"])


def test_build_and_write_outputs_do_not_touch_dictionary(tmp_path: Path):
    pockets = tmp_path / "in" / "pocket_candidates.tsv"
    plddt = tmp_path / "in" / "pocket_local_plddt.tsv"
    _write_tsv(pockets, _candidates(), CANDIDATE_COLUMNS)
    _write_tsv(plddt, _plddt(), PLDDT_COLUMNS)
    before = pockets.read_bytes()

    result = MOD.build(pockets, plddt)
    out = tmp_path / "out"
    paths = MOD.write_outputs(result["rows"], result["summary"], out)

    assert pockets.read_bytes() == before
    assert paths["tsv"].is_file()
    assert paths["summary"].is_file()
    assert paths["report"].is_file()

    header = paths["tsv"].read_text(encoding="utf-8").splitlines()[0]
    assert header.split("\t") == MOD.COLS
    body = paths["tsv"].read_text(encoding="utf-8").splitlines()[1:]
    assert len(body) == 3

    summary = json.loads(paths["summary"].read_text(encoding="utf-8"))
    assert summary["n_rows"] == 3
    assert summary["n_matched"] == 2
    assert summary["c_local_alto"] == 1
    assert summary["local_class_counts"]["high"] == 1
    assert summary["local_class_counts"]["low"] == 1
    assert summary["local_class_counts"][MOD.NA] == 1

    report = paths["report"].read_text(encoding="utf-8")
    assert "C_local_alto" in report
    assert "pocket_candidates.tsv" in report
    assert "no se modifica" in report


def test_main_writes_and_returns_zero(tmp_path: Path):
    pockets = tmp_path / "pocket_candidates.tsv"
    plddt = tmp_path / "pocket_local_plddt.tsv"
    _write_tsv(pockets, _candidates(), CANDIDATE_COLUMNS)
    _write_tsv(plddt, _plddt(), PLDDT_COLUMNS)
    out = tmp_path / "out"
    code = MOD.main(["--pockets", str(pockets), "--plddt", str(plddt),
                     "--out", str(out)])
    assert code == 0
    assert (out / "pocket_candidates_enriched.tsv").is_file()
    assert (out / "pocket_candidates_enriched_summary.json").is_file()
    assert (out / "pocket_candidates_enriched_report.md").is_file()


def test_main_missing_dictionary_returns_two(tmp_path: Path):
    code = MOD.main(["--pockets", str(tmp_path / "no.tsv"),
                     "--plddt", str(tmp_path / "no_plddt.tsv"),
                     "--out", str(tmp_path / "out")])
    assert code == 2
    assert not (tmp_path / "out" / "pocket_candidates_enriched.tsv").exists()


@pytest.mark.skipif(not (CANDIDATES.is_file() and PLDDT.is_file()),
                    reason="corte real de pockets/pLDDT no disponible")
def test_real_cut_numbers():
    result = MOD.build(CANDIDATES, PLDDT)
    summary = result["summary"]
    if summary["n_rows"] != 6738:
        pytest.skip(f"corte distinto: {summary['n_rows']} pockets")
    assert summary["n_structures"] == 1468
    assert summary["n_unmatched"] == 0
    assert summary["local_class_counts"] == {
        "high": 4880, "medium": 769, "low": 1089, "not_available": 0}
    assert summary["by_tier_local_class"]["C"]["high"] == 253
    assert summary["c_local_alto"] == 253
    # Verificación independiente del resumen.
    assert sum(1 for row in result["rows"]
               if row["tier"] == "C"
               and row["local_class"] == "high") == 253
    assert MOD._fmt(4880) == "4.880"
