"""Pruebas del cruce pocket × residuos catalíticos (117_pocket_catalytic_cross.py)."""
from __future__ import annotations

import importlib.util
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location(
    "sigma_pocket_catalytic_cross",
    ROOT / "scripts" / "sigma" / "117_pocket_catalytic_cross.py")
MOD = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
SPEC.loader.exec_module(MOD)


def _pocket(acc: str = "P1", residues: str = "A_107 A_108 A_109",
            score: str = "12.5", rank: str = "1") -> dict[str, str]:
    return {
        "accession": acc, "tier": "A", "genome": "g", "protein_id": "p",
        "pocket_rank": rank, "score": score, "residues": residues,
    }


def _hit(residues: str = "HIS_A_107,ASP_A_108", ec: str = "1.1.1.1",
         rmsd: float = 0.5, correct: bool = True, template: str = "1abc") -> dict:
    return {
        "residues": MOD.parse_matched_residues(residues),
        "template": template, "mcsa_id": "1", "ec": ec, "rmsd": rmsd,
        "log_evalue": -3.0, "predicted_correct": correct,
    }


def test_selftest():
    assert "OK" in MOD.selftest()


def test_parse_pocket_residues_ignores_bad_tokens():
    assert MOD.parse_pocket_residues("A_1 A_107") == {("A", 1), ("A", 107)}
    assert MOD.parse_pocket_residues("A_x B_2") == {("B", 2)}
    assert MOD.parse_pocket_residues("None") == set()
    assert MOD.parse_pocket_residues("A_1,A_2") == {("A", 1), ("A", 2)}


def test_parse_matched_residues_chain_and_number():
    assert MOD.parse_matched_residues("HIS_A_422,ASP_A_117") == {("A", 422), ("A", 117)}
    assert MOD.parse_matched_residues("HIS_A_422;ASP_B_117") == {("A", 422), ("B", 117)}
    assert MOD.parse_matched_residues("") == set()


def test_chain_mismatch_does_not_overlap():
    got = MOD.cross_pocket(_pocket(residues="A_107"), [_hit("HIS_B_107")])
    assert got["catalytic_overlap"] == 0
    assert got["pocket_type"] == "unknown"


def test_overlap_marks_catalytic_with_ec():
    got = MOD.cross_pocket(_pocket(), [_hit("HIS_A_107,ASP_A_108")])
    assert got["catalytic_overlap"] == 2
    assert got["catalytic_residues"] == "A_107;A_108"
    assert got["catalytic_ecs"] == "1.1.1.1"
    assert got["catalytic_templates"] == "1abc"
    assert got["pocket_type"] == "catalytic"
    assert got["enzymm_status"] == "hits"
    assert got["evidence_strength"] == "medium"
    assert got["notes"] == MOD.NOTE


def test_overlap_frac_and_strong():
    got = MOD.cross_pocket(
        _pocket(residues="A_107 A_108 A_109 A_110"),
        [_hit("HIS_A_107,ASP_A_108,GLU_A_109", correct=True)])
    assert got["catalytic_overlap"] == 3
    assert got["overlap_frac"] == "0.750"
    assert got["evidence_strength"] == "strong"
    assert got["predicted_correct"] is True


def test_no_scan_and_no_hits_are_distinct():
    assert MOD.cross_pocket(_pocket(), None)["enzymm_status"] == "no_scan"
    assert MOD.cross_pocket(_pocket(), [])["enzymm_status"] == "no_hits"
    assert MOD.cross_pocket(_pocket(), [])["catalytic_overlap"] == 0


def test_best_hit_is_the_one_with_most_overlap():
    hits = [
        _hit("HIS_A_107", ec="2.2.2.2", rmsd=0.1),
        _hit("HIS_A_107,ASP_A_108", ec="3.3.3.3", rmsd=0.9),
    ]
    got = MOD.cross_pocket(_pocket(), hits)
    assert got["catalytic_overlap"] == 2
    assert set(got["catalytic_ecs"].split(";")) == {"2.2.2.2", "3.3.3.3"}
    assert got["best_rmsd"] == "0.90000"


def test_multi_ec_cell_is_split():
    got = MOD.cross_pocket(_pocket(), [_hit("HIS_A_107", ec="3.1.3.5,3.6.1.45")])
    assert got["catalytic_ecs"] == "3.1.3.5;3.6.1.45"


def test_build_skips_malformed_accession():
    rows = MOD.build([_pocket("A_250 A_253"), _pocket("P1")], {"P1": [_hit()]})
    assert [r["accession"] for r in rows] == ["P1"]


def test_summary_counts():
    pockets = [_pocket("P1"), _pocket("P2", residues="B_5")]
    index = {"P1": [_hit("HIS_A_107")]}
    rows = MOD.build(pockets, index)
    summary = MOD.summarize(rows, len(pockets))
    assert summary["pockets_input"] == 2
    assert summary["pockets_crossed"] == 2
    assert summary["pockets_catalytic"] == 1
    assert summary["by_type"] == {"catalytic": 1, "unknown": 1}
    assert summary["by_enzymm_status"] == {"hits": 1, "no_scan": 1}
    assert summary["n_structures_with_hits"] == 1


def test_scanned_accessions(tmp_path: Path):
    lst = tmp_path / "query_pdbs.list"
    lst.write_text("/tmp/a/P1.pdb\n/tmp/a/P2.pdb\n\n", encoding="utf-8")
    assert MOD.scanned_accessions(lst) == {"P1", "P2"}
    assert MOD.scanned_accessions(tmp_path / "missing.list") == set()


def test_main_writes_outputs(tmp_path: Path):
    pockets = tmp_path / "pockets.tsv"
    pockets.write_text(
        "accession\ttier\tgenome\tprotein_id\tpocket_rank\tscore\tresidues\n"
        "P1\tA\tg\tp\t1\t12.5\tA_107 A_108\n"
        "P2\tB\tg\tp\t1\t1.0\tB_5\n", encoding="utf-8")
    enzymm = tmp_path / "enzymm.tsv"
    enzymm.write_text(
        "# Command: x\n"
        "query_id\ttemplate_pdb_id\ttemplate_mcsa_id\ttemplate_ec\trmsd\t"
        "log_evalue\tpredicted_correct\tmatched_residues\n"
        "P1\t1abc\t1\t1.1.1.1\t0.5\t-3.0\tTrue\tHIS_A_107\n", encoding="utf-8")
    (tmp_path / "query_pdbs.list").write_text(
        "/tmp/x/P1.pdb\n/tmp/x/P2.pdb\n", encoding="utf-8")
    out = tmp_path / "out"
    assert MOD.main(["--pockets", str(pockets), "--enzymm", str(enzymm),
                     "--out", str(out)]) == 0
    rows = (out / "pocket_catalytic_cross.tsv").read_text(encoding="utf-8")
    assert rows.startswith("accession\t")
    assert "P1" in rows and "catalytic" in rows
    summary = json.loads((out / "pocket_catalytic_cross_summary.json").read_text())
    assert summary["pockets_catalytic"] == 1
    assert summary["by_enzymm_status"] == {"hits": 1, "no_hits": 1}
    candidates = (out / "pocket_catalytic_candidates.tsv").read_text(encoding="utf-8")
    assert candidates.count("\n") == 2  # cabecera + 1 candidato
    report = (out / "pocket_catalytic_cross_report.md").read_text(encoding="utf-8")
    assert "hipótesis de sitio catalítico" in report
