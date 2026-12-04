"""Cruce EnzyMM × bolsillos y plantillas M-CSA compartidas."""
from __future__ import annotations

from webapp import analysis_jobs
from webapp import structure_cross as SC


def test_cruce_hit_con_bolsillo():
    hits = [{
        "template_mcsa_id": "1", "template_pdb_id": "1b73",
        "template_ec": "5.1.1.3", "rmsd": "0.8",
        "matched_residues": "ASP_A_8,HIS_A_10,GLU_A_12",
    }]
    p2 = [{"rank": "1", "score": 70, "residues": "A_8 A_9 A_10 A_11"}]
    fp = [{"pocket_id": 2, "score": 0.9,
           "residues": ["ASP8:A", "HIS10:A", "GLU12:A"]}]
    rows = SC.cross_hits(hits, p2, fp)
    assert len(rows) == 1
    row = rows[0]
    assert row["catalytic_overlap"] == 3
    assert row["pocket_source"] == "fpocket"
    assert row["finding"].startswith("hit M-CSA dentro")
    assert row["mcsa_roles"]
    assert row["cofactors"]


def test_plantillas_compartidas():
    results = [
        {"protein_id": "P1", "tools": {"enzymm": {"hits": [
            {"template_mcsa_id": "1", "template_ec": "5.1.1.3", "rmsd": "0.8",
             "matched_residues": "ASP_A_8"}]}}, "cross": []},
        {"protein_id": "P2", "tools": {"enzymm": {"hits": [
            {"template_mcsa_id": "1", "template_ec": "5.1.1.3", "rmsd": "1.2",
             "matched_residues": "ASP_A_80"}]}}, "cross": []},
    ]
    shared = SC.shared_templates(results)
    assert len(shared) == 1
    assert shared[0]["n_proteins"] == 2
    assert shared[0]["best_rmsd"] == 0.8
    findings = SC.interesting_findings(results)
    assert any("M-CSA 1" in line for line in findings)


def test_parsers_residuos():
    assert SC.parse_matched_residues("HIS_A_422,ASP_A_117") == {
        ("A", 422), ("A", 117)}
    assert SC.parse_pocket_residues("A_101 A_102") == {
        ("A", 101), ("A", 102)}
    assert SC.parse_pocket_residues("ALA12:A") == {("A", 12)}


def test_alphafill_requiere_accesion():
    from webapp import function_catalog as FC

    result = FC.run_alphafill("")
    assert result["ok"] is False
    assert "accesión" in result["error"]


def test_analysis_tools_incluye_fpocket_y_alphafill():
    assert "fpocket" in analysis_jobs.TOOLS
    assert "alphafill" in analysis_jobs.TOOLS
