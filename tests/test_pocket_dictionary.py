"""Pruebas del diccionario de bolsillos (105_build_pocket_dictionary.py)."""
from __future__ import annotations

import importlib.util
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location(
    "sigma_pocket_dictionary",
    ROOT / "scripts" / "sigma" / "105_build_pocket_dictionary.py")
MOD = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
SPEC.loader.exec_module(MOD)


def _pocket(acc: str, residues: str = "A_89 A_90 A_91",
            rank: str = "1") -> dict[str, str]:
    return {
        "accession": acc,
        "pocket_rank": rank,
        "score": "10.0",
        "probability": "0.9",
        "residue_ids": residues,
    }


def test_selftest():
    assert "OK" in MOD.selftest()


def test_parse_residue_ids():
    assert MOD.parse_residue_ids("A_1 A_107 A_12") == [
        ("A", 1), ("A", 107), ("A", 12)]
    assert MOD.parse_residue_ids("") == []
    assert MOD.parse_residue_ids("A_x B_2") == [("B", 2)]
    assert MOD.parse_residue_ids("A_1,A_2") == [("A", 1), ("A", 2)]


def test_feature_overlaps_and_types():
    residues = [("A", 10), ("A", 20)]
    features = [
        {"type": "Binding site", "start": 15, "end": 25},
        {"type": "Region", "start": 1, "end": 5},
        {"type": "Site", "start": 10, "end": 10},
    ]
    hits = MOD.feature_overlaps(residues, features)
    assert [h["type"] for h in hits] == ["Binding site", "Site"]
    assert MOD.feature_types(hits) == ["Binding site", "Site"]
    assert MOD.is_binding_feature("Binding site")
    assert MOD.is_binding_feature("Site")
    assert not MOD.is_binding_feature("Region")


def test_parse_ligand_field():
    assert MOD.parse_ligand_field("MG(2VPQ);ATP(4I94)") == [
        "ATP(4I94)", "MG(2VPQ)"]
    assert MOD.parse_ligand_field("MG(2VPQ),ATP(4I94)") == [
        "ATP(4I94)", "MG(2VPQ)"]
    assert MOD.parse_ligand_field("") == []


def test_parse_alphafill_hits_filters():
    rows = [
        {"uniprot": "p1", "ligand": "MG", "pdb_id": "1abc", "clash": "0",
         "error": ""},
        {"uniprot": "P1", "ligand": "ATP", "pdb_id": "2def", "clash": "25",
         "error": ""},
        {"uniprot": "P2", "ligand": "ZN", "pdb_id": "3ghi", "clash": "0",
         "error": "boom"},
        {"uniprot": "P3", "ligand": "CA", "pdb_id": "", "clash": "",
         "error": ""},
    ]
    parsed = MOD.parse_alphafill_hits(rows, max_clash=20)
    assert parsed == {"P1": ["MG(1abc)"], "P3": ["CA"]}


def test_parse_pdb_hetatm_excludes_water():
    pdb = "\n".join([
        "ATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00  0.00           C",
        "HETATM    2  FE  HEM A 501       1.000   1.000   1.000  1.00  0.00          FE",
        "HETATM    3  O   HOH A 601       2.000   2.000   2.000  1.00  0.00           O",
        "HETATM    4 ZN    ZN B 301       3.000   3.000   3.000  1.00  0.00          ZN",
    ])
    assert MOD.parse_pdb_hetatm(pdb) == ["HEM(A_501)", "ZN(B_301)"]


def test_classify_pocket():
    assert MOD.classify_pocket(["MG(1abc)"], ["Binding site"]) == (
        "pocket_ligand_and_site", "high")
    assert MOD.classify_pocket(["MG(1abc)"], ["Region"]) == (
        "pocket_ligand_and_site", "medium")
    assert MOD.classify_pocket(["MG(1abc)"], []) == (
        "pocket_ligand", "low")
    assert MOD.classify_pocket([], ["Binding site"]) == (
        "pocket_site", "medium")
    assert MOD.classify_pocket([], ["Region"]) == (
        "pocket_site", "low")
    assert MOD.classify_pocket([], []) == ("pocket_only", "low")


def test_build_evidence():
    assert MOD.build_evidence(
        ["alphafill"], "1abc", "", ["Binding site"], True, True
    ) == "p2rank;ligand:alphafill;foldseek_template;uniprot_site_pocket"
    assert MOD.build_evidence(
        [], MOD.NA, "", [], False, False
    ) == "p2rank;catalog_missing"
    assert MOD.build_evidence(
        [], MOD.NA, "", [], True, True
    ) == "p2rank;uniprot_site_protein_no_overlap"


def test_build_rows_synthetic_join(tmp_path: Path):
    catalog = [{"accession": "P06709", "genome": "GCF_X",
                "protein_id": "pid_1"}]
    structure_features = [{"accession": "P06709", "foldseek_top": ""}]
    five_filters = [{
        "uniprot": "P06709",
        "foldseek_top": "1bia",
        "enzymm_templates": "1bia",
        "alphafill_ligands": "BIO(1BIA)",
    }]
    sites = [{
        "acc": "P06709",
        "features": [{"type": "Binding site", "start": 89, "end": 91}],
    }]
    rows = MOD.build_rows(
        [_pocket("P06709")], catalog, structure_features, five_filters,
        [], sites, tmp_path)
    assert len(rows) == 1
    row = rows[0]
    assert row["genome"] == "GCF_X"
    assert row["protein_id"] == "pid_1"
    assert row["ligand"] == "BIO(1BIA)"
    assert row["foldseek_top"] == "1bia"
    assert row["uniprot_feature_types"] == "Binding site"
    assert row["status"] == "pocket_ligand_and_site"
    assert row["confidence"] == "high"
    assert "uniprot_site_pocket" in row["evidence"]
    assert row["evidence"].startswith("p2rank;ligand:alphafill")


def test_build_rows_protein_feature_without_overlap(tmp_path: Path):
    sites = [{
        "acc": "P06709",
        "features": [{"type": "Binding site", "start": 200, "end": 210}],
    }]
    rows = MOD.build_rows(
        [_pocket("P06709", residues="A_89 A_90")], [], [], [], [], sites,
        tmp_path)
    row = rows[0]
    assert row["uniprot_feature_types"] == MOD.NA
    assert row["status"] == "pocket_only"
    assert "uniprot_site_protein_no_overlap" in row["evidence"]
    assert row["genome"] == MOD.NA
    assert "catalog_missing" in row["evidence"]


def test_build_rows_real_enriched_accession(tmp_path: Path):
    """El join real con FIVE_FILTERS produce ligando y Foldseek."""
    five_filter_rows = MOD._read_tsv(MOD.DEFAULT_FIVE_FILTERS)
    enriched = [r for r in five_filter_rows
                if r.get("alphafill_ligands") and r.get("foldseek_top")]
    assert enriched
    source = enriched[0]
    acc = source["uniprot"].upper()
    rows = MOD.build_rows(
        [_pocket(acc)], [], [], five_filter_rows, [], [], tmp_path)
    row = rows[0]
    assert row["ligand"] != MOD.NA
    assert row["foldseek_top"] == source["foldseek_top"].lower()
    assert "ligand:alphafill" in row["evidence"]
    assert row["status"] == "pocket_ligand"


def test_build_rows_real_uniprot_site(tmp_path: Path):
    """El join real con uniprot_sites.json produce feature solapada."""
    sites_data = json.loads(MOD.DEFAULT_UNIPROT_SITES.read_text(encoding="utf-8"))
    with_features = [r for r in sites_data if r.get("features")]
    assert with_features
    record = with_features[0]
    feature = next(f for f in record["features"] if f.get("start") is not None)
    pos = int(feature["start"])
    rows = MOD.build_rows(
        [_pocket(record["acc"], residues=f"A_{pos}")],
        [], [], [], [], sites_data, tmp_path)
    row = rows[0]
    assert row["uniprot_feature_types"] != MOD.NA
    assert "uniprot_site_pocket" in row["evidence"]


def test_build_real_pilot():
    result = MOD.build_dictionary()
    rows, summary = result["rows"], result["summary"]
    pocket_rows = MOD._read_tsv(MOD.DEFAULT_POCKETS)

    assert len(rows) == len(pocket_rows)
    assert summary["n_rows"] == len(rows)
    assert summary["n_structures"] == len({r["accession"] for r in rows})
    assert summary["n_rows"] >= 48
    assert set(rows[0]) == set(MOD.COLS)

    for row in rows:
        assert row["evidence"].startswith("p2rank")
        assert row["confidence"] in {"high", "medium", "low"}
        assert row["status"] in {
            "pocket_only", "pocket_site", "pocket_ligand",
            "pocket_ligand_and_site",
        }
        for col in ("accession", "genome", "protein_id", "pocket_rank",
                    "score", "probability", "residues"):
            assert row[col]

    # No se inventa función: el diccionario no nombra actividades.
    text = json.dumps(rows, ensure_ascii=False).lower()
    for banned in ("peroxidase", "peroxidasa", "catalasa", "esterasa"):
        assert banned not in text


def test_summary_and_report_consistency():
    result = MOD.build_dictionary()
    summary = result["summary"]
    report = MOD.render_report(summary)
    assert f"| Pockets | {summary['n_rows']} |" in report
    assert f"| Estructuras | {summary['n_structures']} |" in report
    assert "No asigna función" in report
    assert summary["status_counts"]
    assert summary["confidence_counts"]


def test_write_tsv_uses_not_available(tmp_path: Path):
    out = tmp_path / "pocket_candidates.tsv"
    MOD.write_tsv(out, [{"accession": "A0PMY7", "ligand": ""}], MOD.COLS)
    text = out.read_text(encoding="utf-8")
    lines = text.splitlines()
    assert lines[0].split("\t") == MOD.COLS
    assert len(lines) == 2
    values = dict(zip(lines[0].split("\t"), lines[1].split("\t")))
    assert values["accession"] == "A0PMY7"
    assert values["ligand"] == MOD.NA
    assert values["status"] == MOD.NA


def test_main_writes_three_outputs(tmp_path: Path):
    assert MOD.main(["--out", str(tmp_path)]) == 0
    tsv = tmp_path / "pocket_candidates.tsv"
    summary_path = tmp_path / "pocket_candidates_summary.json"
    report_path = tmp_path / "pocket_candidates_report.md"
    assert tsv.exists() and summary_path.exists() and report_path.exists()

    rows = MOD._read_tsv(tsv)
    summary = json.loads(summary_path.read_text(encoding="utf-8"))
    assert summary["n_rows"] == len(rows)
    assert summary["n_structures"] == len({r["accession"] for r in rows})
    assert "No asigna función" in report_path.read_text(encoding="utf-8")
    assert not list(tmp_path.glob("*.pdb"))
