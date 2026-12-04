"""Catálogo primero: índice, reutilización y análisis bajo demanda."""
from __future__ import annotations

import csv
from pathlib import Path

import pytest

from webapp import function_catalog as FC

SEQ = ("MKKMQSIVLALSLVLVAPMAAQAAEITLVPSVKLQIGDRDNRGYYWDGGHWRDHGWWKQHYEWRGNRWHLH"
       "GPPPPPRHHKKAPHDHHGGHGPGKHHR")


def _write(path: Path, header: list[str], rows: list[list[str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.writer(fh, delimiter="\t")
        writer.writerow(header)
        writer.writerows(rows)


@pytest.fixture()
def catalog(tmp_path: Path) -> tuple[Path, Path]:
    data = tmp_path / "data"
    out = tmp_path / "out"
    faa = data / "annotations_ab_initio" / "G1" / "proteins.faa"
    faa.parent.mkdir(parents=True)
    faa.write_text(f">P1 protein\n{SEQ}\n", encoding="utf-8")
    _write(data / "sigma/structures/kaggler_catalog.tsv",
           ["accession", "genome", "protein_id", "length"],
           [["A0TEST", "G1", "P1", "98"]])
    pdb = data / "metabolism/targets/esmfold_kaggle/A0TEST.pdb"
    pdb.parent.mkdir(parents=True)
    lines = []
    for index, aa in enumerate(SEQ, 1):
        aa3 = {"M": "MET", "K": "LYS", "A": "ALA", "L": "LEU", "S": "SER",
               "V": "VAL", "P": "PRO", "Q": "GLN", "I": "ILE", "T": "THR",
               "E": "GLU", "G": "GLY", "D": "ASP", "R": "ARG", "N": "ASN",
               "Y": "TYR", "W": "TRP", "H": "HIS", "F": "PHE", "C": "CYS"}[aa]
        lines.append(f"ATOM  {index:5d}  CA  {aa3} A{index:4d}       0.000   0.000   0.000  1.00 80.00           C")
    pdb.write_text("\n".join(lines) + "\n", encoding="utf-8")
    _write(data / "metabolism/targets/structure_catalog.tsv",
           ["accession", "source", "plddt", "ptm", "path", "status"],
           [["A0TEST", "ESMFold", "0.8", "0.7",
             "data/metabolism/targets/esmfold_kaggle/A0TEST.pdb", "ok"]])
    _write(data / "metabolism/targets/UNCHAR_AFDB_PRESENT_filters.tsv",
           ["uniprot", "genome", "protein_id", "description"],
           [["A0TEST", "G1", "P1", "proteína de prueba"]])
    _write(data / "sigma/structures/pocket_candidates_enriched.tsv",
           ["accession", "pocket_rank", "score", "probability", "residues",
            "evidence", "status"],
           [["A0TEST", "1", "70.0", "0.9", "A_1 A_2", "p2rank", "pocket_only"]])
    _write(data / "sigma/structures/pocket_metal_curated.tsv",
           ["accession", "pocket_rank", "ions", "metal_residues", "sources",
            "max_confidence", "n_metal_overlap"],
           [["A0TEST", "1", "Zn", "A_2", "uniprot", "high", "1"]])
    _write(data / "sigma/structures/pocket_lmetalsite.tsv",
           ["accession", "pocket_rank", "lmetalsite_metals",
            "lmetalsite_residues", "lmetalsite_max_prob", "has_lmetalsite_site"],
           [["A0TEST", "1", "CA;MG", "A_2", "0.88", "True"]])
    _write(data / "sigma/structures/pocket_multievidence_v3.tsv",
           ["accession"], [["A0TEST"]])
    return data, out


def test_indice_y_lookup_exacto(catalog):
    data, out = catalog
    path = FC.build_structure_index(data, out)
    assert path.is_file()
    index = FC.load_sequence_index(out)
    assert len(index) == 1
    result = FC.lookup_sequence(SEQ, data, out)
    assert result["match"] == "exact" and result["found"] is True
    assert result["accession"] == "A0TEST"
    assert result["catalog"]["structure"]["source"] == "ESMFold"
    assert result["catalog"]["pockets"][0]["score"] == 70.0
    assert result["catalog"]["metals"]["evidence_level"] == "curado"
    assert result["catalog"]["metals"]["curated"][0]["ions"] == "Zn"


def test_lookup_sin_coincidencia(catalog):
    data, out = catalog
    FC.build_structure_index(data, out)
    result = FC.lookup_sequence("A" * 60, data, out)
    assert result["match"] == "none" and result["found"] is False


def test_parse_p2rank_y_lmetalsite(tmp_path):
    pred = tmp_path / "x_predictions.csv"
    pred.write_text("rank,score,probability,residue_ids\n"
                    "1,50.0,0.9,\"A_1 A_2\"\n", encoding="utf-8")
    rows = FC.parse_p2rank(pred)
    assert rows and rows[0]["score"] == 50.0
    lmet = tmp_path / "l.csv"
    lmet.write_text(
        "ID,ZN_prob,ZN_pred,CA_prob,CA_pred,MG_prob,MG_pred,MN_prob,MN_pred\n"
        "query,\"0.1,0.8,0.2\",\"0,1,0\",\"0.1,0.2,0.3\",\"0,0,0\","
        "\"0.1,0.1,0.1\",\"0,0,0\",\"0.1,0.1,0.1\",\"0,0,0\"\n",
        encoding="utf-8")
    parsed = FC._parse_lmetalsite_csv(lmet)
    assert parsed["ok"] and "ZN" in parsed["ions"]
    assert parsed["ions"]["ZN"]["sites"] == [2]


def test_analyze_new_structure_usa_pockets_y_metales(monkeypatch, tmp_path):
    monkeypatch.setattr(FC, "run_p2rank", lambda pdb, out, timeout=900: {
        "ok": True, "pockets": [{"rank": "1", "score": 10.0}]})
    monkeypatch.setattr(FC, "run_lmetalsite", lambda seq, out, timeout=3600: {
        "ok": True, "ions": {"ZN": {"max_probability": 0.8, "sites": [2]}}})
    result = FC.analyze_new_structure(SEQ, tmp_path / "x.pdb", tmp_path, tmp_path,
                                      run_pockets=True, run_metals=True)
    assert result["pockets"][0]["score"] == 10.0
    assert result["metals"]["evidence_level"] == "predicho"
    assert result["found"] is True


def test_species_proteins_estado_plegada_identificada(catalog):
    data, out = catalog
    FC.build_structure_index(data, out)
    rows = FC.species_proteins(data, "G1", out)
    assert len(rows) == 1
    row = rows[0]
    assert row["protein_id"] == "P1"
    assert row["length"] == 98
    assert row["folded"] is True
    assert row["accession"] == "A0TEST"


def test_species_proteins_sin_estructura_ni_funcion(tmp_path):
    data = tmp_path / "data"
    out = tmp_path / "out"
    fasta = data / "annotations_ab_initio" / "G2" / "proteins.faa"
    fasta.parent.mkdir(parents=True)
    fasta.write_text(">Q1 hypothetical protein\n" + "M" * 80 + "\n",
                     encoding="utf-8")
    rows = FC.species_proteins(data, "G2", out)
    assert len(rows) == 1
    assert rows[0]["folded"] is False
    assert rows[0]["identified"] is False


def test_registro_persistente_de_analisis(tmp_path):
    seq = "M" * 80
    assert FC.last_analysis(tmp_path, seq) is None
    record = FC.record_analysis(
        tmp_path, seq, genome="G1", protein_id="P1", match="exact",
        found=True, product="proteína de prueba", accession="A0TEST",
        source="test")
    assert record["analyzed_at"]
    saved = FC.last_analysis(tmp_path, seq)
    assert saved["protein_id"] == "P1"
    assert saved["product"] == "proteína de prueba"
    path = FC.analysis_registry_path(tmp_path)
    assert path.is_file()
    # Sobrescribir con forced deja constancia.
    second = FC.record_analysis(tmp_path, seq, protein_id="P1",
                                match="homolog", found=False, forced=True)
    assert FC.last_analysis(tmp_path, seq)["match"] == "homolog"
    assert second["forced"] is True
