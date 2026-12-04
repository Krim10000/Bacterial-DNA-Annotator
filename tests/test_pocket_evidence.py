from webapp.pocket_evidence import OUTPUT_FIELDS, from_fpocket, from_p2rank, record


def test_contract_fields():
    r = record(genome="g", gene_id="gn", protein_id="p", pocket_id="pocket1",
               source="p2rank")
    assert list(r) == OUTPUT_FIELDS
    assert r["aspect"] == "structure"
    assert r["source"] == "p2rank"
    assert "no confirma" in r["notes"]


def test_from_p2rank():
    r = from_p2rank(genome="g", gene_id="gn", protein_id="p",
                    pocket={"name": "pocket1", "score": "6.37",
                            "residue_ids": "A_11 A_20"})
    assert r["term_id"] == "p2rank:pocket1"
    assert r["p2rank_score"] == 6.37
    assert r["residues"] == "A_11 A_20"


def test_from_fpocket():
    r = from_fpocket(genome="g", gene_id="gn", protein_id="p",
                     pocket={"pocket_id": 1, "residues": ["GLU11:A"]})
    assert r["term_id"] == "fpocket:1"
    assert r["residues"] == "GLU11:A"
    assert r["p2rank_score"] is None
