from webapp import pocket_compare as pc


def test_parse_p2rank():
    assert pc.p2rank_residues("A_11 A_20 A_138") == {"A:11", "A:20", "A:138"}


def test_parse_fpocket():
    assert pc.fpocket_residues("GLU11:A;ASP20:A;TRP138:A") == {"A:11", "A:20", "A:138"}


def test_best_match():
    p2 = {"residue_ids": "A_11 A_20 A_138"}
    fp = [{"pocket_id": 1, "residues": ["GLU11:A", "ASP20:A"]},
          {"pocket_id": 2, "residues": ["GLU11:A", "ASP20:A", "TRP138:A"]}]
    m = pc.best_match(p2, fp)
    assert m["fpocket_id"] == 2
    assert m["jaccard"] == 1.0
    assert m["shared"] == ["A:11", "A:138", "A:20"]
