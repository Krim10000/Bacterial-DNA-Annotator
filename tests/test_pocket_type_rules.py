from webapp.pocket_type_rules import classify_pocket


def test_catalytic():
    r = classify_pocket(catalytic_overlap=3, p2rank_score=8.0)
    assert r["pocket_type"] == "catalytic"
    assert "catalytic" in r["compatible_types"]
    assert r["confidence"] == "medium"


def test_multi_type():
    r = classify_pocket(catalytic_overlap=2, dna_contacts=1)
    assert r["pocket_type"] == "catalytic"
    assert set(r["compatible_types"]) == {"catalytic", "dna_binding"}


def test_unknown():
    r = classify_pocket()
    assert r["pocket_type"] == "unknown"
    assert r["confidence"] == "low"
    assert "no función confirmada" in r["notes"]
