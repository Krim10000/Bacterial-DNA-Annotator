from webapp import credits


def test_go_and_goa_are_credited():
    names = {c["name"]: c for c in credits.CREDITS}
    assert "Gene Ontology (GO)" in names
    assert "GOA / UniProt-GO" in names
    assert "CC BY 4.0" in names["Gene Ontology (GO)"]["license"]
    assert "2026-07-26" in names["Gene Ontology (GO)"]["cite"]
    assert "gene_go.tsv" in names["Gene Ontology (GO)"]["use"]


def test_lmetalsite_and_mib2_are_credited():
    names = {c["name"]: c for c in credits.CREDITS}
    assert "LMetalSite" in names
    assert "MIB2" in names
    assert "10.1093/bib/bbac444" in names["LMetalSite"]["cite"]
    assert "CC BY-NC-ND" in names["LMetalSite"]["license"]
    assert "10.1093/bioinformatics/btac534" in names["MIB2"]["cite"]
    assert "sin licencia explícita" in names["MIB2"]["license"]
    assert "lmetalsite" in credits.SHORT
    assert "mib2" in credits.SHORT
