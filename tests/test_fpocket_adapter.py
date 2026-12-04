from webapp import fpocket_adapter as fa


INFO = """Pocket 1 :
\tScore : \t0.200
\tDruggability Score : \t0.133
\tNumber of Alpha Spheres : \t127
\tTotal SASA : \t375.251
\tPolar SASA : \t176.804
\tApolar SASA : \t198.447
\tVolume : \t1623.394
\tMean local hydrophobic density : \t10.000
\tHydrophobicity score:\t11.152
\tCharge score : \t0
\tFlexibility : \t0.127

Pocket 2 :
\tScore : \t0.132
\tDruggability Score : \t0.184
\tVolume : \t348.220
"""


def test_parse_info():
    p = fa.parse_info(INFO)
    assert len(p) == 2
    assert p[0]["pocket_id"] == 1
    assert p[0]["score"] == 0.2
    assert p[0]["volume"] == 1623.394
    assert p[0]["alpha_spheres"] == 127
    assert p[1]["pocket_id"] == 2
    assert p[1]["druggability"] == 0.184


def test_parse_empty():
    assert fa.parse_info("no pockets") == []


def test_parse_pocket_atoms(tmp_path):
    p = tmp_path / "pocket1_atm.pdb"
    p.write_text(
        "ATOM      1  CA  GLU A  11      0.000   0.000   0.000  1.00  0.00           C\n"
        "ATOM      2  CB  GLU A  11      1.000   0.000   0.000  1.00  0.00           C\n"
        "ATOM      3  CA  ASP A  20      2.000   0.000   0.000  1.00  0.00           C\n")
    r = fa.parse_pocket_atoms(p)
    assert r == ["GLU11:A", "ASP20:A"]
