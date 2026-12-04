from pathlib import Path
from modules.de_novo_tfbs.module import build


def test_build(tmp_path: Path):
    out = tmp_path / "out"; d = out / "sigma_general" / "g"; d.mkdir(parents=True)
    (d / "promoter_candidates.tsv").write_text(
        "operon_id\tcontig\tstrand\ttss\twindow_start\twindow_end\ttreemm_motif\n"
        "o1\tc\t+\t1\t1\t9\ttreemm:2\n", encoding="utf-8")
    r = build(tmp_path / "data", out, "g")
    assert r["n_rows"] == 1
    assert r["rows"][0]["claim_level"] == "de_novo_motif"
