"""Pruebas del clustering estructural Foldseek (script 111)."""
from __future__ import annotations

import importlib.util
import json
import shutil
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location(
    "foldseek_clusters", ROOT / "scripts" / "sigma" / "111_foldseek_clusters.py")
MOD = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
SPEC.loader.exec_module(MOD)

FOLDSEEK = shutil.which("foldseek")
NICE = shutil.which("nice")

PDB3 = (
    "ATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00 85.00\n"
    "ATOM      2  CA  GLY A   2       1.000   0.000   0.000  1.00 75.00\n"
    "ATOM      3  CA  SER A   3       2.000   0.000   0.000  1.00 80.00\n"
)


def _write_pdb(path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(PDB3, encoding="utf-8")


def test_selftest():
    assert "OK" in MOD.selftest()


def test_nice_prefix():
    assert MOD.NICE == ["nice", "-n", "19"]
    cmd = MOD.fs_cmd("foldseek", ["createdb", "in", "out"])
    assert cmd[:4] == ["nice", "-n", "19", "foldseek"]
    assert cmd[4:] == ["createdb", "in", "out"]


def test_cluster_args_threads():
    args = MOD.cluster_args(
        Path("db"), Path("clu"), Path("tmp"), threads=2, coverage=0.8,
        cov_mode=0, min_seq_id=0.0, cluster_mode=0, sensitivity=4.0,
        alignment_type=2, max_seqs=1000)
    assert args[0] == "cluster"
    assert args[args.index("--threads") + 1] == "2"
    assert args[args.index("-c") + 1] == "0.8"


def test_assign_clusters_order_and_size():
    members = [("R2", "R2"), ("R1", "R1"), ("R2", "M2"), ("R1", "M1")]
    rows = MOD.assign_clusters(members)
    assert len(rows) == 4
    assert rows[0] == {"accession": "M1", "cluster": "C0001",
                       "representative": "R1", "cluster_size": 2}
    assert rows[2]["representative"] == "R2"
    assert rows[2]["cluster"] == "C0002"


def test_assign_clusters_dedup():
    rows = MOD.assign_clusters([("R1", "R1"), ("R1", "M1"), ("R2", "M1")])
    assert [r["accession"] for r in rows] == ["M1", "R1"]


def test_parse_members_skips_header(tmp_path: Path):
    p = tmp_path / "members.tsv"
    p.write_text("representative\tmember\nR1\tR1\nR1\tM1\n\nR2\tR2\n",
                 encoding="utf-8")
    assert MOD.parse_members(p) == [("R1", "R1"), ("R1", "M1"), ("R2", "R2")]


def test_build_cluster_rows_applies_scores():
    members = [("R1", "R1"), ("R1", "M1"), ("R2", "R2")]
    scores = {("M1", "R1"): {"tm_score": "0.91", "lddt": "0.84",
                             "fident": "0.22", "alnlen": "150",
                             "prob": "1.0"}}
    rows = MOD.build_cluster_rows(members, scores)
    by_acc = {r["accession"]: r for r in rows}
    assert by_acc["M1"]["tm_score"] == "0.91"
    assert by_acc["M1"]["lddt"] == "0.84"
    assert by_acc["R1"]["tm_score"] == ""
    assert by_acc["R2"]["cluster_size"] == 1


def test_parse_scores_keeps_best(tmp_path: Path):
    p = tmp_path / "scores.tsv"
    p.write_text("Q\tT\t0.90\t0.20\t100\t0.70\t0.60\n"
                 "Q\tT\t0.95\t0.22\t110\t0.85\t0.75\n"
                 "Q\tU\t0.80\t0.10\t50\t0.40\t0.30\n", encoding="utf-8")
    best = MOD.parse_scores(p)
    assert best[("Q", "T")]["tm_score"] == "0.85"
    assert best[("Q", "T")]["alnlen"] == "110"
    assert len(best) == 2


def test_parse_templates_sorts_by_query_and_evalue(tmp_path: Path):
    p = tmp_path / "templates.tsv"
    p.write_text("Z\tT1\t1\t0.2\t100\t1e-5\t300\n"
                 "A\tT2\t1\t0.3\t200\t1e-9\t250\n"
                 "A\tT3\t1\t0.4\t150\t1e-3\t200\n", encoding="utf-8")
    rows = MOD.parse_templates(p)
    assert [r["query"] for r in rows] == ["A", "A", "Z"]
    assert [r["target"] for r in rows] == ["T2", "T3", "T1"]


def test_select_inputs_no_catalog(tmp_path: Path):
    pdb_dir = tmp_path / "pdb"
    _write_pdb(pdb_dir / "B.pdb")
    _write_pdb(pdb_dir / "A.pdb")
    selected, skipped, n_available = MOD.select_inputs(
        pdb_dir, None, limit=1, staging_dir=tmp_path / "stage")
    assert n_available == 2
    assert [s["accession"] for s in selected] == ["A"]
    assert skipped == []


def test_select_inputs_offset(tmp_path: Path):
    pdb_dir = tmp_path / "pdb"
    for acc in ("A", "B", "C"):
        _write_pdb(pdb_dir / f"{acc}.pdb")
    selected, _, n_available = MOD.select_inputs(
        pdb_dir, None, limit=1, staging_dir=tmp_path / "stage", offset=1)
    assert n_available == 3
    assert [s["accession"] for s in selected] == ["B"]


def test_select_inputs_skips_short_pdb(tmp_path: Path):
    pdb_dir = tmp_path / "pdb"
    _write_pdb(pdb_dir / "OK.pdb")
    (pdb_dir / "SHORT.pdb").write_text("ATOM      1  CA  ALA A   1\n",
                                       encoding="utf-8")
    selected, skipped, n_available = MOD.select_inputs(
        pdb_dir, None, limit=0, staging_dir=tmp_path / "stage")
    assert n_available == 2
    assert [s["accession"] for s in selected] == ["OK"]
    assert skipped and skipped[0][0] == "SHORT"


@pytest.mark.skipif(not FOLDSEEK, reason="foldseek no está instalado")
@pytest.mark.skipif(not NICE, reason="nice no está disponible")
def test_end_to_end_two_structures(tmp_path: Path):
    source = sorted((ROOT / "data" / "sigma" / "structures" / "pdb").glob("*.pdb"))
    if len(source) < 2:
        pytest.skip("faltan PDBs de muestra")
    pdb_dir = tmp_path / "pdb"
    pdb_dir.mkdir()
    for src in source[:2]:
        shutil.copy2(src, pdb_dir / src.name)
    out = tmp_path / "out"
    rc = MOD.main([
        "--structures", str(pdb_dir), "--no-catalog", "--limit", "2",
        "--threads", "2", "--skip-templates", "--sensitivity", "1",
        "--max-seqs", "10", "--out", str(out), "--work-dir", str(tmp_path),
    ])
    assert rc == 0
    clusters = out / "clusters.tsv"
    templates = out / "templates.tsv"
    summary = json.loads((out / "summary.json").read_text(encoding="utf-8"))
    assert clusters.exists() and templates.exists()
    header = clusters.read_text(encoding="utf-8").splitlines()[0].split("\t")
    assert header == MOD.CLUSTER_COLS
    rows = clusters.read_text(encoding="utf-8").splitlines()[1:]
    assert len(rows) == 2
    assert summary["status"] == "ok"
    assert summary["inputs"]["n_selected"] == 2
    assert summary["resources"] == {"threads": 2, "nice": 19, "gpu": False}
    assert summary["parameters"]["templates_status"] == "skipped"
    assert templates.read_text(encoding="utf-8").splitlines() == [
        "\t".join(MOD.TEMPLATE_COLS)]
