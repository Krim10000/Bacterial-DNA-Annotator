"""Pruebas del escaneo HMMER/Pfam reusable (110_hmmer_domains)."""
from __future__ import annotations

import gzip
import importlib.util
import json
import shutil
import sys
import time
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location(
    "hmmer_domains", ROOT / "scripts" / "sigma" / "110_hmmer_domains.py")
MOD = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
sys.modules[SPEC.name] = MOD
SPEC.loader.exec_module(MOD)

PANEL = ROOT / "data" / "db" / "pfam" / "panel_focus.hmm"
FASTA = ROOT / "data" / "regulation" / "ecoli_k12" / "proteins.faa"
HAS_HMMER = bool(shutil.which("hmmsearch") and shutil.which("nice"))
needs_hmmer = pytest.mark.skipif(
    not (HAS_HMMER and PANEL.is_file() and FASTA.is_file()),
    reason="HMMER, nice, panel o FASTA no disponibles")

HIT_LINE = ("NP_1 - 100 Thymidylat_synt PF00303.26 265 1.7e-132 438.4 0.0 "
            "1 1 1e-140 1.7e-132 438.4 0.0 2 264 2 264 1 265 0.98 thyA\n")


def _fasta(tmp_path: Path, text: str, name: str = "in.faa") -> Path:
    path = tmp_path / name
    path.write_text(text, encoding="utf-8")
    return path


def test_selftest():
    assert "OK" in MOD.selftest()


def test_parse_domtbl_one_hit():
    rows, bad = MOD.parse_domtbl_lines(
        ["# comentario\n", "\n", HIT_LINE, "linea rota\n"])
    assert bad == 1
    assert len(rows) == 1
    row = rows[0]
    assert row["accession"] == "NP_1"
    assert row["domain"] == "Thymidylat_synt"
    assert row["pfam_acc"] == "PF00303.26"
    assert row["evalue"] == 1.7e-132
    assert row["bitscore"] == 438.4
    assert (row["from"], row["to"]) == (2, 264)
    assert (row["hmm_from"], row["hmm_to"]) == (2, 264)
    assert (row["env_from"], row["env_to"]) == (1, 265)
    assert row["domain_index"] == 1 and row["n_domains"] == 1


def test_parse_domtbl_sin_hits():
    rows, bad = MOD.parse_domtbl_lines(["# solo cabecera\n", "#\n"])
    assert rows == [] and bad == 0


def test_sin_hit_no_inventa_familia():
    agg = MOD.summarize_hits([], ["A", "B"])
    assert agg["families"] == {}
    assert agg["sequences_without_hits"] == ["A", "B"]
    assert "no se asigna familia" in MOD.NO_HIT_POLICY


def test_con_hit_separa_las_demas():
    rows, _ = MOD.parse_domtbl_lines([HIT_LINE])
    agg = MOD.summarize_hits(rows, ["NP_1", "NP_2"])
    assert list(agg["families"]) == ["Thymidylat_synt"]
    assert agg["families"]["Thymidylat_synt"]["n_hits"] == 1
    assert agg["sequences_without_hits"] == ["NP_2"]


def test_build_command_nice_y_hilos():
    cmd = MOD.build_command(Path("panel.hmm"), Path("in.faa"),
                            Path("hits.domtbl"), jobs=2, cut="ga")
    assert cmd[:4] == ["nice", "-n", "19", "hmmsearch"]
    assert cmd[cmd.index("--cpu") + 1] == "2"
    assert "--cut_ga" in cmd
    assert "--noali" in cmd
    assert cmd[-2:] == ["panel.hmm", "in.faa"]


def test_build_command_evalue():
    cmd = MOD.build_command(Path("panel.hmm"), Path("in.faa"),
                            Path("hits.domtbl"), cut="evalue", evalue=1e-5)
    assert "--cut_ga" not in cmd
    assert cmd[cmd.index("-E") + 1] == "1e-05"
    assert cmd[cmd.index("--domE") + 1] == "1e-05"


def test_resolve_cut_auto():
    assert MOD.resolve_cut("auto", 2, 2, 1e-5)["mode"] == "ga"
    fallback = MOD.resolve_cut("auto", 2, 1, 1e-5)
    assert fallback["mode"] == "evalue" and fallback["evalue"] == 1e-5
    with pytest.raises(MOD.ScanError):
        MOD.resolve_cut("ga", 2, 1, 1e-5)


def test_panel_stats(tmp_path):
    panel = tmp_path / "panel.hmm"
    panel.write_text(
        "HMMER3/f [3.3.2]\nNAME A\nGA 25.0 25.0\n//\n"
        "HMMER3/f [3.3.2]\nNAME B\nGA 20.0 20.0\n//\n", encoding="utf-8")
    assert MOD.panel_stats(panel) == (2, 2)
    panel.write_text("HMMER3/f\nNAME A\nGA 25 25\n//\nHMMER3/f\nNAME B\n//\n",
                     encoding="utf-8")
    assert MOD.panel_stats(panel) == (2, 1)
    panel.write_text("no es un panel\n", encoding="utf-8")
    with pytest.raises(MOD.ScanError):
        MOD.panel_stats(panel)


def test_prepare_fasta_limit(tmp_path):
    src = _fasta(tmp_path, ">A descripcion\nMKV\n>B\nAAA\n>B\nCCC\n>C\nGGG\n")
    work = tmp_path / "work"
    work.mkdir()
    prep = MOD.prepare_fasta(src, limit=2, workdir=work)
    assert prep.total == 4
    assert prep.ids == ["A", "B"]
    assert prep.copied is True
    assert prep.duplicated == 1
    assert prep.scanned.read_text(encoding="utf-8").count(">") == 2
    assert "MKV" in prep.scanned.read_text(encoding="utf-8")


def test_prepare_fasta_sin_copia(tmp_path):
    src = _fasta(tmp_path, ">A\nMKV\n")
    work = tmp_path / "work"
    work.mkdir()
    prep = MOD.prepare_fasta(src, limit=0, workdir=work)
    assert prep.copied is False and prep.scanned == src


def test_prepare_fasta_gzip(tmp_path):
    src = tmp_path / "in.faa.gz"
    with gzip.open(src, "wt", encoding="utf-8") as fh:
        fh.write(">A\nMKV\n>B\nAAA\n")
    work = tmp_path / "work"
    work.mkdir()
    prep = MOD.prepare_fasta(src, limit=0, workdir=work)
    assert prep.copied is True
    assert prep.ids == ["A", "B"]
    assert prep.scanned.read_text(encoding="utf-8").count(">") == 2


def test_prepare_fasta_vacio(tmp_path):
    src = _fasta(tmp_path, "")
    work = tmp_path / "work"
    work.mkdir()
    with pytest.raises(MOD.ScanError):
        MOD.prepare_fasta(src, limit=0, workdir=work)


def _extract(fasta: Path, accession: str) -> str:
    for sid, _desc, seq in MOD.iter_fasta(fasta):
        if sid == accession:
            return seq
    raise AssertionError(f"{accession} no está en {fasta}")


@needs_hmmer
@pytest.mark.skipif(not shutil.which("nice"), reason="nice no disponible")
def test_timeout_mata_el_proceso(tmp_path):
    cmd = ["nice", "-n", "19", sys.executable, "-c",
           "import time; time.sleep(30)"]
    started = time.monotonic()
    rc, _msg = MOD.run_hmmsearch(cmd, timeout=1, workdir=tmp_path)
    assert rc == 124
    assert time.monotonic() - started < 10


def test_scan_sin_hmmsearch(monkeypatch, tmp_path):
    monkeypatch.setattr(MOD.shutil, "which", lambda _name: None)
    with pytest.raises(MOD.ScanError, match="hmmsearch"):
        MOD.scan(FASTA, PANEL, tmp_path / "out")


@needs_hmmer
def test_scan_limit_20(tmp_path):
    out = tmp_path / "out"
    rc = MOD.main(["--fasta", str(FASTA), "--panel", str(PANEL),
                   "--out", str(out), "--limit", "20", "--jobs", "2"])
    assert rc == 0
    summary = json.loads((out / "summary.json").read_text(encoding="utf-8"))
    assert summary["status"] == "ok"
    assert summary["tool"]["nice"] == 19
    assert summary["tool"]["cpu"] == 2
    assert Path(summary["run"]["command"][0]).name == "nice"
    assert summary["run"]["command"][1:3] == ["-n", "19"]
    assert summary["inputs"]["sequences_scanned"] == 20
    assert summary["inputs"]["source_sequences"] == 4300
    assert summary["thresholds"]["mode"] == "ga"
    c = summary["counts"]
    assert c["sequences_with_hits"] + c["sequences_without_hits"] == 20
    assert c["hits"] == len((out / "domains.tsv").read_text(
        encoding="utf-8").strip().splitlines()) - 1
    assert not list(out.glob(".hmmer_scan_*"))


@needs_hmmer
def test_scan_fasta_inexistente(tmp_path):
    with pytest.raises(MOD.ScanError, match="FASTA"):
        MOD.scan(tmp_path / "nope.faa", PANEL, tmp_path / "out")


@needs_hmmer
def test_scan_hit_real(tmp_path):
    seq = _extract(FASTA, "NP_417304.1")  # thyA
    fa = _fasta(tmp_path, f">NP_417304.1 thyA\n{seq}\n")
    out = tmp_path / "out"
    rc = MOD.main(["--fasta", str(fa), "--panel", str(PANEL),
                   "--out", str(out), "--jobs", "2"])
    assert rc == 0
    summary = json.loads((out / "summary.json").read_text(encoding="utf-8"))
    assert summary["counts"]["hits"] >= 1
    lines = (out / "domains.tsv").read_text(encoding="utf-8").splitlines()
    header = lines[0].split("\t")
    rows = [dict(zip(header, line.split("\t"))) for line in lines[1:]]
    hits = [r for r in rows if r["domain"] == "Thymidylat_synt"]
    assert hits, rows
    hit = hits[0]
    assert hit["accession"] == "NP_417304.1"
    assert hit["pfam_acc"].startswith("PF00303")
    assert 0 < int(hit["from"]) <= int(hit["to"]) <= len(seq)
    assert float(hit["bitscore"]) > 0
    assert summary["sequences_without_hits"] == []
