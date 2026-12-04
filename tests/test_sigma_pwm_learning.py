"""Pruebas de ``sigma_pwm_learning`` con datos sintéticos, sin red.

Cubren agrupamiento TREEMM/k-mer, extracción de sitios, PWM con pseudoconteo,
``min_sites``/``not_checked``, comparación con referencias sin asignar sigma y
el contrato del módulo.
"""
from __future__ import annotations

import csv
import json
from pathlib import Path

import pytest

from modules.base import RunContext
from modules.sigma_pwm_learning import module as spl


def _rows(path: Path) -> list[dict[str, str]]:
    with Path(path).open(encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


@pytest.fixture()
def demo(tmp_path: Path) -> dict:
    spl._write_demo_dataset(tmp_path)
    result = spl.run_pipeline(
        tmp_path / "data", "demogen",
        tmp_path / "out" / spl.MODULE_ID / "demogen",
        min_sites=5, pseudocount=0.5, site_width=15,
        compare_reference=True, log=lambda _msg: None)
    return {"root": tmp_path, "data": tmp_path / "data",
            "out": tmp_path / "out", "result": result}


def test_api_contract():
    assert spl.MODULE.id == "sigma_pwm_learning"
    assert spl.MODULE.version == spl.VERSION
    assert spl.MODULE.order == 37
    assert callable(spl.MODULE.status_fn)
    assert callable(spl.MODULE.run_fn)
    assert callable(spl.MODULE.selftest_fn)
    keys = {option.key for option in spl.MODULE.options}
    assert {"min_sites", "pseudocount", "site_width",
            "compare_reference"} <= keys
    cfg = spl.MODULE.config()
    assert cfg["min_sites"] == 5
    assert cfg["pseudocount"] == 0.5
    assert cfg["compare_reference"] is True
    assert spl.MODULE.config({"min_sites": 8})["min_sites"] == 8
    with pytest.raises(ValueError):
        spl.MODULE.config({"min_sites": 0})
    with pytest.raises(ValueError):
        spl.MODULE.config({"site_width": 3})
    assert callable(spl.status_fn) and callable(spl.run_fn)
    assert callable(spl.selftest_fn)


def test_status_reports_context(tmp_path: Path):
    spl._write_demo_dataset(tmp_path)
    status = spl.MODULE.status(tmp_path / "data")
    assert status.available
    assert status.detail["reference_pwms_available"] is True
    assert status.detail["sigma_inventories"] == 1
    missing = spl.MODULE.status(tmp_path / "no_existe")
    assert not missing.available
    assert missing.reasons


def test_selftest_runs_without_real_data():
    message = spl.MODULE.selftest()
    assert message.startswith("sigma_pwm_learning OK")
    assert "sin asignar sigma" in message


def test_end_to_end_learned_and_not_checked(demo):
    result = demo["result"]
    assert result["metrics"]["n_groups"] == 3
    assert Path(result["outputs"]["learned_pwms"]).exists()
    assert Path(result["outputs"]["summary"]).exists()
    rows = _rows(Path(result["outputs"]["learned_pwms"]))
    assert list(rows[0].keys()) == list(spl.COLUMNS)
    assert {row["motif_class"] for row in rows} == {
        "treemm:1", "treemm:2", "kmer:GGCATA"}
    assert all(row["claim_level"] == "de_novo_pwm" for row in rows)
    assert all(row["status"] in {"learned", "not_checked"} for row in rows)

    by_class = {row["motif_class"]: row for row in rows}
    treemm1 = by_class["treemm:1"]
    assert treemm1["status"] == "learned"
    assert treemm1["source"] == "treemm:oalloc"
    assert treemm1["width"] == "15"
    assert treemm1["n_sites"] == "6"
    assert len(treemm1["consensus"]) == 15
    assert set(treemm1["consensus"]) <= set("ACGT")
    assert float(treemm1["info_bits"]) > 0.0
    pwm = json.loads(treemm1["pwm"])
    assert len(pwm) == 15 and all(len(column) == 4 for column in pwm)

    kmer = by_class["kmer:GGCATA"]
    assert kmer["status"] == "learned"
    assert kmer["source"] == "site_seq"
    assert kmer["width"] == "6"
    assert kmer["consensus"] == "GGCATA"
    assert kmer["n_sites"] == "5"
    assert len(json.loads(kmer["pwm"])) == 6

    treemm2 = by_class["treemm:2"]
    assert treemm2["status"] == "not_checked"
    assert treemm2["n_sites"] == "2"
    assert treemm2["width"] == ""
    assert treemm2["consensus"] == ""
    assert treemm2["pwm"] == ""
    assert treemm2["info_bits"] == ""
    assert "min_sites=5" in treemm2["evidence"]


def test_min_sites_can_disable_all_pwms(tmp_path: Path):
    spl._write_demo_dataset(tmp_path)
    result = spl.run_pipeline(
        tmp_path / "data", "demogen",
        tmp_path / "out" / spl.MODULE_ID / "demogen",
        min_sites=7, log=lambda _msg: None)
    rows = _rows(Path(result["outputs"]["learned_pwms"]))
    assert result["metrics"]["n_learned"] == 0
    assert all(row["status"] == "not_checked" for row in rows)
    assert all(row["pwm"] == "" for row in rows)


def test_sigma_is_never_assigned(demo):
    rows = _rows(Path(demo["result"]["outputs"]["learned_pwms"]))
    summary = json.loads(
        Path(demo["result"]["outputs"]["summary"]).read_text(encoding="utf-8"))
    assert "sigma" not in spl.COLUMNS
    assert all("sigma" not in row["motif_class"].casefold() for row in rows)
    assert all(row["source"] != "sigma_general:reference" for row in rows)
    assert all(("NO asignado" in row["evidence"]
                or "sin asignación" in row["evidence"]) for row in rows)
    comparison = summary["reference_comparison"]
    assert comparison["available"] is True
    assert comparison["assigned_sigma_names"] is False
    assert comparison["best_by_class"]
    for match in comparison["best_by_class"].values():
        assert match["assigned"] is False
    inventory = summary["context"]["sigma_inventory"]
    assert inventory["used_for_naming"] is False
    assert inventory["n_types"] == 1
    assert inventory["types"] == ["sigma70"]


def test_reference_comparison_is_optional(tmp_path: Path):
    spl._write_demo_dataset(tmp_path)
    result = spl.run_pipeline(
        tmp_path / "data", "demogen",
        tmp_path / "out" / spl.MODULE_ID / "demogen",
        compare_reference=False, log=lambda _msg: None)
    summary = json.loads(
        Path(result["outputs"]["summary"]).read_text(encoding="utf-8"))
    assert summary["reference_comparison"]["available"] is False
    assert summary["reference_comparison"]["n_reference_pwms"] == 0
    assert summary["reference_comparison"]["assigned_sigma_names"] is False
    rows = _rows(Path(result["outputs"]["learned_pwms"]))
    learned = [row for row in rows if row["status"] == "learned"]
    assert learned
    assert all("sin PWMs de referencia" in row["evidence"] for row in learned)


def test_pwm_from_sequences_unit():
    record = spl.pwm_from_sequences(["ACGTACGT"] * 8, pseudocount=0.0)
    assert record["width"] == 8
    assert record["consensus"] == "ACGTACGT"
    assert record["n_sites"] == 8
    assert record["info_bits"] == pytest.approx(16.0, abs=1e-6)
    assert record["pwm"][0][0] == pytest.approx(2.0)
    assert record["pwm"][0][1] == pytest.approx(-99.0)
    smoothed = spl.pwm_from_sequences(["ACGTACGT"] * 8, pseudocount=0.5)
    assert smoothed["info_bits"] < record["info_bits"]
    assert all(value > -99.0 for column in smoothed["pwm"] for value in column)
    # Empate A/C: el consenso respeta el orden A, C, G, T.
    tie = spl.pwm_from_sequences(["AAAA", "CAAA"], pseudocount=0.5)
    assert tie["consensus"][0] == "A"


def test_pwm_from_sequences_rejects_bad_inputs():
    with pytest.raises(ValueError):
        spl.pwm_from_sequences([], pseudocount=0.5)
    with pytest.raises(ValueError):
        spl.pwm_from_sequences(["ACG"], pseudocount=0.5)
    with pytest.raises(ValueError):
        spl.pwm_from_sequences(["ACGT", "ACGTA"], pseudocount=0.5)
    with pytest.raises(ValueError):
        spl.pwm_from_sequences(["ACGTN"], pseudocount=0.5)
    with pytest.raises(ValueError):
        spl.pwm_from_sequences(["ACGT", "ACGTN"], pseudocount=0.5)
    with pytest.raises(ValueError):
        spl.pwm_from_sequences(["ACGT"], pseudocount=-1.0)


def test_treemm_parsers(tmp_path: Path):
    seq_path = tmp_path / "promoters.seq"
    seq_path.write_text(
        "3 8\n"
        "p0\tACGTACGT\n"
        "p1\tACGTNCGT\n"
        "p2\tACGTACGT\n", encoding="utf-8")
    seqs = spl.load_treemm_sequences(seq_path)
    assert seqs == {0: "ACGTACGT", 2: "ACGTACGT"}

    fasta = tmp_path / "promoters.fa"
    fasta.write_text(">sp7\nACGTACGT\n", encoding="utf-8")
    assert spl.load_treemm_sequences(fasta) == {7: "ACGTACGT"}
    assert spl.load_treemm_sequences(tmp_path / "no_existe.seq") == {}

    alloc_path = tmp_path / "oalloc.txt"
    alloc_path.write_text(
        "**** iter 0 ****\n"
        "alloc sp0 1 5 0 1.0 2.0\n"
        "**** iter 50 ****\n"
        "alloc sp0 2 7 0 5.0 6.0 sp1 -1 -1 0 0 0\n",
        encoding="utf-8")
    alloc = spl.load_treemm_alloc(alloc_path)
    assert alloc[0]["class"] == 2
    assert alloc[0]["position"] == 7
    assert alloc[1]["class"] == -1
    assert alloc[1]["position"] == -1
    assert spl.load_treemm_alloc(tmp_path / "no_existe.txt") == {}

    bad = tmp_path / "bad.txt"
    bad.write_text("alloc foo bar\n", encoding="utf-8")
    assert spl.load_treemm_alloc(bad) == {}


def test_pwm_similarity_and_reference_match():
    pwm = [[2.0, -1.0, -1.0, -1.0], [-1.0, 2.0, -1.0, -1.0],
           [-1.0, -1.0, 2.0, -1.0], [-1.0, -1.0, -1.0, 2.0]]
    assert spl.pwm_similarity(pwm, pwm)["r"] == pytest.approx(1.0)
    shifted = spl.pwm_similarity(pwm, [[0.0, 0.0, 0.0, 0.0]] + pwm)
    assert shifted["shift"] == -1
    assert shifted["r"] == pytest.approx(1.0)
    match = spl.best_reference_match(
        pwm, [{"sigma": "sigmaX", "box": "-10", "width": 4, "pwm": pwm}])
    assert match["sigma"] == "sigmaX"
    assert match["assigned"] is False


def test_module_run_context_and_wrapper(tmp_path: Path):
    spl._write_demo_dataset(tmp_path)
    ctx = RunContext(
        data_root=tmp_path / "data", out_root=tmp_path / "out",
        config=spl.MODULE.config({"min_sites": 5}),
        log=lambda _msg: None)
    result = spl.MODULE.run(ctx, "demogen")
    assert result.ok, result.error
    expected = (tmp_path / "out" / spl.MODULE_ID / "demogen"
                / "learned_pwms.tsv")
    assert Path(result.outputs["learned_pwms"]) == expected
    assert result.metrics["n_learned"] == 2
    missing_genome = spl.MODULE.run(ctx, "")
    assert not missing_genome.ok


def test_learn_pwms_wrapper(tmp_path: Path):
    spl._write_demo_dataset(tmp_path)
    result = spl.learn_pwms(
        tmp_path / "data", tmp_path / "out", "demogen",
        compare_reference=False, log=lambda _msg: None)
    assert Path(result["outputs"]["learned_pwms"]) == (
        tmp_path / "out" / spl.MODULE_ID / "demogen" / "learned_pwms.tsv")
    assert result["metrics"]["n_learned"] == 2


def test_missing_candidates_raises(tmp_path: Path):
    with pytest.raises(FileNotFoundError, match="promoter_candidates"):
        spl.run_pipeline(
            tmp_path / "data", "genoma",
            tmp_path / "out" / spl.MODULE_ID / "genoma",
            log=lambda _msg: None)


def test_deterministic_without_reference(tmp_path: Path):
    spl._write_demo_dataset(tmp_path)
    texts = []
    for name in ("a", "b"):
        result = spl.run_pipeline(
            tmp_path / "data", "demogen",
            tmp_path / name / spl.MODULE_ID / "demogen",
            sigma_general_root=tmp_path / "out",
            compare_reference=False, log=lambda _msg: None)
        texts.append(Path(result["outputs"]["learned_pwms"]).read_text(
            encoding="utf-8"))
    assert texts[0] == texts[1]


def test_missing_treemm_files_are_not_checked_but_kmer_still_learns(
        tmp_path: Path):
    spl._write_demo_dataset(tmp_path)
    treemm = (tmp_path / "out" / "sigma_general" / "demogen" / "treemm")
    (treemm / "promoters.seq").unlink()
    (treemm / "oalloc.txt").unlink()
    result = spl.run_pipeline(
        tmp_path / "data", "demogen",
        tmp_path / "out" / spl.MODULE_ID / "demogen",
        log=lambda _msg: None)
    rows = _rows(Path(result["outputs"]["learned_pwms"]))
    treemm_rows = [row for row in rows if row["motif_class"].startswith("treemm:")]
    assert treemm_rows and all(row["status"] == "not_checked"
                               for row in treemm_rows)
    assert all(row["pwm"] == "" for row in treemm_rows)
    kmer = [row for row in rows if row["motif_class"] == "kmer:GGCATA"]
    assert kmer and kmer[0]["status"] == "learned"
    assert any("promoters.seq" in warning for warning in result["warnings"])
    assert any("oalloc" in warning for warning in result["warnings"])


def test_run_pipeline_accepts_output_root(tmp_path: Path):
    spl._write_demo_dataset(tmp_path)
    result = spl.run_pipeline(
        tmp_path / "data", "demogen", tmp_path / "out",
        log=lambda _msg: None)
    expected = (tmp_path / "out" / spl.MODULE_ID / "demogen"
                / "learned_pwms.tsv")
    assert Path(result["outputs"]["learned_pwms"]) == expected
    assert expected.exists()
