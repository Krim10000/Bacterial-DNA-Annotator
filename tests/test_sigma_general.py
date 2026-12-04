"""Pruebas de la pipeline sigma_general (datos sintéticos, sin red).

Cubren inventario de sigmas de la especie, prior de especie, PWMs de
referencia como discriminador, la rama adicional ``novel_learned`` (PWMs de
``sigma_pwm_learning``, sin nombre de sigma) y el contrato del módulo.
"""
from __future__ import annotations

import csv
import json
from pathlib import Path

import pytest

from modules.base import RunContext
from modules.sigma_general import module as sg


def _rows(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


_LEARNED_HEADER = (
    "genome\tmotif_class\twidth\tconsensus\tpwm\tn_sites\tinfo_bits\t"
    "source\tevidence\tclaim_level\tstatus\n")


def _write_learned(path: Path, classes: list[tuple[str, str]]) -> None:
    """Escribe un ``learned_pwms.tsv`` sintético (una fila por clase)."""
    path.parent.mkdir(parents=True, exist_ok=True)
    lines = [_LEARNED_HEADER]
    for motif_class, consensus in classes:
        pwm = json.dumps(sg._demo_pwm(consensus), separators=(",", ":"))
        lines.append(
            f"demogen\t{motif_class}\t{len(consensus)}\t{consensus}\t{pwm}\t"
            f"6\t12.0\ttreemm:oalloc\tsintetico\tde_novo_pwm\tlearned\n")
    path.write_text("".join(lines), encoding="utf-8")


@pytest.fixture()
def demo(tmp_path: Path) -> dict:
    sg._write_demo_dataset(tmp_path)
    data = tmp_path / "data"
    out = tmp_path / "out"
    ctx = RunContext(
        data_root=data, out_root=out,
        config=sg.MODULE.config({
            "window": 180, "max_fdr": 0.05, "seed": 7,
            "max_tfbs": 100, "min_kmer_count": 3,
        }),
        log=lambda _msg: None,
    )
    result = sg.MODULE.run(ctx, "demogen")
    return {"root": tmp_path, "data": data, "out": out, "ctx": ctx,
            "result": result}


def test_api_contract():
    assert sg.MODULE.id == "sigma_general"
    assert sg.MODULE.order == 36
    assert callable(sg.MODULE.status_fn)
    assert callable(sg.MODULE.run_fn)
    assert callable(sg.MODULE.selftest_fn)
    keys = {o.key for o in sg.MODULE.options}
    assert {"window", "max_fdr", "seed", "max_tfbs", "min_kmer_count",
            "use_species_inventory", "use_learned_pwms",
            "learned_pwm_path"} <= keys
    assert sg.MODULE.config()["window"] == 300
    assert sg.MODULE.config()["max_fdr"] == 0.05
    assert sg.MODULE.config()["use_species_inventory"] is True
    assert sg.MODULE.config()["use_learned_pwms"] is True
    assert sg.MODULE.config()["learned_pwm_path"] == ""


def test_status_available_and_missing(tmp_path: Path):
    sg._write_demo_dataset(tmp_path)
    st = sg.MODULE.status(tmp_path / "data")
    assert st.available
    assert st.detail["genomes"] == 1
    assert st.detail["tf_pwms_available"] is True

    empty = tmp_path / "empty"
    empty.mkdir()
    st2 = sg.MODULE.status(empty)
    assert not st2.available
    assert any("promoter_pwms" in r or "PWMs" in r for r in st2.reasons)


def test_selftest_runs_without_real_data():
    msg = sg.MODULE.selftest()
    assert msg.startswith("sigma_general OK")
    assert "categorías A-E" in msg


def test_public_contract_functions_exist():
    assert callable(sg.status_fn)
    assert callable(sg.run_fn)
    assert callable(sg.selftest_fn)
    assert sg.status_fn is sg.MODULE.status_fn
    assert sg.run_fn is sg.MODULE.run_fn
    assert sg.selftest_fn is sg.MODULE.selftest_fn


def test_end_to_end_outputs_and_branches(demo):
    res = demo["result"]
    assert res.ok, res.error
    for key in ("promoters", "tfbs", "convergence", "run"):
        assert Path(res.outputs[key]).exists()
    assert res.metrics["n_operons"] == 6

    promoters = _rows(Path(res.outputs["promoters"]))
    assert len(promoters) == 6
    by_id = {r["operon_id"]: r for r in promoters}
    # Rama A: sigma presente en el inventario de la especie en op1.
    op1 = by_id["demogen:chr1:301:+"]
    assert op1["motif_type"] == "known_sigma"
    assert op1["sigma"] == "sigma70"
    assert op1["status"] == "candidate"
    assert op1["sigma_species_present"] == "yes"
    assert op1["sigma_source"] == "species_inventory"
    assert op1["sigma_evidence"] == "species_inventory"
    assert op1["species_sigma_prior"] == "sigma70"
    assert op1["species_sigma_prior_status"] == "consensus"
    assert op1["species_sigma_prior_supported"] == "yes"
    # El prior no es gold: op5 tiene PWM sigma70 y prior sigma54; manda la
    # evidencia, no el prior.
    op5 = by_id["demogen:chr1:1201:+"]
    assert op5["sigma"] == "sigma70"
    assert op5["species_sigma_prior"] == "sigma54"
    assert op5["species_sigma_prior_supported"] == "yes"
    op3 = by_id["demogen:chr1:701:+"]
    assert op3["motif_type"] in {"novel_kmer", "novel_treemm"}
    if op3["motif_type"] == "novel_kmer":
        assert op3["sigma"] == "novel_kmer"
    assert op3["kmer"] and len(op3["kmer"]) == sg.KMER
    assert op3["kmer_qvalue"] != ""
    # sigma32 existe solo como PWM de referencia: se puntúa, pero no se llama.
    op4 = by_id["demogen:chr1:901:+"]
    assert op4["motif_type"] in {"unresolved", "novel_treemm"}
    assert op4["sigma"] == ""
    assert op4["pwm_sigma_best"] == "sigma32"
    assert op4["pwm_sigma_species_present"] == "no"
    assert op4["sigma_species_present"] == "no"
    assert op4["sigma_source"] == "reference_only"
    assert all(r["sigma"] != "sigma32" for r in promoters)
    # Vocabulario declarado por fila.
    assert all(r["sigma_species_present"] in {"yes", "no"} for r in promoters)
    assert all(r["sigma_source"] in {"", "species_inventory", "reference_only"}
               for r in promoters)
    assert all(r["sigma_evidence"] in {"", "species_inventory", "reference_only"}
               for r in promoters)

    tfbs = _rows(Path(res.outputs["tfbs"]))
    assert any(r["tf"] == "TestTF" and r["pwm_status"] == "pwm"
               and r["pass_fdr"] == "yes" for r in tfbs)
    no_pwm = [r for r in tfbs if r["pwm_status"] == "no_pwm"]
    assert no_pwm
    for row in no_pwm:
        assert row["status"] == "no_pwm"
        assert row["site_seq"] == ""
        assert row["operon_id"] == ""
        assert row["pvalue"] == ""


def test_sigma_inventory_loads_species_types(demo):
    inv = sg.load_sigma_inventory(demo["data"], "demogen")
    assert inv["available"] is True
    assert set(inv["types"]) == {"sigma70", "sigma54"}
    assert "sigma32" not in inv["types"]
    assert inv["types"]["sigma70"] == "sigma70"
    assert inv["n_types"] == 2
    missing = sg.load_sigma_inventory(demo["data"], "no_such_genome")
    assert missing["available"] is False
    assert missing["types"] == {}


def test_species_prior_is_loaded_but_not_gold(demo):
    prior, meta = sg.load_species_sigma_prior(demo["data"], "demogen")
    assert meta["available"] is True
    assert meta["is_gold"] is False
    assert meta["n_prior_operons"] == 2
    assert prior["demogen:chr1:301:+"]["sigma"] == "sigma70"
    assert prior["demogen:chr1:1201:+"]["sigma"] == "sigma54"
    # La fila unresolved/sin sigma no se convierte en prior.
    assert "demogen:chr1:901:+" not in prior


def test_use_species_inventory_false_allows_reference_sigma(tmp_path: Path):
    sg._write_demo_dataset(tmp_path)
    res = sg.run_pipeline(
        tmp_path / "data", "demogen", tmp_path / "out_ref", window=180,
        max_fdr=0.05, seed=7, max_tfbs=100, min_kmer_count=3,
        use_fimo=False, use_treemm=False, use_species_inventory=False,
        log=lambda _m: None)
    rows = _rows(Path(res["outputs"]["promoters"]))
    by_id = {r["operon_id"]: r for r in rows}
    op4 = by_id["demogen:chr1:901:+"]
    assert op4["motif_type"] == "known_sigma"
    assert op4["sigma"] == "sigma32"
    assert op4["sigma_species_present"] == "no"
    assert op4["sigma_source"] == "reference_only"
    assert op4["sigma_evidence"] == "reference_only"
    assert res["metrics"]["n_promoter_known_reference_only"] == 1
    assert res["metrics"]["use_species_inventory"] is False


def test_missing_inventory_falls_back_to_reference_only(tmp_path: Path):
    sg._write_demo_dataset(tmp_path)
    (tmp_path / "data" / "sigma" / "demogen" / "sigma_factors.tsv").unlink()
    res = sg.run_pipeline(
        tmp_path / "data", "demogen", tmp_path / "out_no_inv", window=180,
        max_fdr=0.05, seed=7, max_tfbs=100, min_kmer_count=3,
        use_fimo=False, use_treemm=False, log=lambda _m: None)
    rows = _rows(Path(res["outputs"]["promoters"]))
    op1 = {r["operon_id"]: r for r in rows}["demogen:chr1:301:+"]
    assert op1["motif_type"] == "known_sigma"
    assert op1["sigma"] == "sigma70"
    assert op1["sigma_species_present"] == "no"
    assert op1["sigma_source"] == "reference_only"
    assert res["metrics"]["n_sigma_inventory_types"] == 0
    assert any("sigma_factors.tsv" in w for w in res["warnings"])


def test_learned_pwm_hits_promoter_as_novel_learned(tmp_path: Path):
    """Una PWM de sigma_pwm_learning que coincide con el promotor lo marca."""
    sg._write_demo_dataset(tmp_path)
    data, out = tmp_path / "data", tmp_path / "out"
    _write_learned(out / "sigma_pwm_learning" / "demogen" / "learned_pwms.tsv",
                   [("treemm:0", "TTGACA"), ("treemm:2", "GCGAAA")])
    res = sg.run_pipeline(
        data, "demogen", out / "sigma_general" / "demogen",
        window=180, max_fdr=0.05, seed=7, max_tfbs=100, min_kmer_count=3,
        use_fimo=False, use_treemm=False, log=lambda _m: None)
    rows = _rows(Path(res["outputs"]["promoters"]))
    op4 = {r["operon_id"]: r for r in rows}["demogen:chr1:901:+"]
    assert op4["motif_type"] == "novel_learned"
    assert op4["motif_id"] == "learned:treemm:2"
    assert op4["pwm_source"] == "learned"
    assert op4["learned_pwm_best"] == "treemm:2"
    assert op4["learned_pwm_qvalue"] != ""
    assert float(op4["learned_pwm_qvalue"]) <= 0.05
    assert res["metrics"]["n_promoter_novel_learned"] >= 1
    assert res["metrics"]["n_learned_pwms"] == 2
    learned_input = res["manifest"]["inputs"]["learned_pwms"]
    assert learned_input["available"] is True
    assert learned_input["used_for_naming"] is False
    assert learned_input["source"].endswith("learned_pwms.tsv")


def test_learned_pwm_path_override(tmp_path: Path):
    """``learned_pwm_path`` explícito tiene prioridad sobre la ruta canónica."""
    sg._write_demo_dataset(tmp_path)
    custom = tmp_path / "custom" / "mis_pwms.tsv"
    _write_learned(custom, [("treemm:2", "GCGAAA")])
    res = sg.run_pipeline(
        tmp_path / "data", "demogen", tmp_path / "out_custom",
        window=180, max_fdr=0.05, seed=7, max_tfbs=100, min_kmer_count=3,
        use_fimo=False, use_treemm=False, learned_pwm_path=str(custom),
        log=lambda _m: None)
    assert res["manifest"]["inputs"]["learned_pwms"]["source"] == str(custom)
    assert res["metrics"]["n_promoter_novel_learned"] >= 1


def test_learned_loader_ignores_not_checked(tmp_path: Path):
    """Solo las filas status=learned con PWM válida se escanean."""
    path = tmp_path / "learned_pwms.tsv"
    _write_learned(path, [("treemm:2", "GCGAAA")])
    with path.open("a", encoding="utf-8") as fh:
        fh.write("demogen\ttreemm:9\t\t\t\t\t\t\t\tde_novo_pwm\tnot_checked\n")
    pwms = sg.load_learned_pwms(path)
    assert set(pwms) == {"treemm:2"}
    assert pwms["treemm:2"]["width"] == 6
    assert pwms["treemm:2"]["claim_level"] == "de_novo_pwm"
    assert pwms["treemm:2"]["matrix"].shape == (6, 5)


def test_missing_learned_pwms_warns_but_does_not_fail(tmp_path: Path):
    """Sin learned_pwms.tsv no se rompe: solo se advierte y no hay rama."""
    sg._write_demo_dataset(tmp_path)
    res = sg.run_pipeline(
        tmp_path / "data", "demogen", tmp_path / "out_missing",
        window=180, max_fdr=0.05, seed=7, max_tfbs=100, min_kmer_count=3,
        use_fimo=False, use_treemm=False, log=lambda _m: None)
    assert Path(res["outputs"]["promoters"]).exists()
    assert any("learned_pwms" in w and "novel_learned" in w
               for w in res["warnings"])
    rows = _rows(Path(res["outputs"]["promoters"]))
    assert not any(r["motif_type"] == "novel_learned" for r in rows)
    assert res["metrics"]["n_learned_pwms"] == 0
    assert res["metrics"]["n_promoter_novel_learned"] == 0


def test_learned_branch_keeps_known_sigma_and_never_names_sigma(tmp_path: Path):
    """novel_learned es adicional: no reemplaza known_sigma ni es un sigma."""
    sg._write_demo_dataset(tmp_path)
    data, out = tmp_path / "data", tmp_path / "out"
    _write_learned(out / "sigma_pwm_learning" / "demogen" / "learned_pwms.tsv",
                   [("treemm:0", "TTGACA"), ("treemm:2", "GCGAAA")])
    res = sg.run_pipeline(
        data, "demogen", out / "sigma_general" / "demogen",
        window=180, max_fdr=0.05, seed=7, max_tfbs=100, min_kmer_count=3,
        use_fimo=False, use_treemm=False, log=lambda _m: None)
    rows = _rows(Path(res["outputs"]["promoters"]))
    by_id = {r["operon_id"]: r for r in rows}
    # La PWM aprendida TTGACA también puntúa op1/op5, pero known_sigma manda.
    for oid in ("demogen:chr1:301:+", "demogen:chr1:1201:+"):
        row = by_id[oid]
        assert row["motif_type"] == "known_sigma"
        assert row["sigma"] == "sigma70"
        assert row["pwm_source"] == "reference_sigma"
        assert row["learned_pwm_best"] == "treemm:0"
        assert row["learned_pwm_qvalue"] != ""
    novel = [r for r in rows if r["motif_type"] == "novel_learned"]
    assert novel
    for row in novel:
        assert row["motif_id"].startswith("learned:")
        assert "sigma" not in row["motif_id"]
        assert row["sigma"] == ""
        assert row["sigma_source"] == ""
        assert row["sigma_evidence"] == ""
        assert row["sigma_species_present"] == "no"
    assert not any(r["sigma"] in {"treemm:0", "treemm:2", "GCGAAA"}
                   for r in rows)
    assert all(r["pwm_source"] in {"", "learned", "reference_sigma"}
               for r in rows)


def test_convergence_categories_and_orientation(demo):
    conv = _rows(Path(demo["result"].outputs["convergence"]))
    cats = {r["category"] for r in conv}
    assert {"A", "B", "C", "D", "E"} <= cats
    by_id = {r["operon_id"]: r for r in conv}
    assert by_id["demogen:chr1:301:+"]["category"] == "A"
    assert by_id["demogen:chr1:301:+"]["same_orientation"] == "yes"
    assert by_id["demogen:chr1:501:+"]["category"] == "C"
    assert by_id["demogen:chr1:501:+"]["same_orientation"] == "no"
    assert by_id["demogen:chr1:1201:+"]["category"] == "B"
    assert by_id["demogen:chr1:901:+"]["category"] == "D"
    assert by_id["demogen:chr1:1501:+"]["category"] == "E"
    # La convergencia nunca se etiqueta como unión demostrada.
    assert all(r["status"] in {"candidate", "no_convergence"} for r in conv)
    assert all("unión demostrada" not in r["evidence"] for r in conv)


def test_run_json_declares_parameters_and_tools(demo):
    manifest = json.loads(Path(demo["result"].outputs["run"]).read_text(encoding="utf-8"))
    assert manifest["module"] == "sigma_general"
    assert manifest["parameters"]["window"] == 180
    assert manifest["parameters"]["min_kmer_count"] == 3
    assert manifest["parameters"]["use_species_inventory"] is True
    assert "meme" in manifest["tools"] and "fimo" in manifest["tools"]
    assert manifest["tools"]["meme"]["checked_with"] == "shutil.which"
    assert "limitations" in manifest
    assert any("MEME" in x for x in manifest["limitations"])
    assert any("reference_only" in x or "inventario" in x
               for x in manifest["limitations"])
    assert manifest["inputs"]["sigma_inventory"]["n_types"] == 2
    assert manifest["inputs"]["sigma_prior"]["is_gold"] is False
    assert manifest["counts"]["n_sigma_inventory_types"] == 2
    assert manifest["counts"]["n_sigma_species_present_pwms"] == 1
    assert manifest["counts"]["n_sigma_reference_only_pwms"] == 1
    assert manifest["counts"]["sigma_pwms_reference_only"] == ["sigma32"]
    assert manifest["counts"]["n_promoter_known"] >= 1
    assert manifest["counts"]["n_promoter_known_species_inventory"] >= 1
    assert manifest["counts"]["n_promoter_known_reference_only"] == 0
    assert (manifest["counts"]["n_promoter_novel"] +
            manifest["counts"].get("n_promoter_novel_treemm", 0)) >= 1


def test_deterministic_with_seed(tmp_path: Path):
    sg._write_demo_dataset(tmp_path)
    outs = []
    for name in ("a", "b"):
        out = tmp_path / name
        res = sg.run_pipeline(
            tmp_path / "data", "demogen", out, window=180, max_fdr=0.05,
            seed=11, max_tfbs=50, min_kmer_count=3, log=lambda _m: None)
        outs.append((Path(res["outputs"]["promoters"]).read_text(encoding="utf-8"),
                     Path(res["outputs"]["tfbs"]).read_text(encoding="utf-8"),
                     Path(res["outputs"]["convergence"]).read_text(encoding="utf-8")))
    assert outs[0] == outs[1]


def test_bh_fdr_unit():
    q = sg._bh_fdr([0.01, 0.04, 0.03])
    assert q == pytest.approx([0.03, 0.04, 0.04])


def test_kmer_enrichment_rejects_low_complexity():
    assert sg._kmer_entropy("AAAAAA") == 0.0
    assert sg._kmer_entropy("ACGTAC") > 1.5
