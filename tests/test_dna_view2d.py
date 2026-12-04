"""Pruebas del visor 2D y de su evaluación contract-level.

Todo es sintético salvo el caso LacI O1, que es un caso documentado de un solo
sitio y se usa solo para comprobar que O2/O3 quedan ``not_checked``.
"""
from __future__ import annotations

import json
import xml.etree.ElementTree as ET
from pathlib import Path

from modules.dna_topology.view2d import (
    demo_case,
    laci_case,
    laci_loop_case,
    load_case_from_modules,
    render_case_svg,
    render_circular_case_svg,
    render_html,
    render_laci_states_svg,
    render_loop_fold_svg,
    render_loop_geometry_scale_svg,
    render_scale_ladder_svg,
    render_twist_svg,
    write_example,
)
from modules.dna_topology.view_eval import (
    run_evaluation,
    format_markdown,
)

HEADER = "region_id\tcontig\tstart\tend\tstrand\n"


def _write(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")


def test_demo_svg_has_tracks_states_and_limits():
    svg = render_case_svg(demo_case())
    assert svg.startswith("<svg")
    assert "Arquitectura" in svg
    assert "NAPs" in svg
    assert "Torsión" in svg
    assert "Ocupación" in svg
    assert "Loops" in svg
    assert "candidate" in svg
    assert "no_evidence" in svg
    assert "not_checked" in svg
    assert "geometry_only" in svg
    assert "no es bending/twisting físico" in svg
    assert "no una trayectoria 3D" in svg
    assert "Presencia ≠ unión" in svg
    assert "Loop candidato ≠ loop demostrado" in svg
    ET.fromstring(svg)

    circular = render_circular_case_svg(demo_case())
    assert "vista circular" in circular
    assert "mapa genómico, no simulación física" in circular
    assert "No es un cromosoma doblado" in circular
    assert "geometry_only" not in circular or "candidate" in circular
    ET.fromstring(circular)

    twist = render_twist_svg(demo_case())
    assert "plectonema" in twist.lower()
    assert "no es una simulación" in twist.lower()
    assert "ΔLk" in twist
    ET.fromstring(twist)

    scale = render_scale_ladder_svg([demo_case(), laci_case()])
    assert "Escala logarítmica" in scale
    assert "loop" in scale and "cromosoma" in scale
    assert "no se ven a la misma escala lineal" in scale
    ET.fromstring(scale)


def test_html_has_two_cases_and_credits():
    html = render_html([demo_case(), laci_case(), laci_loop_case()])
    assert "Caso sintético controlado" in html
    assert "Caso documentado LacI" in html
    assert "LacI O1–O2/O1–O3" in html
    assert "Créditos" in html
    assert "webapp/browser.py" in html
    assert "Sin código de terceros" in html
    assert "not_checked" in html
    assert "Vista circular general" in html
    assert "Esquema de torsión" in html
    assert "Escala logarítmica" in html


def test_laci_loop_case_uses_documented_offsets_and_labels_literature():
    case = laci_loop_case()
    assert set(case["sites"]) == {"lacO1", "lacO2", "lacO3"}
    assert case["sites"]["lacO2"]["evidence"] == \
        "derived_from_documented_offsets"
    assert case["sites"]["lacO3"]["evidence"] == \
        "derived_from_documented_offsets"
    by_pair = {(loop["site_a"], loop["site_b"]): loop
               for loop in case["loops"]}
    assert by_pair[("lacO1", "lacO2")]["distance_bp"] == 401.0
    assert by_pair[("lacO1", "lacO3")]["distance_bp"] == 92.0
    assert all(loop["status"] == "no_evidence" for loop in case["loops"])
    assert all(loop["evidence_kind"] == "literature_documented"
               for loop in case["loops"])
    fold = render_loop_fold_svg(case, by_pair[("lacO1", "lacO2")])
    assert "Sub-ventana: lacO1–lacO2" in fold
    assert "401" in fold
    assert "literatura" in fold.lower()
    assert "RNAP" in fold
    assert "LacI" in fold and "represor" in fold
    assert "TSS" in fold
    assert "bloquea RNAP" in fold
    assert "no se calcula la longitud" in fold
    ET.fromstring(fold)
    linear = render_case_svg(case)
    assert "RNAP / P_lac" in linear
    assert "TSS" in linear
    assert "lacO2" in linear and "lacO3" in linear


def test_laci_states_svg_shows_repressor_mechanism():
    svg = render_laci_states_svg(laci_loop_case())
    assert "1. LacI se une a O1" in svg
    assert "2. Puente O1–O3: loop" in svg
    assert "3. Inductor: liberación" in svg
    assert "RNAP" in svg and "bloquea RNAP" in svg
    assert "LacI (represor)" in svg
    assert "no es loop extrusion" in svg
    assert "transcripción activa" in svg
    assert "transcripción bloqueada" in svg
    ET.fromstring(svg)


def test_loop_geometry_scale_panel_respects_distances_and_phase():
    svg = render_loop_geometry_scale_svg(laci_loop_case())
    assert "401 pb" in svg and "92 pb" in svg
    assert "68.6°" in svg and "274.3°" in svg
    assert "circunferencia" in svg
    assert "giros" in svg
    assert "RNAP/P" in svg
    assert "distribución local de bending" in svg
    assert "Relación de tamaños" in svg
    ET.fromstring(svg)


def test_laci_case_does_not_invent_o2_o3():
    case = laci_case()
    assert list(case["sites"]) == ["lacO1"]
    assert {item["site_id"] for item in case["missing_sites"]} == {
        "lacO2", "lacO3"}
    svg = render_case_svg(case)
    assert "lacO2" in svg and "lacO3" in svg
    assert "No localizados" in svg
    assert "candidate" not in svg or "not_checked" in svg


def test_write_example_creates_svg_html_json_and_readme(tmp_path: Path):
    paths = write_example(tmp_path)
    for key in ("index", "svg", "circular", "twist", "scale", "states",
                "geometry", "json", "readme"):
        assert paths[key].exists(), key
    assert "<svg" in paths["svg"].read_text(encoding="utf-8")
    assert "<!DOCTYPE html>" in paths["index"].read_text(encoding="utf-8")
    cases = json.loads(paths["json"].read_text(encoding="utf-8"))
    assert len(cases) == 3
    assert paths["loop_folds"]
    assert all(path.exists() for path in paths["loop_folds"])
    ET.fromstring(paths["svg"].read_text(encoding="utf-8"))


def _make_module_outputs(root: Path) -> None:
    topo = root / "dna_topology" / "demo"
    arch = root / "dna_architectural" / "demo"
    loop = root / "dna_loop" / "demo"
    _write(topo / "architectural_features.tsv",
           "genome\tregion_id\tcontig\tstart\tend\tstrand\tstatus\t"
           "curvature_proxy\tbendability_proxy\n"
           "demo\tr1\tchr1\t1000\t1200\t+\tcandidate\t0.8\t0.4\n")
    _write(topo / "architecture_components.tsv",
           "genome\tregion_id\tcontig\tstart\tend\tstrand\tstatus\t"
           "thresholds_met\ta_tract_count_ext\tg4_motif_count\n"
           "demo\tr1\tchr1\t1000\t1200\t+\tcandidate\tphase\t3\t1\n")
    _write(topo / "torsion_context.tsv",
           "genome\tregion_id\tcomponent\tmechanism\tstatus\tmetric_value\t"
           "metric_kind\tthreshold\tevidence\tlimits\tsource\n"
           "demo\tr1\tsupercoiling_torsion\tsupercoiling_delta_lk\t"
           "not_checked\t\tnone\t\tSin medición.\t\tx\n")
    _write(topo / "occupancy_context.tsv",
           "genome\tregion_id\tcomponent\tmechanism\tstatus\tmetric_value\t"
           "metric_kind\tthreshold\tevidence\tlimits\tsource\n"
           "demo\tr1\troadblock_occupancy\troadblock_occupancy\t"
           "not_checked\t\tnone\t\tSin ocupación.\t\tx\n")
    _write(arch / "nap_context.tsv",
           "genome\tregion_id\tcontig\tstart\tend\tstrand\twindow_bp\t"
           "window_len\tvalid_bp\tstatus\tnap_factors_present\t"
           "presence_status\toccupancy_status\tbinding_status\tat_frac\t"
           "a_tract_max\tcurvature_proxy\tbendability_proxy\tgc_skew\t"
           "g4_motif_count\tg4_proxy_per_kb\tinverted_repeat_pairs\t"
           "repeat_density_proxy\tevidence\tlimits\n"
           "demo\tr1\tchr1\t1000\t1200\t+\t200\t200\t200\tnot_checked\t"
           "H-NS\tcandidate\tnot_checked\tnot_checked\t0.5\t4\t0.8\t0.4\t"
           "0\t1\t0\t1\t0\tpresencia\tlímite\n")
    _write(arch / "nap_candidates.tsv",
           "genome\tregion_id\tfactor\tmechanism\tstatus\tmetric_value\t"
           "metric_kind\toperator_model\tmode\tevidence\tlimits\tsource\n"
           "demo\tr1\tH-NS\tnap_presence\tcandidate\t1\tcount\t"
           "not_discrete\tnucleoid\tpresencia\tlímite\ttf\n"
           "demo\tr1\tH-NS\tnap_occupancy\tnot_checked\t0\tcount\t"
           "not_discrete\tnucleoid\tsin ocupación\tlímite\tnap\n"
           "demo\tr1\tH-NS\tnap_binding\tnot_checked\t0\tcount\t"
           "not_discrete\tnucleoid\tsin unión\tlímite\tnap\n")
    _write(loop / "loop_sites.tsv",
           "genome\tsite_id\tregion_id\tcontig\tstart\tend\tstrand\tmotif\t"
           "family\tsource\tevidence\tscore\tstatus\treason\n"
           "demo\ts1\tr1\tchr1\t1050\t1070\t-\tO1\tLacI\tsynthetic\t"
           "curated\t\tcandidate\t\n"
           "demo\ts2\tr1\tchr1\t1071\t1091\t+\tO2\tLacI\tsynthetic\t"
           "curated\t\tcandidate\t\n")
    _write(loop / "loop_geometry.tsv",
           "genome\tregion_id\tsite_a\tsite_b\tcontig\tdistance_bp\tturns\t"
           "phase_deg\tphase_class\tsame_face\topposite_face\t"
           "same_face_dev_bp\topposite_face_dev_bp\tgeometry_compatible\t"
           "relative_orientation\tarrangement\tstatus\tclaim_level\t"
           "loop_demonstrated\tmetric_value\tmetric_kind\tevidence\tlimits\n"
           "demo\tr1\ts1\ts2\tchr1\t21.0\t2.0\t0.0\tsame_face\tyes\tno\t"
           "0.0\t5.25\tyes\tinverted\tconvergent\tcandidate\tgeometry_only\t"
           "no\t0.0\tbp\tgeometría\tlímite\n")


def test_load_case_from_modules(tmp_path: Path):
    out = tmp_path / "out"
    _make_module_outputs(out)
    case = load_case_from_modules(out, "demo", "r1")
    assert case["genome"] == "demo"
    assert case["region_start"] == 1000
    assert case["naps"][0]["factor"] == "H-NS"
    assert case["naps"][0]["binding"] == "not_checked"
    assert case["torsion"]["status"] == "not_checked"
    assert len(case["loops"]) == 1
    assert case["loops"][0]["status"] == "candidate"
    svg = render_case_svg(case)
    assert "H-NS" in svg
    assert "s1" in svg and "s2" in svg
    assert "geometry_only" in svg


def test_evaluation_is_contract_level_and_has_no_false_candidates():
    report = run_evaluation()
    loop = report["loop_geometry"]
    assert loop["n"] == 10
    assert (loop["tp"], loop["fp"], loop["tn"], loop["fn"]) == (4, 0, 6, 0)
    assert loop["baselines"]["always_candidate"]["fp"] == 6
    assert loop["baselines"]["always_not_checked"]["fn"] == 4
    assert loop["accuracy_contract"] == 1.0
    assert "no es accuracy biológica" in loop["note"]

    nap = report["nap_presence"]
    assert (nap["tp"], nap["fp"], nap["tn"], nap["fn"]) == (5, 0, 3, 0)
    assert nap["binding_without_table"]["binding_status"] == "not_checked"

    assert report["no_gold_interfaces"]["pass"] is True
    assert report["no_gold_interfaces"]["torsion_false_candidates"] == 0
    assert report["no_gold_interfaces"]["occupancy_false_candidates"] == 0

    assert report["documented_laci"]["pass"] is True
    assert report["documented_laci"]["located"] == ["lacO1"]
    assert set(report["documented_laci"]["missing"]) == {"lacO2", "lacO3"}

    loop = report["documented_laci_loop"]
    assert loop["pass"] is True
    assert loop["loops"] == {"lacO1-lacO2": 401.0, "lacO1-lacO3": 92.0}
    assert loop["checks"]["geometry_not_candidate"] is True
    assert loop["checks"]["literature_evidence"] is True
    assert loop["checks"]["promoter_present"] is True
    assert loop["checks"]["promoter_approx"] is True

    assert report["view_claims"]["pass"] is True
    assert "webapp/browser.py" in " ".join(report["credits"])
    assert "Sin código de terceros" in " ".join(report["credits"])


def test_tool_comparison_has_own_existing_and_combine_decisions():
    report = run_evaluation()
    decisions = " ".join(item["decision"] for item in report["tool_comparison"])
    assert "mantener" in decisions
    assert "combinar" in decisions
    assert "usar" in decisions
    assert any("JBrowse" in item["tool"] for item in report["tool_comparison"])
    assert any("oxDNA" in item["tool"] for item in report["tool_comparison"])
    assert set(report["decision"]) == {"own", "existing", "combine",
                                       "no_replace"}


def test_format_markdown_contains_fp_fn_and_no_gold():
    text = format_markdown(run_evaluation())
    assert "TP=4 FP=0 TN=6 FN=0" in text
    assert "TP=5 FP=0 TN=3 FN=0" in text
    assert "no_gold" in text
    assert "Caso documentado LacI" in text
    assert "lacO1-lacO2" in text


def test_evaluation_document_and_example_files_exist():
    root = Path(__file__).resolve().parents[1]
    doc = (root / "docs/DNA_VISUALIZATION_EVALUATION.md").read_text(
        encoding="utf-8")
    for token in ("no_gold", "Créditos", "JBrowse", "oxDNA",
                  "TP=4, FP=0, TN=6, FN=0", "Sin código de terceros",
                  "contract-level", "LacI", "plectonema", "vista circular"):
        assert token in doc, token
    for relative in ("docs/examples/dna_topology_view/index.html",
                     "docs/examples/dna_topology_view/demo_case.svg",
                     "docs/examples/dna_topology_view/demo_case_circular.svg",
                     "docs/examples/dna_topology_view/demo_case_twist.svg",
                     "docs/examples/dna_topology_view/scale_ladder.svg",
                     "docs/examples/dna_topology_view/laci_states.svg",
                     "docs/examples/dna_topology_view/loop_geometry_scale.svg",
                     "docs/examples/dna_topology_view/loop_fold_lacO1_lacO2.svg",
                     "docs/examples/dna_topology_view/loop_fold_lacO1_lacO3.svg",
                     "docs/examples/dna_topology_view/cases.json",
                     "docs/examples/dna_topology_view/README.md"):
        assert (root / relative).exists(), relative


def test_end_to_end_modules_to_viewer(tmp_path: Path):
    """Los TSV reales de los módulos se convierten en un caso del visor."""
    import json
    from modules import get
    from modules.base import RunContext

    data = tmp_path / "data"
    out = tmp_path / "out"
    base = data / "regulation" / "demo"
    base.mkdir(parents=True)
    seq = list("ACGT" * 300)
    seq[200:220] = list("AAAA" + "CGCGCG" + "AAAA" + "CG")
    seq[600:800] = list("GGGCCC" * 33 + "GG")
    text = "".join(seq)
    (base / "operons.tsv").write_text(
        "operon_id\tlabel\tcontig\tstart\tend\tstrand\n"
        "op1\tuno\tchr1\t401\t500\t1\n", encoding="utf-8")
    (base / "genes_meta.json").write_text(json.dumps({
        "genome": "demo",
        "seq_source": {"kind": "fasta",
                       "path": "regulation/demo/demo.fna"}}),
        encoding="utf-8")
    (base / "demo.fna").write_text(">chr1\n" + text + "\n", encoding="utf-8")
    (base / "dna_sites.tsv").write_text(
        "site_id\tregion_id\tcontig\tstart\tend\tstrand\n"
        "s1\top1\tchr1\t450\t470\t+\n"
        "s2\top1\tchr1\t471\t491\t-\n", encoding="utf-8")
    for module_id in ("dna_topology", "dna_architectural", "dna_loop"):
        module = get(module_id)
        result = module.run(RunContext(data, out, module.config({})), "demo")
        assert result.ok, (module_id, result.error)
    case = load_case_from_modules(out, "demo", "op1", data)
    assert case["region_id"] == "op1"
    assert case["torsion"]["status"] == "not_checked"
    assert len(case["loops"]) == 1
    assert case["loops"][0]["status"] == "candidate"
    svg = render_case_svg(case)
    assert "geometry_only" in svg
    assert "not_checked" in svg
    assert "vista circular" in render_circular_case_svg(case)
    assert "plectonema" in render_twist_svg(case).lower()
