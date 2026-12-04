"""Clasificación de componentes no-TF."""
from __future__ import annotations

from modules.tf_candidates.module import NEG_COMPONENTS, _component


def test_component_classes():
    assert _component("30S ribosomal protein S14") == "ribosomal"
    assert _component("Flagellar hook-basal body protein FliE") == "flagellar"
    assert _component("Stage II sporulation protein SB") == "sporulation"
    assert _component("Chaperone modulatory protein CbpM") == "chaperone"
    assert _component("Septation ring formation regulator EzrA") == "septation"
    assert _component("lactose permease") == "transporter"
    assert _component("aspartate kinase") == "enzyme"
    assert _component("IS30 transposase") == "mobile"
    assert _component("Antitoxin YefM") == "toxin_antitoxin"
    assert _component("DNA-binding protein H-NS") == "architectural"


def test_sporulation_and_antitoxin_are_not_hard_veto():
    assert "sporulation" not in NEG_COMPONENTS
    assert "toxin_antitoxin" not in NEG_COMPONENTS
    assert "ribosomal" in NEG_COMPONENTS


def test_operon_function_context():
    from pathlib import Path
    from modules.tf_candidates.module import _context
    ctx = _context(Path("data"), "ecoli_k12", ["NP_414543.1"], {})
    row = ctx["NP_414543.1"]
    assert row["operon"]
    assert row["operon_size"] >= 2
    assert "enzyme" in row["operon_components"]
    assert row["operon_dominant"] == "enzyme"
    assert row["operon_products"]


def test_sigma_regulator_and_sensor_are_not_sigma():
    from modules.tf_candidates.module import _family
    assert _family("mucA", "Sigma factor AlgU negative regulatory protein") == "sigma_regulator"
    assert _family("mucB", "Sigma factor AlgU regulatory protein MucB") == "sigma_regulator"
    assert _family("fecR", "Ferric citrate uptake sigma factor regulator FecR") == "sigma_regulator"
    assert _family("phoQ", "Two-component sensor PhoQ") == "sensor_kinase"
    assert _family("fecI", "Ferric citrate uptake sigma factor FecI") == "sigma"
