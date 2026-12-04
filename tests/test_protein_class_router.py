"""Pruebas del router heurístico de clase de proteína.

El router es una heurística aislada: estas pruebas fijan el contrato de
salida, la prioridad sigma sobre enzima y que no se invente clase sin
evidencia. No prueban función biológica ni validación experimental.
"""
from __future__ import annotations

import copy

import pytest

import protein_class_router as router

ALLOWED_CLASSES = {
    "enzyme_like",
    "sigma_regulator",
    "other_regulator",
    "transporter",
    "ribosomal",
    "structural_accessory",
    "unknown",
}
ALLOWED_CONFIDENCE = {"high", "medium", "low", "unknown"}
ROUTE_FOR_CLASS = {
    "enzyme_like": "enzyme",
    "sigma_regulator": "sigma_regulator",
    "other_regulator": "regulator",
    "transporter": "transporter",
    "ribosomal": "ribosomal",
    "structural_accessory": "structural",
    "unknown": "unknown",
}


def assert_contract(record: dict) -> None:
    """Toda salida debe tener las cuatro claves y valores del contrato."""
    assert set(record) == {
        "protein_class", "class_confidence", "class_reason", "route",
    }
    assert record["protein_class"] in ALLOWED_CLASSES
    assert record["class_confidence"] in ALLOWED_CONFIDENCE
    assert isinstance(record["class_reason"], str)
    assert record["class_reason"].strip()
    assert record["route"] in router.ROUTES
    assert record["route"] == ROUTE_FOR_CLASS[record["protein_class"]]


def test_sigma_product_is_sigma_regulator_and_never_enzyme():
    record = router.route_record({
        "product": "RNA polymerase sigma factor RpoD",
        "hth": True,
    })
    assert_contract(record)
    assert record["protein_class"] == "sigma_regulator"
    assert record["route"] == "sigma_regulator"
    assert record["route"] != "enzyme"
    assert record["class_confidence"] == "high"
    # F2 (M-CSA) y F3 (P2Rank) no son evidencia enzimática en esta rama.
    assert "F2" in record["class_reason"]
    assert "F3" in record["class_reason"]


def test_hth_flag_routes_to_sigma_without_enzyme_route():
    record = router.route_record({"hth": True})
    assert_contract(record)
    assert record["protein_class"] == "sigma_regulator"
    assert record["route"] != "enzyme"
    # HTH no es específico de sigma: la clase es tentativa.
    assert record["class_confidence"] == "low"
    assert "HTH" in record["class_reason"]


def test_hth_domain_text_routes_to_sigma():
    record = router.route_record({
        "description": "helix-turn-helix domain protein",
    })
    assert record["protein_class"] == "sigma_regulator"
    assert record["route"] != "enzyme"


def test_pfam_hth_routes_to_sigma():
    assert router.route_record({"pfam": "PF01381"})["protein_class"] == (
        "sigma_regulator"
    )


def test_pfam_sigma_domain_routes_to_sigma():
    record = router.route_record({"pfam": "PF04542"})
    assert record["protein_class"] == "sigma_regulator"
    assert record["route"] == "sigma_regulator"


def test_transporter_with_tm_is_transporter():
    record = router.route_record({
        "description": "ABC transporter permease",
        "tm": 6,
    })
    assert_contract(record)
    assert record["protein_class"] == "transporter"
    assert record["route"] == "transporter"
    assert record["class_confidence"] in {"high", "medium"}


def test_transporter_requires_tm():
    record = router.route_record({"description": "MFS transporter"})
    assert_contract(record)
    assert record["protein_class"] != "transporter"
    assert record["protein_class"] == "unknown"
    assert "TM" in record["class_reason"]


def test_transporter_with_zero_tm_is_not_transporter():
    record = router.route_record({"description": "transporter", "tm": 0})
    assert record["protein_class"] == "unknown"
    assert record["route"] == "unknown"


@pytest.mark.parametrize("tm", [True, 6, "6", [1, 2], "yes"])
def test_tm_representations_count_as_positive(tm):
    record = router.route_record({"description": "permease", "tm": tm})
    assert record["protein_class"] == "transporter"


@pytest.mark.parametrize("tm", [False, 0, "0", [], None, "no"])
def test_tm_representations_count_as_negative(tm):
    record = router.route_record({"description": "permease", "tm": tm})
    assert record["protein_class"] == "unknown"


def test_known_enzyme_is_enzyme_like():
    record = router.route_record({"description": "alcohol dehydrogenase"})
    assert_contract(record)
    assert record["protein_class"] == "enzyme_like"
    assert record["route"] == "enzyme"
    assert record["class_confidence"] == "high"
    assert "dehydrogenase" in record["class_reason"]


@pytest.mark.parametrize("text", [
    "DNA polymerase",
    "beta-lactamase",
    "aminotransferase",
    "oxidoreductase",
    "peptidase",
    "epimerase",
])
def test_enzyme_keyword_variants(text):
    record = router.route_record({"description": text})
    assert record["protein_class"] == "enzyme_like"
    assert record["route"] == "enzyme"


def test_empty_description_is_unknown():
    record = router.route_record({"description": ""})
    assert_contract(record)
    assert record["protein_class"] == "unknown"
    assert record["class_confidence"] == "unknown"
    assert record["class_reason"] == "sin evidencia de clase en los campos disponibles"
    assert record["route"] == "unknown"


def test_empty_row_is_unknown():
    record = router.route_record({})
    assert_contract(record)
    assert record["protein_class"] == "unknown"


def test_sigma_wins_over_enzyme_when_both_signals_exist():
    record = router.route_record({
        "description": "RNA polymerase sigma factor",
        "product": "alcohol dehydrogenase",
    })
    assert_contract(record)
    assert record["protein_class"] == "sigma_regulator"
    assert record["route"] == "sigma_regulator"
    assert record["route"] != "enzyme"
    assert "F2" in record["class_reason"]
    assert "F3" in record["class_reason"]


def test_hth_wins_over_enzyme_signal():
    record = router.route_record({
        "description": "dehydrogenase with HTH domain",
        "hth": True,
    })
    assert record["protein_class"] == "sigma_regulator"
    assert record["route"] != "enzyme"


def test_other_regulator_without_sigma_signal():
    record = router.route_record({
        "description": "LysR family transcriptional regulator",
    })
    assert_contract(record)
    assert record["protein_class"] == "other_regulator"
    assert record["route"] == "regulator"
    assert record["class_confidence"] == "high"


def test_ribosomal_protein():
    record = router.route_record({"description": "30S ribosomal protein S12"})
    assert_contract(record)
    assert record["protein_class"] == "ribosomal"
    assert record["route"] == "ribosomal"


def test_structural_accessory_chaperone():
    record = router.route_record({"description": "molecular chaperone DnaK"})
    assert_contract(record)
    assert record["protein_class"] == "structural_accessory"
    assert record["route"] == "structural"


def test_membrane_plus_tm_is_tentative_transporter():
    record = router.route_record({"description": "membrane protein", "tm": 6})
    assert record["protein_class"] == "transporter"
    assert record["route"] == "transporter"
    assert record["class_confidence"] == "low"


def test_membrane_bound_enzyme_stays_enzyme():
    record = router.route_record({
        "description": "membrane-bound dehydrogenase",
        "tm": 6,
    })
    assert record["protein_class"] == "enzyme_like"
    assert record["route"] == "enzyme"


def test_anti_sigma_is_not_a_sigma_factor():
    record = router.route_record({"description": "anti-sigma factor Rsd"})
    assert record["protein_class"] == "other_regulator"
    assert record["route"] == "regulator"


def test_rna_polymerase_sigma_is_sigma_but_core_subunit_is_enzyme():
    sigma = router.route_record({"description": "RNA polymerase sigma factor"})
    core = router.route_record({"description": "RNA polymerase subunit alpha"})
    assert sigma["protein_class"] == "sigma_regulator"
    assert core["protein_class"] == "enzyme_like"
    assert core["route"] == "enzyme"


def test_ec_only_is_enzyme_like():
    record = router.route_record({"ec": "2.7.1.1"})
    assert record["protein_class"] == "enzyme_like"
    assert record["route"] == "enzyme"
    assert record["class_confidence"] == "medium"


def test_neighbor_products_do_not_assign_class():
    record = router.route_record({
        "description": "hypothetical protein",
        "neighbor_products": ["MFS transporter", "alcohol dehydrogenase"],
        "context": "operón de transporte",
    })
    assert record["protein_class"] == "unknown"
    assert record["route"] == "unknown"


def test_signal_peptide_alone_is_unknown():
    record = router.route_record({
        "description": "hypothetical protein",
        "signal_peptide": True,
    })
    assert record["protein_class"] == "unknown"


def test_none_and_non_mapping_are_unknown():
    assert router.route_record(None)["protein_class"] == "unknown"
    assert router.route_record(["description"])["protein_class"] == "unknown"


def test_input_row_is_not_mutated():
    row = {
        "description": "ABC transporter permease",
        "tm": 6,
        "hth": False,
        "neighbor_products": ["sigma factor"],
        "pfam": "PF00001",
    }
    before = copy.deepcopy(row)
    router.route_record(row)
    assert row == before


def test_hth_case_insensitive_and_list_fields():
    record = router.route_record({
        "hth": ["HTH_3", "PF01381"],
        "product": "transcriptional regulator",
    })
    assert record["protein_class"] == "sigma_regulator"
    assert record["route"] != "enzyme"


@pytest.mark.parametrize("row, expected_class, expected_route", [
    ({"product": "alcohol dehydrogenase"}, "enzyme_like", "enzyme"),
    ({"product": "sigma factor"}, "sigma_regulator", "sigma_regulator"),
    ({"product": "LysR family transcriptional regulator"},
     "other_regulator", "regulator"),
    ({"product": "MFS transporter", "tm": 12}, "transporter", "transporter"),
    ({"product": "30S ribosomal protein S9"}, "ribosomal", "ribosomal"),
    ({"product": "chaperone GroEL"}, "structural_accessory", "structural"),
    ({"product": "hypothetical protein"}, "unknown", "unknown"),
])
def test_all_classes_keep_route_contract(row, expected_class, expected_route):
    record = router.route_record(row)
    assert_contract(record)
    assert record["protein_class"] == expected_class
    assert record["route"] == expected_route

def test_bare_sigma_signal_routes_to_sigma():
    for text in ("sigma", "sigma-like protein"):
        record = router.route_record({"description": text})
        assert record["protein_class"] == "sigma_regulator"
        assert record["route"] != "enzyme"


class _RowLike:
    """Fila tipo pandas: tiene ``get`` pero no es ``Mapping``."""

    def __init__(self, data):
        self._data = data

    def get(self, key, default=None):
        return self._data.get(key, default)


def test_mapping_like_row_is_supported():
    record = router.route_record(_RowLike({"product": "alcohol dehydrogenase"}))
    assert record["protein_class"] == "enzyme_like"
    assert record["route"] == "enzyme"


def test_lysozyme_is_enzyme_like() -> None:
    record = router.route_record({"description": "T4 lysozyme"})
    assert record["protein_class"] == "enzyme_like"
    assert record["route"] == "enzyme"
