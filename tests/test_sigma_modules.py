"""Pruebas de la capa de módulos funcionales sigma.

Solo funciones puras de extracción de términos, agrupación y estadística.
No dependen de los 400 genomas ni de datos pesados.
"""
from __future__ import annotations

import importlib.util
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
MODULE_PATH = ROOT / "scripts" / "sigma" / "80_build_modules.py"

_spec = importlib.util.spec_from_file_location("sigma_modules_builder",
                                               MODULE_PATH)
assert _spec is not None and _spec.loader is not None
SM = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(SM)


# --------------------------------------------------------------------------
# Fixtures sintéticas
# --------------------------------------------------------------------------
@pytest.fixture
def rows():
    return [
        {
            "genome": "demo", "operon_id": "demo:1:+",
            "operon_label": "abcA", "sigma": "sigma32",
            "sigma_class": "stress", "confidence_label": "sospecha_fuerte",
            "sigma_status": "assigned", "target_genes": "abcA,abcB",
            "target_functions": (
                "abcA:chaperone A [EC 1.1.1.1]; abcB:heat shock protein"
            ),
            "tf_overlap": "1", "tf_names": "LexA",
        },
        {
            "genome": "demo", "operon_id": "demo:2:+",
            "operon_label": "abcC", "sigma": "sigma32",
            "sigma_class": "stress", "confidence_label": "sospecha_media",
            "sigma_status": "assigned", "target_genes": "abcC",
            "target_functions": "abcC:chaperone B",
            "tf_overlap": "0", "tf_names": "",
        },
        {
            "genome": "demo", "operon_id": "demo:3:+",
            "operon_label": "xyzA", "sigma": "sigma70",
            "sigma_class": "housekeeping",
            "confidence_label": "sospecha_fuerte",
            "sigma_status": "assigned", "target_genes": "xyzA",
            "target_functions": "xyzA:ribosomal protein L1",
            "tf_overlap": "not_available", "tf_names": "not_available",
        },
        {
            "genome": "demo", "operon_id": "demo:4:+",
            "operon_label": "xyzB", "sigma": "sigma70",
            "sigma_class": "housekeeping",
            "confidence_label": "sospecha_baja",
            "sigma_status": "ambiguous", "target_genes": "xyzB",
            "target_functions": "xyzB:DNA polymerase III [EC 2.7.7.7]",
            "tf_overlap": "0", "tf_names": "",
        },
    ]


# --------------------------------------------------------------------------
# Términos
# --------------------------------------------------------------------------
def test_extract_terms_ec_rhea_producto_y_keyword():
    terms = SM.extract_terms(
        "abcA:chaperone A [EC 1.1.1.1] [RHEA:12345]; abcB:flagellin"
    )
    assert ("ec", "1.1.1.1") in terms
    assert ("rhea", "RHEA:12345") in terms
    assert ("kw", "chaperone") in terms
    assert ("kw", "flagellar") in terms
    assert ("product", "chaperone a") in terms
    assert ("product", "flagellin") in terms


def test_extract_terms_descarta_genericos_y_moviles():
    assert SM.extract_terms("hypothetical protein") == []
    generic = SM.extract_terms("putative inner membrane protein")
    assert not any(term_type == "product" for term_type, _ in generic)
    assert ("kw", "membrane") in generic
    assert SM.extract_terms("IS5 transposase") == []
    assert SM.extract_terms("not_available") == []
    assert SM.extract_terms("") == []


def test_extract_terms_completa_ec_desde_genes_tsv():
    annotations = {"abcA": {"product": "chaperone A", "ec": "9.9.9.9"}}
    terms = SM.extract_terms("abcA:chaperone A", "abcA", annotations)
    assert ("ec", "9.9.9.9") in terms


def test_keyword_prioriza_especifico():
    assert SM.keyword_for_product("flagellar basal-body rod protein") == \
        "flagellar"
    assert SM.keyword_for_product("50S ribosomal protein L1") == "ribosomal"
    assert SM.keyword_for_product("ATP-dependent protease") == "protease"
    assert SM.keyword_for_product("DNA polymerase III") == "dna replication"


def test_parse_genes():
    assert SM.parse_genes("abcA,abcB,abcA") == ["abcA", "abcB"]
    assert SM.parse_genes("not_available") == []
    assert SM.parse_genes("") == []


# --------------------------------------------------------------------------
# Estadística
# --------------------------------------------------------------------------
def test_fisher_exact_greater_valor_conocido():
    pvalue = SM.fisher_exact_greater(8, 2, 1, 5)
    assert pvalue == pytest.approx(0.024475524475524476, rel=1e-12)
    assert SM.fisher_exact_greater(5, 5, 5, 85) == pytest.approx(
        0.00067162774826505, rel=1e-12
    )


def test_fisher_exact_greater_bordes():
    assert SM.fisher_exact_greater(0, 0, 0, 0) == 1.0
    assert SM.fisher_exact_greater(0, 5, 0, 5) == 1.0
    assert SM.fisher_exact_greater(3, 0, 0, 4) <= 1.0


def test_bh_fdr_monotonia_y_empates():
    qvalues = SM.bh_fdr([0.01, 0.04, 0.03, 0.5])
    assert qvalues[0] <= qvalues[2] <= qvalues[1]
    assert qvalues[0] == pytest.approx(0.04, rel=1e-12)
    assert SM.bh_fdr([]) == []
    ties = SM.bh_fdr([0.02, 0.02])
    assert ties[0] == ties[1]


def test_enrichment_marca_ok_y_not_available():
    ok = SM._enrichment(5, 10, 10, 100)
    assert ok["status"] == "ok"
    assert ok["pvalue"] is not None
    assert ok["odds_ratio"] is not None

    few = SM._enrichment(2, 4, 2, 8)
    assert few["status"] == "not_available"
    assert few["pvalue"] is None


# --------------------------------------------------------------------------
# Agrupación y tiers
# --------------------------------------------------------------------------
def test_confidence_tier():
    assert SM.confidence_tier({"strong": 3, "medium": 0, "low": 0,
                               "none": 0}) == "alta"
    assert SM.confidence_tier({"strong": 1, "medium": 1, "low": 0,
                               "none": 0}) == "alta"
    assert SM.confidence_tier({"strong": 0, "medium": 1, "low": 0,
                               "none": 0}) == "media"
    assert SM.confidence_tier({"strong": 0, "medium": 0, "low": 0,
                               "none": 1}) == "baja"


def test_build_modules_agrupa_por_sigma_y_termino(rows):
    modules, stats = SM.build_modules(
        rows, genome="demo", scope="all", min_operons=2
    )
    assert stats["n_operons_selected"] == 4
    assert stats["n_operons_with_terms"] == 4
    assert stats["n_modules_raw"] >= stats["n_modules"]
    assert stats["n_modules"] >= 1

    chaperone = [
        module for module in modules
        if module["sigma"] == "sigma32" and module["term"] == "chaperone"
    ]
    assert len(chaperone) == 1
    module = chaperone[0]
    assert module["n_operons"] == 2
    assert module["n_genes"] == 3
    assert module["n_operons_strong"] == 1
    assert module["n_operons_medium"] == 1
    assert module["confidence_tier"] == "alta"
    assert module["tf_overlap"] == 1
    assert module["tf_names"] == "LexA"
    assert module["scope"] == "all"
    assert module["genomes_support"] == 1
    assert module["enrichment_status"] == "not_available"


def test_build_modules_core_excluye_baja_confianza(rows):
    core, core_stats = SM.build_modules(
        rows, genome="demo", scope="core", min_operons=1
    )
    assert core_stats["n_operons_selected"] == 3
    assert any(module["sigma"] == "sigma70"
               and module["term"] == "ribosomal" for module in core)
    assert not any(module["sigma"] == "sigma70"
                   and module["term"] == "dna replication" for module in core)


def test_build_modules_sin_terminos_no_inventa():
    modules, stats = SM.build_modules(
        [{
            "genome": "demo", "operon_id": "demo:9:+", "sigma": "sigma70",
            "confidence_label": "sospecha_fuerte",
            "sigma_status": "assigned", "target_genes": "x",
            "target_functions": "hypothetical protein",
            "tf_overlap": "not_available", "tf_names": "not_available",
        }],
        genome="demo", scope="all", min_operons=1,
    )
    assert modules == []
    assert stats["n_modules"] == 0
    assert stats["n_operons_with_terms"] == 0


def test_build_modules_tf_not_available():
    modules, _ = SM.build_modules(
        [{
            "genome": "demo", "operon_id": "demo:1:+",
            "operon_label": "x", "sigma": "sigma70",
            "confidence_label": "sospecha_fuerte",
            "sigma_status": "assigned", "target_genes": "x",
            "target_functions": "x:ribosomal protein L1",
            "tf_overlap": "not_available", "tf_names": "not_available",
        }],
        genome="demo", scope="all", min_operons=1,
    )
    assert len(modules) == 2  # kw:ribosomal y product:ribosomal protein l1
    assert all(module["tf_status"] == "not_available" for module in modules)
    assert all(module["tf_overlap"] == "not_available" for module in modules)


def test_selftest():
    assert SM.selftest().startswith("OK sigma_modules selftest")
