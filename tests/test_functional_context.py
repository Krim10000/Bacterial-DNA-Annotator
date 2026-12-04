"""Pruebas del contexto funcional/genómico (137)."""
from __future__ import annotations

import importlib.util
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location(
    "functional_context", ROOT / "scripts" / "sigma" / "137_functional_context.py")
MOD = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
SPEC.loader.exec_module(MOD)


def test_selftest():
    base = {"description": "zinc transporter", "gene_name": "zntA",
            "features": "Metal-binding", "protein_class": "transporter"}
    assert MOD.classify_function(**base) == "metal_transporter"
    assert MOD.classify_function(description="ferritin", gene_name="ftnA",
                                 features="", protein_class="enzyme_like") == "metal_storage"
    assert MOD.classify_function(description="kinase", gene_name="kin",
                                 features="", protein_class="enzyme_like") == "enzyme_other"


def test_context_and_priority():
    assert MOD.context_class("metal_transporter", 2, 0, 5, True) == "metal_homeostasis_cluster"
    assert MOD.context_class("metal_enzyme", 0, 0, 3, True) == "metal_gene_in_operon"
    assert MOD.context_class("hypothetical", 0, 0, 5, True) == "no_metal_context"
    assert MOD.priority("metal_enzyme", "metal_gene_in_operon") == "A"
    assert MOD.priority("metal_enzyme", "isolated_metal_gene") == "B"
    assert MOD.priority("enzyme_other", "no_metal_context") == "C"
