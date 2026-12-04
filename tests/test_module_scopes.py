"""Contrato de alcance (`scope`) de los módulos."""
from __future__ import annotations

import pytest

from modules import discover
from modules.base import SCOPES, Module, scope_label


def test_all_modules_have_valid_scope():
    mods = discover()
    assert len(mods) >= 39
    for m in mods:
        assert m.scope in SCOPES, m.id


def test_scope_counts_and_key_examples():
    mods = {m.id: m for m in discover()}
    assert mods["pocket_metals"].scope == "catalog_species"
    assert mods["pocket_allostery"].scope == "catalog_species"
    assert mods["pocket_pipeline"].scope == "catalog"
    assert mods["pocket_evidence"].scope == "catalog"
    assert mods["sigma_general"].scope == "catalog_species"
    assert mods["validation"].scope == "benchmark"
    assert mods["regulation"].scope == "species"
    assert mods["complexes"].scope == "catalog_species"
    assert mods["target_map"].scope == "catalog_species"


def test_scope_properties():
    m = Module("x", "X", "", scope="catalog_species")
    assert m.needs_active_species and m.needs_catalog
    assert not m.needs_reference
    b = Module("b", "B", "", scope="benchmark", modes=("benchmark",))
    assert not b.needs_active_species
    assert b.needs_reference
    assert scope_label("catalog_species") == "Catálogo × especie"


def test_invalid_scope_rejected():
    with pytest.raises(ValueError):
        Module("bad", "Bad", "", scope="inventado")
