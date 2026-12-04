"""Contrato de modos de ejecución (`modes`)."""
from __future__ import annotations

import pytest

from modules import discover
from modules.base import MODES, Module


def test_all_modules_declare_known_modes():
    for m in discover():
        assert m.modes, m.id
        assert set(m.modes) <= set(MODES), m.id


def test_no_catalog_only_module_claims_species():
    for m in discover():
        if m.scope == "catalog":
            assert "species" not in m.modes, m.id


def test_key_modes():
    mods = {m.id: m for m in discover()}
    assert mods["pocket_pipeline"].modes == ("catalog",)
    assert mods["pocket_evidence"].modes == ("catalog",)
    assert mods["pocket_metals"].modes == ("catalog", "species")
    assert mods["pocket_allostery"].modes == ("catalog", "species")
    assert mods["target_map"].modes == ("catalog", "species")
    assert mods["complexes"].modes == ("species",)
    assert mods["sigma"].modes == ("species",)
    assert mods["sigma_general"].modes == ("species",)
    assert mods["validation"].modes == ("benchmark",)


def test_invalid_mode_rejected():
    with pytest.raises(ValueError):
        Module("bad", "Bad", "", modes=("inventado",))


def test_modes_properties():
    m = Module("x", "X", "", scope="catalog_species",
               modes=("catalog",))
    assert m.needs_active_species and m.needs_catalog
    s = Module("s", "S", "", scope="species", modes=("species",))
    assert s.needs_active_species and not s.needs_catalog
