"""Contrato del módulo de candidatos a TF."""
from __future__ import annotations

from pathlib import Path

from modules.registry import get

ROOT = Path(__file__).resolve().parents[1]


def test_module_contract():
    m = get("tf_candidates")
    assert m is not None
    assert m.input_kind == "genome"
    assert m.order == 27
    assert "hmmsearch" in m.requires
    assert "diamond" in m.requires
    assert m.status(ROOT / "data").available
    assert "OK" in m.selftest()


def test_architecture_filter_declared():
    from modules.tf_candidates.module import ARCH_NON_TF
    assert any(x.startswith(ARCH_NON_TF) for x in ("DDE_Tnp_1", "Phage_integrase"))
    assert not any("HTH_1".startswith(x) for x in ARCH_NON_TF)


def test_family_and_component_options():
    m = get("tf_candidates")
    keys = {o.key for o in m.options}
    assert "family_rescue" in keys
    assert "component" in __import__("modules.tf_candidates.module", fromlist=["FIELDS"]).FIELDS
