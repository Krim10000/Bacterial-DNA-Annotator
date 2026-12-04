"""Contrato de los cinco componentes de arquitectura/topología.

Todo es sintético: no se leen datos del proyecto ni se usa la red.
"""
from __future__ import annotations

import json
from pathlib import Path

import pytest

from modules import get
from modules.dna_topology.contracts import (
    COMPONENTS,
    CONTRACT_FIELDS,
    GOLD_NO_GOLD,
    INTEGRATION_TARGETS,
    INTERFACE_CANDIDATE_FIELDS,
    STATUSES,
    component,
    component_ids,
    contracts_as_rows,
    interface_candidate,
)


def test_five_components_are_declared_and_unique():
    assert len(COMPONENTS) == 5
    ids = component_ids()
    assert len(set(ids)) == 5
    assert ids == (
        "dna_architecture",
        "architectural_proteins",
        "supercoiling_torsion",
        "dna_loops",
        "roadblock_occupancy",
    )
    for component_id in ids:
        assert component(component_id).component_id == component_id


def test_each_component_declares_inputs_outputs_states_and_limits():
    for item in COMPONENTS:
        assert item.inputs, item.component_id
        assert item.outputs, item.component_id
        assert item.states == STATUSES
        assert item.limits, item.component_id
        assert item.gold in {GOLD_NO_GOLD, "partial_reference"}
        assert item.gold_note
        assert set(INTEGRATION_TARGETS) <= set(item.integrates_with)
        assert item.integration_rules
        data = item.as_dict()
        assert json.loads(json.dumps(data))["component_id"] == \
            item.component_id


def test_torsion_loops_and_occupancy_are_honest_about_gold():
    torsion = component("supercoiling_torsion")
    loops = component("dna_loops")
    occupancy = component("roadblock_occupancy")
    assert torsion.gold == GOLD_NO_GOLD
    assert loops.gold == GOLD_NO_GOLD
    assert occupancy.gold == GOLD_NO_GOLD
    assert "interface" in torsion.implementation
    assert "interface" in occupancy.implementation
    assert "interface" in loops.implementation
    assert any("no se estima" in limit.lower()
               for limit in torsion.limits)


def test_no_probability_columns_and_declared_states():
    assert not any("prob" in field.lower()
                   for field in INTERFACE_CANDIDATE_FIELDS)
    assert "score" not in INTERFACE_CANDIDATE_FIELDS
    row = interface_candidate(
        "g", "r1", "dna_loops", "dna_loop", "candidate",
        metric_value=1.0, metric_kind="turn", evidence="synthetic",
        limits="geometry only", source="test",
    )
    assert row["status"] == "candidate"
    assert set(INTERFACE_CANDIDATE_FIELDS) <= set(row)
    with pytest.raises(ValueError):
        interface_candidate("g", "r1", "c", "m", "probability")


def test_contract_rows_are_flat_table_ready():
    rows = contracts_as_rows()
    assert len(rows) == 5
    for row in rows:
        assert tuple(row) == CONTRACT_FIELDS
        assert isinstance(row["inputs"], str)
        assert isinstance(row["outputs"], str)
        assert isinstance(row["integration_rules"], str)


def test_documentation_contract():
    root = Path(__file__).resolve().parents[1]
    doc = (root / "docs/DNA_TOPOLOGY_COMPONENTS.md").read_text(
        encoding="utf-8")
    assert "2026-11-29" in doc
    for token in ("control_loops", "sigma_general", "tf_candidates",
                  "no_gold", "ΔLk", "O1/O2/O3", "Herramientas",
                  "CREDITOS.md", "presencia ≠ unión",
                  "loop candidato", "no_gold", "Cómo se crea una interfaz",
                  "De dónde salen los datos", "Para qué se usa",
                  "Trazabilidad", "PubMed", "Rhodes", "Rhee", "Dekker",
                  "Importadores futuros", "topo-seq", "ChIP-exo", "3C/4C",
                  "Visualización y cruce de efectos",
                  "reutilizar vs. reimplementar", "JBrowse", "oxDNA"):
        assert token in doc, token

    for relative in ("modules/dna_architectural/README.md",
                     "modules/dna_loop/README.md"):
        text = (root / relative).read_text(encoding="utf-8")
        assert "2026-11-29" in text, relative
        assert "Herramientas y bases de datos" in text, relative
        assert "CREDITOS.md" in text, relative
        assert "## Benchmark" in text, relative
        assert "no_gold" in text, relative

def test_dna_modules_are_species_not_catalog():
    """Los tres módulos dependen de la especie activa, no de un catálogo."""
    for module_id in ("dna_topology", "dna_architectural", "dna_loop"):
        module = get(module_id)
        assert module is not None, module_id
        assert module.scope == "species", module_id
        assert module.modes == ("species",), module_id
        assert module.input_kind == "genome", module_id
        assert module.needs_active_species is True, module_id
        assert module.needs_catalog is False, module_id
        assert module.needs_reference is False, module_id

