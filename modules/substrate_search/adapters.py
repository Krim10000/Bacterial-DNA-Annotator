"""Registro de adaptadores de sustrato.

El motor general no predice cualquier sustrato: enruta el candidato al
adaptador correcto. Si no hay adaptador implementado o benchmark, se bloquea.
"""
from __future__ import annotations

from typing import Any

ADAPTERS: dict[str, dict[str, Any]] = {
    "protease/m16": {
        "substrate_type": "peptide",
        "enzyme_class": "3.4.24",
        "implemented": True,
        "benchmark": "data/benchmark/substrate_search/m16_group_benchmark.json",
        "benchmark_status": "limited",
        "experimental_status": "not_tested",
        "pwm": "data/reference/merops_m16_pwm.tsv",
        "requires": "PWM M16 + proteoma",
    },
    "protease/m13": {
        "substrate_type": "peptide",
        "enzyme_class": "3.4.24.11",
        "implemented": True,
        "benchmark": "data/benchmark/substrate_search/m13_group_benchmark.json",
        "benchmark_status": "limited",
        "experimental_status": "not_tested",
        "pwm": "data/reference/merops_m13_pwm.tsv",
        "requires": "PWM M13 + proteoma",
    },
    "protease/m20": {
        "substrate_type": "peptide",
        "enzyme_class": "3.4.17",
        "implemented": True,
        "benchmark": "data/benchmark/substrate_search/m20_group_benchmark.json",
        "benchmark_status": "limited",
        "experimental_status": "not_tested",
        "cterm": True,
        "model": "data/reference/merops_m20_cterm_model.json",
        "requires": "modelo C-terminal M20 (no P4–P4′)",
    },
    "protease/s1": {
        "substrate_type": "peptide",
        "enzyme_class": "3.4.21",
        "implemented": True,
        "benchmark": "data/benchmark/substrate_search/s1_group_benchmark.json",
        "benchmark_status": "limited",
        "experimental_status": "not_tested",
        "pwm": "data/reference/merops_s1_pwm.tsv",
        "skip_motif": True,
        "requires": "PWM S1 + proteoma; sin motivo M16",
    },
    "protease/unknown": {
        "substrate_type": "peptide",
        "enzyme_class": "3.4",
        "implemented": False,
        "benchmark": "",
        "benchmark_status": "none",
        "requires": "asignar familia",
    },
    "small_molecule": {
        "substrate_type": "metabolite",
        "enzyme_class": "1,2,3.1,3.5,4,5,6",
        "implemented": True,
        "benchmark": "data/benchmark/substrate_search/small_molecule_coverage.json",
        "benchmark_status": "coverage",
        "experimental_status": "not_tested",
        "small_molecule": True,
        "requires": "Rhea/BRENDA + metaboloma; docking pendiente",
    },
    "glycan": {
        "substrate_type": "glycan",
        "enzyme_class": "3.2",
        "implemented": False,
        "benchmark": "",
        "benchmark_status": "none",
        "requires": "CAZy + glicoma",
    },
    "nucleic_acid": {
        "substrate_type": "nucleic",
        "enzyme_class": "3.1.21-3.1.31",
        "implemented": False,
        "benchmark": "",
        "benchmark_status": "none",
        "requires": "motivo ADN/ARN + benchmark",
    },
    "lipid": {
        "substrate_type": "lipid",
        "enzyme_class": "3.1.1",
        "implemented": False,
        "benchmark": "",
        "benchmark_status": "none",
        "requires": "lípido + benchmark",
    },
}

M16_MOTIFS = ("HXXEH", "HExxH", "HxH", "HxxxH")


def _ecs(card: dict) -> list[str]:
    raw = str(card.get("candidate", {}).get("catalytic_ecs") or "")
    return [x.strip() for x in raw.replace(",", ";").split(";") if x.strip()]


def _motifs(card: dict) -> set[str]:
    raw = str(card.get("candidate", {}).get("motifs") or "")
    return {x.strip() for x in raw.replace(",", ";").split(";") if x.strip()}


def choose_adapter(card: dict) -> tuple[str | None, str]:
    """Devuelve (adapter_id, reason). No adivina si no hay EC/familia."""
    ecs = _ecs(card)
    motifs = _motifs(card)
    if any(e.startswith("3.4.21") for e in ecs):
        return "protease/s1", "EC 3.4.21 (S1)"
    if any(e.startswith("3.4.17") for e in ecs):
        return "protease/m20", "EC 3.4.17 (M20)"
    if any(e.startswith("3.4.24.11") or e.startswith("3.4.24.71") for e in ecs):
        return "protease/m13", "EC 3.4.24.11/71 (M13)"
    if "HXXEH" in motifs:
        return "protease/m16", "motivo HXXEH (M16)"
    if "HExxH" in motifs:
        return "protease/m13", "motivo HExxH (M13)"
    if any(e.startswith("3.4.24") for e in ecs):
        return "protease/m16", "EC 3.4.24 sin HExxH; se asume M16-like"
    if any(e.startswith("3.4") for e in ecs):
        return "protease/unknown", "proteasa sin familia M16"
    if any(e.startswith("3.2") for e in ecs):
        return "glycan", "EC 3.2"
    if any(e.startswith("3.1.21") or e.startswith("3.1.22")
           or e.startswith("3.1.23") or e.startswith("3.1.24")
           or e.startswith("3.1.25") or e.startswith("3.1.26")
           or e.startswith("3.1.27") or e.startswith("3.1.28")
           or e.startswith("3.1.29") or e.startswith("3.1.30")
           or e.startswith("3.1.31") for e in ecs):
        return "nucleic_acid", "EC 3.1.21-31"
    if any(e.startswith("3.1") for e in ecs):
        return "small_molecule", "EC 3.1 esterasa/fosfatasa"
    if any(e.startswith(("1.", "2.", "3.5", "4.", "5.", "6.")) for e in ecs):
        return "small_molecule", "EC 1/2/3.5/4/5/6"
    return None, "sin EC/familia compatible"
