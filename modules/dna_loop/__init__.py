"""Loops físicos de ADN: geometría de pares de sitios.

Distancia, orientación y fase helicoidal se calculan; un par compatible es un
loop candidato (``claim_level=geometry_only``), nunca un loop demostrado.
LacI O1/O2/O3 es un caso de estudio, no entrenamiento.
"""
from .case import CASE_PATH, case_report, case_sites, load_case  # noqa: F401
from .geometry import (  # noqa: F401
    EVIDENCE_FIELDS,
    GEOMETRY_FIELDS,
    SITE_FIELDS,
    Site,
    arrangement,
    helical_phase,
    loop_pairs,
    pair_geometry,
    pwm_sites,
    pwm_sites_from_regions,
    read_pwms,
    read_sites,
    region_evidence,
    relative_orientation,
)
from .module import (  # noqa: F401
    CONTRACT,
    MODULE,
    MODULE_ID,
    run_fn,
    selftest_fn,
    status_fn,
)

__all__ = [
    "CASE_PATH",
    "CONTRACT",
    "EVIDENCE_FIELDS",
    "GEOMETRY_FIELDS",
    "MODULE",
    "MODULE_ID",
    "SITE_FIELDS",
    "Site",
    "arrangement",
    "case_report",
    "case_sites",
    "helical_phase",
    "load_case",
    "loop_pairs",
    "pair_geometry",
    "pwm_sites",
    "pwm_sites_from_regions",
    "read_pwms",
    "read_sites",
    "region_evidence",
    "relative_orientation",
    "run_fn",
    "selftest_fn",
    "status_fn",
]
