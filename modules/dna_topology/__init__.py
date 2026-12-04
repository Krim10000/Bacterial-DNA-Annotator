"""Topología y arquitectura del ADN: features de secuencia, sin medición.

El contrato vive en :mod:`modules.dna_topology.module`. Este paquete solo lo
hace descubrible por ``modules.registry.discover()``.

Qué es: features por ventana regulatoria (A-tracts, AT-richness, curvatura
proxy, bendability, GC skew) y candidatos con estados ``candidate``,
``no_evidence`` y ``not_checked``.

Qué no es: una medición de supercoiling, ΔLk, unión de proteínas
arquitectónicas o loops LacI. Ver ``README.md`` y
``docs/DNA_TOPOLOGY_PLAN.md``.
"""
from .contracts import (  # noqa: F401
    COMPONENTS,
    INTERFACE_CANDIDATE_FIELDS,
    STATUSES,
    contracts_as_rows,
)
from .module import (  # noqa: F401
    MODULE,
    MODULE_ID,
    extract_regions,
    load_genome_sequence,
    run_fn,
    selftest_fn,
    sequence_features,
    status_fn,
    topology_candidates,
)
from .occupancy import build_occupancy_rows, read_occupancy  # noqa: F401
from .shape import extended_features, helical_phase  # noqa: F401
from .torsion import (  # noqa: F401
    build_torsion_rows,
    delta_lk_from_lk,
    delta_lk_from_sigma,
    read_measurements,
    read_topoisomerases,
)

__all__ = [
    "COMPONENTS",
    "INTERFACE_CANDIDATE_FIELDS",
    "MODULE",
    "MODULE_ID",
    "STATUSES",
    "build_occupancy_rows",
    "build_torsion_rows",
    "contracts_as_rows",
    "delta_lk_from_lk",
    "delta_lk_from_sigma",
    "extract_regions",
    "extended_features",
    "helical_phase",
    "load_genome_sequence",
    "read_measurements",
    "read_occupancy",
    "read_topoisomerases",
    "run_fn",
    "selftest_fn",
    "sequence_features",
    "status_fn",
    "topology_candidates",
]
