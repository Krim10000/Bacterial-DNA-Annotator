"""Proteínas arquitectónicas (H-NS/Fis/IHF/HU/StpA).

Presencia candidata, ocupación medida y unión son estados separados. Este
paquete no modela NAPs como operadores discretos. El contrato vive en
:mod:`modules.dna_architectural.module`.
"""
from .module import (  # noqa: F401
    CANDIDATE_FIELDS,
    CONTEXT_FIELDS,
    CONTRACT,
    MODULE,
    MODULE_ID,
    PRESENCE_FIELDS,
    run_fn,
    selftest_fn,
    status_fn,
)
from .nap import (  # noqa: F401
    NAP_FACTORS,
    NAP_MODES,
    classify_occupancy,
    detect_nap_presence,
)

__all__ = [
    "CANDIDATE_FIELDS",
    "CONTEXT_FIELDS",
    "CONTRACT",
    "MODULE",
    "MODULE_ID",
    "NAP_FACTORS",
    "NAP_MODES",
    "PRESENCE_FIELDS",
    "classify_occupancy",
    "detect_nap_presence",
    "run_fn",
    "selftest_fn",
    "status_fn",
]
