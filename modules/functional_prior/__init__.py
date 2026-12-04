"""Módulo ``functional_prior``: contrato y ejecución.

Deriva un prior funcional por TF (rol, efector candidato, condición y signos
separados) desde anotación funcional/proteína local. No lee CASES, GT ni
regulones documentados, y no usa red.
"""
from __future__ import annotations

from .module import (  # noqa: F401
    CLAIM_LEVEL,
    COLUMNS,
    MODULE,
    MODULE_ID,
    build,
    run_fn,
    selftest_fn,
    status_fn,
)

__all__ = [
    "CLAIM_LEVEL", "COLUMNS", "MODULE", "MODULE_ID", "build", "run_fn",
    "selftest_fn", "status_fn",
]
