"""Auditoría de autopoiesis por subsistemas.

El contrato del módulo vive en :mod:`modules.autopoiesis_audit.module`; este
paquete solo lo hace descubrible por ``modules.registry.discover()``.
"""
from .module import MODULE, build_audit, run_fn, selftest_fn

__all__ = ["MODULE", "build_audit", "run_fn", "selftest_fn"]
