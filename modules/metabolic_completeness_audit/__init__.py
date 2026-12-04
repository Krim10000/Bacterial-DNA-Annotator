"""Completitud metabólica paso a paso (auditoría, no cierre).

El contrato del módulo vive en :mod:`modules.metabolic_completeness_audit.module`;
este paquete solo lo hace descubrible por ``modules.registry.discover()``.
"""
from .module import (CANDIDATE_COLUMNS, MODULE, MODULE_ID, PATHWAY_COLUMNS,
                     STATUSES, GAP_TYPES)
__all__ = ["MODULE", "MODULE_ID", "PATHWAY_COLUMNS", "CANDIDATE_COLUMNS",
           "STATUSES", "GAP_TYPES"]
