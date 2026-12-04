"""Ciclo de cierre metabólico: vacíos, proteínas candidatas y prioridades.

El contrato vive en :mod:`modules.metabolic_closure_cycle.module`; este paquete
solo lo hace descubrible por ``modules.registry.discover()``.
"""
from .module import MODULE, MODULE_ID

__all__ = ["MODULE", "MODULE_ID"]
