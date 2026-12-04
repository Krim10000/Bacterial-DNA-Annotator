"""Módulos autodescubiertos del anotador.

Uso:
    from modules import discover, get
    from modules.base import RunContext

Cada módulo vive en ``modules/<id>/module.py`` y exporta ``MODULE``.
"""
from .base import (MODES, SCOPES, Module, ModuleResult, ModuleStatus,
                   Option, RunContext, mode_label, scope_label)
from .registry import discover, get, list_ids

__all__ = ["MODES", "SCOPES", "Module", "ModuleResult", "ModuleStatus",
           "Option", "RunContext", "mode_label", "scope_label",
           "discover", "get", "list_ids"]
