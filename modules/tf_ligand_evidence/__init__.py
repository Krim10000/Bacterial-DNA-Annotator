"""Módulo ``tf_ligand_evidence``: contrato y ejecución.

Convierte ``effector_structure`` + ``effector_consensus`` + metal/ligando en
evidencia de ligando por TF. No hace docking y no escribe en ``data/``.
"""
from __future__ import annotations
