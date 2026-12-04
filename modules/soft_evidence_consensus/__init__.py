"""Módulo ``soft_evidence_consensus``: contrato y ejecución.

Integra evidencia suave ya calculada (transporte, motivo→TF, ligando, prior
funcional y signo) en un score ponderado y estados acotados. No descubre
evidencia, no hace docking, no consulta la red y no escribe en ``data/``.
"""
from __future__ import annotations
