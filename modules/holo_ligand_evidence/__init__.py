"""Módulo ``holo_ligand_evidence``: ligandos HETATM en estructuras locales.

Lee PDB/mmCIF ya presentes en disco y cruza contactos HETATM↔proteína con los
TF de ``tf_candidates``. No hace docking, no pliega y no consulta la red. El
contrato de columnas y los estados están en :mod:`module`.
"""
from __future__ import annotations
