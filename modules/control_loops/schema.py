"""Esquema tipado de la capa de lazos de control."""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Literal

NODE_TYPES = ("operon", "gene", "tf", "sigma", "metabolite",
              "condition", "protein")
EDGE_TYPES = ("tf_regulon", "sigma_promoter", "metabolite_modulates",
              "protein_modulates", "operon_encodes", "enzyme_produces",
              "condition_enables")
SIGNS = ("+", "-", "unknown")
STATUSES = ("documented", "motif", "candidate", "structural", "unknown",
            "curated_case")
CONFIDENCE = ("high", "medium", "low")
LOOP_STATUSES = ("documented_loop_candidate", "signed_loop_candidate",
                 "structural_loop_candidate", "incomplete")


@dataclass(frozen=True)
class Node:
    id: str
    type: Literal["operon", "gene", "tf", "sigma", "metabolite",
                  "condition", "protein"]
    label: str = ""
    source: str = ""


@dataclass(frozen=True)
class Edge:
    source: str
    target: str
    type: Literal["tf_regulon", "sigma_promoter", "metabolite_modulates",
                  "protein_modulates", "operon_encodes", "enzyme_produces",
                  "condition_enables"]
    sign: Literal["+", "-", "unknown"] = "unknown"
    condition: str = ""
    status: str = "unknown"
    confidence: str = "low"
    evidence: tuple[str, ...] = field(default_factory=tuple)
    source_ref: str = ""
    citation: str = ""
    mechanism: str = "unknown"


@dataclass
class Loop:
    loop_id: str
    nodes: tuple[str, ...]
    status: str
    sign: str = "unknown"
    condition: str = ""
    statement: str = ""
    suspicion: str = "unknown"
    missing: tuple[str, ...] = field(default_factory=tuple)
