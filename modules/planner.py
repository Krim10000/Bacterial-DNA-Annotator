"""Planificador por artefactos: resuelve productores y reutiliza caché.

No ejecuta módulos. Dado un artefacto o módulo objetivo, recorre
``Module.consumes``/``produces`` y el registro de artefactos para obtener el
orden topológico mínimo. Es la base para no editar una política por módulo.
"""
from __future__ import annotations

import sys as _sys
import types as _types
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Iterable

# ``discover()`` no debe registrar este helper como módulo roto.
__path__ = []
_sys.modules.setdefault(
    __name__ + ".module", _types.ModuleType(__name__ + ".module"))

from .artifacts import DEFAULT_DATA_ROOT, DEFAULT_REGISTRY, ArtifactRegistry

#: Artefactos cuyo productor escribe bajo ``out_root`` (no ``data_root``).
OUT_ARTIFACTS: dict[str, str] = {
    "regulatory_network": "regulatory_network/{genome}/edges.tsv",
    "regulatory_cycles": "regulatory_cycles/{genome}/cycles.tsv",
    "metabolic_edges": "metabolic_edges/{genome}/reaction_metabolite.tsv",
    "transport_edges": "transport_edges/{genome}/transport_edges.tsv",
    "effector_consensus": "effector_consensus/{genome}/tf_effector_edges.tsv",
    "tf_ligand_evidence": "tf_ligand_evidence/{genome}/tf_ligand_edges.tsv",
    "pocket_catalog": "pocket_catalog/{genome}/pockets.tsv",
    "structure_catalog": "structure_catalog/structures.tsv",
    # Auditorías (2026-12-02): salidas bajo out_root/<módulo>/<genoma>/.
    "pathway_completeness": (
        "metabolic_completeness_audit/{genome}/pathway_completeness.tsv"),
    "missing_enzyme_candidates": (
        "metabolic_completeness_audit/{genome}/missing_enzyme_candidates.tsv"),
    "review_priority": (
        "metabolic_completeness_audit/{genome}/review_priority.tsv"),
    "autopoiesis_subsystems": (
        "autopoiesis_audit/{genome}/autopoiesis_subsystems.tsv"),
    "autopoiesis_summary": (
        "autopoiesis_audit/{genome}/autopoiesis_summary.tsv"),
    "closure_cycle_gaps": (
        "metabolic_closure_cycle/{genome}/closure_gaps.tsv"),
    "closure_cycle_candidates": (
        "metabolic_closure_cycle/{genome}/closure_candidates.tsv"),
    "closure_cycle_recommendations": (
        "metabolic_closure_cycle/{genome}/closure_recommendations.tsv"),
    "closure_cycle_summary": (
        "metabolic_closure_cycle/{genome}/summary.json"),
    "autopoiesis_closure_summary": (
        "autopoiesis_closure_workflow/{genome}/workflow_summary.json"),
    "autopoiesis_closure_report": (
        "autopoiesis_closure_workflow/{genome}/"
        "autopoiesis_closure_report.md"),
    "autopoiesis_closure_state": (
        "autopoiesis_closure_workflow/{genome}/state.json"),
}
from .dag import build_dag
from .registry import discover


@dataclass(frozen=True)
class PlanStep:
    module_id: str
    artifacts: tuple[str, ...]
    present: tuple[str, ...]
    missing: tuple[str, ...]
    cached: bool
    mode: str = "module"

    def as_dict(self) -> dict[str, Any]:
        return {
            "module_id": self.module_id,
            "artifacts": list(self.artifacts),
            "present": list(self.present),
            "missing": list(self.missing),
            "cached": self.cached,
            "mode": self.mode,
        }


@dataclass
class ArtifactPlan:
    targets: tuple[str, ...]
    steps: list[PlanStep] = field(default_factory=list)
    unknown: list[str] = field(default_factory=list)

    @property
    def module_ids(self) -> tuple[str, ...]:
        return tuple(step.module_id for step in self.steps)

    def as_dict(self) -> dict[str, Any]:
        return {
            "targets": list(self.targets),
            "steps": [s.as_dict() for s in self.steps],
            "unknown": list(self.unknown),
            "cache_first": True,
            "executes": False,
        }


def _module_index(modules: Iterable[Any] | None = None) -> dict[str, Any]:
    values = list(modules) if modules is not None else discover()
    return {m.id: m for m in values}


def _producer_of(artifact: str, modules: dict[str, Any],
                 registry: ArtifactRegistry) -> str | None:
    producer = registry.producer_of(artifact)
    if producer:
        return producer
    for mid, module in modules.items():
        if artifact in (getattr(module, "produces", ()) or ()):
            return mid
    return None


def _artifact_path(artifact: str, genome: str, data_root: Path,
                   out_root: Path) -> Path | None:
    if artifact in OUT_ARTIFACTS:
        return out_root / OUT_ARTIFACTS[artifact].format(genome=genome)
    spec = DEFAULT_REGISTRY.get(artifact)
    return spec.path(genome, data_root) if spec else None


def _target_modules(targets: Iterable[str], modules: dict[str, Any],
                    registry: ArtifactRegistry) -> tuple[set[str], list[str]]:
    wanted: set[str] = set()
    unknown: list[str] = []
    for target in targets:
        if target in modules:
            wanted.add(target)
            continue
        producer = _producer_of(target, modules, registry)
        if producer and producer in modules:
            wanted.add(producer)
        else:
            unknown.append(target)
    return wanted, unknown


def _ancestors(wanted: set[str], modules: dict[str, Any],
               registry: ArtifactRegistry) -> set[str]:
    out = set(wanted)
    stack = list(wanted)
    while stack:
        mid = stack.pop()
        module = modules.get(mid)
        if module is None:
            continue
        for artifact in getattr(module, "consumes", ()) or ():
            producer = _producer_of(artifact, modules, registry)
            if producer and producer in modules and producer not in out:
                out.add(producer)
                stack.append(producer)
        for documented in registry.documented_consumes(mid):
            producer = _producer_of(documented, modules, registry)
            if producer and producer in modules and producer not in out:
                out.add(producer)
                stack.append(producer)
    return out


def build_artifact_plan(targets: Iterable[str], genome: str,
                        data_root: Path | str = DEFAULT_DATA_ROOT,
                        *,
                        out_root: Path | str | None = None,
                        registry: ArtifactRegistry | None = None,
                        modules: Iterable[Any] | None = None) -> ArtifactPlan:
    """Plan cache-first por artefactos. No ejecuta ni crea directorios."""
    registry = registry or DEFAULT_REGISTRY
    data_root = Path(data_root)
    out_root = Path(out_root) if out_root is not None else data_root.parent / "out"
    index = _module_index(modules)
    target_list = tuple(dict.fromkeys(str(t) for t in targets))
    wanted, unknown = _target_modules(target_list, index, registry)
    needed = _ancestors(wanted, index, registry)
    dag = build_dag(registry=registry)
    ordered = [mid for mid in dag.topological_order() if mid in needed]
    steps: list[PlanStep] = []
    for mid in ordered:
        module = index[mid]
        artifacts = tuple(dict.fromkeys(
            tuple(getattr(module, "consumes", ()) or ()) +
            registry.documented_consumes(mid)))
        present = []
        missing = []
        for artifact in artifacts:
            path = _artifact_path(artifact, genome, data_root, out_root)
            if path is None:
                missing.append(artifact)
            elif path.exists():
                present.append(artifact)
            else:
                missing.append(artifact)
        steps.append(PlanStep(mid, artifacts, tuple(present), tuple(missing),
                              cached=not missing))
    return ArtifactPlan(target_list, steps, unknown)


def plan_for_module(module_id: str, genome: str,
                    data_root: Path | str = DEFAULT_DATA_ROOT,
                    **kwargs: Any) -> ArtifactPlan:
    return build_artifact_plan([module_id], genome, data_root, **kwargs)


__all__ = ["ArtifactPlan", "PlanStep", "build_artifact_plan", "plan_for_module"]
