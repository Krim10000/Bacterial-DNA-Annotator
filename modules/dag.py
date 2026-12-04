"""DAG ejecutable y comprobable de los módulos del anotador.

Construye el grafo a partir de ``discover()`` y del contrato
``Module.consumes`` / ``Module.produces``, completado con
:mod:`modules.artifacts` cuando un módulo todavía no declara sus artefactos.
No ejecuta módulos: ``plan()`` y ``resolve()`` solo leen el disco para saber qué
artefactos existen. No escriben, no crean directorios y no lanzan subprocess.

Uso:
    from modules.dag import build_dag, plan, resolve

    dag = build_dag()
    dag.cycles                 # ()
    dag.topological_order()    # productores antes que consumidores
    plan("ecoli_k12", "data")  # plan completo, sin efectos secundarios
    resolve("control_loops", "ecoli_k12", "data")
"""
from __future__ import annotations

import heapq
import sys as _sys
import types as _types
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Iterable, Mapping

# Mismo motivo que en ``modules.artifacts``: ``discover()`` no debe registrar
# este helper como un módulo roto de la GUI.
__path__ = []
_sys.modules.setdefault(
    __name__ + ".module", _types.ModuleType(__name__ + ".module"))

from .artifacts import (
    ARTIFACTS,
    DEFAULT_DATA_ROOT,
    DEFAULT_REGISTRY,
    ArtifactRegistry,
    ArtifactSpec,
    _safe_genome,
)
from .base import Module
from .registry import discover

STATUS_READY = "ready"
STATUS_WAITING = "waiting"
STATUS_SKIPPED_EXTERNAL = "skipped_external"
STATUS_SKIPPED_GOLD = "skipped_gold"
STATUS_BLOCKED_MISSING_PRODUCER = "blocked_missing_producer"
STATUS_BLOCKED_UNKNOWN = "blocked_unknown"
STATUS_BLOCKED_CYCLE = "blocked_cycle"

SKIPPED_STATUSES = frozenset({
    STATUS_SKIPPED_EXTERNAL, STATUS_SKIPPED_GOLD,
    STATUS_BLOCKED_MISSING_PRODUCER, STATUS_BLOCKED_UNKNOWN,
    STATUS_BLOCKED_CYCLE,
})


class DAGError(Exception):
    """Error de construcción o consulta del DAG."""


class CycleError(DAGError):
    """El grafo contiene uno o más ciclos."""

    def __init__(self, cycles: Iterable[Iterable[str]]) -> None:
        self.cycles = tuple(tuple(c) for c in cycles)
        super().__init__(
            "ciclos en el DAG: " + "; ".join(" -> ".join(c) for c in self.cycles))


class UnknownModuleError(DAGError):
    """El módulo pedido no está en el DAG."""

    def __init__(self, module_id: str, known: Iterable[str]) -> None:
        self.module_id = module_id
        self.known = tuple(sorted(known))
        super().__init__(f"módulo desconocido: {module_id}")


def _exists(path: Path) -> bool:
    try:
        return path.exists()
    except OSError:
        return False


@dataclass(frozen=True)
class ArtifactState:
    """Estado de un artefacto consumido por un módulo para un genoma."""

    id: str
    path: Path | None
    kind: str
    scope: str
    required: bool
    present: bool
    producer: str | None
    description: str = ""

    def as_dict(self) -> dict[str, Any]:
        return {
            "id": self.id,
            "path": str(self.path) if self.path is not None else None,
            "kind": self.kind,
            "scope": self.scope,
            "required": self.required,
            "present": self.present,
            "producer": self.producer,
            "description": self.description,
        }


@dataclass(frozen=True)
class Resolution:
    """Resultado de ``resolve()``: qué falta y quién debería producirlo."""

    module_id: str
    genome: str
    data_root: Path
    status: str
    skip_reason: str | None
    artifacts: tuple[ArtifactState, ...]
    present_artifacts: tuple[str, ...]
    missing_artifacts: tuple[str, ...]
    required_missing: tuple[str, ...]
    optional_missing: tuple[str, ...]
    producers_to_execute: tuple[str, ...]
    external_skips: tuple[str, ...] = ()
    gold_skips: tuple[str, ...] = ()
    warnings: tuple[str, ...] = ()

    @property
    def executable(self) -> bool:
        return self.status == STATUS_READY

    #: alias cortos y estables para consumidores externos
    @property
    def present(self) -> tuple[str, ...]:
        return self.present_artifacts

    @property
    def missing(self) -> tuple[str, ...]:
        return self.missing_artifacts

    @property
    def producers(self) -> tuple[str, ...]:
        return self.producers_to_execute

    @property
    def artifacts_present(self) -> tuple[str, ...]:
        return self.present_artifacts

    @property
    def artifacts_missing(self) -> tuple[str, ...]:
        return self.missing_artifacts

    def __getitem__(self, key: str) -> Any:
        data = self.as_dict()
        if key == "module_id":
            key = "module"
        return data[key]

    def artifact(self, artifact_id: str) -> ArtifactState | None:
        return next((a for a in self.artifacts if a.id == artifact_id), None)

    def as_dict(self) -> dict[str, Any]:
        return {
            "module": self.module_id,
            "genome": self.genome,
            "data_root": str(self.data_root),
            "status": self.status,
            "executable": self.executable,
            "skip_reason": self.skip_reason,
            "present_artifacts": list(self.present_artifacts),
            "missing_artifacts": list(self.missing_artifacts),
            "artifacts_present": list(self.present_artifacts),
            "artifacts_missing": list(self.missing_artifacts),
            "required_missing": list(self.required_missing),
            "optional_missing": list(self.optional_missing),
            "producers_to_execute": list(self.producers_to_execute),
            "external_skips": list(self.external_skips),
            "gold_skips": list(self.gold_skips),
            "warnings": list(self.warnings),
            "artifacts": [a.as_dict() for a in self.artifacts],
        }


@dataclass(frozen=True)
class Plan:
    """Plan completo para un genoma. No ejecuta nada."""

    genome: str
    data_root: Path
    order: tuple[str, ...]
    modules: tuple[Resolution, ...]
    cycles: tuple[tuple[str, ...], ...] = ()
    missing_producers: Mapping[str, tuple[str, ...]] = field(default_factory=dict)
    unknown_artifacts: tuple[str, ...] = ()
    contract_issues: tuple[str, ...] = ()

    @property
    def by_module(self) -> dict[str, Resolution]:
        return {r.module_id: r for r in self.modules}

    def module(self, module_id: str) -> Resolution:
        try:
            return self.by_module[module_id]
        except KeyError as exc:
            raise UnknownModuleError(module_id, self.by_module) from exc

    @property
    def ready(self) -> tuple[Resolution, ...]:
        return tuple(r for r in self.modules if r.status == STATUS_READY)

    @property
    def skipped(self) -> tuple[Resolution, ...]:
        return tuple(r for r in self.modules if r.status in SKIPPED_STATUSES)

    @property
    def waiting(self) -> tuple[Resolution, ...]:
        return tuple(r for r in self.modules if r.status == STATUS_WAITING)

    @property
    def executable(self) -> tuple[str, ...]:
        return tuple(r.module_id for r in self.ready)

    #: alias cortos para planes y reportes
    @property
    def present(self) -> tuple[str, ...]:
        return self.present_artifacts

    @property
    def missing(self) -> tuple[str, ...]:
        return self.missing_artifacts

    @property
    def producers(self) -> tuple[str, ...]:
        return self.producers_to_execute

    @property
    def skip_reasons(self) -> dict[str, str | None]:
        return {r.module_id: r.skip_reason for r in self.modules}

    @property
    def artifacts_present(self) -> tuple[str, ...]:
        return self.present_artifacts

    @property
    def artifacts_missing(self) -> tuple[str, ...]:
        return self.missing_artifacts

    def __getitem__(self, key: str) -> Any:
        return self.as_dict()[key]

    @property
    def producers_to_execute(self) -> tuple[str, ...]:
        seen: list[str] = []
        for r in self.modules:
            for mid in r.producers_to_execute:
                if mid not in seen:
                    seen.append(mid)
        index = {mid: i for i, mid in enumerate(self.order)}
        return tuple(sorted(seen, key=lambda m: (index.get(m, 10**9), m)))

    @property
    def present_artifacts(self) -> tuple[str, ...]:
        return tuple(dict.fromkeys(
            a for r in self.modules for a in r.present_artifacts))

    @property
    def missing_artifacts(self) -> tuple[str, ...]:
        return tuple(dict.fromkeys(
            a for r in self.modules for a in r.missing_artifacts))

    @property
    def external_skips(self) -> tuple[str, ...]:
        return tuple(dict.fromkeys(
            a for r in self.modules for a in r.external_skips))

    @property
    def gold_skips(self) -> tuple[str, ...]:
        return tuple(dict.fromkeys(
            a for r in self.modules for a in r.gold_skips))

    def as_dict(self) -> dict[str, Any]:
        return {
            "genome": self.genome,
            "data_root": str(self.data_root),
            "order": list(self.order),
            "cycles": [list(c) for c in self.cycles],
            "executable": list(self.executable),
            "producers_to_execute": list(self.producers_to_execute),
            "present_artifacts": list(self.present_artifacts),
            "missing_artifacts": list(self.missing_artifacts),
            "artifacts_present": list(self.present_artifacts),
            "artifacts_missing": list(self.missing_artifacts),
            "external_skips": list(self.external_skips),
            "gold_skips": list(self.gold_skips),
            "missing_producers": {k: list(v) for k, v in self.missing_producers.items()},
            "unknown_artifacts": list(self.unknown_artifacts),
            "contract_issues": list(self.contract_issues),
            "modules": [r.as_dict() for r in self.modules],
        }


class DAG:
    """Grafo dirigido de módulos unidos por artefactos.

    Los nodos son ids de módulo. Una arista ``productor -> consumidor`` existe
    cuando un módulo consume un artefacto que otro produce. El orden topológico
    desempata por ``(Module.order, Module.id)`` para ser estable.
    """

    def __init__(
        self,
        modules: Iterable[Module] | None = None,
        *,
        registry: ArtifactRegistry | None = None,
        use_documented: bool = True,
        documented_consumes: Mapping[str, Iterable[str]] | None = None,
    ) -> None:
        if registry is None and documented_consumes is not None:
            registry = ArtifactRegistry(
                ARTIFACTS, documented_consumes=documented_consumes)
        self.registry = registry or DEFAULT_REGISTRY
        self.use_documented = bool(use_documented)
        ordered = tuple(modules) if modules is not None else discover()
        self.modules: dict[str, Module] = {}
        for module in ordered:
            if module.id in self.modules:
                raise DAGError(f"id de módulo duplicado en el DAG: {module.id}")
            self.modules[module.id] = module

        self._declared_consumes = {
            mid: tuple(dict.fromkeys(m.consumes or ()))
            for mid, m in self.modules.items()
        }
        self._declared_produces = {
            mid: tuple(dict.fromkeys(m.produces or ()))
            for mid, m in self.modules.items()
        }
        self._consumes: dict[str, tuple[str, ...]] = {}
        self._produces: dict[str, tuple[str, ...]] = {}
        self._documented_produces: dict[str, tuple[str, ...]] = {}
        self._build_contract()

        self.edges: tuple[tuple[str, str, str], ...] = self._build_edges()
        self._out: dict[str, set[str]] = {mid: set() for mid in self.modules}
        self._in: dict[str, set[str]] = {mid: set() for mid in self.modules}
        for producer, consumer, _artifact in self.edges:
            self._out[producer].add(consumer)
            self._in[consumer].add(producer)

        self.cycles = self._find_cycles()
        self._order_index: dict[str, int] = {}
        self.order = self.topological_order(strict=False)
        self.missing_producers, self.unknown_artifacts, self.contract_issues = \
            self._audit()

    # -- construcción ------------------------------------------------------
    @classmethod
    def from_discovery(cls, *, registry: ArtifactRegistry | None = None,
                       use_documented: bool = True) -> "DAG":
        return cls(discover(), registry=registry, use_documented=use_documented)

    @classmethod
    def from_modules(cls, modules: Iterable[Module], *,
                     registry: ArtifactRegistry | None = None,
                     use_documented: bool = True) -> "DAG":
        return cls(modules, registry=registry, use_documented=use_documented)

    def _build_contract(self) -> None:
        for mid, module in self.modules.items():
            consumed = list(self._declared_consumes[mid])
            if self.use_documented:
                for artifact in self.registry.documented_consumes(mid):
                    if artifact not in consumed:
                        consumed.append(artifact)
            self._consumes[mid] = tuple(consumed)

            produced = list(self._declared_produces[mid])
            for spec in self.registry.produced_by(mid):
                if spec.id not in produced:
                    produced.append(spec.id)
                    self._documented_produces.setdefault(mid, []).append(spec.id)
            self._produces[mid] = tuple(produced)

    def _build_edges(self) -> tuple[tuple[str, str, str], ...]:
        edges: set[tuple[str, str, str]] = set()
        artifacts = set()
        for arts in self._consumes.values():
            artifacts.update(arts)
        for arts in self._produces.values():
            artifacts.update(arts)
        for artifact in artifacts:
            producers = [mid for mid in self.modules
                         if artifact in self._produces[mid]]
            consumers = [mid for mid in self.modules
                         if artifact in self._consumes[mid]]
            for producer in producers:
                for consumer in consumers:
                    if producer != consumer:
                        edges.add((producer, consumer, artifact))
        return tuple(sorted(edges, key=lambda e: (
            self._order_key(e[0]), self._order_key(e[1]), e[2])))

    def _order_key(self, module_id: str) -> tuple[int, str]:
        module = self.modules.get(module_id)
        return ((module.order if module else 10**9), module_id)

    def _find_cycles(self) -> tuple[tuple[str, ...], ...]:
        """Tarjan SCC; devuelve ciclos y auto-lazos en orden determinista."""
        index = 0
        indices: dict[str, int] = {}
        low: dict[str, int] = {}
        stack: list[str] = []
        on_stack: set[str] = set()
        components: list[tuple[str, ...]] = []

        def visit(node: str) -> None:
            nonlocal index
            indices[node] = low[node] = index
            index += 1
            stack.append(node)
            on_stack.add(node)
            for neighbour in sorted(self._out.get(node, ()),
                                    key=self._order_key):
                if neighbour not in indices:
                    visit(neighbour)
                    low[node] = min(low[node], low[neighbour])
                elif neighbour in on_stack:
                    low[node] = min(low[node], indices[neighbour])
            if low[node] == indices[node]:
                component: list[str] = []
                while True:
                    item = stack.pop()
                    on_stack.discard(item)
                    component.append(item)
                    if item == node:
                        break
                if len(component) > 1 or node in self._out.get(node, ()):
                    components.append(tuple(sorted(component, key=self._order_key)))

        for node in sorted(self.modules, key=self._order_key):
            if node not in indices:
                visit(node)
        return tuple(sorted(components, key=lambda c: self._order_key(c[0])))

    # -- consulta del contrato --------------------------------------------
    def declared_consumes(self, module_id: str) -> tuple[str, ...]:
        return self._declared_consumes.get(module_id, ())

    def declared_produces(self, module_id: str) -> tuple[str, ...]:
        return self._declared_produces.get(module_id, ())

    def documented_consumes(self, module_id: str) -> tuple[str, ...]:
        return self.registry.documented_consumes(module_id)

    def consumes(self, module_id: str) -> tuple[str, ...]:
        """Consumos efectivos: declarados + documentados en el registro."""
        return self._consumes.get(module_id, ())

    def produces(self, module_id: str) -> tuple[str, ...]:
        """Producciones efectivas: declaradas + las del registro."""
        return self._produces.get(module_id, ())

    def producers_of(self, artifact_id: str) -> tuple[str, ...]:
        return tuple(mid for mid in self.modules
                     if artifact_id in self._produces[mid])

    def consumers_of(self, artifact_id: str) -> tuple[str, ...]:
        return tuple(mid for mid in self.modules
                     if artifact_id in self._consumes[mid])

    def artifact(self, artifact_id: str) -> ArtifactSpec | None:
        return self.registry.get(artifact_id)

    @property
    def contract_gaps(self) -> tuple[str, ...]:
        """Módulos con consumos documentados pero sin contrato declarado."""
        return tuple(mid for mid in self.modules
                     if not self._declared_consumes.get(mid)
                     and self.documented_consumes(mid))

    def _audit(self) -> tuple[dict[str, tuple[str, ...]], tuple[str, ...],
                              tuple[str, ...]]:
        unknown: set[str] = set()
        issues: list[str] = []
        for mid in self.modules:
            for artifact in self._consumes[mid] + self._produces[mid]:
                if self.registry.get(artifact) is None:
                    unknown.add(artifact)
        for artifact in sorted(unknown):
            consumers = self.consumers_of(artifact)
            issues.append(f"artefacto no registrado {artifact!r} "
                          f"(consumido por {', '.join(consumers) or '—'})")

        multiple = [art for art in self.registry.ids
                    if len(self.producers_of(art)) > 1]
        for artifact in multiple:
            issues.append(
                f"artefacto con varios productores {artifact!r}: "
                f"{', '.join(self.producers_of(artifact))}")

        missing: dict[str, tuple[str, ...]] = {}
        for mid in self.modules:
            for artifact in self._consumes[mid]:
                spec = self.registry.get(artifact)
                if spec is None or not spec.is_derived:
                    continue
                if not self.producers_of(artifact):
                    missing[artifact] = tuple(sorted(
                        set(self.consumers_of(artifact)) |
                        set(missing.get(artifact, ())),
                        key=self._order_key))
        for artifact, consumers in missing.items():
            issues.append(
                f"sin productor para el artefacto derivado {artifact!r} "
                f"(consumido por {', '.join(consumers)})")
        return (dict(sorted(missing.items())), tuple(sorted(unknown)),
                tuple(issues))

    # -- orden topológico --------------------------------------------------
    def topological_order(self, strict: bool = True) -> tuple[str, ...]:
        """Orden estable productores→consumidores.

        Con ``strict=True`` lanza :class:`CycleError` si hay ciclos. Con
        ``strict=False`` añade los nodos restantes en su orden estable para que
        un contrato roto se pueda inspeccionar sin romper la herramienta.
        """
        indegree = {mid: len(self._in.get(mid, ())) for mid in self.modules}
        heap: list[tuple[tuple[int, str], str]] = [
            (self._order_key(mid), mid)
            for mid, degree in indegree.items() if degree == 0
        ]
        heapq.heapify(heap)
        out: list[str] = []
        while heap:
            _key, mid = heapq.heappop(heap)
            out.append(mid)
            for neighbour in sorted(self._out.get(mid, ()), key=self._order_key):
                indegree[neighbour] -= 1
                if indegree[neighbour] == 0:
                    heapq.heappush(heap, (self._order_key(neighbour), neighbour))
        if len(out) != len(self.modules):
            if strict:
                raise CycleError(self.cycles)
            remaining = [mid for mid in sorted(self.modules, key=self._order_key)
                         if mid not in out]
            out.extend(remaining)
        self._order_index = {mid: i for i, mid in enumerate(out)}
        return tuple(out)

    def dependency_order(self, module_id: str) -> tuple[str, ...]:
        """Productores directos que deben correr antes que ``module_id``."""
        if module_id not in self.modules:
            raise UnknownModuleError(module_id, self.modules)
        return tuple(sorted(self._in.get(module_id, ()), key=self._order_key))

    # -- plan / resolve ----------------------------------------------------
    def resolve(self, module_id: str, genome: str,
                data_root: Path | str = DEFAULT_DATA_ROOT) -> Resolution:
        """Resuelve un módulo para un genoma. Solo lee ``Path.exists()``."""
        if module_id not in self.modules:
            raise UnknownModuleError(module_id, self.modules)
        gid = _safe_genome(genome)
        root = Path(data_root)

        states: list[ArtifactState] = []
        present: list[str] = []
        missing: list[str] = []
        required_missing: list[str] = []
        optional_missing: list[str] = []
        external_skips: list[str] = []
        gold_skips: list[str] = []
        derived_missing: list[str] = []
        missing_producer: list[str] = []
        unknown: list[str] = []
        warnings: list[str] = []

        for artifact in self.consumes(module_id):
            spec = self.registry.get(artifact)
            if spec is None:
                unknown.append(artifact)
                missing.append(artifact)
                required_missing.append(artifact)
                states.append(ArtifactState(
                    artifact, None, "unknown", "unknown", True, False, None,
                    "artefacto no registrado"))
                warnings.append(f"Artefacto no registrado: {artifact}")
                continue
            path = spec.path(gid, root)
            is_present = _exists(path)
            required = self.registry.required_for(module_id, artifact)
            state = ArtifactState(
                id=artifact, path=path, kind=spec.kind, scope=spec.scope,
                required=required, present=is_present, producer=spec.producer,
                description=spec.description,
            )
            states.append(state)
            if is_present:
                present.append(artifact)
                continue
            missing.append(artifact)
            if required:
                required_missing.append(artifact)
                if spec.kind == "external":
                    external_skips.append(artifact)
                elif spec.kind == "gold":
                    gold_skips.append(artifact)
                elif spec.is_derived:
                    if self.producers_of(artifact):
                        derived_missing.append(artifact)
                    else:
                        missing_producer.append(artifact)
            else:
                optional_missing.append(artifact)
                if artifact not in {"genome"}:
                    warnings.append(
                        f"Recurso {spec.kind} opcional ausente: {artifact} "
                        f"({path})")

        producers = self._collect_producers(
            module_id, gid, root, seen={module_id})

        cycle_set = {mid for cycle in self.cycles for mid in cycle}
        if module_id in cycle_set:
            status = STATUS_BLOCKED_CYCLE
            reason = "Módulo dentro de un ciclo: " + "; ".join(
                " -> ".join(c) for c in self.cycles if module_id in c)
        elif unknown:
            status = STATUS_BLOCKED_UNKNOWN
            reason = ("Artefactos no registrados: " + ", ".join(unknown) +
                      ". Regístralos en modules/artifacts.py.")
        elif missing_producer:
            status = STATUS_BLOCKED_MISSING_PRODUCER
            reason = ("Sin productor para artefactos derivados: " +
                      ", ".join(missing_producer) + ".")
        elif external_skips:
            status = STATUS_SKIPPED_EXTERNAL
            reason = self._reason_for_skips(external_skips, "externo")
        elif gold_skips:
            status = STATUS_SKIPPED_GOLD
            reason = self._reason_for_skips(gold_skips, "gold")
        elif derived_missing:
            status = STATUS_WAITING
            reason = ("Requiere ejecutar productores: " +
                      ", ".join(producers) + ".")
        else:
            status = STATUS_READY
            reason = None

        project_present = [
            a for a in present
            if self.registry.get(a) is not None
            and self.registry.get(a).scope == "project"
        ]
        if project_present:
            warnings.append(
                "Alcance proyecto: " + ", ".join(project_present) +
                f"; su presencia global no garantiza filas para {gid}.")
        if self.contract_gaps and module_id in self.contract_gaps:
            warnings.append(
                "Consumos documentados en modules/artifacts.py, aún no "
                "declarados en Module.consumes (no se editaron los módulos).")

        return Resolution(
            module_id=module_id, genome=gid, data_root=root,
            status=status, skip_reason=reason,
            artifacts=tuple(states),
            present_artifacts=tuple(present),
            missing_artifacts=tuple(missing),
            required_missing=tuple(required_missing),
            optional_missing=tuple(optional_missing),
            producers_to_execute=tuple(producers),
            external_skips=tuple(external_skips),
            gold_skips=tuple(gold_skips),
            warnings=tuple(dict.fromkeys(warnings)),
        )

    def _reason_for_skips(self, artifacts: Iterable[str], kind: str) -> str:
        rows = []
        for artifact in artifacts:
            spec = self.registry.get(artifact)
            # La ruta concreta ya está en ArtifactState; para el texto usamos
            # la plantilla, que es independiente del genoma.
            template = spec.path_template if spec is not None else artifact
            rows.append(f"{artifact} ({template})")
        label = {"externo": "externos", "gold": "gold"}.get(kind, kind)
        return (f"Recursos {label} requeridos ausentes: " + ", ".join(rows) +
                ". No los produce ningún módulo del DAG; no se ejecuta nada.")

    def _collect_producers(self, module_id: str, genome: str, data_root: Path,
                           seen: set[str]) -> list[str]:
        """Productores directos y transitivos de los derivados que faltan."""
        found: list[str] = []
        for artifact in self.consumes(module_id):
            spec = self.registry.get(artifact)
            if spec is None or not spec.is_derived:
                continue
            if not self.registry.required_for(module_id, artifact):
                continue
            if _exists(spec.path(genome, data_root)):
                continue
            for producer in self.producers_of(artifact):
                if producer in seen:
                    continue
                seen.add(producer)
                if producer not in found:
                    found.append(producer)
                for upstream in self._collect_producers(
                        producer, genome, data_root, seen):
                    if upstream not in found:
                        found.append(upstream)
        order = self._order_index or {mid: i for i, mid in enumerate(self.order)}
        return sorted(found, key=lambda mid: (order.get(mid, 10**9), mid))

    def plan(self, genome: str, data_root: Path | str = DEFAULT_DATA_ROOT,
             module_ids: Iterable[str] | None = None) -> Plan:
        """Plan sin efecto secundario para un genoma.

        ``module_ids`` permite acotar el plan a unos módulos; por defecto se
        resuelven todos los del DAG en orden topológico.
        """
        gid = _safe_genome(genome)
        root = Path(data_root)
        order = self.topological_order(strict=False)
        wanted: set[str] | None = None
        if module_ids is not None:
            wanted = {module_ids} if isinstance(module_ids, str) else set(module_ids)
            absent = sorted(wanted - set(self.modules))
            if absent:
                raise UnknownModuleError(absent[0], self.modules)
            order = tuple(mid for mid in order if mid in wanted)
        resolutions = tuple(
            self.resolve(mid, gid, root) for mid in order)
        return Plan(
            genome=gid, data_root=root, order=tuple(order),
            modules=resolutions, cycles=self.cycles,
            missing_producers=self.missing_producers,
            unknown_artifacts=self.unknown_artifacts,
            contract_issues=self.contract_issues,
        )

    def executable(self, genome: str,
                   data_root: Path | str = DEFAULT_DATA_ROOT) -> tuple[str, ...]:
        """Ids de módulos ejecutables ahora mismo para un genoma."""
        return tuple(r.module_id for r in self.plan(genome, data_root).modules
                     if r.executable)

    def describe(self, genome: str,
                 data_root: Path | str = DEFAULT_DATA_ROOT) -> dict[str, Any]:
        return self.plan(genome, data_root).as_dict()


# ---------------------------------------------------------------------------
# API de conveniencia
# ---------------------------------------------------------------------------
def build_dag(*, registry: ArtifactRegistry | None = None,
              use_documented: bool = True) -> DAG:
    """Construye el DAG de los módulos descubiertos."""
    return DAG.from_discovery(registry=registry, use_documented=use_documented)


def plan(genome: str, data_root: Path | str = DEFAULT_DATA_ROOT,
         module_ids: Iterable[str] | None = None, *,
         dag: DAG | None = None) -> Plan:
    """Atajo de :meth:`DAG.plan`; no ejecuta módulos."""
    return (dag or build_dag()).plan(genome, data_root, module_ids)


def resolve(module_id: str, genome: str,
            data_root: Path | str = DEFAULT_DATA_ROOT, *,
            dag: DAG | None = None) -> Resolution:
    """Atajo de :meth:`DAG.resolve`; no ejecuta módulos."""
    return (dag or build_dag()).resolve(module_id, genome, data_root)


__all__ = [
    "ArtifactState", "CycleError", "DAG", "DAGError", "Plan", "Resolution",
    "STATUS_BLOCKED_CYCLE", "STATUS_BLOCKED_MISSING_PRODUCER",
    "STATUS_BLOCKED_UNKNOWN", "STATUS_READY", "STATUS_SKIPPED_EXTERNAL",
    "STATUS_SKIPPED_GOLD", "STATUS_WAITING", "UnknownModuleError",
    "build_dag", "plan", "resolve",
]
