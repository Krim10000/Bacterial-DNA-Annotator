"""Orquestador declarativo por ramas de análisis.

Una **rama** es una cadena ordenada de módulos ya existentes que corresponde a
lo que el usuario puede elegir en la GUI. No ejecuta ciencia nueva ni define
algoritmos, umbrales ni estados: solo dice *qué módulos forman una cadena*,
*para qué pantalla* y *qué requiere* (FASTA, especie activa o catálogo).

La cadena canónica es::

    rama (declarativa)  ->  modules.dag (plan/resolve)  ->  modules.executor

``plan_branch`` responde «qué se puede ejecutar ahora y qué falta» sin escribir
en disco (usa :meth:`modules.dag.DAG.resolve`, que solo hace ``Path.exists``).
``run_branch`` delega la ejecución en :func:`modules.executor.execute` con los
``module_ids`` de la rama y devuelve un informe serializable; nunca lanza.

El orden de los módulos no se duplica a mano: se deriva del orden topológico de
``modules.dag`` restringido a la rama. ``Branch.modules`` es una **declaración**
de pertenencia (y un orden de lectura estable para docs/tests); el ejecutor
siempre re-ordena con el DAG.

Uso::

    from modules.branches import list_branches, plan_branch, run_branch

    plan = plan_branch("red_regulacion", "ecoli_k12", "data")
    informe = run_branch("red_regulacion", "ecoli_k12", "data", "out")

Este módulo no importa Streamlit y no descubre módulos ni construye el DAG al
importarse: el DAG se construye en la primera llamada a ``plan_branch``/
``run_branch`` (y se reutiliza).
"""
from __future__ import annotations

import time
from collections import Counter
from dataclasses import dataclass, field
from functools import lru_cache
from pathlib import Path
from types import MappingProxyType
from typing import Any, Iterable, Mapping

from .artifacts import _safe_genome
from .base import SCOPES as MODULE_SCOPES
from .dag import (
    DAG,
    STATUS_BLOCKED_CYCLE,
    STATUS_BLOCKED_MISSING_PRODUCER,
    STATUS_BLOCKED_UNKNOWN,
    STATUS_READY,
    STATUS_SKIPPED_EXTERNAL,
    STATUS_SKIPPED_GOLD,
    STATUS_WAITING,
    build_dag,
)
from .planner import OUT_ARTIFACTS

#: Banderas que puede declarar una rama en ``requires``. La GUI las usa para
#: avisar de requisitos; no sustituyen a la resolución de artefactos del DAG.
REQUIRED_FLAGS = ("genome", "fasta", "catalog")

#: Tipos de entrada admitidos por una rama.
INPUT_KINDS = ("fasta", "genome", None)

#: Estados del plan por módulo (los que consume la GUI).
PLAN_READY = "ready"
PLAN_WAITING = "waiting"
PLAN_SKIPPED = "skipped"

PLAN_STATUSES = (PLAN_READY, PLAN_WAITING, PLAN_SKIPPED)

#: Traducción de estados del DAG a estados del plan.
_DAG_TO_PLAN = {
    STATUS_READY: PLAN_READY,
    STATUS_WAITING: PLAN_WAITING,
    STATUS_SKIPPED_EXTERNAL: PLAN_SKIPPED,
    STATUS_SKIPPED_GOLD: PLAN_SKIPPED,
    STATUS_BLOCKED_MISSING_PRODUCER: PLAN_SKIPPED,
    STATUS_BLOCKED_UNKNOWN: PLAN_SKIPPED,
    STATUS_BLOCKED_CYCLE: PLAN_SKIPPED,
}


@dataclass(frozen=True)
class Branch:
    """Cadena declarativa de módulos asociada a una pantalla de la GUI.

    ``modules`` es la pertenencia declarada (sin duplicados); el orden de
    ejecución se deriva del DAG. ``optional`` marca módulos de la rama que
    pueden omitirse sin invalidar el resto (p. ej. capas de catálogo).
    ``requires`` declara banderas de requisito (``genome``, ``fasta``,
    ``catalog``) para que la GUI avise sin adivinar.
    """

    id: str
    name: str
    summary: str
    screen: str
    scope: str = "species"
    input_kind: str | None = None
    modules: tuple[str, ...] = ()
    optional: tuple[str, ...] = ()
    requires: Mapping[str, bool] = field(default_factory=dict, hash=False,
                                         compare=False)
    gui_hint: str = ""
    targets: tuple[str, ...] = ()

    def __post_init__(self) -> None:
        if not str(self.id or "").strip():
            raise ValueError("Branch.id no puede estar vacío")
        if not str(self.name or "").strip():
            raise ValueError(f"{self.id}: falta name")
        if not str(self.screen or "").strip():
            raise ValueError(f"{self.id}: falta screen (clave de modo de la GUI)")
        if self.scope not in MODULE_SCOPES:
            raise ValueError(
                f"{self.id}: scope inválido {self.scope!r}; "
                f"usa {sorted(MODULE_SCOPES)}")
        if self.input_kind not in INPUT_KINDS:
            raise ValueError(
                f"{self.id}: input_kind inválido {self.input_kind!r}; "
                f"usa {INPUT_KINDS}")
        modules = tuple(str(m) for m in (self.modules or ()))
        if not modules:
            raise ValueError(f"{self.id}: modules no puede estar vacío")
        if len(set(modules)) != len(modules):
            raise ValueError(f"{self.id}: modules duplicados {modules}")
        optional = tuple(str(m) for m in (self.optional or ()))
        missing_optional = [m for m in optional if m not in modules]
        if missing_optional:
            raise ValueError(
                f"{self.id}: optional fuera de modules: {missing_optional}")
        raw = dict(self.requires or {})
        bad_flags = sorted(set(raw) - set(REQUIRED_FLAGS))
        if bad_flags:
            raise ValueError(
                f"{self.id}: flags de requires no soportadas {bad_flags}; "
                f"usa {list(REQUIRED_FLAGS)}")
        for flag, value in raw.items():
            if not isinstance(value, bool):
                raise ValueError(
                    f"{self.id}: requires[{flag!r}] debe ser bool, "
                    f"no {type(value).__name__}")
        object.__setattr__(self, "modules", modules)
        object.__setattr__(self, "optional", optional)
        object.__setattr__(self, "requires", MappingProxyType(raw))
        object.__setattr__(self, "targets",
                           tuple(str(t) for t in (self.targets or ())))

    # -- consulta ----------------------------------------------------------
    @property
    def module_set(self) -> frozenset[str]:
        return frozenset(self.modules)

    def is_optional(self, module_id: str) -> bool:
        return module_id in self.optional

    def needs(self, flag: str) -> bool:
        """``True`` si la rama declara el requisito ``flag``."""
        return bool(self.requires.get(flag, False))

    def as_dict(self) -> dict[str, Any]:
        return {
            "id": self.id,
            "name": self.name,
            "summary": self.summary,
            "screen": self.screen,
            "scope": self.scope,
            "input_kind": self.input_kind,
            "modules": list(self.modules),
            "optional": list(self.optional),
            "requires": dict(self.requires),
            "gui_hint": self.gui_hint,
            "targets": list(self.targets),
            "n_modules": len(self.modules),
        }


# ---------------------------------------------------------------------------
# Registro declarativo
# ---------------------------------------------------------------------------
#: Ramas reales del proyecto. Los ids de módulo existen en ``discover()`` y la
#: pertenencia se valida en ``tests/test_branches.py``; el orden de ejecución
#: lo deriva el DAG. ``screen`` es una clave de ``webapp/pages.py``.
BRANCHES: tuple[Branch, ...] = (
    Branch(
        id="anotar_fasta",
        name="Anotar un FASTA",
        summary=(
            "Anota un genoma subido: genes, rRNA, oriC, genes fantasma, "
            "membrana y complejos. Es la capa 0 que alimenta al resto de ramas."
        ),
        screen="annotate",
        scope="species",
        input_kind="fasta",
        modules=("annotation", "rrna", "oric", "complexes", "ghost", "membrane"),
        optional=("complexes", "ghost", "membrane"),
        requires={"fasta": True, "catalog": False, "genome": False},
        gui_hint=(
            "Se ejecuta desde Anotar FASTA con un archivo subido; en Módulos "
            "solo se puede planificar si hay un FASTA en data/genomes/."),
        targets=("genome_annotation", "proteins",
                 "functional_annotation", "membrane", "complexes"),
    ),
    Branch(
        id="post_anotacion",
        name="Cadena posterior a la anotación",
        summary=(
            "Módulos derivados que pueden calcularse desde las salidas de un "
            "FASTA anotado: coste, GO, etiquetas, sigma, regulón y ciclos. "
            "La usa webapp/module_pipeline.run_chain."
        ),
        screen="annotate",
        scope="species",
        input_kind="genome",
        modules=(
            "metabolism", "protein_cost", "protein_class", "ncrna_go",
            "go_mf_cc", "labels", "go_bp", "regulon", "sigma",
            "tf_candidates", "control_loops",
        ),
        optional=("metabolism", "protein_class", "ncrna_go"),
        requires={"fasta": False, "catalog": False, "genome": True},
        gui_hint=(
            "Se ejecuta automáticamente después de anotar si la casilla "
            "«Ejecutar módulos derivados» está marcada."),
        targets=("gaps", "ncrna_go", "go_mf_cc", "go_bp", "labels",
                 "sigma_promoters", "regulon", "control_loops"),
    ),
    Branch(
        id="red_regulacion",
        name="Red de regulación y ciclos",
        summary=(
            "Regulación, operones, sigma, regulón, ciclos regulatorios y la "
            "red canónica de nodos y aristas. Alimenta las pantallas de "
            "Regulación y Ciclos regulatorios."
        ),
        screen="regulacion",
        scope="species",
        input_kind="genome",
        modules=(
            "regulation", "labels", "regulon", "sigma", "tf_candidates",
            "control_loops", "regulatory_network", "regulatory_cycles",
        ),
        optional=("labels", "control_loops", "regulatory_cycles"),
        requires={"fasta": False, "catalog": False, "genome": True},
        gui_hint=(
            "Requiere operones/genes de la especie activa; se muestran en "
            "Regulación y Ciclos regulatorios."),
        targets=("regulon", "sigma_promoters", "labels", "tf_candidates",
                 "control_loops", "regulatory_network", "regulatory_cycles"),
    ),
    Branch(
        id="integracion_ir",
        name="Integración GenomeIR",
        summary=(
            "Construye GenomeIR a partir de regulón, red regulatoria y ciclos "
            "de control, y alimenta los consumidores que leen ir_nodes, "
            "ir_edges e ir_circuits."
        ),
        screen="regulacion",
        scope="species",
        input_kind="genome",
        modules=(
            "regulation", "regulon", "sigma", "tf_candidates",
            "control_loops", "regulatory_network", "regulatory_cycles",
            "operon_regulator_candidates", "case_template_transfer",
            "genome_ir",
        ),
        optional=("sigma", "control_loops", "operon_regulator_candidates",
                  "case_template_transfer"),
        requires={"fasta": False, "catalog": False, "genome": True},
        gui_hint=(
            "GenomeIR es la fuente única para las vistas de circuitos; los "
            "consumidores leen out/genome_ir/<genoma>/."),
        targets=("ir_nodes", "ir_edges", "ir_circuits"),
    ),
    Branch(
        id="metabolismo",
        name="Metabolismo y brechas",
        summary=(
            "Construye la red metabólica, interpreta brechas, busca genes "
            "diana, contexto de brechas, aristas de transporte y rutas curadas."
        ),
        screen="metabolism",
        scope="reference_species",
        input_kind="genome",
        modules=(
            "metabolism", "gap_evidence", "evidence", "metabolic_edges",
            "gap_target", "gap_context", "transport_edges",
            "transport_inference", "curated_pathways",
        ),
        optional=("evidence", "gap_evidence", "gap_target", "gap_context",
                  "curated_pathways"),
        requires={"fasta": False, "catalog": True, "genome": True},
        gui_hint=(
            "Necesita proteínas y tablas metabólicas del proyecto; se explora "
            "en la pantalla de Metabolismo."),
        targets=("gaps", "gap_evidence", "gap_target", "metabolic_edges",
                 "transport_edges", "transport_inference", "curated_pathways"),
    ),
    Branch(
        id="estructura_bolsillos",
        name="Estructura y bolsillos",
        summary=(
            "Selecciona/descarga estructuras, calcula bolsillos y añade metal, "
            "alostería y evidencia multinivel por bolsillo."
        ),
        screen="structure",
        scope="catalog_species",
        input_kind="genome",
        modules=(
            "structure_catalog", "structure_fetch", "pockets",
            "pocket_metals", "pocket_allostery", "pocket_evidence",
        ),
        optional=("structure_catalog", "pocket_metals", "pocket_allostery"),
        requires={"fasta": False, "catalog": True, "genome": True},
        gui_hint=(
            "Requiere PDB/mmCIF o plegados disponibles; la pantalla de "
            "Estructura muestra el resultado."),
        targets=("structures", "pockets", "pocket_multievidence",
                 "pocket_metal_v3"),
    ),
    Branch(
        id="candidatos_operon",
        name="Candidatos por operón y efectores",
        summary=(
            "Cruza operones, factores de transcripción, motivos de novo y "
            "efectores para proponer candidatos teóricos y transferir "
            "plantillas de casos documentados."
        ),
        screen="modules",
        scope="catalog_species",
        input_kind="genome",
        modules=(
            "regulation", "sigma_general", "effector_consensus",
            "tf_candidates", "condition_edges", "de_novo_tfbs",
            "motif_tf_assignment", "functional_prior",
            "operon_regulator_candidates", "case_template_transfer",
        ),
        optional=("condition_edges", "functional_prior",
                  "case_template_transfer"),
        requires={"fasta": False, "catalog": True, "genome": True},
        gui_hint=(
            "Los candidatos son teóricos: no son unión demostrada. Se revisan "
            "módulo a módulo en la pantalla de Módulos."),
        targets=("effector_consensus", "de_novo_tfbs", "motif_tf_assignment",
                 "operon_regulator_candidates", "case_instances"),
    ),
    Branch(
        id="sigmas_promotores",
        name="Sigmas y promotores",
        summary=(
            "Anota sigmas y promotores, ejecuta la estrategia promotor-primero "
            "y TF-primero, aprende PWMs de novo y usa PWMs de PRODORIC."
        ),
        screen="regulacion",
        scope="species",
        input_kind="genome",
        modules=(
            "regulation", "sigma", "sigma_general", "sigma_pwm_learning",
            "tf_candidates", "prodoric_pwms",
        ),
        optional=("sigma_pwm_learning", "prodoric_pwms"),
        requires={"fasta": False, "catalog": False, "genome": True},
        gui_hint=(
            "Se explora en la pantalla de Sigmas; los PWMs de novo son "
            "aprendizaje, no nombran el factor sigma."),
        targets=("sigma_promoters", "promoter_candidates", "tfbs_candidates",
                 "learned_pwms", "prodoric_pwms"),
    ),
    Branch(
        id="composicion_proteoma",
        name="Composición del proteoma",
        summary=(
            "Coste de aminoácidos, clases de proteína y símbolos de gen desde "
            "el GFF local: resúmenes de composición, no predicción funcional."
        ),
        screen="composition",
        scope="species",
        input_kind="genome",
        modules=("protein_cost", "protein_class", "gene_symbols"),
        optional=("protein_class", "gene_symbols"),
        requires={"fasta": False, "catalog": False, "genome": True},
        gui_hint=(
            "Se explora en la pantalla de Composición; no cambia la anotación."),
        targets=("protein_class_table", "gene_symbols"),
    ),
    Branch(
        id="validacion",
        name="Validación y auditoría",
        summary=(
            "Auditoría de cierre de ciclos, clasificador de proteínas del "
            "catálogo y validación contra gold/benchmark. No suma evidencia "
            "nueva a la anotación."
        ),
        screen="modules",
        scope="benchmark",
        input_kind=None,
        modules=("catalog_protein_classifier", "closure_audit", "validation"),
        optional=("catalog_protein_classifier",),
        requires={"fasta": False, "catalog": True, "genome": False},
        gui_hint=(
            "Se ejecuta sobre el catálogo y gold del proyecto; no usa la "
            "especie activa."),
        targets=("closure_audit",),
    ),
)

_BRANCHES_BY_ID: dict[str, Branch] = {b.id: b for b in BRANCHES}


# ---------------------------------------------------------------------------
# DAG perezoso
# ---------------------------------------------------------------------------
@lru_cache(maxsize=1)
def _dag() -> DAG:
    """DAG de todos los módulos descubiertos (se construye una sola vez)."""
    return build_dag()


# ---------------------------------------------------------------------------
# Consulta del registro
# ---------------------------------------------------------------------------
def list_branches() -> tuple[Branch, ...]:
    """Todas las ramas, en el orden declarado (estable para la GUI)."""
    return BRANCHES


def get_branch(branch_id: str) -> Branch | None:
    """Rama por id; ``None`` si no existe (no lanza)."""
    return _BRANCHES_BY_ID.get(str(branch_id or "").strip())


def require_branch(branch_id: str) -> Branch:
    """Rama por id; ``KeyError`` legible si no existe."""
    branch = get_branch(branch_id)
    if branch is None:
        raise KeyError(
            f"rama desconocida: {branch_id!r}; disponibles: "
            f"{', '.join(_BRANCHES_BY_ID)}")
    return branch


def branches_for_screen(screen: str) -> tuple[Branch, ...]:
    """Ramas asociadas a una clave de modo de la GUI (p. ej. ``"control"``)."""
    key = str(screen or "").strip()
    return tuple(b for b in BRANCHES if b.screen == key)


def branches_for_module(module_id: str) -> tuple[Branch, ...]:
    """Ramas que incluyen el módulo, en el orden declarado."""
    mid = str(module_id or "").strip()
    return tuple(b for b in BRANCHES if mid in b.module_set)


def branch_for_module(module_id: str) -> Branch | None:
    """Primera rama que incluye el módulo; ``None`` si no pertenece a ninguna."""
    found = branches_for_module(module_id)
    return found[0] if found else None


def validate_branches(branches: Iterable[Branch] | None = None, *,
                      dag: DAG | None = None) -> list[str]:
    """Problemas de coherencia del registro (lista vacía = todo bien).

    Comprueba ids duplicados, módulos inexistentes en el DAG, duplicados
    internos, ``optional`` fuera de ``modules`` y pantallas vacías. No lanza:
    devuelve la lista de problemas para tests, docs y diagnóstico.
    """
    values = tuple(BRANCHES if branches is None else branches)
    try:
        graph = dag or _dag()
    except Exception as exc:  # noqa: BLE001 - el diagnóstico no debe romper
        return [f"no se pudo construir el DAG: {type(exc).__name__}: {exc}"]
    issues: list[str] = []
    seen: set[str] = set()
    for branch in values:
        if branch.id in seen:
            issues.append(f"id de rama duplicado: {branch.id}")
        seen.add(branch.id)
        if not branch.screen:
            issues.append(f"{branch.id}: screen vacío")
        if len(set(branch.modules)) != len(branch.modules):
            issues.append(f"{branch.id}: módulos duplicados")
        for mid in branch.modules:
            if mid not in graph.modules:
                issues.append(f"{branch.id}: módulo desconocido {mid!r}")
        for mid in branch.optional:
            if mid not in branch.module_set:
                issues.append(f"{branch.id}: optional fuera de modules: {mid!r}")
        if not branch.modules:
            issues.append(f"{branch.id}: rama sin módulos")
    return issues


# ---------------------------------------------------------------------------
# Orden y dependencias derivados del DAG
# ---------------------------------------------------------------------------
def ordered_modules(branch: Branch | str, *, dag: DAG | None = None) -> tuple[str, ...]:
    """Ids de la rama en orden topológico (productores antes que consumidores).

    Los módulos declarados que no estén en el DAG (no debería ocurrir) se
    añaden al final en su orden declarado para que la GUI pueda señalarlos.
    """
    value = require_branch(branch) if isinstance(branch, str) else branch
    graph = dag or _dag()
    internal = value.module_set
    order = tuple(mid for mid in graph.topological_order(strict=False)
                  if mid in internal)
    unknown = tuple(mid for mid in value.modules if mid not in graph.modules)
    return order + unknown


def branch_dependencies(branch: Branch | str, *,
                        dag: DAG | None = None) -> dict[str, tuple[str, ...]]:
    """Dependencias internas de cada módulo de la rama, según el DAG.

    Devuelve solo productores que también pertenecen a la rama: son los que el
    ejecutor de la rama puede haber ejecutado antes. Las dependencias externas
    quedan como estado ``waiting``/``skipped`` en el plan.
    """
    value = require_branch(branch) if isinstance(branch, str) else branch
    graph = dag or _dag()
    internal = value.module_set
    deps: dict[str, tuple[str, ...]] = {}
    for mid in ordered_modules(value, dag=graph):
        if mid not in graph.modules:
            deps[mid] = ()
            continue
        deps[mid] = tuple(dep for dep in graph.dependency_order(mid)
                          if dep in internal)
    return deps


# ---------------------------------------------------------------------------
# Planificación (sin ejecutar)
# ---------------------------------------------------------------------------
def _artifact_path(artifact_id: str, genome: str, data_root: Path,
                   out_root: Path, dag: DAG) -> Path | None:
    """Ruta de un artefacto producido; ``None`` si no está registrado."""
    template = OUT_ARTIFACTS.get(artifact_id)
    if template:
        return out_root / template.format(genome=genome)
    spec = dag.registry.get(artifact_id)
    return spec.path(genome, data_root) if spec is not None else None


def _produced_artifacts(module_id: str, dag: DAG) -> tuple[str, ...]:
    """Artefactos que el módulo declara producir (registro + contrato)."""
    ids = [spec.id for spec in dag.registry.produced_by(module_id)]
    module = dag.modules.get(module_id)
    deliverable = str(getattr(module, "deliverable", "") or "").strip()
    if deliverable and deliverable not in ids:
        ids.append(deliverable)
    return tuple(ids)


def _is_cached(module_id: str, dag: DAG, genome: str, data_root: Path,
               out_root: Path) -> bool:
    """``True`` si todos los artefactos declarados del módulo ya están en disco.

    Solo es determinable cuando el módulo declara ``produces``/``deliverable``
    y el artefacto está registrado en ``modules.artifacts``; si no, se asume
    ``False`` (hay que ejecutarlo para saberlo).
    """
    produced = _produced_artifacts(module_id, dag)
    if not produced:
        return False
    for artifact_id in produced:
        path = _artifact_path(artifact_id, genome, data_root, out_root, dag)
        if path is None or not path.exists():
            return False
    return True


def _plan_row(module_id: str, branch: Branch, dag: DAG, genome: str,
              data_root: Path, out_root: Path) -> dict[str, Any]:
    row: dict[str, Any] = {
        "module": module_id,
        "name": module_id,
        "status": PLAN_SKIPPED,
        "optional": branch.is_optional(module_id),
        "cached": False,
        "dag_status": "",
        "reason": "",
        "producers": [],
        "missing": [],
    }
    module = dag.modules.get(module_id)
    if module is None:
        row["reason"] = (
            "módulo desconocido: no existe en discover(); revisa "
            "modules/branches.py")
        return row
    row["name"] = module.name
    row["cached"] = _is_cached(module_id, dag, genome, data_root, out_root)
    resolution = dag.resolve(module_id, genome, data_root)
    row["dag_status"] = resolution.status
    row["status"] = _DAG_TO_PLAN.get(resolution.status, PLAN_SKIPPED)
    row["reason"] = resolution.skip_reason or ""
    row["producers"] = list(resolution.producers_to_execute)
    row["missing"] = list(resolution.required_missing)
    return row


def plan_branch(branch_id: str, genome: str, data_root: Path | str,
                out_root: Path | str | None = None, *,
                dag: DAG | None = None) -> dict[str, Any]:
    """Plan de una rama para un genoma, **sin ejecutar ni escribir**.

    Devuelve un dict serializable con el orden topológico derivado del DAG y,
    por módulo, ``status`` (``ready``/``waiting``/``skipped``), ``reason``
    (motivo de omisión), ``cached`` y ``producers``. Solo lee ``Path.exists``
    a través de :meth:`modules.dag.DAG.resolve`.

    ``waiting`` significa que faltan artefactos derivados que produce otro
    módulo (quizá fuera de la rama); ``skipped`` incluye recursos externos o
    gold ausentes y artefactos sin productor registrado.
    """
    branch = require_branch(branch_id)
    gid = _safe_genome(genome)
    root = Path(data_root)
    out = Path(out_root) if out_root is not None else root.parent / "out"
    graph = dag or _dag()
    order = ordered_modules(branch, dag=graph)
    rows = [_plan_row(mid, branch, graph, gid, root, out) for mid in order]
    counts: Counter[str] = Counter(row["status"] for row in rows)
    cached = sum(1 for row in rows if row["cached"])
    required_skipped = [row["module"] for row in rows
                        if row["status"] == PLAN_SKIPPED and not row["optional"]]
    return {
        "branch": branch.id,
        "name": branch.name,
        "screen": branch.screen,
        "scope": branch.scope,
        "input_kind": branch.input_kind,
        "requires": dict(branch.requires),
        "gui_hint": branch.gui_hint,
        "targets": list(branch.targets),
        "genome": gid,
        "data_root": str(root),
        "out_root": str(out),
        "order": list(order),
        "declared_modules": list(branch.modules),
        "modules": rows,
        "counts": {
            "ready": counts.get(PLAN_READY, 0),
            "waiting": counts.get(PLAN_WAITING, 0),
            "skipped": counts.get(PLAN_SKIPPED, 0),
            "cached": cached,
            "total": len(rows),
        },
        #: Hay algo ejecutable ahora mismo en la rama.
        "runnable": any(row["status"] in {PLAN_READY, PLAN_WAITING}
                        for row in rows),
        #: Ningún módulo obligatorio quedó omitido por falta de recursos.
        "complete": not required_skipped,
        "missing_required": required_skipped,
        "dry_run": True,
    }


# ---------------------------------------------------------------------------
# Ejecución (delegada al ejecutor del DAG)
# ---------------------------------------------------------------------------
def _branch_steps(report: Any, branch: Branch) -> list[dict[str, Any]]:
    steps: list[dict[str, Any]] = []
    for execution in getattr(report, "modules", ()):  # ModuleExecution
        steps.append({
            "module": execution.module,
            "status": execution.status,
            "elapsed": float(execution.elapsed or 0.0),
            "outputs": dict(execution.outputs or {}),
            "skip_reason": execution.skip_reason,
            "error": execution.error,
            "optional": branch.is_optional(execution.module),
        })
    return steps


def run_branch(branch_id: str, genome: str, data_root: Path | str,
               out_root: Path | str, config: Mapping[str, Any] | None = None,
               dry_run: bool = False, *, sandbox: bool = False,
               genome_path: Path | str | None = None,
               log: Any | None = None,
               dag: DAG | None = None) -> dict[str, Any]:
    """Ejecuta (o planifica) una rama con el ejecutor del DAG.

    Delega en :func:`modules.executor.execute` con ``module_ids`` de la rama y
    devuelve un informe serializable con el estado por módulo, ``elapsed``,
    ``outputs`` y ``skip_reason``. **No lanza**: cualquier error se devuelve en
    ``error`` con estado ``error``.

    ``sandbox=False`` (valor por defecto para la GUI) ejecuta sobre
    ``data_root``/``out_root`` reales; ``sandbox=True`` usa un espacio de
    trabajo temporal y publica sin sobrescribir. ``dry_run=True`` no ejecuta ni
    escribe.
    """
    started = time.perf_counter()
    base = {
        "branch": str(branch_id),
        "genome": str(genome),
        "data_root": str(data_root),
        "out_root": str(out_root),
        "dry_run": bool(dry_run),
        "status": "error",
        "ok": False,
        "elapsed": 0.0,
        "counts": {},
        "order": [],
        "steps": [],
        "error": None,
    }
    try:
        branch = require_branch(branch_id)
        base.update({
            "name": branch.name,
            "screen": branch.screen,
            "targets": list(branch.targets),
            "declared_modules": list(branch.modules),
        })
        from .executor import execute

        report = execute(
            genome, data_root, out_root,
            module_ids=list(branch.modules),
            dry_run=dry_run,
            config=config,
            sandbox=sandbox,
            genome_path=genome_path,
            log=log,
            dag=dag or _dag(),
        )
        steps = _branch_steps(report, branch)
        base.update({
            "genome": report.genome,
            "data_root": report.data_root,
            "out_root": report.out_root,
            "status": report.status,
            "ok": report.status in {"ok", "planned"},
            "elapsed": float(report.elapsed or 0.0),
            "counts": dict(report.counts or {}),
            "order": [step["module"] for step in steps],
            "steps": steps,
            "outputs": dict(report.outputs or {}),
        })
        staging = report.staging or {}
        if staging.get("published") or staging.get("workspace"):
            base["staging"] = {
                "workspace": staging.get("workspace"),
                "published": len(staging.get("published") or []),
                "sandbox": staging.get("sandbox"),
            }
        if dry_run:
            base["plan"] = plan_branch(branch.id, report.genome, data_root,
                                       out_root, dag=dag or _dag())
    except Exception as exc:  # noqa: BLE001 - la GUI nunca debe caerse
        base["status"] = "error"
        base["ok"] = False
        base["error"] = f"{type(exc).__name__}: {exc}"
    base["elapsed"] = round(time.perf_counter() - started, 3)
    return base


__all__ = [
    "BRANCHES", "Branch", "INPUT_KINDS", "PLAN_READY", "PLAN_SKIPPED",
    "PLAN_STATUSES", "PLAN_WAITING", "REQUIRED_FLAGS", "branch_dependencies",
    "branch_for_module", "branches_for_module", "branches_for_screen",
    "get_branch", "list_branches", "ordered_modules", "plan_branch",
    "require_branch", "run_branch", "validate_branches",
]
