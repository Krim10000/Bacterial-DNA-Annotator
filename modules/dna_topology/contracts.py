"""Contratos de los cinco componentes de arquitectura/topología del ADN.

Este archivo es la fuente de verdad *declarativa* de la separación:

1. ``dna_architecture`` — features de secuencia (implementado en
   ``dna_topology``);
2. ``architectural_proteins`` — presencia de NAPs y features relacionadas
   (implementado en ``dna_architectural``);
3. ``supercoiling_torsion`` — interfaz para ΔLk y topoisomerasas, no medición
   (implementado solo como interfaz en ``dna_topology.torsion``);
4. ``dna_loops`` — geometría de pares de sitios (implementado en
   ``dna_loop``);
5. ``roadblock_occupancy`` — interfaz para ocupación/roadblock (implementado
   solo como interfaz en ``dna_topology.occupancy``).

Ningún contrato emite probabilidades. Los estados son solo ``candidate``,
``no_evidence`` y ``not_checked``. ``candidate`` significa "se cumplió un
criterio declarado", nunca "medición demostrada".
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import Any

STATUS_CANDIDATE = "candidate"
STATUS_NO_EVIDENCE = "no_evidence"
STATUS_NOT_CHECKED = "not_checked"
STATUSES = (STATUS_CANDIDATE, STATUS_NO_EVIDENCE, STATUS_NOT_CHECKED)

GOLD_NO_GOLD = "no_gold"
GOLD_PARTIAL_REFERENCE = "partial_reference"

#: Módulos con los que cada componente declara una interfaz de solo lectura.
INTEGRATION_TARGETS = ("control_loops", "sigma_general", "tf_candidates")

#: Campos comunes de las tablas de candidatos de interfaz.
INTERFACE_CANDIDATE_FIELDS = (
    "genome", "region_id", "component", "mechanism", "status",
    "metric_value", "metric_kind", "threshold", "evidence", "limits",
    "source",
)


@dataclass(frozen=True)
class InputSpec:
    """Una entrada declarada por un componente."""

    name: str
    path: str
    required: bool
    description: str

    def as_dict(self) -> dict[str, Any]:
        return {
            "name": self.name,
            "path": self.path,
            "required": self.required,
            "description": self.description,
        }


@dataclass(frozen=True)
class OutputSpec:
    """Una salida declarada por un componente."""

    name: str
    path: str
    fields: tuple[str, ...]
    description: str

    def as_dict(self) -> dict[str, Any]:
        return {
            "name": self.name,
            "path": self.path,
            "fields": self.fields,
            "description": self.description,
        }


@dataclass(frozen=True)
class ComponentContract:
    """Contrato auditable de un componente.

    ``implementation`` distingue lo que calcula de lo que solo declara:
    ``implemented``, ``interface_only`` o ``implemented_and_interface``.
    """

    component_id: str
    label: str
    question: str
    module: str
    implementation: str
    inputs: tuple[InputSpec, ...]
    outputs: tuple[OutputSpec, ...]
    states: tuple[str, ...] = STATUSES
    limits: tuple[str, ...] = ()
    gold: str = GOLD_NO_GOLD
    gold_note: str = ""
    integrates_with: tuple[str, ...] = INTEGRATION_TARGETS
    integration_rules: tuple[str, ...] = ()
    evidence_kind: str = ""

    def as_dict(self) -> dict[str, Any]:
        return {
            "component_id": self.component_id,
            "label": self.label,
            "question": self.question,
            "module": self.module,
            "implementation": self.implementation,
            "inputs": [spec.as_dict() for spec in self.inputs],
            "outputs": [spec.as_dict() for spec in self.outputs],
            "states": list(self.states),
            "limits": list(self.limits),
            "gold": self.gold,
            "gold_note": self.gold_note,
            "integrates_with": list(self.integrates_with),
            "integration_rules": list(self.integration_rules),
            "evidence_kind": self.evidence_kind,
        }


def interface_candidate(genome: str, region_id: str, component: str,
                        mechanism: str, status: str,
                        metric_value: Any = None, metric_kind: str = "none",
                        threshold: str = "", evidence: str = "",
                        limits: str = "", source: str = "") -> dict[str, Any]:
    """Fila de una tabla de candidatos de interfaz."""
    if status not in STATUSES:
        raise ValueError(f"estado no declarado: {status!r}")
    return {
        "genome": genome,
        "region_id": region_id,
        "component": component,
        "mechanism": mechanism,
        "status": status,
        "metric_value": metric_value,
        "metric_kind": metric_kind,
        "threshold": threshold,
        "evidence": evidence,
        "limits": limits,
        "source": source,
    }


_ARCH_RULES = (
    "Solo contexto: no crea aristas TF→operón ni signos en control_loops.",
    "No filtra ni reescribe promotores de sigma_general.",
    "Una feature no convierte a un candidato de tf_candidates en unión.",
)

_NAP_RULES = (
    "La presencia de una NAP no es unión: binding queda not_checked sin "
    "ocupación medida.",
    "No se modelan H-NS/Fis/IHF/HU/StpA como operadores discretos.",
    "control_loops puede leer la tabla como contexto, nunca como arista.",
    "sigma_general no debe usar la presencia de NAP como PWM ni filtro.",
)

_TORSION_RULES = (
    "Solo se acepta ΔLk/Lk medido con método declarado; no se estima desde "
    "secuencia.",
    "La presencia de un gen de topoisomerasa no es actividad.",
    "control_loops puede anotar contexto, no cambiar signos ni condiciones.",
    "sigma_general y tf_candidates no se recalibran con torsión inventada.",
)

_LOOP_RULES = (
    "Un par geométricamente compatible es un loop candidato, no demostrado.",
    "Se requiere sitio con coordenadas y orientación; sin ellas es "
    "not_checked.",
    "LacI O1/O2/O3 es caso de estudio, no set de entrenamiento.",
    "control_loops no usa el loop físico como ciclo regulatorio.",
)

_OCC_RULES = (
    "La ocupación de RNAP/nucleoide no demuestra por sí sola roadblock.",
    "Sin tabla de competencia/oclusión el mecanismo queda not_checked.",
    "No se infiere competencia desde la secuencia.",
    "control_loops no convierte ocupación en represión sin sitio/efector.",
)


COMPONENTS: tuple[ComponentContract, ...] = (
    ComponentContract(
        component_id="dna_architecture",
        label="Arquitectura del ADN (features de secuencia)",
        question="¿La ventana tiene rasgos de composición, fase o "
                 "flexibilidad comparables a ADN curvo?",
        module="dna_topology",
        implementation="implemented",
        inputs=(
            InputSpec("regiones", "regulation/<genoma>/{operons,genes}.tsv",
                      True, "Regiones regulatorias ya construidas."),
            InputSpec("secuencia", "FASTA/GBFF del genoma", False,
                      "Ventana aguas arriba; si falta, not_checked."),
        ),
        outputs=(
            OutputSpec("architectural_features",
                       "out/dna_topology/<genoma>/architectural_features.tsv",
                       ("status", "curvature_proxy", "bendability_proxy",
                        "at_frac", "gc_skew"),
                       "Features por región con estados explícitos."),
            OutputSpec("architecture_components",
                       "out/dna_topology/<genoma>/architecture_components.tsv",
                       ("a_tract_phase_coherence", "g4_proxy_per_kb",
                        "direct_repeat_density", "inverted_repeat_pairs"),
                       "Features extendidas; todas son proxies declarados."),
        ),
        limits=(
            "curvature_proxy y bendability_proxy son proxies, no ángulos ni "
            "energías.",
            "Un A-tract no es una curvatura; AT-rich no es supercoiling.",
            "La ventana se trunca en bordes de contig; no envuelve el genoma.",
        ),
        gold=GOLD_NO_GOLD,
        gold_note="Sin gold de curvatura/arquitectura para estas regiones.",
        integration_rules=_ARCH_RULES,
        evidence_kind="sequence_feature",
    ),
    ComponentContract(
        component_id="architectural_proteins",
        label="Proteínas arquitectónicas (H-NS/Fis/IHF/HU/StpA)",
        question="¿Hay presencia candidata de una NAP y, por separado, "
                 "evidencia de ocupación o unión?",
        module="dna_architectural",
        implementation="implemented_and_interface",
        inputs=(
            InputSpec("tf_candidates",
                      "tf_candidates/<genoma>/tf_candidates.tsv", False,
                      "Presencia candidata de proteínas; no unión."),
            InputSpec("nap_occupancy",
                      "regulation/<genoma>/nap_occupancy.tsv", False,
                      "Ocupación medida (ChIP/footprint/EMSA); opcional."),
            InputSpec("regiones", "regulation/<genoma>/{operons,genes}.tsv",
                      True, "Regiones para calcular features y contexto."),
            InputSpec("secuencia", "FASTA/GBFF del genoma", False,
                      "Features de secuencia; si falta, not_checked."),
        ),
        outputs=(
            OutputSpec("nap_presence",
                       "out/dna_architectural/<genoma>/nap_presence.tsv",
                       ("factor", "presence_status", "source"),
                       "Presencia candidata, nunca unión."),
            OutputSpec("nap_context",
                       "out/dna_architectural/<genoma>/nap_context.tsv",
                       ("presence_status", "occupancy_status",
                        "binding_status"),
                       "Contexto por región con los tres estados separados."),
            OutputSpec("nap_candidates",
                       "out/dna_architectural/<genoma>/nap_candidates.tsv",
                       ("mechanism", "status", "operator_model"),
                       "Candidatos por mecanismo; operator_model=not_discrete."),
        ),
        limits=(
            "Presencia de proteína ≠ unión.",
            "Chip-seq es ocupación poblacional; footprint/EMSA es más "
            "próximo a unión, pero ninguno demuestra función.",
            "H-NS/Fis/IHF/HU/StpA no se tratan como operadores discretos.",
        ),
        gold=GOLD_NO_GOLD,
        gold_note="Sin gold de unión de NAPs para estas regiones.",
        integration_rules=_NAP_RULES,
        evidence_kind="presence_and_occupancy",
    ),
    ComponentContract(
        component_id="supercoiling_torsion",
        label="Supercoiling/torsión (interfaz)",
        question="¿Existe un ΔLk/Lk medido y actividad de topoisomerasa "
                 "declarada para esta región?",
        module="dna_topology",
        implementation="interface_only",
        inputs=(
            InputSpec("torsion_measurements",
                      "regulation/<genoma>/torsion_measurements.tsv", False,
                      "ΔLk, Lk o densidad superhelicoidal medidos con método."),
            InputSpec("topoisomerases",
                      "regulation/<genoma>/topoisomerases.tsv", False,
                      "Gen, actividad o susceptibilidad de topoisomerasas."),
        ),
        outputs=(
            OutputSpec("torsion_context",
                       "out/dna_topology/<genoma>/torsion_context.tsv",
                       ("status", "metric_value", "evidence"),
                       "Interfaz: not_checked si falta medición."),
        ),
        limits=(
            "No se estima supercoiling desde la secuencia.",
            "ΔLk = Lk - Lk0 solo se calcula si Lk fue medido y se declara el "
            "método.",
            "La presencia de gyrA/parC/topA no es actividad.",
        ),
        gold=GOLD_NO_GOLD,
        gold_note="No hay gold de torsión; no se inventa F1 ni accuracy.",
        integration_rules=_TORSION_RULES,
        evidence_kind="measured_torsion_interface",
    ),
    ComponentContract(
        component_id="dna_loops",
        label="Loops físicos de ADN (geometría)",
        question="¿Dos sitios tienen distancia, orientación y fase "
                 "helicoidal compatibles con un loop?",
        module="dna_loop",
        implementation="implemented_and_interface",
        inputs=(
            InputSpec("sites", "regulation/<genoma>/dna_sites.tsv", False,
                      "Sitios por coordenadas, orientación y evidencia."),
            InputSpec("pwms", "regulation/<genoma>/dna_pwms.json", False,
                      "PWMs para generar sitios candidatos; no unión."),
            InputSpec("regiones", "regulation/<genoma>/{operons,genes}.tsv",
                      True, "Agrupa pares y calcula estado por región."),
            InputSpec("secuencia", "FASTA/GBFF del genoma", False,
                      "Necesaria solo para escanear PWMs."),
        ),
        outputs=(
            OutputSpec("loop_sites",
                       "out/dna_loop/<genoma>/loop_sites.tsv",
                       ("site_id", "start", "end", "strand", "evidence"),
                       "Sitios normalizados; PWM = candidato, no unión."),
            OutputSpec("loop_geometry",
                       "out/dna_loop/<genoma>/loop_geometry.tsv",
                       ("status", "distance_bp", "phase_deg",
                        "geometry_compatible", "claim_level"),
                       "Pares; claim_level=geometry_only, nunca demostrado."),
        ),
        limits=(
            "La geometría no demuestra ocupación, looping ni efecto "
            "regulatorio.",
            "Sin sitios/coordenadas el par es not_checked.",
            "LacI es caso de estudio; no se entrena ni se valida con él.",
        ),
        gold=GOLD_NO_GOLD,
        gold_note="Sin gold de loops; no se inventa F1.",
        integration_rules=_LOOP_RULES,
        evidence_kind="geometry_only",
    ),
    ComponentContract(
        component_id="roadblock_occupancy",
        label="Ocupación/roadblock (interfaz)",
        question="¿Hay evidencia funcional de que RNAP, nucleoide o un "
                 "competidor bloquee la región?",
        module="dna_topology",
        implementation="interface_only",
        inputs=(
            InputSpec("occupancy",
                      "regulation/<genoma>/occupancy.tsv", False,
                      "Ocupación medida y, si existe, evidencia funcional de "
                      "roadblock/competencia."),
        ),
        outputs=(
            OutputSpec("occupancy_context",
                       "out/dna_topology/<genoma>/occupancy_context.tsv",
                       ("status", "metric_value", "evidence"),
                       "Interfaz: not_checked sin tabla."),
        ),
        limits=(
            "Ocupación de RNAP o nucleoide no es roadblock demostrado.",
            "Solo competencia/oclusión declarada puede ser candidate.",
            "No se infiere competencia desde la secuencia.",
        ),
        gold=GOLD_NO_GOLD,
        gold_note="Sin gold de ocupación/roadblock.",
        integration_rules=_OCC_RULES,
        evidence_kind="measured_occupancy_interface",
    ),
)

_BY_ID = {component.component_id: component for component in COMPONENTS}


def component(component_id: str) -> ComponentContract:
    return _BY_ID[component_id]


def component_ids() -> tuple[str, ...]:
    return tuple(component.component_id for component in COMPONENTS)


def contracts_as_rows() -> list[dict[str, Any]]:
    """Una fila por componente para ``component_contracts.tsv``."""
    rows: list[dict[str, Any]] = []
    for item in COMPONENTS:
        rows.append({
            "component_id": item.component_id,
            "label": item.label,
            "module": item.module,
            "implementation": item.implementation,
            "question": item.question,
            "inputs": "; ".join(
                f"{spec.name}:{spec.path}" for spec in item.inputs),
            "outputs": "; ".join(
                f"{spec.name}:{spec.path}" for spec in item.outputs),
            "states": ",".join(item.states),
            "limits": " | ".join(item.limits),
            "gold": item.gold,
            "gold_note": item.gold_note,
            "integrates_with": ",".join(item.integrates_with),
            "integration_rules": " | ".join(item.integration_rules),
            "evidence_kind": item.evidence_kind,
        })
    return rows


CONTRACT_FIELDS = (
    "component_id", "label", "module", "implementation", "question",
    "inputs", "outputs", "states", "limits", "gold", "gold_note",
    "integrates_with", "integration_rules", "evidence_kind",
)
