"""Catálogo de artefactos lógicos que conectan los módulos del anotador.

El contrato ``Module.consumes`` / ``Module.produces`` dice qué necesita y qué
produce un módulo, pero no dónde vive cada dato ni quién lo materializa. Este
módulo añade esa pieza: un :class:`ArtifactSpec` por artefacto y un
:class:`ArtifactRegistry` que resuelve rutas por genoma.

Tipos de artefacto
------------------
``derived``
    Lo produce un módulo del DAG (o la etapa de pipeline que el módulo envuelve).
    Si falta, se puede planificar su productor.
``external``
    Recurso precalculado, panel, base de datos o tabla del proyecto. No lo
    produce ningún módulo del DAG: si falta, el plan lo declara como omisión.
``gold``
    Verdad curada (RegulonDB, DBTBS, gold de brechas). Nunca se genera
    ejecutando módulos; sirve para validar y se omite con motivo si falta.

Este catálogo no ejecuta nada ni escribe en disco. Solo describe rutas.

Nota de alcance (2026-11-29)
---------------------------
Solo siete módulos declaran ``consumes``/``produces`` en su ``Module``. Para no
editar los módulos existentes, ``DOCUMENTED_CONSUMES`` completa los consumos
que ya están documentados en sus fichas y scripts. El DAG distingue ambos
orígenes y reporta las diferencias como deuda de contrato.
"""
from __future__ import annotations

import re
import sys as _sys
import types as _types
from dataclasses import dataclass
from pathlib import Path
from string import Formatter
from typing import Any, Iterable, Mapping

# ``modules.registry.discover()`` recorre ``pkgutil.iter_modules`` e intenta
# importar ``modules.<nombre>.module``. ``artifacts`` y ``dag`` son helpers, no
# módulos de la GUI; este submódulo vacío hace que discover los ignore en vez
# de registrarlos como ``broken:*`` sin tocar ``registry.py``.
__path__ = []
_sys.modules.setdefault(
    __name__ + ".module", _types.ModuleType(__name__ + ".module"))

PROJECT_ROOT = Path(__file__).resolve().parents[1]
DEFAULT_DATA_ROOT = PROJECT_ROOT / "data"

KINDS = frozenset({"derived", "external", "gold"})
SCOPES = frozenset({"genome", "project", "global"})

_GENOME_RE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9_.-]{0,127}$")


def _safe_genome(genome: str) -> str:
    """Valida un id de genoma para que no pueda escapar de ``data_root``."""
    value = str(genome or "").strip()
    if not value or not _GENOME_RE.match(value) or ".." in value:
        raise ValueError(f"genoma inválido: {genome!r}")
    return value


@dataclass(frozen=True)
class ArtifactSpec:
    """Un artefacto lógico y la plantilla de su ruta.

    ``path_template`` usa ``{genome}`` cuando la ruta es por genoma; las rutas
    globales (bases, paneles, gold) no llevan placeholder. ``producer`` es el
    id del módulo que lo materializa o ``None`` para ``external``/``gold``.
    """

    id: str
    path_template: str
    producer: str | None = None
    required: bool = True
    description: str = ""
    kind: str = "derived"
    scope: str = "genome"

    def __post_init__(self) -> None:
        if not str(self.id or "").strip():
            raise ValueError("ArtifactSpec.id no puede estar vacío")
        if self.kind not in KINDS:
            raise ValueError(f"{self.id}: kind inválido {self.kind!r}")
        if self.scope not in SCOPES:
            raise ValueError(f"{self.id}: scope inválido {self.scope!r}")
        if not str(self.path_template or "").strip():
            raise ValueError(f"{self.id}: falta path_template")
        template = str(self.path_template)
        if Path(template).is_absolute() or template.startswith("~"):
            raise ValueError(f"{self.id}: la ruta debe ser relativa a data_root")
        if ".." in Path(template).parts or "\\" in template:
            raise ValueError(f"{self.id}: la ruta no puede salir de data_root")
        try:
            names = {name for _, name, _, _ in Formatter().parse(template)
                     if name is not None}
            template.format(genome="genoma")
        except (KeyError, ValueError) as exc:
            raise ValueError(f"{self.id}: plantilla inválida: {exc}") from exc
        if names - {"genome"}:
            raise ValueError(f"{self.id}: placeholders no soportados: "
                             f"{sorted(names - {'genome'})}")
        if self.scope == "genome" and "{genome}" not in template:
            raise ValueError(f"{self.id}: scope=genome exige {{genome}}")
        if self.kind == "derived" and not (self.producer or "").strip():
            raise ValueError(f"{self.id}: un artefacto derived exige producer")
        if self.kind in {"external", "gold"} and self.producer:
            raise ValueError(f"{self.id}: {self.kind} no puede tener producer")

    @property
    def is_derived(self) -> bool:
        return self.kind == "derived"

    @property
    def is_external(self) -> bool:
        return self.kind == "external"

    @property
    def is_gold(self) -> bool:
        return self.kind == "gold"

    def path(self, genome: str, data_root: Path | str = DEFAULT_DATA_ROOT) -> Path:
        """Resuelve la ruta del artefacto para ``genome`` bajo ``data_root``."""
        gid = _safe_genome(genome)
        return Path(data_root) / self.path_template.format(genome=gid)

    def as_dict(self, genome: str,
                data_root: Path | str = DEFAULT_DATA_ROOT) -> dict[str, Any]:
        return {
            "id": self.id,
            "kind": self.kind,
            "scope": self.scope,
            "producer": self.producer,
            "required": self.required,
            "description": self.description,
            "path": str(self.path(genome, data_root)),
        }


class ArtifactRegistry:
    """Mapa de artefactos conocidos, con rutas por genoma.

    ``documented_consumes`` completa los consumos que aún no están declarados
    en ``Module.consumes``; ``optional_consumes`` marca consumos que no bloquean
    a un módulo concreto (por ejemplo, gold opcional para ``control_loops``).
    """

    def __init__(
        self,
        specs: Iterable[ArtifactSpec] | Mapping[str, ArtifactSpec] = (),
        *,
        documented_consumes: Mapping[str, Iterable[str]] | None = None,
        optional_consumes: Mapping[str, Iterable[str]] | None = None,
    ) -> None:
        self._specs: dict[str, ArtifactSpec] = {}
        values = specs.values() if isinstance(specs, Mapping) else specs
        for spec in values:
            if spec.id in self._specs:
                raise ValueError(f"artefacto duplicado: {spec.id}")
            self._specs[spec.id] = spec
        self._documented = {
            str(mid): tuple(dict.fromkeys(str(a) for a in artifacts))
            for mid, artifacts in (documented_consumes or {}).items()
        }
        self._optional = {
            str(mid): frozenset(str(a) for a in artifacts)
            for mid, artifacts in (optional_consumes or {}).items()
        }

    # -- lectura -----------------------------------------------------------
    def __len__(self) -> int:
        return len(self._specs)

    def __iter__(self):
        return iter(self._specs.values())

    def __contains__(self, artifact_id: object) -> bool:
        return artifact_id in self._specs

    def get(self, artifact_id: str) -> ArtifactSpec | None:
        return self._specs.get(str(artifact_id))

    def spec(self, artifact_id: str) -> ArtifactSpec:
        try:
            return self._specs[str(artifact_id)]
        except KeyError as exc:
            raise KeyError(f"artefacto no registrado: {artifact_id}") from exc

    @property
    def ids(self) -> tuple[str, ...]:
        return tuple(self._specs)

    @property
    def artifacts(self) -> tuple[ArtifactSpec, ...]:
        return tuple(self._specs.values())

    @property
    def by_id(self) -> dict[str, ArtifactSpec]:
        return dict(self._specs)

    def path(self, artifact_id: str, genome: str,
             data_root: Path | str = DEFAULT_DATA_ROOT) -> Path:
        """Ruta del artefacto para un genoma. No comprueba que exista."""
        return self.spec(artifact_id).path(genome, data_root)

    def path_for(self, spec: ArtifactSpec, genome: str,
                 data_root: Path | str = DEFAULT_DATA_ROOT) -> Path:
        return spec.path(genome, data_root)

    def producer_of(self, artifact_id: str) -> str | None:
        spec = self.get(artifact_id)
        return spec.producer if spec else None

    def produced_by(self, module_id: str) -> tuple[ArtifactSpec, ...]:
        return tuple(s for s in self._specs.values()
                     if s.producer == str(module_id))

    def documented_consumes(self, module_id: str) -> tuple[str, ...]:
        return self._documented.get(str(module_id), ())

    def optional_consumes(self, module_id: str) -> frozenset[str]:
        return self._optional.get(str(module_id), frozenset())

    def required_for(self, module_id: str, artifact_id: str) -> bool:
        spec = self.get(artifact_id)
        if spec is None or not spec.required:
            return False
        return artifact_id not in self.optional_consumes(module_id)

    def merged_consumes(self, module: Any, *, use_documented: bool = True
                        ) -> tuple[str, ...]:
        """Consumos efectivos: ``Module.consumes`` + documentados, sin duplicar."""
        mid = module if isinstance(module, str) else getattr(module, "id", "")
        declared = () if isinstance(module, str) else tuple(
            getattr(module, "consumes", ()) or ())
        documented = self.documented_consumes(mid) if use_documented else ()
        return tuple(dict.fromkeys(tuple(declared) + tuple(documented)))

    @property
    def module_ids(self) -> frozenset[str]:
        """Módulos mencionados como consumidores o productores."""
        ids = set(self._documented)
        ids.update(s.producer for s in self._specs.values() if s.producer)
        return frozenset(ids)

    def validate(self) -> list[str]:
        """Problemas de coherencia del catálogo (sin mirar el disco)."""
        issues: list[str] = []
        for mid, artifacts in self._documented.items():
            for art in artifacts:
                if art not in self._specs:
                    issues.append(f"{mid}: consumo documentado desconocido {art}")
        for mid, artifacts in self._optional.items():
            for art in artifacts:
                if art not in self._specs:
                    issues.append(f"{mid}: consumo opcional desconocido {art}")
        return issues

    def describe(self, genome: str,
                 data_root: Path | str = DEFAULT_DATA_ROOT) -> dict[str, dict]:
        """Inventario legible (no ejecuta ni escribe)."""
        out: dict[str, dict] = {}
        for spec in self._specs.values():
            row = spec.as_dict(genome, data_root)
            row["present"] = Path(row["path"]).exists()
            out[spec.id] = row
        return out


# ---------------------------------------------------------------------------
# Catálogo de artefactos del proyecto
# ---------------------------------------------------------------------------
ARTIFACTS: tuple[ArtifactSpec, ...] = (
    # -- entradas ---------------------------------------------------------
    ArtifactSpec(
        "genome", "genomes/{genome}.fna", None, False,
        "FASTA de entrada; lo aporta el usuario y puede no estar en data_root.",
        "external", "genome",
    ),
    # -- anotación --------------------------------------------------------
    ArtifactSpec(
        "genome_annotation", "annotations_ab_initio/{genome}/annotation.gff3",
        "annotation", True, "GFF3 de CDS/tRNA/rRNA/ORFs de la anotación ab initio.",
        "derived", "genome",
    ),
    ArtifactSpec(
        "proteins", "annotations_ab_initio/{genome}/proteins.faa",
        "annotation", True, "Proteoma derivado de la anotación.",
        "derived", "genome",
    ),
    ArtifactSpec(
        "go_orthology", "labels/go_orthology/{genome}/go_orthology.tsv",
        "go_orthology", True,
        "GO transferida por accesión/ortología con evidencia ISS/IEA.",
        "derived", "genome",
    ),
    ArtifactSpec(
        "curated_pathways",
        "metabolism/curated_pathways/{genome}/curated_pathway_steps.tsv",
        "curated_pathways", True,
        "Pasos de rutas curadas P1/P2/P3 evaluados por genoma.",
        "derived", "genome",
    ),
    ArtifactSpec(
        "functional_annotation", "annotations_ab_initio/{genome}/functional.tsv",
        "annotation", True, "Función por gen (DIAMOND/Swiss-Prot) de la anotación.",
        "derived", "genome",
    ),
    # -- regulación -------------------------------------------------------
    ArtifactSpec(
        "genes", "regulation/{genome}/genes.tsv", "regulation", True,
        "Genes normalizados con coordenadas, hebra y producto.",
        "derived", "genome",
    ),
    ArtifactSpec(
        "operons", "regulation/{genome}/operons.tsv", "regulation", True,
        "Operones por reglas deterministas.",
        "derived", "genome",
    ),
    ArtifactSpec(
        "operon_genes", "regulation/{genome}/operon_genes.tsv", "regulation", True,
        "Membresía gen → operón.",
        "derived", "genome",
    ),
    ArtifactSpec(
        "promoters", "regulation/{genome}/promoters.tsv", "regulation", True,
        "Promotores anotados por genoma.",
        "derived", "genome",
    ),
    ArtifactSpec(
        "regulon", "regulation/{genome}/regulon.json", "regulon", True,
        "Regulón TF–operón con aristas y evidencia; lo produce ``regulon``.",
        "derived", "genome",
    ),
    # -- capas derivadas --------------------------------------------------
    ArtifactSpec(
        "tf_candidates", "tf_candidates/{genome}/tf_candidates.tsv",
        "tf_candidates", True, "Candidatos de factor de transcripción.",
        "derived", "genome",
    ),
    ArtifactSpec(
        "ncrna_go", "labels/ncrna_go/{genome}/ncrna_go.tsv",
        "ncrna_go", True, "GO de rRNA/tRNA/ncRNA desde Rfam2GO.",
        "derived", "genome",
    ),
    ArtifactSpec(
        "go_mf_cc", "labels/go_mf_cc/{genome}/gene_go.tsv",
        "go_mf_cc", True, "GO MF/CC por gen.",
        "derived", "genome",
    ),
    ArtifactSpec(
        "go_bp", "labels/go_bp/{genome}/gene_bp.tsv",
        "go_bp", True, "GO BP directo y propagado desde MF.",
        "derived", "genome",
    ),
    ArtifactSpec(
        "labels", "labels/{genome}/operon_labels.tsv", "labels", True,
        "Etiquetas de proceso por gen/operón.",
        "derived", "genome",
    ),
    ArtifactSpec(
        "promoter_candidates", "sigma/general/{genome}/promoter_candidates.tsv",
        "sigma_general", True,
        "Candidatos promotor-primero (PWM o k-mer enriquecido).",
        "derived", "genome",
    ),
    ArtifactSpec(
        "tfbs_candidates", "sigma/general/{genome}/tfbs_candidates.tsv",
        "sigma_general", True,
        "TFBS candidatos con FDR y procedencia.",
        "derived", "genome",
    ),
    ArtifactSpec(
        "convergence", "sigma/general/{genome}/convergence.tsv",
        "sigma_general", True,
        "Convergencia promotor × TFBS con categorías A-E.",
        "derived", "genome",
    ),
    ArtifactSpec(
        "sigma_promoters", "sigma/{genome}/sigma_promoters.tsv",
        "sigma", True, "Promotores sigma-dependientes y factor asignado.",
        "derived", "genome",
    ),
    # -- estructura y bolsillos -------------------------------------------
    ArtifactSpec(
        "complexes", "complexes/{genome}.complexes.tsv", "complexes", True,
        "Candidatos a complejo por genoma.",
        "derived", "genome",
    ),
    ArtifactSpec(
        "membrane", "membrane/{genome}.tsv", "membrane", True,
        "Clasificación de membrana, señal péptido y transporte.",
        "derived", "genome",
    ),
    ArtifactSpec(
        "structures", "metabolism/targets/structures", "structure_fetch", True,
        "Directorio de estructuras seleccionadas/descargadas.",
        "derived", "project",
    ),
    ArtifactSpec(
        "pockets", "sigma/structures/pocket_candidates_enriched.tsv",
        "pockets", True,
        "Tabla agregada de bolsillos P2Rank/fpocket del proyecto.",
        "derived", "project",
    ),
    ArtifactSpec(
        "pocket_multievidence", "sigma/structures/pocket_multievidence.tsv",
        "pocket_evidence", True,
        "Evidencia multi-pista por bolsillo (catálisis/metal/alostería/ligando).",
        "derived", "project",
    ),
    ArtifactSpec(
        "pocket_metal_v3", "sigma/structures/pocket_multievidence_v3.tsv",
        "pocket_evidence", True,
        "Tiers de metal por bolsillo (v3).",
        "derived", "project",
    ),
    # -- plegado ESMFold (fuente de estructura, no categoría de proteína) ----
    ArtifactSpec(
        "targets_unchar", "metabolism/targets/UNCHAR_UNIQUE_3931.tsv",
        None, True,
        "Dianas desconocidas del proyecto (universo a plegar).",
        "external", "project",
    ),
    ArtifactSpec(
        "esmfold_queue", "out/esmfold_queue/queue.tsv",
        "esmfold_queue", False,
        "Cola de proteínas a plegar con ESMFold, con homólogo y prioridad.",
        "derived", "project",
    ),
    ArtifactSpec(
        "esmfold_catalog", "sigma/structures/esmfold_catalog.tsv",
        "esmfold_results", True,
        "Estructuras calculadas con ESMFold (source=esmfold, compute_venue anotado).",
        "derived", "project",
    ),
    ArtifactSpec(
        "esmfold_pending", "sigma/structures/esmfold_pending_targets.tsv",
        "esmfold_results", False,
        "Dianas que siguen sin estructura tras el último lote plegado.",
        "derived", "project",
    ),
    ArtifactSpec(
        "metal_candidates_v3", "sigma/structures/metal_candidates_v3.tsv",
        "pocket_pipeline", False,
        "Candidatos metálicos v3 por bolsillo (reglas ordinales).",
        "derived", "project",
    ),
    ArtifactSpec(
        "analysis_recommendations", "sigma/structures/analysis_recommendations.tsv",
        "next_analysis", False,
        "Siguiente paso recomendado por proteína, con la razón escrita.",
        "derived", "project",
    ),
    # -- metabolismo, brechas y targets -----------------------------------
    ArtifactSpec(
        "gaps", "metabolism/gap_interpretation.tsv", "metabolism", True,
        "Brechas metabólicas interpretadas del proyecto (tabla agregada).",
        "derived", "project",
    ),
    ArtifactSpec(
        "gap_evidence", "metabolism/evidence/gap_evidence.tsv",
        "gap_evidence", True, "Evidencia DIAMOND+HMMER por brecha.",
        "derived", "project",
    ),
    ArtifactSpec(
        "gap_target", "metabolism/gap_target_gene.tsv", "gap_target", True,
        "Gen diana por brecha (DIAMOND/RBH).",
        "derived", "project",
    ),
    ArtifactSpec(
        "target_map", "metabolism/targets/target_candidates.tsv",
        "target_map", True, "Candidatos de target por genoma/proyecto.",
        "derived", "project",
    ),
    # -- móviles y taxonomía ----------------------------------------------
    ArtifactSpec(
        "mobile_typing", "mobile_typing/{genome}.tsv", "mobile_typing", True,
        "Tipado móvil (IS, CRISPR, AMR, profagos).",
        "derived", "genome",
    ),
    ArtifactSpec(
        "taxonomy", "taxonomy/{genome}.json", "taxonomy_assign", True,
        "Asignación taxonómica del genoma (fastANI/GTDB).",
        "derived", "genome",
    ),
    # -- tablas externas por genoma ---------------------------------------
    ArtifactSpec(
        "protein_class_table", "labels/protein_class/{genome}.tsv", None, True,
        "Clases de proteína precalculadas por el clasificador del proyecto.",
        "external", "genome",
    ),
    ArtifactSpec(
        "expression", "expression/{genome}.tsv", None, False,
        "Expresión opcional para sigma; si falta se declara.",
        "external", "genome",
    ),
    ArtifactSpec(
        "external_edges", "regulation/{genome}/external_edges.tsv", None, False,
        "Aristas regulatorias externas/curadas opcionales.",
        "external", "genome",
    ),
    # -- recursos externos globales ---------------------------------------
    ArtifactSpec(
        "rfam_rrna_model", "rfam_models/bac_rRNA.cm", None, True,
        "Modelo Infernal/Rfam de rRNA bacteriano.",
        "external", "global",
    ),
    ArtifactSpec(
        "orca_model", "models/ORCA_RFC_model_1_4_0.pkl.gz", None, True,
        "Modelo ORCA para predicción de oriC.",
        "external", "global",
    ),
    ArtifactSpec(
        "swissprot_db", "db/swissprot.dmnd", None, True,
        "Base DIAMOND de UniProt/Swiss-Prot.",
        "external", "global",
    ),
    ArtifactSpec(
        "rhea_panel", "metabolism/rhea2uniprot_sprot.tsv", None, True,
        "Panel Rhea↔UniProt para metabolismo.",
        "external", "global",
    ),
    ArtifactSpec(
        "pfam_panel", "db/pfam/panel_focus.hmm", None, True,
        "Panel HMMER/Pfam de dominios de interés.",
        "external", "global",
    ),
    ArtifactSpec(
        "pdb_panel", "metabolism/targets/afdb_catalog.tsv", None, True,
        "Catálogo de estructuras AFDB/PDB para selección.",
        "external", "global",
    ),
    ArtifactSpec(
        "refpanel", "reference_genomes", None, True,
        "Panel de genomas de referencia para ANI/GTDB.",
        "external", "global",
    ),
    ArtifactSpec(
        "target_catalog", "metabolism/targets/targets.tsv", None, True,
        "Catálogo curado P1/P2/P3 de targets esenciales.",
        "external", "project",
    ),
    ArtifactSpec(
        "structure_filters", "metabolism/targets/FIVE_FILTERS_1000_REVIEW.tsv",
        None, True, "Revisión de los cinco filtros estructurales del proyecto.",
        "external", "project",
    ),
    ArtifactSpec(
        "metal_evidence", "sigma/structures/pocket_metal_curated.tsv", None, True,
        "Evidencia curada de metales por bolsillo (MetalPDB/BioLiP/UniProt).",
        "external", "project",
    ),
    ArtifactSpec(
        "allostery_prior", "sigma/structures/pocket_allosteric_prior.tsv",
        None, True, "Prior alostérico PASSer/AlloPred por bolsillo.",
        "external", "project",
    ),
    ArtifactSpec(
        "structure_identity", "sigma/structures/structure_identity.tsv",
        "pocket_pipeline", True,
        "Identidad estructura↔UniProt por alineamiento global.",
        "derived", "project",
    ),
    ArtifactSpec(
        "pocket_lmetalsite", "sigma/structures/pocket_lmetalsite.tsv",
        "pocket_pipeline", True,
        "Predicciones LMetalSite por bolsillo; no redistribuir modelo.",
        "derived", "project",
    ),
    ArtifactSpec(
        "pocket_catalysis", "sigma/structures/pocket_catalytic_cross.tsv",
        None, True, "Cruce catalítico M-CSA/EnzyMM por bolsillo.",
        "external", "project",
    ),
    ArtifactSpec(
        "go_ontology", "labels/external/go/go.obo", None, True,
        "Ontología GO local (go.obo).",
        "external", "global",
    ),
    ArtifactSpec(
        "go_rfam2go", "labels/external/go/rfam2go", None, True,
        "Mapa Rfam2GO para GO de ncRNA.",
        "external", "global",
    ),
    ArtifactSpec(
        "go_mf_cc_index", "labels/go_mf_cc/goa.sqlite", None, False,
        "Índice SQLite GOA para GO MF/CC; opcional (sin él la salida queda vacía).",
        "external", "global",
    ),
    ArtifactSpec(
        "labels_external", "labels/external", None, False,
        "Catálogos externos de GO/KEGG para etiquetas; opcional.",
        "external", "global",
    ),
    ArtifactSpec(
        "dbtbs_pwms", "dbtbs/promoter_pwms_subtilis_all.tsv", None, False,
        "PWMs de DBTBS para B. subtilis; opcional.",
        "external", "global",
    ),
    ArtifactSpec(
        "tf_panel", "tf_external", None, False,
        "Panel externo de candidatos/arquitecturas de TF; opcional.",
        "external", "global",
    ),
    # -- salidas de módulos que sí viven en data_root ---------------------
    # Añadidas al formalizar el contrato (task-3): su módulo las escribe
    # realmente en data_root según module.py, así que no pueden ser deuda
    # out-root. Las salidas que viven en out_root no se registran aquí.
    ArtifactSpec(
        "prodoric_pwms", "regulatory/external/prodoric/pwms/{genome}.tsv",
        "prodoric_pwms", True,
        "PWMs PRODORIC normalizadas por TF y genoma (las escribe prodoric_pwms).",
        "derived", "genome",
    ),
    ArtifactSpec(
        "pocket_allosteric_allopred",
        "sigma/structures/pocket_allosteric_allopred.tsv",
        "pocket_pipeline", True,
        "Prior alostérico AlloPred por bolsillo (cadena sigma 119).",
        "derived", "project",
    ),
    ArtifactSpec(
        "allosteric_consensus", "sigma/structures/allosteric_consensus.tsv",
        "pocket_pipeline", True,
        "Consenso alostérico PASSer/AlloPred por bolsillo (cadena sigma 120).",
        "derived", "project",
    ),
    # -- gold -------------------------------------------------------------
    ArtifactSpec(
        "regulondb_gt", "regulondb/gt/gt_operons.tsv", None, True,
        "Verdad curada de operones de RegulonDB (K-12).",
        "gold", "global",
    ),
    ArtifactSpec(
        "regulondb_pwms", "regulondb/gt/promoter_pwms.tsv", None, True,
        "PWMs curadas de RegulonDB usadas como prior por sigma.",
        "gold", "global",
    ),
    ArtifactSpec(
        "dbtbs_gt", "dbtbs/gt_operons.tsv", None, False,
        "Verdad curada de operones de DBTBS (B. subtilis); opcional.",
        "gold", "global",
    ),
    ArtifactSpec(
        "gap_gold", "metabolism/gap_gold_gapmind.tsv", None, False,
        "Gold externo de brechas (GapMind); no se usa para ejecutar el DAG.",
        "gold", "global",
    ),
)


#: Consumos documentados en fichas/scripts que todavía no están en
#: ``Module.consumes``. No se editaron los módulos existentes a propósito.
#: El DAG los marca como ``documented`` para que la deuda sea visible.
DOCUMENTED_CONSUMES: dict[str, tuple[str, ...]] = {
    "annotation": ("genome",),
    "rrna": ("genome", "rfam_rrna_model"),
    "oric": ("genome", "orca_model"),
    "metabolism": ("proteins", "swissprot_db", "rhea_panel"),
    "evidence": ("gap_evidence",),
    "protein_cost": ("proteins",),
    "tf_candidates": (
        "proteins", "genes", "operons", "sigma_promoters",
        "functional_annotation", "complexes", "tf_panel",
    ),
    "protein_class": ("protein_class_table",),
    "ncrna_go": ("genome_annotation", "genes", "go_ontology", "go_rfam2go"),
    "regulation": ("genome",),
    "go_mf_cc": ("genes", "go_mf_cc_index"),
    "labels": ("genes", "operons", "labels_external"),
    "go_bp": ("genes", "go_mf_cc", "go_ontology"),
    "sigma": (
        "genes", "operons", "promoters", "labels",
        "regulondb_pwms", "expression", "dbtbs_pwms",
    ),
    "structure": ("structure_filters",),
    "pockets": ("structures",),
    "pocket_metals": ("pockets", "metal_evidence"),
    "pocket_allostery": ("pockets", "allostery_prior"),
    "sigma_general": ("genes", "operons", "regulondb_pwms", "tf_panel"),
    "go_orthology": ("proteins", "go_mf_cc_index"),
    "curated_pathways": ("proteins", "target_catalog"),
    "pocket_evidence": (
        "pockets", "pocket_catalysis", "metal_evidence", "allostery_prior",
    ),
    "complexes": ("genome",),
    "gap_target": ("gaps", "gap_evidence", "proteins"),
    "gap_context": ("gap_target", "operons", "complexes"),
    "control_loops": (
        "regulon", "sigma_promoters", "operons", "genes",
        "tf_candidates", "external_edges", "regulondb_gt",
    ),
    "mobile": ("mobile_typing",),
    "mobile_typing": ("proteins", "pfam_panel"),
    "ghost": ("genome",),
    "taxonomy": ("taxonomy",),
    "taxonomy_assign": ("genome", "refpanel"),
    "membrane": ("genome",),
    "targets": ("target_map", "target_catalog"),
    "target_map": ("gaps", "target_catalog"),
    "validation": ("regulondb_gt", "dbtbs_gt"),
}


#: Consumos que no bloquean a un módulo concreto aunque el artefacto sea
#: ``required`` a nivel global (por ejemplo, gold opcional en control_loops).
OPTIONAL_CONSUMES: dict[str, tuple[str, ...]] = {
    "control_loops": ("regulondb_gt", "external_edges"),
    "sigma": ("expression", "dbtbs_pwms"),
    "go_mf_cc": ("go_mf_cc_index",),
    "labels": ("labels_external",),
    "validation": ("dbtbs_gt",),
    "rrna": ("genome",),
    "oric": ("genome",),
}


#: Deuda de contrato declarada (2026-12-01).
#:
#: Artefactos lógicos que los módulos citan en ``Module.consumes`` /
#: ``produces`` pero que **no** tienen ``ArtifactSpec`` porque no viven en
#: ``data_root``. No se registran aquí como specs a propósito:
#:
#: - **salidas out-root**: las escribe el propio ``run_fn`` bajo
#:   ``out_root/<módulo>/<genoma>/``. Algunas ya están en
#:   ``modules/planner.OUT_ARTIFACTS`` (el DAG las resuelve); el resto queda
#:   pendiente de mover a ese mapa.
#: - **entradas externas**: tablas precalculadas que aún no se catalogaron
#:   (transporte, ChEBI, matrices, etc.).
#:
#: La lista es la deuda visible: ``tools/modules/audit_contract.py`` la usa
#: para distinguir «sin registrar» de «sin registrar y sin declarar», y se
#: documenta en ``docs/MODULE_CONTRACT.md``. Cuando un artefacto salga de esta
#: lista debe aparecer en ``ARTIFACTS`` (si vive en ``data_root``) o en
#: ``OUT_ARTIFACTS`` (si vive en ``out_root``).
UNREGISTERED_ARTIFACTS: frozenset[str] = frozenset({
    # -- salidas bajo out_root -------------------------------------------
    "rrna_features", "oric_prediction", "metabolism_network",
    "evidence_summary", "protein_cost_grid", "catalog_protein_class_labels",
    "structure_summary", "effector_curated", "tf_effector_orthology",
    "tf_effector_context", "tf_effector_structure", "effector_uniprot",
    "effector_regprecise", "sign_normalization", "pocket_metal_labels",
    "pocket_allostery_labels", "metal_tfbs_candidates",
    "metal_effector_candidates", "condition_edges", "gap_context_table",
    "substrate_hypotheses", "de_novo_tfbs", "motif_tf_assignment",
    "evidence_vector_consensus", "dna_topology_features",
    "dna_topology_candidates", "mobile_summary", "nap_presence",
    "nap_context", "dna_architectural_candidates", "dna_loop_sites",
    "dna_loop_geometry", "dna_loop_evidence", "functional_prior",
    "dna_binding_proteins", "gene_symbols", "ligand_pathway_match",
    "ptm_evidence", "closure_audit", "ghost_candidates",
    "dna_interface_contacts", "dna_interface_kmer_dictionary",
    "dna_interface_tf_map", "taxonomy_summary", "targets_summary",
    "validation_summary", "transport_inference", "substrate_scan",
    "soft_evidence_consensus", "tf_ligand_evidence",
    "holo_ligand_evidence", "regulatory_network", "metabolic_edges",
    "transport_edges", "effector_consensus", "pocket_catalog",
    "structure_catalog", "regulatory_cycles",
    # -- módulos nuevos (2026-12-03) pendientes de catalogar ----------------
    "pathway_completeness", "missing_enzyme_candidates",
    "autopoiesis_summary", "autopoiesis_subsystems",
    # -- ciclo de cierre metabólico (2026-12-04) ---------------------------
    "closure_cycle_gaps", "closure_cycle_candidates",
    "closure_cycle_recommendations", "closure_cycle_summary",
    # -- flujo automático autopoiesis → cierre (2026-12-04) ---------------
    "autopoiesis_closure_summary", "autopoiesis_closure_report",
    "autopoiesis_closure_state",
    # -- entradas externas todavía sin catalogar --------------------------
    "candidate_decision_matrix", "cycles", "cycle_edges", "chebi_names",
    "ligand_names", "dna_sites", "transport", "sigma_factors",
    "prodoric_effectors", "uniprot_effectors", "regprecise_effectors",
    "learned_pwms", "supercoiling_context", "dna_loop_candidates",
})


#: Registro por defecto que usa ``modules.dag``. Es inmutable en la práctica:
#: sus estructuras son tuplas/dicts de solo lectura.
DEFAULT_REGISTRY = ArtifactRegistry(
    ARTIFACTS,
    documented_consumes=DOCUMENTED_CONSUMES,
    optional_consumes=OPTIONAL_CONSUMES,
)


__all__ = [
    "ARTIFACTS", "ArtifactRegistry", "ArtifactSpec", "DEFAULT_DATA_ROOT",
    "DEFAULT_REGISTRY", "DOCUMENTED_CONSUMES", "KINDS", "OPTIONAL_CONSUMES",
    "PROJECT_ROOT", "SCOPES", "UNREGISTERED_ARTIFACTS",
]
