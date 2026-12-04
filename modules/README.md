# Diccionario de módulos

> **Última modificación:** 2026-11-27
> **Qué es este archivo:** el índice y la lógica de composición de los módulos
> del anotador. Cada módulo tiene su propia ficha en
> `modules/<id>/README.md`.

El anotador se organiza en **módulos relativamente independientes** que
consumen y producen datos con un contrato común. Un módulo declara qué hace,
qué opciones ofrece, qué necesita, cómo se prueba y —si aplica— cómo se ejecuta.
La GUI los descubre sola: no hay una pestaña escrita a mano por módulo.

## Alcance (`scope`)

Cada módulo declara `scope`: `species`, `catalog`, `catalog_species`,
`reference_species` o `benchmark`. No es lo mismo que `category` ni que
`input_kind`: dice **qué artefactos necesita** para tener sentido.

- `catalog_species`: especie activa + candidato/tabla del catálogo.
- `reference_species`: especie activa + referencia/modelo externo.
- `benchmark`: evaluación; no usa especie activa.

`modes` declara qué backends existen (`catalog`, `species`, `comparative`,
`benchmark`). Sin `modes=("species",)`, un módulo catalog-only no debe
presentarse como herramienta de especie. Ver
[`docs/MODULE_MODES.md`](../docs/MODULE_MODES.md).

Mapa completo y regla de decisión: [`docs/MODULE_SCOPES.md`](../docs/MODULE_SCOPES.md).

## Cómo se compone el pipeline

```text
FASTA
  │
  ├─ 10 annotation ──► CDS, tRNA, rRNA, ORFs, desiertos
  │        ├─ 11 rrna ──► 16S/23S/5S (Infernal/Rfam)
  │        ├─ 15 oric ──► ORCA + skew + dnaA/DoriC
  │        │
  │        ├─ 20 metabolism ──► reacciones, brechas, transporte
  │        │        ├─ 21 evidence ──► homología+dominio por brecha
  │        │        │
  │        │        └─ 90 targets ──► prioridad de pasos esenciales
  │        │
  │        ├─ 30 regulation ──► operones, promotores, TSS/TTS, horquillas
  │        │        │
  │        │        ├─ 32 labels ──► etiquetas de proceso
  │        │        └─ 35 sigma ──► sigma por promotor
  │        │
  │        ├─ 29 ncrna_go ──► GO de ARN
  │        ├─ 31 go_mf_cc ──► GO MF/CC
  │        ├─ 33 go_bp ──────► GO BP (MF→BP)
  │        ├─ 40 structure ──► resumen de filtros 3D
  │        ├─ 41 pockets ───► P2Rank/fpocket
  │        ├─ 42 pocket_metals ► metales por bolsillo
  │        ├─ 43 pocket_allostery ► prior alostérico por bolsillo
  │        ├─ 45 complexes ──► candidatos a complejo
  │        ├─ 47 gap_context ► gen diana → operón → complejo
  │        ├─ 48 control_loops ► TF/sigma/efector → lazo
  │        ├─ 50 mobile ─────► móviles, CRISPR, AMR, profagos
  │        ├─ 60 ghost ──────► genes no anotados
  │        ├─ 70 taxonomy ───► ANI/GTDB
  │        ├─ 80 membrane ───► membrana y transporte
  │        └─ 100 validation ► contraste con gold
  │
  └─ componentes de pipeline (referencia, L2/L3, alostería profunda)
```

Los productores nuevos (`regulon`, `gap_target`, `gap_evidence`, `structure_fetch`,
`mobile_typing`, `taxonomy_assign`, `target_map`) son envoltorios de scripts
existentes; algunos siguen siendo de alcance proyecto.

Los módulos de **resumen** (`regulation`, `structure`, `evidence`, `pocket_metals`,
`pocket_allostery`, `complexes`, `protein_cost`, `protein_class`, `mobile`, `taxonomy`, `membrane`, `targets`, `validation`) leen
tablas/JSON ya calculados y devuelven conteos verificables; no recalculan el
pipeline. `annotation`, `rrna`, `oric`, `metabolism`, `sigma`, `ghost`,
`labels`, `go_*`, `ncrna_go`, `tf_candidates` y `pockets` sí ejecutan su motor.

## Los 86 módulos

| # | id | Nombre | Qué aporta | Ficha |
|---:|---|---|---|---|
| 10 | `annotation` | Anotación de FASTA | CDS, tRNA, rRNA, ORFs, desiertos | [README](annotation/README.md) |
| 11 | `rrna` | ARN ribosómico | 16S/23S/5S con Infernal/Rfam | [README](rrna/README.md) |
| 15 | `oric` | Origen de replicación | ORCA + GC skew + dnaA/DoriC | [README](oric/README.md) |
| 20 | `metabolism` | Red metabólica y brechas | reacciones, brechas, transporte | [README](metabolism/README.md) |
| 21 | `evidence` | Evidencia de brechas | homología+dominio por brecha | [README](evidence/README.md) |
| 25 | `protein_cost` | Coste de aminoácidos | longitud × coste por proteoma | [README](protein_cost/README.md) |
| 27 | `tf_candidates` | Proteínas reguladoras candidatas (TF) | dominio + arquitectura + homología + contexto | [README](tf_candidates/README.md) |
| 28 | `protein_class` | Clases de proteína | capas → clase → rama | [README](protein_class/README.md) |
| 29 | `ncrna_go` | GO ARN | GO de rRNA/tRNA/ncRNA | [README](ncrna_go/README.md) |
| 30 | `regulation` | Regulación y operones | operones, promotores, TSS/TTS | [README](regulation/README.md) |
| 31 | `go_mf_cc` | GO MF/CC | función y componente por accesión | [README](go_mf_cc/README.md) |
| 32 | `labels` | Etiquetas de proceso | GO/KEGG/EC/léxico por gen y operón | [README](labels/README.md) |
| 33 | `go_bp` | GO BP | propagación oficial MF→BP | [README](go_bp/README.md) |
| 35 | `sigma` | Factores sigma y promotores | sigma por operón + inventario | [README](sigma/README.md) |
| 36 | `sigma_general` | Promotores sigma y sitios TF | promotor-primero + TF-primero + convergencia | [README](sigma_general/README.md) |
| 34 | `go_orthology` | GO por ortología | transferencia ISS/IEA con procedencia | [README](go_orthology/README.md) |
| 92 | `curated_pathways` | Rutas curadas | pasos P1/P2/P3 por especie | [README](curated_pathways/README.md) |
| 40 | `structure` | Estructura y filtros | resumen de Foldseek/EnzyMM/P2Rank/AlphaFill | [README](structure/README.md) |
| 41 | `pockets` | Bolsillos | P2Rank/fpocket y descriptores | [README](pockets/README.md) |
| 42 | `pocket_metals` | Metales en bolsillos | metal / metal_weak / sin evidencia | [README](pocket_metals/README.md) |
| 44 | `pocket_evidence` | Evidencia de bolsillos | catálisis, metal, alostería y ligando | [README](pocket_evidence/README.md) |
| 40 | `pocket_pipeline` | Productor de bolsillos | cadena P2Rank/fpocket→catálisis→metal→alostería | [README](pocket_pipeline/README.md) |
| 43 | `pocket_allostery` | Alostería en bolsillos | prior PASSer/AlloPred y consenso | [README](pocket_allostery/README.md) |
| 45 | `complexes` | Complejos proteicos | candidatos y completitud | [README](complexes/README.md) |
| 47 | `gap_context` | Contexto de brechas | gen diana, operón y complejo | [README](gap_context/README.md) |
| 48 | `control_loops` | Ciclos regulatorios (no loops de ADN) | TF/sigma/efector y frases con evidencia | [README](control_loops/README.md) |
| 37 | `effector_curated` | Efectores TF curados | PRODORIC/RegulonDB normalizados | [README](effector_curated/README.md) |
| 38 | `effector_orthology` | Efectores por ortología | TF local → ortólogo curado | [README](effector_orthology/README.md) |
| 39 | `effector_context` | Efectores por contexto | TF → operón → ruta → metabolito | [README](effector_context/README.md) |
| 40 | `effector_consensus` | Consenso de efectores | prioridad y conflictos | [README](effector_consensus/README.md) |
| 49 | `dna_topology` | Arquitectura del ADN | A-tracts, curvatura, bendability; no supercoiling | [README](dna_topology/README.md) |
| 52 | `dna_architectural` | Proteínas arquitectónicas (NAPs) | presencia/ocupación, no unión | [README](dna_architectural/README.md) |
| 53 | `dna_loop` | Loops físicos de ADN | geometría, no loop demostrado | [README](dna_loop/README.md) |
| 50 | `mobile` | Móviles y defensa | IS, CRISPR, AMR, profagos | [README](mobile/README.md) |
| 60 | `ghost` | Genes fantasma | ORFs en huecos y desiertos | [README](ghost/README.md) |
| 70 | `taxonomy` | Taxonomía y ANI | ANI, GTDB, especie cercana | [README](taxonomy/README.md) |
| 80 | `membrane` | Membrana y transporte | TM, señal péptido, transportadores | [README](membrane/README.md) |
| 22 | `gap_evidence` | Evidencia de brechas | ejecuta DIAMOND+HMMER del lote | [README](gap_evidence/README.md) |
| 34 | `regulon` | Aristas TF→operón | produce `regulon.json` | [README](regulon/README.md) |
| 41 | `structure_fetch` | Estructuras y filtros | ejecuta selección/descarga de estructuras | [README](structure_fetch/README.md) |
| 45 | `gap_target` | Gen diana por brecha | DIAMOND/RBH y filtra el genoma | [README](gap_target/README.md) |
| 51 | `mobile_typing` | Tipado móvil | ejecuta HMMER/Pfam y CRT | [README](mobile_typing/README.md) |
| 71 | `taxonomy_assign` | Asignación taxonómica | ejecuta fastANI/GTDB | [README](taxonomy_assign/README.md) |
| 91 | `target_map` | Mapa de targets | ejecuta candidatos de targets | [README](target_map/README.md) |
| 90 | `targets` | Targets esenciales | prioridad P1/P2/P3 y candidatos | [README](targets/README.md) |
| 100 | `validation` | Validación y benchmarks | acuerdo con RegulonDB/DBTBS | [README](validation/README.md) |
| 63 | `case_template_transfer` | Transferencia de plantillas | casos documentados | [README](case_template_transfer/README.md) |
| 62 | `genome_ir` | Representación intermedia | nodos/aristas/circuitos | [README](genome_ir/README.md) |
| 61 | `operon_regulator_candidates` | Reguladores teóricos por operón | ligandos + TF | [README](operon_regulator_candidates/README.md) |
| 60 | `closure_audit` | Auditoría de cierre | aristas + fuente | [README](closure_audit/README.md) |
| 50 | `dna_interface_mapping` | Mapeo PDB→TF | structural_match | [README](dna_interface_mapping/README.md) |
| 49 | `dna_interface_dictionary` | Diccionario interfaz proteína–ADN | PDB local | [README](dna_interface_dictionary/README.md) |
| 46 | `ptm_evidence` | Fosforilación candidata | computational_prior | [README](ptm_evidence/README.md)
| 45 | `condition_edges` | Aristas condición→TF | curada | [README](condition_edges/README.md)
| 48 | `evidence_vector_consensus` | Soporte vectorial de lazos | neto; no closed | [README](evidence_vector_consensus/README.md)
| 59 | `catalog_protein_classifier` | Clasificador de proteínas del catálogo | modelo + benchmark agrupado | [README](catalog_protein_classifier/README.md) |
| 56 | `gene_symbols` | Símbolos de genes | GFF local | [README](gene_symbols/README.md) |
| 58 | `sigma_pwm_learning` | PWM de novo por especie | no nombra sigma | [README](sigma_pwm_learning/README.md) |
| 57 | `ligand_pathway_match` | Calce ligando–operón | soft_match; no cierra | [README](ligand_pathway_match/README.md) |
| 55 | `dna_binding_proteins` | Proteínas de unión al ADN | clasificación funcional | [README](dna_binding_proteins/README.md) |
| 54 | `dna_loop_abinitio` | Candidatos de loops de ADN | pares; no loops demostrados | [README](dna_loop_abinitio/README.md) |
| 50 | `prodoric_pwms` | PWMs PRODORIC | matriz por especie | [README](prodoric_pwms/README.md) |
| 42 | `effector_regprecise` | Efectores RegPrecise | catálogo curado | [README](effector_regprecise/README.md) |
| 43 | `effector_uniprot` | Efectores UniProt | texto/GO | [README](effector_uniprot/README.md) |
| 47 | `functional_prior` | Prior funcional | rol/efector/signo | [README](functional_prior/README.md) |
| 47 | `holo_ligand_evidence` | Ligando holo | HETATM | [README](holo_ligand_evidence/README.md) |
| 48 | `sign_normalization` | Normalizar signos | target vs efector | [README](sign_normalization/README.md) |
| 49 | `soft_evidence_consensus` | Evidencia suave | score; nunca cierra | [README](soft_evidence_consensus/README.md) |
| 36 | `esmfold_queue` | Cola ESMFold | qué plegar | [README](esmfold_queue/README.md) |
| 37 | `esmfold_results` | Resultados ESMFold | catálogo | [README](esmfold_results/README.md) |
| 39 | `next_analysis` | Siguiente análisis | recomendación | [README](next_analysis/README.md) |
| 47 | `transport_inference` | Transporte inferido | evidencia suave; no revisado | [README](transport_inference/README.md) |
| 48 | `motif_tf_assignment` | Asignación motivo→TF | soft; no regulón documentado | [README](motif_tf_assignment/README.md) |
| 47 | `de_novo_tfbs` | Motivos de novo | TREEMM; no nombre de TF | [README](de_novo_tfbs/README.md) |
| 48 | `regulatory_network` | Red regulatoria canónica | nodos/aristas/procedencia | [README](regulatory_network/README.md) |
| 47 | `substrate_search` | Sustratos candidatos | enruta M16/M13 | [README](substrate_search/README.md) |
| 46 | `tf_ligand_evidence` | Ligando/metal de TF | co-ocurrencia, no unión | [README](tf_ligand_evidence/README.md) |
| 39 | `pocket_catalog` | Catálogo de pockets | indexa P2Rank ya calculado | [README](pocket_catalog/README.md) |
| 46 | `substrate_scan` | Sustratos candidatos | M16; exploratory | [README](substrate_scan/README.md) |
| 38 | `structure_catalog` | Catálogo de estructuras | cache-first | [README](structure_catalog/README.md) |
| 39 | `structure_fetch` | Descargar estructuras | AFDB v6, sin sobrescribir | [README](structure_fetch/README.md) |
| 23 | `metabolic_edges` | Aristas metabólicas | Rhea productos | [README](metabolic_edges/README.md) |
| 81 | `transport_edges` | Aristas de transporte | importe/transporte | [README](transport_edges/README.md) |
| 45 | `effector_structure` | Efectores estructurales | bolsillo/ligando, no unión | [README](effector_structure/README.md) |
| 50 | `metal_regulatory_elements` | Elementos de metal | Fur/Zur/MerR/FNR; no ChIP | [README](metal_regulatory_elements/README.md) |
| 54 | `regulatory_cycles` | Ciclos regulatorios | ciclos genéricos; no CASES | [README](regulatory_cycles/README.md) |

## Componentes sin `module.py`

No todos los componentes funcionales son módulos de la GUI. Los que no lo son
tienen su ficha junto al código o en `docs/`. Los que sí se formalizaron como
módulo (`rrna`, `oric`, `complexes`, `pocket_allostery`, `evidence`) aparecen
en la tabla de arriba y su ficha de código queda como detalle:

| Componente | Qué hace | Ficha |
|---|---|---|
| **alostería** | bolsillos alostéricos, GBA, ANM, Boltz | [scripts/allostery/README.md](../scripts/allostery/README.md) |
| **referencia** | genomas de referencia y paridad de coordenadas | [scripts/reference/README.md](../scripts/reference/README.md) |
| **regulación L2/L3** | construcción de operones/regulón por CLI | [scripts/regulation/README.md](../scripts/regulation/README.md) |

## Contrato de un módulo

Un módulo es una carpeta con `module.py` que exporta `MODULE`:

```text
modules/
  mi_modulo/
    __init__.py
    module.py     # exporta MODULE
    README.md     # esta ficha
```

```python
MODULE = Module(
    id="mi_modulo",
    name="Mi módulo",
    summary="Qué hace, en una frase.",
    order=70,
    options=(Option("activo", "Activar análisis", "bool", True),),
    run_fn=_run,
    selftest_fn=_selftest,
    status_fn=_status,
)
```

Reglas:

1. Nada de Streamlit en `modules/`: la GUI se genera desde el contrato.
2. `selftest()` es rápido, sin descargas; sirve para CI.
3. `status()` dice si falta un binario, un dato o una licencia.
4. Importar un módulo no calcula nada.
5. Un módulo, una carpeta; sin lista central.
6. Toda salida se declara en `outputs`.
7. Cada módulo documenta sus herramientas, bases de datos y licencias.

Detalle del contrato: [`docs/MODULES.md`](../docs/MODULES.md).

## CLI

```bash
python -m modules --list
python -m modules --describe sigma
python -m modules --selftest sigma
```

## Auditoría de pipelines → módulos

Qué pipelines de ~400 especies ya tienen módulo y cuáles siguen como
componente: [`docs/MODULE_AUDIT.md`](../docs/MODULE_AUDIT.md).

## Cobertura actual (importante)

No todos los módulos cubren los 400 genomas:

| Capa | Cobertura |
|---|---|
| Anotación ab initio | 402 genomas |
| Regulación/operones | 449 genomas |
| GO MF/CC, BP, ARN | según anotación/regulación disponible |
| Sigma | 401 genomas |
| Taxonomía | 18 genomas piloto |
| Membrana | 22 genomas piloto |
| Móviles | 23 genomas piloto |
| Estructura/targets | tablas agregadas del proyecto |
| Bolsillos | 12.371 bolsillos / 2.187 estructuras |
| Metales | 423 bolsillos con predicción |
| Alostería | 1.767 bolsillos / 275 estructuras |
| Complejos | ~797 tablas de genoma |

Cada ficha declara su cobertura y sus límites. Si un módulo no tiene datos para
un genoma, debe devolver un error explícito, no un resultado vacío.

## Herramientas para la meta

Lista priorizada de herramientas para metabolismo, cinética, regulación y
estructura: [`docs/TOOLS_FOR_GOAL.md`](../docs/TOOLS_FOR_GOAL.md).

## Qué corre con un FASTA nuevo

No todos los módulos aplican a un FASTA crudo. El pipeline ejecuta `core` y
luego encadena los `derived` con staging y gating de dependencias; `structure` y
`project` se omiten con motivo. Orden y plan:
[`docs/FASTA_PIPELINE.md`](../docs/FASTA_PIPELINE.md) y
`python -m modules --plan-fasta`.

## Benchmarks

Cada módulo declara su benchmark o su ausencia de gold en
[`benchmarks/registry.tsv`](../benchmarks/registry.tsv); el criterio está en
[`benchmarks/README.md`](../benchmarks/README.md).

## Procedencia y fuentes

Cada evidencia debe declarar `source_id` (`SRC:...`) y tipo de fuente (curada,
automática, publicación). Registro: [`provenance/sources.tsv`](../provenance/sources.tsv);
contrato: [`provenance/README.md`](../provenance/README.md).

## Créditos

Todas las herramientas y bases de datos están en
[`CREDITOS.md`](../CREDITOS.md); el detalle legal, en
[`THIRD_PARTY_LICENSES.md`](../THIRD_PARTY_LICENSES.md).
