# Set Sigma v1.0 — documentación de cierre

> **Qué es:** el conjunto de anotación, evaluación e integración de factores
> sigma del proyecto, con gold curado K-12/Subtilis y gold parcial para nuevas
> especies.
>
> **Estado:** cerrado como **generador de hipótesis**; no es un clasificador
> validado. La documentación de la siguiente etapa está en
> [`archivo/sigma/SIGMA_NEXT_STAGE.md`](archivo/sigma/SIGMA_NEXT_STAGE.md).

---

## 1. Qué contiene el set

| Pieza | Ruta | Estado |
|---|---|---|
| Anotación de sigma | `scripts/sigma/10_annotate_sigma.py` | producción |
| Agrupación por ortólogo | `scripts/sigma/20_group_sigma.py` | producción |
| Validación TSS-level | `scripts/sigma/30_validate_sigma.py` | benchmark |
| Red sigma→regulón | `scripts/sigma/40_build_sigma_regulon.py` | producción |
| Evaluación por capas | `scripts/sigma/50_eval_layers.py` | evaluación |
| Combinaciones de features | `scripts/sigma/60_feature_combinations.py` | análisis |
| Localización/fondo | `scripts/sigma/70_local_background.py` | análisis |
| Motivo σ54/σ38 | `scripts/sigma/72_motif_calibration.py` | análisis |
| Multietiqueta | `scripts/sigma/74_multilabel.py` | análisis |
| Módulos funcionales | `scripts/sigma/80_build_modules.py` | construido |
| Candidatos experimentales | `scripts/sigma/82_select_candidates.py` | construido |
| Dossier de validación | `scripts/sigma/83_build_validation_dossier.py` | construido |
| Plan experimental | `scripts/sigma/84_design_experimental_plan.py` | construido |
| Grafo de control | `scripts/sigma/90_build_control_graph.py` | construido |
| Gramática de CASES | `scripts/sigma/91_annotate_cases.py` | construido |
| Escaneo PWM de TF | `scripts/sigma/93_scan_tf_sites.py` | construido |
| Cruce de evidencia | `scripts/sigma/94_cross_evidence.py` | construido |
| Segundo cruce (sitios) | `scripts/sigma/95_site_cases.py` | construido |
| Ensamblaje de lazos | `scripts/sigma/96_assemble_loops.py` | prueba |
| Ensamblaje multi-ruta | `scripts/sigma/97_assemble_pathways.py` | construido |
| Partners de reguladores | `scripts/sigma/98_partner_candidates.py` | construido |
| Ingesta Kaggler | `scripts/sigma/99_ingest_kaggler.py` | construido |
| StructureStore | `scripts/sigma/structure_store.py` | construido |
| Enriquecimiento estructural | `scripts/sigma/100_enrich_structures.py` | construido |
| Cola cuaternaria | `scripts/sigma/101_quaternary_queue.py` | construido |
| P2Rank por lotes | `scripts/sigma/102_p2rank_batch.py` | construido |
| Inputs de complejos | `scripts/sigma/103_prepare_complex_inputs.py` | construido |
| Ingesta ipTM/PAE | `scripts/sigma/104_ingest_complex_scores.py` | construido |
| Controles negativos | `scripts/sigma/106_prepare_negative_controls.py` | construido |
| Módulo GUI | `modules/sigma/module.py` | experimental |
| Vista GUI | `webapp/sigma_view.py` | experimental |
| Pista navegador | `webapp/browser.py` | experimental |

---

## 2. Cobertura de producción

| Métrica | Valor |
|---|---:|
| Genomas | 401 (400 + K-12) |
| Operones | 786.805 |
| Asignaciones sigma→operón | 73.202 (9,3 %) |
| `sospecha_fuerte` | 752 |
| `sospecha_media` | 72.450 |
| `sospecha_baja` | 423.310 |
| `sin_sospecha` | 289.877 |
| Factores sigma contables | 2.135 / 5.993 |
| `sigma_unresolved` | 3.765 |
| Grupos ortólogos | 2.432 (663 contables) |
| Expansiones | 213 |
| Red sigma→regulón | 786.389 aristas |

Salidas:

```text
data/sigma/<genoma>/sigma_factors.tsv
data/sigma/<genoma>/sigma_promoters.tsv
data/sigma/<genoma>/sigma_summary.json
data/sigma/<genoma>/sigma_report.md

data/sigma/sigma_orthologs.tsv
data/sigma/summary_all.tsv
data/sigma/regulon/sigma_regulon_all.tsv
```

---

## 3. Validación con gold

### K-12

| Métrica | Valor |
|---|---:|
| TSS gold | 3.189 |
| Single / multi-sigma | 3.065 / 124 |
| Top-1 | **57,0 %** |
| Top-3 cualquiera | **90,2 %** |
| Top-3 todos | 88,9 % |
| Mayoría trivial (σ70) | 62,6 % |
| Capa 1 (soporte de motivo) | 49,5 % |

Por sigma (top-1):

| Sigma | Precision | Recall | F1 |
|---|---:|---:|---:|
| σ70 | 0,863 | 0,576 | 0,691 |
| σ24 | 0,565 | 0,625 | 0,593 |
| σ32 | 0,569 | 0,596 | 0,582 |
| σ28 | 0,268 | 0,497 | 0,348 |
| σ38 | 0,231 | 0,710 | 0,348 |
| σ54 | 0,169 | 0,333 | 0,224 |

### *B. subtilis*

| Métrica | Valor |
|---|---:|
| TSS gold | 2.226 |
| Top-1 | **44,8 %** |
| Top-3 cualquiera | 85,5 % |
| Mayoría trivial (A→σ70) | 87,6 % |
| Capa 1 | 41,0 % |

**Lectura:** K-12 está **5,6 pp por debajo** de la mayoría trivial. El top-3 es
alto pero dominado por σ70. En Subtilis el problema es transferencia de PWMs de
*E. coli*.

### Multietiqueta K-12

| Métrica | Valor |
|---|---:|
| Multi: `top3_any` | 97,6 % |
| Multi: `top3_all` | 62,9 % |
| Multi: `top6_all` | 100 % |
| TSS multi incompletos con top-3 | 46 |

---

## 4. Decisiones cerradas

| Decisión | Estado |
|---|---|
| No cambiar el núcleo por las reglas de features | cerrado |
| No recortar PWMs al core | cerrado: no mejora |
| No usar umbrales z/p de K-12 en Subtilis | cerrado: no transfieren |
| σ54 `margen + distancia` | opcional, no default |
| σ38 en Subtilis | bloqueado por PWM de *E. coli* (AUC 0,276) |
| Rutas metabólicas como clasificador | no; +0,35 pp |
| Top-3 como revisión | sí; no reemplaza top-1 |
| Gold parcial | no se mezcla con K-12/Subtilis |
| GUI | vista Sigma + pista navegador; aviso de benchmark |

---

## 5. Gold

| Especie | Filas | Estado | Uso |
|---|---:|---|---|
| K-12 | 3.314 | completo | benchmark |
| B. subtilis | 2.226 | completo | benchmark |
| M. tuberculosis | 34 | parcial | no accuracy global |
| S. coelicolor | 29 | parcial | no accuracy global |
| S. aureus | 25 | parcial | no accuracy global |
| P. aeruginosa PAO1 | 18 | exploratorio σE | no accuracy global |
| C. glutamicum | 32 | en curación | no accuracy global |

`50_eval_layers.py --all` usa solo los genomas completos declarados en
`schema.json`; los parciales requieren `--include-partial`.

---

## 6. Documentos del set

| Documento | Para qué |
|---|---|
| [`SIGMA_MODULE.md`](SIGMA_MODULE.md) | Módulo, uso, schema y GUI |
| [`archivo/sigma/SIGMA_AUDIT.md`](archivo/sigma/SIGMA_AUDIT.md) | Auditoría del sistema previo |
| [`archivo/sigma/SIGMA_GROUPS.md`](archivo/sigma/SIGMA_GROUPS.md) | Agrupación por ortólogo |
| [`SIGMA_BENCHMARK.md`](SIGMA_BENCHMARK.md) | Benchmark TSS-level inicial |
| [`archivo/sigma/SIGMA_LAYERED_EVAL.md`](archivo/sigma/SIGMA_LAYERED_EVAL.md) | Evaluación por capas con gold |
| [`archivo/sigma/SIGMA_FEATURE_COMBINATIONS.md`](archivo/sigma/SIGMA_FEATURE_COMBINATIONS.md) | Reglas de features |
| [`archivo/sigma/SIGMA_PATHWAY_PRIOR.md`](archivo/sigma/SIGMA_PATHWAY_PRIOR.md) | Rutas como prior |
| [`archivo/sigma/SIGMA_LOCALIZATION.md`](archivo/sigma/SIGMA_LOCALIZATION.md) | Ventanas y fondos |
| [`archivo/sigma/SIGMA_MOTIF_CALIBRATION.md`](archivo/sigma/SIGMA_MOTIF_CALIBRATION.md) | σ54/σ38 |
| [`SIGMA_MULTILABEL.md`](SIGMA_MULTILABEL.md) | Top-k y multi-sigma |
| [`archivo/sigma/SIGMA_ITERATION2.md`](archivo/sigma/SIGMA_ITERATION2.md) | Resumen de la iteración 2 |
| [`archivo/sigma/SIGMA_MODULES.md`](archivo/sigma/SIGMA_MODULES.md) | Módulos sigma + término |
| [`archivo/sigma/SIGMA_CANDIDATES.md`](archivo/sigma/SIGMA_CANDIDATES.md) | Candidatos para validación |
| [`archivo/sigma/SIGMA_VALIDATION.md`](archivo/sigma/SIGMA_VALIDATION.md) | Dossier de 10 casos |
| [`archivo/sigma/SIGMA_EXPERIMENTAL_PLAN.md`](archivo/sigma/SIGMA_EXPERIMENTAL_PLAN.md) | Promotores, primers y controles |
| [`CONTROL_GRAPH.md`](CONTROL_GRAPH.md) | Grafo σ/TF y motivos |
| [`CONTROL_LOOPS_ASSESSMENT.md`](CONTROL_LOOPS_ASSESSMENT.md) | Estado frente a la meta |
| [`CASE_GRAMMAR.md`](CASE_GRAMMAR.md) | CASES, posición y rutas |
| [`REGULATOR_CHARACTERIZATION.md`](REGULATOR_CHARACTERIZATION.md) | TF, activadores/represores y 3D |
| [`PROJECT_PROGRESS.md`](PROJECT_PROGRESS.md) | Porcentaje y rúbrica |
| [`archivo/sigma/SIGMA_TF_SCAN.md`](archivo/sigma/SIGMA_TF_SCAN.md) | Escaneo de 82 PWM en dianas |
| [`archivo/sigma/SIGMA_CROSS_EVIDENCE.md`](archivo/sigma/SIGMA_CROSS_EVIDENCE.md) | Primer cruce y resultado negativo |
| [`archivo/sigma/SIGMA_SITE_CROSS.md`](archivo/sigma/SIGMA_SITE_CROSS.md) | Segundo cruce con sitios curados |
| [`archivo/sigma/SIGMA_LOOP_ASSEMBLY.md`](archivo/sigma/SIGMA_LOOP_ASSEMBLY.md) | Prueba de ensamblaje por piezas |
| [`archivo/sigma/SIGMA_MULTIPATHWAY_ASSEMBLY.md`](archivo/sigma/SIGMA_MULTIPATHWAY_ASSEMBLY.md) | Generalización a 5 rutas |
| [`archivo/sigma/SIGMA_PARTNER_CANDIDATES.md`](archivo/sigma/SIGMA_PARTNER_CANDIDATES.md) | Anti-sigma y partners |
| [`archivo/sigma/SIGMA_PARTNERS_ALL.md`](archivo/sigma/SIGMA_PARTNERS_ALL.md) | Partners en 441 genomas |
| [`PROTEIN_SITE_LAYER.md`](PROTEIN_SITE_LAYER.md) | Sitios y bolsillos: qué falta |
| [`STRUCTURAL_PIPELINE_STATUS.md`](STRUCTURAL_PIPELINE_STATUS.md) | Kaggler, cobertura y próximos pasos |
| [`KAGGLER_INGEST.md`](KAGGLER_INGEST.md) | Catálogo incremental y tiers |
| [`STRUCTURE_STORE.md`](STRUCTURE_STORE.md) | API reusable y features |
| [`WAITING_KAGGLER_PLAN.md`](WAITING_KAGGLER_PLAN.md) | Qué avanzar mientras Kaggler termina |
| [`QUATERNARY_QUEUE.md`](QUATERNARY_QUEUE.md) | Cola de complejos |
| [`P2RANK_BATCH.md`](P2RANK_BATCH.md) | Pockets por lote |
| [`P2RANK_VISUALS.md`](P2RANK_VISUALS.md) | PyMOL/ChimeraX y límites 3D |
| [`POCKETS_GUI.md`](POCKETS_GUI.md) | Pestaña Pockets en Streamlit |
| [`POCKET_DICTIONARY.md`](POCKET_DICTIONARY.md) | Evidencia por pocket |
| [`TIER_SEMANTICS.md`](TIER_SEMANTICS.md) | A/B/C: confianza, no calidad biológica |
| [`P2RANK_B_C_DRIVER.md`](P2RANK_B_C_DRIVER.md) | Driver B→C |
| [`SIGMA_P2RANK.md`](SIGMA_P2RANK.md) | P2Rank propio de sigma |
| [`SIGMA_POCKET_COVERAGE.md`](SIGMA_POCKET_COVERAGE.md) | Cobertura sigma→pocket |
| [`SIGMA_EVIDENCE.md`](SIGMA_EVIDENCE.md) | pLDDT local y HMMER de sigma |
| [`PROTEIN_EVIDENCE.md`](PROTEIN_EVIDENCE.md) | Features por proteína/sigma |
| [`CONTEXT_EVIDENCE.md`](CONTEXT_EVIDENCE.md) | Operón, vecinos, promotor y partners |
| [`CROSS_EVIDENCE_REPORT.md`](CROSS_EVIDENCE_REPORT.md) | Cruce estructura + contexto |
| [`SIGMA_ANNOTATIONS.md`](SIGMA_ANNOTATIONS.md) | Especie y fuentes por sigma |
| [`SIGMA_COMPLEX_MANIFEST.md`](SIGMA_COMPLEX_MANIFEST.md) | Complejos sigma–ADN/RNAP |
| [`SIGMA_POCKETS_GUI.md`](SIGMA_POCKETS_GUI.md) | Pestaña Sigma pockets |
| [`LOCAL_PLDDT.md`](LOCAL_PLDDT.md) | pLDDT local por pocket |
| [`CPU_SATURATION.md`](CPU_SATURATION.md) | Alerta/diagnóstico de CPU saturada |
| [`LIGAND_POCKET_REVIEW.md`](LIGAND_POCKET_REVIEW.md) | Revisión de 138 pockets con ligando |
| [`UNIPROT_PDB_MAPPING.md`](UNIPROT_PDB_MAPPING.md) | Mapeo UniProt/PDB de los 10 |
| [`SUPER_ANNOTATOR_INTERFACE.md`](SUPER_ANNOTATOR_INTERFACE.md) | Contrato de features para el super anotador |
| [`REGULATOR_STATE_CATALOG.md`](REGULATOR_STATE_CATALOG.md) | Estados/co-reguladores de TFs |
| [`MECHANISTIC_REGULATOR_MODEL.md`](MECHANISTIC_REGULATOR_MODEL.md) | Modelo mecánico de estados/energías |
| [`POCKET_SPECIFICITY_MODEL.md`](POCKET_SPECIFICITY_MODEL.md) | Carga/tamaño/huella de bolsillo |
| [`ELIMINATION_FUNNEL.md`](ELIMINATION_FUNNEL.md) | Embudo de descarte previo |
| [`LITERATURE_FILTER_VALIDATION.md`](LITERATURE_FILTER_VALIDATION.md) | Validación contra publicaciones |
| [`CONTEXTUAL_EVIDENCE.md`](CONTEXTUAL_EVIDENCE.md) | Evidencia contextual múltiple |
| [`POCKET_LOCAL_JOIN.md`](POCKET_LOCAL_JOIN.md) | pLDDT local en diccionario y GUI |
| [`KAGGLER_NEW_BLOCKS.md`](KAGGLER_NEW_BLOCKS.md) | Origen de las 510 nuevas |
| [`COMPLEX_MODELING_INPUTS.md`](COMPLEX_MODELING_INPUTS.md) | FASTA y controles para modelar |
| [`COMPLEX_SCORE_INGEST.md`](COMPLEX_SCORE_INGEST.md) | Parser de ipTM/PAE |
| [`NEGATIVE_CONTROLS.md`](NEGATIVE_CONTROLS.md) | 9 pares negativos |
| [`PATHWAY_STATE_MODEL.md`](PATHWAY_STATE_MODEL.md) | Rutas como máquinas de estado |
| [`PATHWAY_UNCERTAINTY.md`](PATHWAY_UNCERTAINTY.md) | Estados con incertidumbre |
| [`archivo/sigma/SIGMA_CASES.md`](archivo/sigma/SIGMA_CASES.md) | Los 6 mecanismos y su estado |
| [`archivo/sigma/SIGMA_REGULON.md`](archivo/sigma/SIGMA_REGULON.md) | Sigma→operón→TF |
| [`SIGMA_BROWSER.md`](SIGMA_BROWSER.md) | Navegador y vista |
| [`SIGMA_CREDITS.md`](SIGMA_CREDITS.md) | Créditos y licencias |
| [`archivo/sigma/SIGMA_HANDOFF.md`](archivo/sigma/SIGMA_HANDOFF.md) | Integración al pipeline |

---

## 7. Reproducir

```bash
# anotar y agrupar
python scripts/sigma/10_annotate_sigma.py --all --jobs 8
python scripts/sigma/20_group_sigma.py --all --threads 8

# red
python scripts/sigma/40_build_sigma_regulon.py --all --jobs 8

# evaluación
python scripts/sigma/50_eval_layers.py --gold-root data/sigma/gold --all
python scripts/sigma/60_feature_combinations.py --all --min-support 10 --top 8

# análisis de iteración 2
python scripts/sigma/70_local_background.py --all --jobs 8
python scripts/sigma/72_motif_calibration.py --all
python scripts/sigma/74_multilabel.py --all --source promoters --top-k 3 --no-refine
```

Etapas:

```bash
bash run_pipeline.sh sigma
bash run_pipeline.sh sigma_eval
bash run_pipeline.sh sigma_features
bash run_pipeline.sh sigma_multilabel
```

---

## 8. Límites que hay que declarar

1. **No es un clasificador validado.** Top-1 K-12 57,0 % vs mayoría 62,6 %.
2. **Una fila por operón** en producción; 124 TSS multi-sigma en K-12.
3. **σ38 en Subtilis** usa PWM de *E. coli*; AUC 0,276.
4. **σ54** tiene una regla opcional, no validada en gold independiente.
5. **Gold parcial** no se usa para accuracy global.
6. **Sin gold negativo** no se puede declarar falso positivo.
7. **`sospecha_fuerte` no es confirmación experimental.**
8. **Los 6 mecanismos** no están implementados ni etiquetados.

---

## 9. Frase de cierre

**El set Sigma v1.0 deja anotados, agrupados y evaluados los sigma de 401
genomas, con gold K-12/Subtilis y una GUI para explorarlos. La evaluación dice
que sirve para priorizar, no para confirmar; la siguiente etapa debe usar la red
sigma→operón para construir módulos funcionales y candidatos experimentales.**

---

_Última modificación: 2026-11-26._
