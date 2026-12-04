# Plegado ESMFold y siguiente paso recomendado

> **Última modificación:** 2026-11-30
> **Módulos:** `esmfold_queue`, `esmfold_results`, `next_analysis`
> **Pruebas:** `tests/test_esmfold_modules.py`

## 1. Nomenclatura

Las proteínas plegadas con ESMFold **no son una categoría aparte**. Son
proteínas del catálogo cuya estructura no existe en una base preexistente
(AFDB o PDB). Lo que las distingue es la **fuente** de la estructura:

```text
source ∈ { afdb, pdb, esmfold }
compute_venue ∈ { kaggle, modal, local }   # dónde se calculó, no de dónde viene
```

Kaggle es el sitio de cómputo, no el origen del dato. Por eso los artefactos se
llaman `esmfold_*`; los ficheros `kaggler_*.tsv` quedan sólo como espejo de
compatibilidad mientras 102/105/126/134 los leen por su nombre antiguo
(`esmfold_results` los reescribe con todas sus columnas originales intactas).

## 2. Los tres módulos

| módulo | scope | pregunta que responde | salida |
|---|---|---|---|
| `esmfold_queue` | catalog | ¿qué proteínas se pliegan y con qué prioridad? | `out/esmfold_queue/queue.tsv` |
| `esmfold_results` | catalog | ¿qué se plegó y cómo queda en el catálogo? | `sigma/structures/esmfold_catalog.tsv` |
| `next_analysis` | catalog | ¿qué hago ahora con cada proteína? | `sigma/structures/analysis_recommendations.tsv` |

### Universo: de dónde salen las proteínas a plegar

| `universe` | fuente | qué captura |
|---|---|---|
| `proteomas` (defecto) | todos los `annotations_ab_initio/*/protein_paths.tsv` | cualquier genoma nuevo entra solo |
| `panel` | `UNCHAR_UNIQUE_3931.tsv` | reproduce las cifras históricas |

Ambos excluyen lo que ya tiene estructura (catálogo ESMFold + `afdb_catalog.tsv`).
Diferencia observada (2026-11-30):

```text
panel     185 dianas → 129 a plegar   (127 genomas, mediana 737 aa)
proteomas 9.111 dianas → 1.916 a plegar (391 genomas, mediana 271 aa)
```

**Límite importante:** las proteínas `C_no_swissprot_hit` (las realmente
desconocidas, sin homólogo) **no tienen accesión UniProt**: 647.588 en 400
genomas, y quedan fuera de un universo indexado por accesión. Plegarlas exige
una clave propia (`genoma|protein_id` + hash de secuencia); está pendiente.

### Generar un lote plegable

```bash
# rango barato (151-300 aa): lo que ya está en set_050/051/052
.venv/bin/python -m modules.esmfold_queue.module --batch set_053 --min-len 301 --max-len 600
# largo
.venv/bin/python -m modules.esmfold_queue.module --batch set_054 --min-len 601 --max-len 1200
```

Filtra por prioridad 1 (sin homólogo), deduplica por `sequence_sha256`, ordena
por longitud y escribe `esmfold_batches/<name>.fa` + manifiesto.

### Reglas de la cola

| condición | needs_fold | prioridad |
|---|---|---|
| homólogo ≥30 % id y ≥70 % cob | `false` (plantilla) | 3 |
| sin homólogo, ≤150 aa | `true` (riesgo de desorden) | 2 |
| sin homólogo, >150 aa | `true` (de novo) | 1 |

### Qué modelo, si es que hay que cambiar de modelo

`next_analysis` escribe dos columnas independientes: `recommendation` (qué
hacer) y `model_advice` (con qué herramienta mirarla).

| situación | `model_advice` | por qué |
|---|---|---|
| homólogo ≥30 % id / ≥70 % cob | `plantilla` | modelar por plantilla; replegar no aporta |
| pLDDT bajo, sin homólogo, >150 aa | `msa_model` | **ESMFold va sin MSA**; AF2-ColabFold/Boltz-2 sí la usan: ahí está la mejora esperada |
| pLDDT bajo, sin homólogo, ≤150 aa | `desorden` | corta y floja: predecir desorden; un modelo con MSA también dará baja confianza |
| pLDDT ≥0,70 | `ninguno` | no hay nada que arreglar con otro modelo |

### Reglas de la recomendación

| situación | recomendación |
|---|---|
| metal `strong`/`confirmed` en tier A/B | `revisar_sitio_metal` |
| sin homólogo, >150 aa, pLDDT <0,70 | `plegar_gpu` |
| sin homólogo, ≤150 aa, pLDDT <0,70 | `predecir_desorden` |
| homólogo ≥30 % id y ≥70 % cob | `modelo_plantilla` |
| pLDDT ≥0,80 sin señales | `sin_accion` |

## 3. Estado observado (2026-11-30)

```text
dianas sin estructura: 185 en 127 genomas
  a plegar de novo:     129   (prioridad 1)
  con plantilla:         56   (prioridad 3)
catálogo ESMFold: 2.554 estructuras · cobertura 3.746/3.931
recomendaciones sobre 2.554 proteínas:
  model_advice: plantilla 1.686 · ninguno 726 · msa_model 76 · desorden 66
  modelo_plantilla      1.499
  revisar_sitio_metal     314
  sin_accion              599
  plegar_gpu               76   (de ellos, candidatos metálicos: 9)
  predecir_desorden        66
```

## 4. Visibilidad en el DAG

Artefactos registrados en `modules/artifacts.py`:
`targets_unchar` (external) → `esmfold_queue` → `esmfold_catalog` /
`esmfold_pending` → `analysis_recommendations`, más `metal_candidates_v3`
(producido por `pocket_pipeline`). `resolve()` devuelve `ready` para los tres
módulos y el DAG no tiene ciclos.

## 5. Límites

- La recomendación propone el siguiente paso; **no** afirma función.
- `plegar_gpu` significa «no hay homólogo y el modelo es flojo», no «esta
  proteína es importante».
- Las proteínas cortas con pLDDT bajo suelen ser desorden intrínseco: plegarlas
  otra vez no las arregla.
