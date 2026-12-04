# Clasificador de proteínas del catálogo (`catalog_protein_classifier`)

> **Última modificación:** 2026-11-30
> **Tipo:** módulo GUI · **Orden:** 29 · **Categoría:** anotación
> **Alcance:** `scope=catalog`, `modes=(catalog, benchmark)`
> **Fuente de verdad del comportamiento:** [`module.py`](module.py).

## Qué hace

Entrena un clasificador supervisado con proteínas **ya existentes en el
catálogo** y lo aplica a un genoma nuevo o mal documentado. No es un predictor
de unión al ADN desde secuencia: es una herramienta de catálogo que aprende a
reproducir las etiquetas funcionales derivadas de las reglas del proyecto y a
transferirlas a una especie con poca anotación.

```text
data/regulation/<genoma>/genes.tsv              ─┐
data/tf_candidates/<genoma>/tf_candidates.tsv   ─┤
data/sigma/<genoma>/sigma_factors.tsv           ─┼─> etiqueta (reglas) ─> features ─> HGB
data/annotations_ab_initio/<genoma>/functional.tsv ─┘                              │
                                                                                    ▼
                                             out/catalog_protein_classifier/<genoma>/predictions.tsv
```

**No descarga datos, no modifica `data/` y no usa red.** Lee tablas existentes
y escribe sus propios artefactos bajo `out/`.

## Entradas

| Ruta | Uso | Obligatoria |
|---|---|---|
| `data/regulation/<genoma>/genes.tsv` | proteínas, producto, contig/start/end/strand | sí |
| `data/tf_candidates/<genoma>/tf_candidates.tsv` | flags DBD/TF, familia, arquitectura, longitud y fracciones | no |
| `data/sigma/<genoma>/sigma_factors.tsv` | filas sigma y su tipo/clase | no |
| `data/annotations_ab_initio/<genoma>/functional.tsv` | anotación funcional; única fuente de `non_DNA` | no |
| `data/structures/pdb_contacts` | solo flag de disponibilidad de dataset | no |
| `data/catalog/catalog.sqlite` | **no se usa**; es catálogo de pockets, no de proteínas | no |

El join con TF/sigma es por identificador único (`protein_id`, `gene`,
`gene_id`, `locus_tag`, `gene_name`). Si la coincidencia es ambigua o no
existe, **no se inventa**: la proteína se clasifica con su texto y el flag
correspondiente queda ausente. Solo se iteran filas de `genes.tsv`; las filas
huérfanas de TF/sigma no crean proteínas nuevas.

## Etiquetas

La etiqueta canónica se deriva de
`modules.dna_binding_proteins.module.classify_protein` (documentado, sin
copiar sus `CASES` ni `PRODORIC`). El mapeo es:

| Resultado de `classify_protein` | Clase del catálogo |
|---|---|
| `TF` | `TF` |
| `sigma` | `sigma` |
| `NAP` | `NAP` |
| `DNA_repair` | `DNA_repair` |
| `DNA_polymerase` | `DNA_polymerase` |
| `DNA_ligase` | `DNA_ligase` |
| `ssDNA_binding` | `ssDNA_binding` |
| `recombinase_integrase_transposase` | `recombinase` |
| `helicase_topoisomerase_gyrase` | `helicase_topoisomerase` |
| `restriction_modification_methyltransferase` | `restriction_modification` |
| `nuclease_other_DNA_binding` | `nuclease_other` |
| `unknown` + `functional.tsv` no-ADN específico | `non_DNA` |
| `RNAP_subunit`, `unknown` sin anotación no-ADN | `unknown` (no se entrena) |

Reglas de `non_DNA`:

1. La regla de `classify_protein` debe devolver `unknown`.
2. Debe existir `functional.tsv` (no basta el producto) con una descripción
   específica, no genérica (`hypothetical`, `uncharacterized`, `DUF…`).
3. La descripción no debe contener indicios de ADN/ARN/plásmido
   (`DNA`, `helicase`, `polymerase`, `RecB`, `nuclease`, `nucle…`, etc.). Si
   los contiene, la fila queda `unknown` y **no se entrena**: es más seguro
   perder un positivo que inventar un negativo.

`unknown` **nunca** entra al entrenamiento. El modelo no aprende `unknown`,
pero puede **abstenerse** y emitirlo en `predictions.tsv` cuando una proteína
no tiene ninguna señal tabular: sin composición (no hay `tf_candidates`), sin
sigma, sin `functional.tsv` y sin GO. En ese caso la fila queda
`protein_class=unknown`, `confidence=low` y
`evidence` incluye `abstain=insufficient_features`. Es preferible a una
llamada de apariencia segura basada solo en la longitud.

## Features

Todas las features se calculan sin mirar la etiqueta y se guardan en el
artefacto del modelo (vocabulario incluido).

| Grupo | Features |
|---|---|
| Longitud | `length_log`; `length_from_tf` (longitud exacta de `tf_candidates` vs. aproximación `(end-start+1)/3-1` de `genes.tsv`) |
| Composición | `basic_frac`, `acidic_frac`, `aromatic_frac`, `hydrophobic_frac`, `net_charge`, `has_composition` |
| `tf_candidates` | `tf_candidate` (one-hot), `hmm_dbd` (top 40), `diamond_tf`, `tf_family` (top 16), `architecture` (top 8), flags de dominio/familia |
| `sigma` | `sigma_class` (top 12), `sigma_type` (top 12), `has_sigma_row`, `sigma_countable` |
| Producto | TF-IDF determinista de palabras del producto, vocabulario top 96 ajustado **solo en train**, sin stopwords de anotación |
| Funcional/GO | `has_functional`, `go_term_count` (solo si `use_go`) |
| Estructura | `structure_available`: disponibilidad de `data/structures/pdb_contacts`; **sin mapeo PDB→gen** |
| Metadatos | `has_product`, `product_token_count`, `is_hypothetical`, `has_gene_name` |

Limitación importante: el catálogo no garantiza FASTA de proteínas completo
por genoma, así que la “composición aminoacídica” son las fracciones agregadas
de `tf_candidates.tsv`, no 20 frecuencias de aminoácidos. Si falta esa tabla,
las fracciones quedan en 0 y `has_composition=0`; no se imputan valores.

## Modelo

- `sklearn.ensemble.HistGradientBoostingClassifier` (`MODEL_KIND`).
- `class_weight="balanced"` para compensar el desbalance fuerte de clases.
- `early_stopping=False`, `random_state=seed`: entrenamiento reproducible y
  sin una validación interna aleatoria que mezcle genomas.
- El vocabulario categórico y el TF-IDF se ajustan **solo** con filas de
  genomas de entrenamiento y se persisten en `model.joblib`.
- Predicción: `predict_proba`; se elige la clase de mayor probabilidad.
  `confidence` se deriva de la probabilidad con umbrales documentados:
  `>= 0.75` → `high`, `>= 0.50` → `medium`, resto → `low`. La probabilidad
  exacta va en `evidence` como `p=0.xxxx`.
- Abstención: si no hay composición, TF, sigma, funcional ni GO, se escribe
  `protein_class=unknown`, `confidence=low` y
  `abstain=insufficient_features`. `p` sigue siendo la probabilidad máxima del
  modelo sobre las clases entrenadas y `top_class` guarda esa clase tentativa;
  no es una probabilidad de `unknown`.
- Sin composición pero con señal de producto/funcional/sigma, la confianza se
  limita como máximo a `medium`.

## Split y benchmark

- **Split agrupado por genoma:** los genomas se ordenan, se barajan con
  `random.Random(seed)` y una fracción queda en validación. Un genoma está en
  train o en validación, nunca en ambos. No hay split aleatorio por filas.
- **Benchmark por especie:** `metrics.json` y `summary.json` incluyen métricas
  globales y una entrada por genoma retenido (`per_genome`), con su `n`,
  `macro_f1`, `balanced_accuracy` y soporte por clase.
- **`status="no_gold"`:** no se usa gold, CASES ni PRODORIC. Se evalúa la
  reproducibilidad de etiquetas derivadas de reglas, no una verdad
  experimental de unión al ADN.
- **Fuga por construcción:** `tf_candidates`, `sigma`, el producto y
  `functional.tsv` son a la vez features y fuente de etiqueta. Por eso el
  benchmark mide consistencia con el catálogo y está inflado; **no** debe
  presentarse como generalización biológica independiente. El split por
  genoma evita la fuga entre especies, que es la fuga que sí se puede
  controlar aquí.
- Las clases ausentes en validación tienen `support=0` y F1=0 en
  `per_class.tsv`; el macro-F1 global se calcula sobre las 12 clases del
  contrato para que la ausencia de una clase no desaparezca del promedio.
- El macro-F1 por genoma se calcula sobre las clases presentes en ese genoma
  (verdad o predicción) para no penalizar 11 clases imposibles en una especie
  con pocos positivos.

## Salidas

```text
out/catalog_protein_classifier/model.joblib
out/catalog_protein_classifier/metrics.json
out/catalog_protein_classifier/per_class.tsv
out/catalog_protein_classifier/summary.json
out/catalog_protein_classifier/<genoma>/predictions.tsv
```

### `predictions.tsv`: contrato exacto

Cabecera exacta, en este orden:

```text
genome	protein_id	gene_id	gene_name	contig	start	end	strand	protein_class	protein_subclass	family	confidence	evidence	source
```

| Columna | Significado |
|---|---|
| `genome` | genoma objetivo |
| `protein_id` | identificador de proteína (`genes.tsv` o `tf_candidates`), sin inventar |
| `gene_id` | identificador de gen de `genes.tsv` |
| `gene_name` | símbolo si existe |
| `contig`, `start`, `end`, `strand` | coordenadas de `genes.tsv` |
| `protein_class` | clase predicha (`TF`, `sigma`, …, `non_DNA`) o `unknown` como abstención por falta de evidencia |
| `protein_subclass` | subclase descriptiva: familia TF, `hmm_dbd`, `sigma_type`, la subclase de la regla si coincide con la clase predicha (p. ej. `DNA_polymerase_I`), `annotated_non_DNA`/`predicted_non_DNA` o `unresolved` |
| `family` | `tf_family` si existe; `sigma_class` para sigma; vacío si no hay |
| `confidence` | `high`/`medium`/`low` por umbral de probabilidad |
| `evidence` | `model=…; p=…; status=candidate; claim_level=functional_prior; …`; incluye canales, estructura y `seen_in_training` |
| `source` | `classifier` para predicciones; `catalog_label`, `tf_candidates`, `sigma_factors` o `functional.tsv` para etiquetas de entrenamiento |

`protein_subclass` no es una segunda predicción jerárquica: es un descriptor
de las tablas de entrada cuando existe. El modelo predice solo
`protein_class`.

### `per_class.tsv`

```text
class	support	predicted	precision	recall	f1
```

Una fila por clase del contrato (12 clases de entrenamiento, sin `unknown`),
en el orden de `TRAIN_CLASSES`.

### `metrics.json`

Incluye `status="no_gold"`, `gold=false`, `grouped_by_genome=true`,
`overlap=0`, `overall` (`accuracy`, `macro_f1`, `weighted_f1`,
`balanced_accuracy`, `n`), `per_class`, `confusion_matrix` (etiquetas + matriz)
y `per_genome` (benchmark por especie).

## API

| Función | Uso |
|---|---|
| `discover_genomes(data_root)` | genomas con `genes.tsv`, ordenados |
| `split_genomes(genomes, validation_fraction, seed)` | split determinista por genoma |
| `build_examples(data_root, genomes, ...)` | etiqueta, excluye `unknown` y devuelve ejemplos con features |
| `label_row(row)` | etiqueta una fila con `classify_protein` (+ `non_DNA` conservador) |
| `raw_features(row)` | features crudas, sin etiqueta |
| `fit_feature_vocabulary(examples)` | vocabulario categórico top-N de train |
| `ProductTfidf.fit/transform` | TF-IDF determinista de producto |
| `feature_names(vocabulary, tfidf)` | nombres y orden de la matriz |
| `vectorize_raw(features, vocabulary, tfidf)` | vector numérico |
| `train_model(examples, ...)` | entrena el HGB |
| `train_catalog(data_root, out_root, ...)` | entrena, evalúa y escribe artefactos |
| `predictions_for_genome(artifact, data_root, genome, ...)` | filas de predicción |
| `predict_genome(data_root, out_root, genome, ...)` | aplica y escribe `predictions.tsv` |
| `select_target_genome(data_root, training_genomes)` | elige un genoma retenido mal documentado |
| `evaluate_examples(artifact, examples)` | macro-F1, balanced accuracy, per-class y confusión |
| `benchmark_catalog(data_root, out_root, ...)` | recalcula el benchmark sobre genomas retenidos |

## CLI

```bash
# Entrenar + benchmark (442 genomas; tarda minutos)
python -m modules.catalog_protein_classifier.module \
  --mode train --data-root data --out-root out

# Aplicar a un genoma retenido concreto
python -m modules.catalog_protein_classifier.module \
  --mode predict --genome GCF_000006685.1_ASM668v1 \
  --data-root data --out-root out

# Recalcular el benchmark del modelo ya entrenado
python -m modules.catalog_protein_classifier.module \
  --mode benchmark --data-root data --out-root out
```

Sin `--genome`, `predict` elige un genoma retenido priorizando los que no
tienen `functional.tsv` (los menos anotados). Si además carecen de
`tf_candidates.tsv`, el módulo se abstiene y lo declara en `evidence` en vez
de inventar una clase.

## Opciones principales

| Opción | Default | Qué controla |
|---|---|---|
| `stage` | `train` | `train`, `predict` o `benchmark` desde la GUI |
| `genome` | vacío | genoma objetivo de `predict`; vacío = automático |
| `validation_fraction` | `0.25` | fracción de **genomas** retenidos |
| `seed` | `42` | split y `random_state` |
| `max_per_class_per_genome` | `200` | tope determinista de train por clase/genoma |
| `max_benchmark_per_class` | `500` | tope de validación por clase/genoma |
| `max_iter`, `learning_rate`, `max_leaf_nodes`, `min_samples_leaf` | `120`, `0.1`, `31`, `20` | capacidad del HGB |
| `use_functional` | `true` | lee `functional.tsv`; también habilita `non_DNA` |
| `use_go` | `false` | lee GO local si existe (offline) |

## Herramientas y bases de datos

| Herramienta | Para qué |
|---|---|
| [`module.py`](module.py) | implementación, API y CLI (`train`/`predict`/`benchmark`) |
| `python -m modules --selftest catalog_protein_classifier` | autotest rápido sin datos reales |
| `python -m modules --describe catalog_protein_classifier` | contrato y opciones para la GUI |
| `tests/test_catalog_protein_classifier.py` | catálogo sintético: split, features, predicción, no fuga, `unknown`, benchmark y columnas exactas |
| `docs/CATALOG_PROTEIN_CLASSIFIER.md` | documentación larga y límites |

## Corrida real (2026-11-30)

Comando de la corrida reportada:

```bash
python -m modules.catalog_protein_classifier.module \
  --mode train --data-root data --out-root out \
  --validation-fraction 0.25 --seed 42 \
  --max-per-class 200 --max-benchmark-per-class 500 \
  --max-iter 120 --learning-rate 0.1 \
  --max-leaf-nodes 31 --min-samples-leaf 20
```

| Dato | Valor |
|---|---|
| Genomas del catálogo | 442 |
| Split train / validación | 332 / 110 · solapamiento 0 |
| Filas train / validación | 111.060 / 70.435 |
| Genomas evaluados | 104 (6 retenidos sin etiqueta resoluble) |
| Macro-F1 | **0,9785** |
| Balanced accuracy | **0,9823** |
| Accuracy | 0,9927 |
| Weighted-F1 | 0,9927 |
| Estado | `no_gold` |

Per-class (validación):

| Clase | Support | F1 |
|---|---:|---:|
| TF | 10.551 | 0,9992 |
| sigma | 1.568 | 1,0000 |
| NAP | 336 | 0,9539 |
| DNA_repair | 1.798 | **0,9234** |
| DNA_polymerase | 739 | 1,0000 |
| DNA_ligase | 165 | 1,0000 |
| ssDNA_binding | 271 | 1,0000 |
| recombinase | 1.830 | 0,9597 |
| helicase_topoisomerase | 1.111 | 0,9614 |
| restriction_modification | 463 | 0,9891 |
| nuclease_other | 689 | 0,9592 |
| non_DNA | 50.914 | 0,9961 |

El macro-F1 por genoma va de 0,9348 a 0,9977. La clase más difícil es
`DNA_repair`; `sigma`, polimerasa, ligasa y ssDNA son casi deterministas con
las reglas actuales.

Dos genomas retenidos, ambos con `seen_in_training=no`:

| Genoma | Filas | Resultado |
|---|---:|---|
| `crescentus` | 3.797 | sin `tf_candidates` ni `functional.tsv`: **3.797/3.797** filas `unknown/low` con `abstain=insufficient_features` |
| `GCF_003366055.1_ASM336605v1` | 1.132 | 46 abstenciones; el resto se reparte en `non_DNA` (775), `DNA_repair` (123), `recombinase` (76), `nuclease_other` (60), `DNA_ligase` (28), `helicase_topoisomerase` (6), `TF` (6), `restriction_modification` (4), `DNA_polymerase` (4), `ssDNA_binding` (2), `sigma` (1), `NAP` (1) |

La corrida con `crescentus` demuestra el comportamiento esperado en un genoma
sin evidencia: abstenerse, no inventar. La segunda corrida demuestra la
transferencia a una especie retenida con tablas laterales. **No** interpretar
estas cifras como F1 de unión al ADN; ver la sección de benchmark parcial.

**No es generalización biológica.** Las features `tf_candidates`/`sigma` son
las mismas tablas que generan las etiquetas; el número mide consistencia con
las reglas del catálogo. Para un benchmark biológico honesto hay que excluir
esas features o usar etiquetas curadas independientes.

## Benchmark partial/no_gold

El benchmark de este módulo es **parcial y `no_gold`**:

- No hay verdad experimental de unión al ADN por proteína en el catálogo.
- Las etiquetas de evaluación se generan con las mismas reglas y tablas que
  alimentan las features. Las métricas miden **reproducibilidad del catálogo**
  y sirven para detectar regresiones, no para afirmar descubrimientos.
- El split por genoma evita que una misma especie aporte a train y validación,
  pero no convierte el problema en un benchmark externo.
- Los genomas mal documentados tienen muchos `unknown`; esos genes no se
  evalúan ni se entrenan. El denominador del benchmark son las proteínas con
  etiqueta resoluble, no todas las proteínas del genoma.
- `non_DNA` está subrepresentado en genomas sin `functional.tsv`; la
  comparación entre especies debe leerse junto al soporte por genoma.

## Créditos

- Reglas de clasificación: módulo
  [`modules/dna_binding_proteins`](../dna_binding_proteins/module.py) del
  proyecto; este módulo lo importa y lo cita como generador de etiquetas, sin
  copiar `CASES`, `PRODORIC` ni sus tablas curadas.
- Aprendizaje: scikit-learn (`HistGradientBoostingClassifier`) y joblib.
- Datos: tablas ya generadas por los pipelines del proyecto
  (`regulation`, `tf_candidates`, `sigma`, `annotations_ab_initio`,
  `structures`). Este módulo no descarga ni reanota.
- Autoría y licencias del proyecto: ver `AUTHORS.md`, `CREDITOS.md` y
  `LICENSE-SCOPE.md`. Este README no modifica esos archivos.

## Límites

1. `status=candidate`/`claim_level=functional_prior`: no hay función
   demostrada ni unión in vivo.
2. El modelo no entrena `unknown`; puede emitirlo solo como abstención
   (`abstain=insufficient_features`) cuando faltan todas las señales tabulares.
   Una probabilidad baja no es una abstención.
3. `non_DNA` solo existe con `functional.tsv`; sin esa tabla, una proteína no
   ADN queda `unknown` y no se entrena.
4. El TF-IDF y los flags de dominio son también fuente de etiqueta: el
   benchmark está inflado por construcción.
5. La composición aminoacídica es agregada, no las 20 frecuencias.
6. La estructura es solo un flag de disponibilidad del dataset; no se mapea
   PDB→gen ni se afirma contacto.
7. No se usan gold, CASES, PRODORIC ni red.
8. Las reglas de etiqueta tienen falsos negativos conocidos. `DnaA` y
   `RecBCD` se bloquean como `non_DNA` en la etiqueta por la guardia de ADN,
   pero el modelo todavía puede predecir `non_DNA` para proteínas de ADN poco
   nombradas. El benchmark mide reproducibilidad, no corrige esos errores.

<!-- auto:contract:start -->

## Contrato del módulo (generado)

> Generado por `tools/modules/docgen.py` a partir de `module.py`, `modules/artifacts.py`, `provenance/sources.tsv` y `benchmarks/registry.tsv`.
> No editar a mano: edita el contrato y ejecuta `python3 tools/modules/docgen.py --write`.

| Campo | Valor |
|---|---|
| `id` | `catalog_protein_classifier` |
| `name` | Clasificador de proteínas del catálogo |
| `version` | `1.0.0` |
| `scope` | `catalog` — solo catálogo precalculado; no usa especie activa. |
| `modes` | `catalog` (Catálogo) · `benchmark` (Benchmark) |
| `input_kind` | `None` — sin entrada de archivo: lee catálogo/proyecto o recibe `None`. |
| `deliverable` | `catalog_protein_class_labels` |
| `experimental` | no |
| `gpu` | no |

### Entradas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `genes` | `data/regulation/{genome}/genes.tsv` | Genes normalizados con coordenadas, hebra y producto. |
| `tf_candidates` | `data/tf_candidates/{genome}/tf_candidates.tsv` | Candidatos de factor de transcripción. |
| `functional_annotation` | `data/annotations_ab_initio/{genome}/functional.tsv` | Función por gen (DIAMOND/Swiss-Prot) de la anotación. |

### Salidas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `catalog_protein_class_labels` | `out/<módulo>/<genoma>/ (id lógico)` | artefacto lógico sin `ArtifactSpec`; deuda declarada en `modules/artifacts.py`. |

- **Principal** (`deliverable`): `catalog_protein_class_labels`.
- **Carpeta de ejecución**: `out/catalog_protein_classifier/<genoma>/` (o `out/catalog_protein_classifier/` si la salida no es por genoma).
- **Manifiesto**: cada ejecución deja `run_manifest.json` con el contrato, las opciones, las entradas, las salidas, las métricas y los créditos (ver `modules/store.py`).
- **Deuda de registro**: `catalog_protein_class_labels` son ids lógicos fuera de `data_root`; ver `docs/MODULE_CONTRACT.md`.

### Créditos

- **DIAMOND** (`SRC:diamond`) — features de entrada del clasificador (decorador `@credit`) · [https://github.com/bbuchfink/diamond](https://github.com/bbuchfink/diamond)
- **Gene Ontology** (`SRC:go`) — features de entrada del clasificador (decorador `@credit`) · [https://geneontology.org/](https://geneontology.org/)
- **HMMER** (`SRC:hmmer`) — features de entrada del clasificador (decorador `@credit`) · [http://hmmer.org/](http://hmmer.org/)
- **Pfam / InterPro** (`SRC:pfam`) — features de entrada del clasificador (decorador `@credit`) · [https://www.ebi.ac.uk/interpro/](https://www.ebi.ac.uk/interpro/)
- **UniProt / Swiss-Prot** (`SRC:uniprot`) — features de entrada del clasificador (decorador `@credit`) · [https://www.uniprot.org/](https://www.uniprot.org/)

### Benchmark

| Estado | Dataset | Métrica | Valor | Fuente |
|---|---|---|---|---|
| partial | catálogo 442 genomas | clasificador proteínas | macro-F1 0.9957; consistencia con etiquetas, no generalización | `docs/CATALOG_PROTEIN_CLASSIFIER.md` |

### GUI

- Autodescubierto en la página **Módulos** (`modules/registry.py`); no hay registro central que editar.
- **12 opciones**: `stage`, `genome`, `validation_fraction`, `seed`, `max_per_class_per_genome`, `max_benchmark_per_class`, `max_iter`, `learning_rate`, `max_leaf_nodes`, `min_samples_leaf`, `use_functional`, `use_go`.
- Botón de ejecución: «Entrenar / predecir / evaluar»; `input_kind=None`.

### Enlaces

- [`module.py`](module.py) — contrato y ejecución.
- [`docs/MODULE_CONTRACT.md`](../../docs/MODULE_CONTRACT.md) — plantilla y ciclo de vida de un módulo.
- [`docs/MODULE_REGISTRY.md`](../../docs/MODULE_REGISTRY.md) — registro generado (contrato + DAG).
- [`docs/CREDITS_MODULES.md`](../../docs/CREDITS_MODULES.md) — créditos por módulo y cobertura.
- [`provenance/sources.tsv`](../../provenance/sources.tsv) — registro de fuentes.

<!-- auto:contract:end -->
