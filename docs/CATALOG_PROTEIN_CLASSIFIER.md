# Clasificador de proteínas del catálogo

**Módulo:** `catalog_protein_classifier`
**Fecha de esta versión:** 2026-11-30
**Código:** `modules/catalog_protein_classifier/module.py`
**Tests:** `tests/test_catalog_protein_classifier.py`
**Contrato de salida:** `predictions.tsv` con 14 columnas exactas.

## 1. Problema

El catálogo del proyecto tiene cientos de genomas con anotación heterogénea.
Algunos están bien documentados; otros llegan como borradores con muchos
productos `hypothetical protein`. El objetivo es entrenar un clasificador de
proteínas con las proteínas **ya anotadas del catálogo** y aplicarlo a un
genoma nuevo o mal documentado, reportando el desempeño **por especie** y no
con un split aleatorio de filas.

La pregunta que responde el módulo es acotada:

> Dada la evidencia tabular disponible (producto, flags de dominio TF, sigma,
> anotación funcional opcional), ¿qué clase funcional del catálogo es más
> probable para esta proteína?

No responde si la proteína une ADN in vivo. Por eso todas las filas son
`candidate`/`functional_prior` y el benchmark es `no_gold`.

## 2. Decisiones de diseño

| Decisión | Motivo |
|---|---|
| Etiquetas desde `dna_binding_proteins.classify_protein` | una sola fuente de reglas, ya documentada y testeada; no se duplican `CASES` ni `PRODORIC` |
| `unknown` fuera del entrenamiento | no es un negativo: es ausencia de evidencia; entrenarlo convertiría “no sé” en clase |
| `non_DNA` solo con `functional.tsv` específico | el producto solo no basta; se exige anotación funcional no-ADN y se bloquea cualquier indicio de ADN |
| Split agrupado por genoma | evita fuga entre filas de la misma especie; es el único split honesto para “especie nueva” |
| `HistGradientBoostingClassifier` | rápido en tablas medianas, maneja no linealidades e interacciones, `class_weight="balanced"`, sin necesidad de escalar |
| Features de dominio + sigma + producto | son las señales que el catálogo sí tiene de forma masiva; la secuencia completa no está garantizada por genoma |
| Estructura solo como flag | `pdb_contacts` no tiene mapeo PDB→gen; afirmar contacto sería inventar |
| Benchmark `no_gold` | no hay verdad experimental por proteína; se mide reproducibilidad de etiquetas |

## 3. Entradas y join

```text
data/regulation/<genoma>/genes.tsv
data/tf_candidates/<genoma>/tf_candidates.tsv
data/sigma/<genoma>/sigma_factors.tsv
data/annotations_ab_initio/<genoma>/functional.tsv   (opcional)
data/structures/pdb_contacts                          (solo disponibilidad)
```

`data/catalog/catalog.sqlite` **no se usa**: es el catálogo de pockets, no una
tabla de proteínas.

El join se hace por identificador único:

- TF: `protein_id`, luego `gene`.
- sigma: `gene_id`, `locus_tag`, luego `gene_name`.
- funcional: `protein_id`, `gene_name`, `gene_id` mediante
  `dna_binding_proteins.load_functional` (que también lee `protein_paths.tsv`).

Una coincidencia ambigua no se resuelve por orden de archivo: se descarta y la
proteína queda sin ese flag. Las filas huérfanas de TF/sigma no crean
proteínas nuevas; la unidad de predicción es una fila de `genes.tsv`.

## 4. Etiquetas

### 4.1 Mapeo

```text
TF                                          -> TF
sigma                                       -> sigma
NAP                                         -> NAP
DNA_repair                                  -> DNA_repair
DNA_polymerase                              -> DNA_polymerase
DNA_ligase                                  -> DNA_ligase
ssDNA_binding                               -> ssDNA_binding
recombinase_integrase_transposase           -> recombinase
helicase_topoisomerase_gyrase               -> helicase_topoisomerase
restriction_modification_methyltransferase  -> restriction_modification
nuclease_other_DNA_binding                  -> nuclease_other
unknown + functional.tsv no-ADN específico  -> non_DNA
RNAP_subunit / unknown restante             -> unknown (no se entrena)
```

La decisión de `non_DNA` exige las tres condiciones:

1. `classify_protein` devolvió `unknown`.
2. Hay `functional.tsv` con una descripción específica; se rechazan
   `hypothetical protein`, `uncharacterized protein`, `DUF…`, `UPF…`, etc.
3. La descripción no contiene un lexema de ácido nucleico o de enzima de ADN
   (`DNA`, `helicase`, `polymerase`, `ligase`, `nuclease`, `RecB`, `nucle…`,
   `plasmid`, etc.).

La guardia 3 es deliberadamente conservadora. Ejemplo: `RecBCD enzyme subunit
RecB` puede no ser resuelto por las reglas; en vez de etiquetarlo `non_DNA`
—un falso negativo seguro— queda `unknown` y no entra al entrenamiento.

### 4.2 Distribución y muestreo

En un genoma bien anotado, la mayoría de las proteínas no son de ADN. Si se
entrenara con todas, `non_DNA` dominaría. Para evitarlo:

- Se conservan todas las clases positivas hasta un tope
  `max_per_class_per_genome` (default 200).
- El submuestreo, cuando hace falta, es determinista por SHA-256 de
  `genoma + protein_id + clase`, no por orden de archivo.
- `unknown` se cuenta (`skipped_unknown`) y se descarta.

El benchmark usa el mismo criterio con otro tope (`max_benchmark_per_class`,
default 500) para que el costo sea acotado y el soporte quede reportado.

## 5. Features

### 5.1 Numéricas

| Feature | Cálculo |
|---|---|
| `length_log` | `log1p(longitud en aa)` |
| `length_from_tf` | 1 si la longitud viene de `tf_candidates.length`; 0 si es la aproximación de `genes.tsv` |
| `basic_frac`, `acidic_frac`, `aromatic_frac`, `hydrophobic_frac` | fracciones agregadas de `tf_candidates.tsv` |
| `net_charge` | `basic_frac - acidic_frac` |
| `has_composition` | 1 si las cuatro fracciones existen; 0 si no |
| `has_product`, `product_token_count` | presencia y tamaño del producto tokenizado |
| `has_functional`, `go_term_count` | anotación funcional y GO local (si `use_go`) |
| `has_tf_row`, `hmm_dbd_present`, `diamond_tf`, `tf_family_specific`, `architecture_non_tf_mobile` | flags TF |
| `has_sigma_row`, `sigma_countable` | flags sigma |
| `structure_available` | existe `data/structures/pdb_contacts` (nivel dataset) |
| `is_hypothetical`, `has_gene_name` | calidad de la anotación |

### 5.2 Categóricas one-hot

Vocabulario limitado por campo, ajustado **solo con train** y persistido:

| Campo | Tope |
|---|---|
| `tf_candidate` | 6 |
| `hmm_dbd` | 40 |
| `tf_family` | 16 |
| `architecture` | 8 |
| `sigma_class` | 12 |
| `sigma_type` | 12 |

Cada campo agrega un centinela `<other>` para valores no vistos. El orden es
`(-frecuencia, valor)`, por lo que el vocabulario es determinista.

### 5.3 TF-IDF de producto

- Tokenización `[a-z0-9]{2,}` en minúsculas.
- Stopwords fijas de anotación (`protein`, `subunit`, `putative`,
  `hypothetical`, `domain`, etc.).
- Vocabulario top 96 por `(-document_frequency, token)`, ajustado solo en
  train.
- TF sublineal `1 + log(tf)` por IDF `log((1+N)/(1+df)) + 1`, normalización L2.

No se incluye la etiqueta ni la subclase en el texto del producto: sería fuga
directa.

### 5.4 Límite de composición

El catálogo no garantiza `proteins.faa` por genoma. Por eso no se calculan 20
frecuencias de aminoácidos: se usan las cuatro fracciones agregadas que sí
trae `tf_candidates.tsv`. Si faltan, quedan en 0 con
`has_composition=0`; no se imputa la media del catálogo.

## 6. Modelo

```python
HistGradientBoostingClassifier(
    max_iter=120,
    learning_rate=0.1,
    max_leaf_nodes=31,
    min_samples_leaf=20,
    l2_regularization=0.0,
    class_weight="balanced",
    early_stopping=False,
    random_state=seed,
)
```

`early_stopping=False` evita una validación interna aleatoria por filas. El
modelo se serializa con `joblib` junto con:

- vocabulario categórico,
- tokens e IDF del TF-IDF,
- orden de `feature_names`,
- clases del modelo,
- genomas de train y validación,
- parámetros y regla de etiqueta.

`predict` **no reajusta** el vocabulario ni el TF-IDF: usa el artefacto.

### Probabilidad y confianza

`predict_proba` devuelve la probabilidad de cada clase; se elige el máximo.

| Probabilidad | `confidence` |
|---|---|
| `p >= 0.75` | `high` |
| `0.50 <= p < 0.75` | `medium` |
| `p < 0.50` | `low` |

La probabilidad exacta se escribe en `evidence` (`p=0.8123`). No se reporta
como calibrada; es la salida del modelo.

### Abstención

El modelo no se entrena con `unknown`, pero sí puede emitirlo como abstención.
Si una proteína no tiene composición (no hay `tf_candidates`), ni fila sigma,
ni `functional.tsv`, ni GO, no hay señal tabular suficiente. En ese caso:

```text
protein_class = unknown
confidence    = low
evidence      = ...; p=<máximo del modelo>; top_class=<clase tentativa>;
                abstain=insufficient_features
```

`p` y `top_class` describen la llamada tentativa del modelo, no una
probabilidad de `unknown`. Se prefiere esta abstención a una clase de ADN con
apariencia segura basada solo en la longitud. Si falta composición pero hay
producto específico, sigma o funcional, se permite predecir, con confianza
máxima `medium`.

## 7. Split y benchmark

### 7.1 Split

```python
names = sorted(genomes)
random.Random(seed).shuffle(names)
n_validation = round(len(names) * validation_fraction)
```

Con `validation_fraction=0.25`, `seed=42`, 442 genomas: 110 retenidos y 332
para train. Se garantiza:

- `train ∩ validation = ∅`,
- ambos lados no vacíos,
- mismo split para la misma lista y semilla,
- `summary.json` guarda `overlap=0`.

### 7.2 Métricas

Global:

- `accuracy`,
- `macro_f1` sobre las 12 clases de `TRAIN_CLASSES`,
- `weighted_f1`,
- `balanced_accuracy`,
- `per_class`: `support`, `predicted`, `precision`, `recall`, `f1`,
- `confusion_matrix`: etiquetas y matriz 12×12.

Por especie (`per_genome`):

- `n`,
- `macro_f1` sobre las clases presentes en ese genoma,
- `balanced_accuracy`,
- `support` por clase.

El macro-F1 por genoma no promedia 11 clases con soporte cero: usa las clases
presentes en la verdad o en la predicción de ese genoma. El macro-F1 global sí
usa las 12 clases para que una clase ausente no desaparezca del promedio.

### 7.3 Corrida real

Comando:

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
| Genomas | 442 |
| Split train / validación | 332 / 110 · overlap 0 |
| Filas train / validación | 111.060 / 70.435 |
| Genomas evaluados | 104 (6 sin etiqueta resoluble) |
| `macro_f1` | **0,9785** |
| `balanced_accuracy` | **0,9823** |
| `accuracy` | 0,9927 |
| `weighted_f1` | 0,9927 |
| `status` | `no_gold` |

Per-class (validación):

| Clase | Support | F1 |
|---|---:|---:|
| TF | 10.551 | 0,9992 |
| sigma | 1.568 | 1,0000 |
| NAP | 336 | 0,9539 |
| DNA_repair | 1.798 | 0,9234 |
| DNA_polymerase | 739 | 1,0000 |
| DNA_ligase | 165 | 1,0000 |
| ssDNA_binding | 271 | 1,0000 |
| recombinase | 1.830 | 0,9597 |
| helicase_topoisomerase | 1.111 | 0,9614 |
| restriction_modification | 463 | 0,9891 |
| nuclease_other | 689 | 0,9592 |
| non_DNA | 50.914 | 0,9961 |

El macro-F1 por genoma va de 0,9348 a 0,9977. `DNA_repair` es la clase más
difícil; las clases casi deterministas (`sigma`, polimerasas, ligasa, ssDNA)
confirman que el modelo reproduce reglas, no que descubra biología.

Objetivos retenidos:

| Genoma | Filas | Resultado |
|---|---:|---|
| `crescentus` | 3.797 | sin `tf_candidates` ni `functional.tsv`; 3.797/3.797 `unknown/low` con `abstain=insufficient_features` |
| `GCF_003366055.1_ASM336605v1` | 1.132 | 46 abstenciones; 775 `non_DNA`, 123 `DNA_repair`, 76 `recombinase`, 60 `nuclease_other`, 28 `DNA_ligase`, 6 `helicase_topoisomerase`, 6 `TF`, 4 `restriction_modification`, 4 `DNA_polymerase`, 2 `ssDNA_binding`, 1 `sigma`, 1 `NAP` |

`crescentus` es el caso de abstención: un genoma con 3.738/3.797 productos
`hypothetical protein` y sin tablas laterales no permite una llamada honesta.
El segundo genoma, también retenido (`seen_in_training=no`), sí tiene
composición y anotación funcional parcial.

**Advertencia de lectura:** `dnaA` de
`GCF_003366055.1_ASM336605v1` aparece como `non_DNA` con `p=0.9709`. Es un
error de etiqueta/modelo: la guardia impide que `DnaA` se convierta en
`non_DNA` al etiquetar, pero el modelo todavía puede aprender y predecir ese
patrón. Prueba concreta de que el benchmark mide reproducibilidad, no verdad
biológica.

### 7.4 Por qué `no_gold`

No hay un conjunto gold de unión al ADN por proteína. Las etiquetas de
evaluación se derivan de reglas y las features incluyen las mismas tablas.
Entonces:

- el benchmark mide **reproducibilidad** de las etiquetas del catálogo,
- detecta regresiones y clases que el modelo no distingue,
- **no** demuestra generalización biológica,
- **no** debe citarse como F1 de unión al ADN.

El nombre `partial` aplica además porque:

- los genomas sin `functional.tsv` no aportan `non_DNA`,
- `unknown` queda fuera del denominador,
- el tope por clase/genoma submuestrea las mayoritarias.

## 8. Salidas

```text
out/catalog_protein_classifier/
├── model.joblib
├── metrics.json
├── per_class.tsv
├── summary.json
└── <genoma>/
    └── predictions.tsv
```

### 8.1 `predictions.tsv`

Cabecera exacta y en orden:

```text
genome	protein_id	gene_id	gene_name	contig	start	end	strand	protein_class	protein_subclass	family	confidence	evidence	source
```

- `protein_class`: clase predicha; `unknown` solo como abstención por falta de
  evidencia, nunca como clase entrenada.
- `protein_subclass`: descriptor (`LysR`, `HTH_3`, `sigma70`,
  `DNA_polymerase_I`, `annotated_non_DNA`, `predicted_non_DNA`,
  `unresolved`). Para clases que no son TF/sigma se usa la subclase de la
  regla solo si coincide con la clase predicha; no es una segunda predicción.
- `family`: `tf_family` si existe; `sigma_class` para sigma; vacío si no.
- `confidence`: `high`/`medium`/`low`.
- `evidence`: `model=HistGradientBoostingClassifier; p=…; status=candidate;
  claim_level=functional_prior; label_rule=…; features=…; …;
  seen_in_training=no`.
- `source`: `classifier` en predicción.

### 8.2 `per_class.tsv`

```text
class	support	predicted	precision	recall	f1
```

12 filas, una por clase de entrenamiento, en el orden de `TRAIN_CLASSES`.

### 8.3 `metrics.json`

```json
{
  "status": "no_gold",
  "gold": false,
  "grouped_by_genome": true,
  "overlap": 0,
  "overall": {"accuracy": 0.0, "macro_f1": 0.0, "weighted_f1": 0.0,
               "balanced_accuracy": 0.0, "n": 0},
  "per_class": {"TF": {"support": 0, "predicted": 0, "precision": 0.0,
                        "recall": 0.0, "f1": 0.0}},
  "confusion_matrix": {"labels": ["TF"], "matrix": [[0]]},
  "per_genome": [{"genome": "...", "n": 0, "macro_f1": 0.0,
                   "balanced_accuracy": 0.0, "support": {}}],
  "limits": ["..."]
}
```

### 8.4 `summary.json`

Resumen legible: split, filas, distribución de clases, modelo, benchmark
global, `per_genome`, rutas de salida y límites. `stage` indica si viene de
`train` o `benchmark`.

## 9. API y CLI

### API principal

```python
from modules.catalog_protein_classifier import (
    train_catalog, predict_genome, benchmark_catalog, select_target_genome,
    build_examples, split_genomes, raw_features, vectorize_raw,
)
```

| Función | Devuelve |
|---|---|
| `discover_genomes(data_root)` | lista ordenada de genomas |
| `split_genomes(genomes, validation_fraction=0.25, seed=42)` | `(train, validation)` |
| `build_examples(data_root, genomes, ...)` | `(examples, stats)` |
| `label_row(row)` | fila etiquetada o `None` si `unknown` |
| `raw_features(row)` | dict de features crudas |
| `fit_feature_vocabulary(examples)` | vocabulario |
| `ProductTfidf.fit/transform` | vectorizador persistible |
| `feature_names(vocabulary, tfidf)` | nombres en orden |
| `vectorize_raw(features, vocabulary, tfidf)` | vector `list[float]` |
| `train_model(examples, ...)` | modelo sklearn |
| `train_catalog(...)` | `summary` y escribe 4 artefactos |
| `predictions_for_genome(artifact, data_root, genome)` | `(rows, summary)` |
| `predict_genome(...)` | `summary` y escribe `predictions.tsv` |
| `select_target_genome(data_root, training_genomes)` | genoma retenido mal documentado |
| `evaluate_examples(artifact, examples)` | métricas |
| `benchmark_catalog(...)` | recalcula y reescribe métricas |

### CLI

```bash
python -m modules.catalog_protein_classifier.module --mode train
python -m modules.catalog_protein_classifier.module --mode predict --genome <GENOMA>
python -m modules.catalog_protein_classifier.module --mode benchmark
```

Flags útiles: `--data-root`, `--out-root`, `--validation-fraction`, `--seed`,
`--max-per-class`, `--max-benchmark-per-class`, `--max-iter`,
`--learning-rate`, `--no-functional`, `--use-go`, `--json`.

### GUI

El módulo se descubre solo (`modules/registry.py`) y expone `stage`, `genome`,
`validation_fraction`, `seed`, topes y parámetros del modelo. No requiere la
especie activa (`scope=catalog`).

## 10. Tests

`tests/test_catalog_protein_classifier.py` crea un catálogo sintético de 6
genomas con todas las clases de entrenamiento y dos genes `unknown`. Cubre:

1. **Split por genoma**: determinista, disjunto, ambos lados no vacíos.
2. **Features**: con y sin `tf_candidates`; longitud aproximada; vector
   finito; nombres y orden estables; sin campos de etiqueta.
3. **Predicción**: `predictions.tsv` existe, una fila por gen, subclase y
   familia descriptivas; un genoma sin tablas ni funcional se abstiene.
4. **No fuga**: train ∩ validation = ∅; el token exclusivo de validación
   (`zebrafish`) no está en el vocabulario de train.
5. **`unknown` excluido**: no aparece en ejemplos ni en
   `kept_label_counts`; `non_DNA` requiere anotación funcional específica y
   `DnaA`/`RecBCD` no se convierten en `non_DNA`.
6. **Benchmark**: `status=no_gold`, `overlap=0`, `per_class`, matriz de
   confusión 12×12 y `per_genome`.
7. **Columnas exactas**: cabecera de 14 columnas en el orden obligatorio.

Ejecutar:

```bash
pytest -q tests/test_catalog_protein_classifier.py
python -m modules --selftest catalog_protein_classifier
```

## 11. Límites y validez

1. **No es un gold biológico.** `functional_prior`/`candidate` no equivalen a
   función demostrada.
2. **Fuga por construcción.** Dominio, sigma, producto y funcional son
   features y etiqueta. El benchmark está inflado.
3. **`unknown` no se entrena, pero se puede abstener.** Sin composición, TF,
   sigma, funcional ni GO, la predicción es `unknown/low` con
   `abstain=insufficient_features`. Una probabilidad baja no es una abstención.
4. **`non_DNA` depende de `functional.tsv`.** Genomas sin esa tabla no aportan
   negativos y la clase queda subrepresentada.
5. **Composición agregada.** No hay 20 frecuencias de aminoácidos sin FASTA
   completo.
6. **Estructura no mapeada.** Solo se marca disponibilidad del dataset.
7. **Sesgo de anotación.** Los genomas bien anotados dominan el train; el
   modelo puede reproducir sus sesgos taxonómicos.
8. **Muestreo determinista de mayoritarias.** Cambiar el tope cambia el
   balance y las métricas.
9. **Falsos negativos de etiqueta y de modelo.** `DnaA` y `RecBCD` se bloquean
   como `non_DNA` al etiquetar, pero el modelo todavía puede predecir
   `non_DNA` para proteínas de ADN poco nombradas. En la corrida real, `dnaA`
   de `GCF_003366055.1_ASM336605v1` salió `non_DNA` con `p=0.9709`. Es un
   ejemplo concreto de por qué el benchmark es `no_gold` y de reproducibilidad.
10. **No sustituye validación experimental.** Cualquier uso debe reportar
    `no_gold` y el soporte por especie.

## 12. Reproducibilidad

```bash
# split, entrenamiento y benchmark
python -m modules.catalog_protein_classifier.module \
  --mode train --data-root data --out-root out \
  --validation-fraction 0.25 --seed 42 \
  --max-per-class 200 --max-benchmark-per-class 500 \
  --max-iter 120 --learning-rate 0.1 \
  --max-leaf-nodes 31 --min-samples-leaf 20
```

El split depende solo de la lista ordenada de genomas y `seed`; el
vocabulario y el TF-IDF dependen solo de las filas de train. `model.joblib`
guarda todo lo necesario para que `predict` sea reproducible.

## 13. Créditos

- Reglas de etiqueta: `modules/dna_binding_proteins` del proyecto. Se importa
  `classify_protein` y se documenta el mapeo; no se copian `CASES`,
  `PRODORIC` ni tablas curadas.
- scikit-learn: Pedregosa et al. (2011), `HistGradientBoostingClassifier`.
- joblib para serialización.
- Datos: pipelines del proyecto (`regulation`, `tf_candidates`, `sigma`,
  `annotations_ab_initio`, `structures`).
- Autoría, licencias y créditos generales: `AUTHORS.md`, `CREDITOS.md`,
  `LICENSE-SCOPE.md`. Este documento no modifica esos archivos.

---

_Última modificación: 2026-11-30._
