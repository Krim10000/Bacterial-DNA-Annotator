# PredicTF en Python 3

> **Última modificación:** 2026-11-27

Port de inferencia de **PredicTF/DeepARG-LS** a Python 3 con NumPy y DIAMOND
2.1.11. No requiere Theano, Lasagne, nolearn ni la pila Python 2.7 original.

- Runner: `scripts/regulatory/18_run_predicTF_py3.py`
- Evaluador de benchmarks: `scripts/regulatory/18_benchmark_predicTF.py`
- Tests: `tests/test_predicTF_py3.py`

## 1. Qué se reimplementó

El modelo `data/Modelo_TF/model_LS.pkl` es un `OrderedDict` con pesos NumPy:

| capa | forma | activación |
|---|---:|---|
| `dense1` | 11952 × 2000 | ReLU |
| `dense3` | 2000 × 1000 | ReLU |
| `dense5` | 1000 × 500 | ReLU |
| `dense7` | 500 × 100 | ReLU |
| `dense8` | 100 × 755 | softmax |

Los `dropout` no tienen pesos y están inactivos en inferencia. La arquitectura
se confirmó contra `deeparg/predict/bin/model.py` del paquete legacy de DeepARG:
`DenseLayer` usa ReLU por defecto en Lasagne y la última capa declara
`nonlinearities.softmax`. El forward pass del runner es:

```python
h = X
for capa in ("dense1", "dense3", "dense5", "dense7"):
    h = relu(h @ W + b)
p = softmax(h @ W8 + b8)      # softmax estable (resta del máximo)
```

El resto del preprocesamiento reproduce `deepARG --align --genes`:

1. **DIAMOND blastp** de las proteínas contra BacTFDB (`features.fasta`).
2. **Filtros por alineamiento**: identidad ≥ 30 %, e-value ≤ 1e-10 y cobertura
   ≥ 80 % de la longitud de la feature de referencia (`features.gene.length`).
   Son los valores de `--genes` en PredicTF.
3. **Bitscore máximo por feature** para cada query. Se usa
   `--max-hsps 1 --max-target-seqs 1000`, igual que la predicción original.
4. **Matriz query × feature** con 11952 columnas en el orden exacto de
   `metadata_LS.pkl["features"]`. Ese orden es el de `DictVectorizer`
   (lexicográfico) y está verificado como ordenado.
5. **MinMaxScaler por lote**, ajustado sobre las queries del lote. El original
   usaba chunks de 10000; el runner usa `--batch-size 10000` por defecto.
6. **Forward pass** y una fila por proteína de entrada.

### Features y base DIAMOND

- `metadata_LS.pkl` contiene 11952 features y 755 clases.
- `features.fasta` local contiene 11960 secuencias: es un superconjunto. Las 8
  secuencias extra no tienen columna en el modelo y se ignoran.
- Los identificadores de features son el **primer token** del header (lo que
  usa DIAMOND y `SeqRecord.id` de Biopython). Por eso aparecen truncados en
  `metadata` y en `features.gene.length`, p. ej.
  `A0A075TMP0|FEATURES|UniProt|zinc-containing`.
- La `features.dmnd` original es formato 0 de DIAMOND 0.9.x (build 58) y no se
  puede leer con DIAMOND 2.1.11. El runner construye/reutiliza
  `.scratch/external/predicTF_db/features.dmnd` con `diamond makedb` y guarda
  un sidecar `features.meta.json` con SHA-256 del FASTA y versión de DIAMOND.
  Si cambia cualquiera de los dos, reconstruye. También se puede forzar con
  `--force-db`.

## 2. Definición de `tf` (importante)

**`tf=true` significa: la clase top-1 del softmax tiene probabilidad
≥ `--min-prob` (0.8 por defecto).** Es exactamente la condición con la que el
PredicTF original escribe una predicción en `*.TF` (el original además podía
escribir la top-2 cuando la top-1 estaba entre 0.8 y 0.9; aquí se expone en
`top2_class`/`top2_score`).

**No es un clasificador binario TF/no-TF.** El modelo se entrenó únicamente con
secuencias de BacTFDB y tiene 755 clases de familia; no existe una clase
`no-TF` ni un score de "es TF". La columna `tf_class` es la familia top-1 de
BacTFDB y `score`/`class_score` son su probabilidad softmax. Por tanto:

- `tf=true` = "asignación de familia con confianza ≥ 0.8";
- `tf=false` con `tf_class` distinto de `unclassified` = "el modelo asignó una
  familia, pero con baja confianza";
- `tf=false` con `tf_class=unclassified` = "ningún alineamiento pasó los
  filtros"; no se ejecutó la red para esa proteína.

La etiqueta de familia de BacTFDB no equivale a "TF con dominio DBD": el campo
`class` de la base incluye familias que no son factores de transcripción
clásicos (p. ej. `peptidase`, `ABC`, `MurCDEF`, `class-I`). Esas clases pueden
recibir probabilidades altas y producir falsos positivos. Ver límites.

## 3. Comando

```bash
.venv/bin/python scripts/regulatory/18_run_predicTF_py3.py \
  --genome ecoli_k12 \
  --fasta data/regulation/ecoli_k12/proteins.faa \
  --threads 8
```

Salida por defecto (subcarpeta para no pisar DeepTFactor):

```text
data/tf_external/predicTF/<genome>.tsv
```

Opciones principales:

| opción | por defecto | uso |
|---|---|---|
| `--model-dir` | `data/Modelo_TF` | `model_LS.pkl` + `metadata_LS.pkl` |
| `--features-fasta` | BacTFDB `features.fasta` | referencia |
| `--gene-lengths` | junto a `features.fasta` | `features.gene.length` |
| `--db-dir` | `.scratch/external/predicTF_db` | base DIAMOND |
| `--out` | `data/tf_external/predicTF/<genome>.tsv` | TSV |
| `--min-prob` | `0.8` | umbral de `tf=true` |
| `--batch-size` | `10000` | lote del MinMaxScaler |
| `--keep-alignments` | — | guardar el `.m8` de DIAMOND |
| `--force-db` | — | reconstruir la base DIAMOND |

El runner no descarga nada: solo lee archivos locales y ejecuta `diamond`.

## 4. Formato de salida

Una fila por proteína del FASTA, incluidas las que no tienen hit:

```text
protein_id  tf  score  source  tf_class  class_score
top2_class  top2_score  n_features_hit  best_hit
best_pident  best_bitscore  best_evalue
```

| columna | contenido |
|---|---|
| `protein_id` | primer token del header de la proteína |
| `tf` | `true`/`false`, regla de la sección 2 |
| `score` | probabilidad softmax de la clase top-1 |
| `source` | siempre `PredicTF` |
| `tf_class` | familia top-1, o `unclassified` si no hubo hit |
| `class_score` | igual a `score` (probabilidad de esa familia) |
| `top2_class`, `top2_score` | segunda clase y su probabilidad |
| `n_features_hit` | features con alineamiento que pasó filtros |
| `best_hit`, `best_pident`, `best_bitscore`, `best_evalue` | mejor alineamiento |

Las columnas mínimas que consume `modules.tf_candidates` (`protein_id`, `tf`,
`score`, `source`) están presentes. El lector actual de `tf_candidates` busca
`data/tf_external/<genome>.tsv`; esta salida va a la subcarpeta
`data/tf_external/predicTF/` para convivir con DeepTFactor. La integración del
lector queda a cargo del agente raíz; **no se modificó**
`modules/tf_candidates/module.py`.

## 5. Verificación con benchmarks

Sets usados (los tres ya existían):

- K-12: `data/benchmark/tf_detection/k12_sets.tsv` + `sets.faa`
- *B. subtilis*: `data/benchmark/tf_detection/bsu/sets.tsv` + `sets.faa`
- *P. aeruginosa*: `data/benchmark/tf_detection/pae/sets.tsv` + `sets.faa`

Comandos reproducibles:

```bash
.venv/bin/python scripts/regulatory/18_run_predicTF_py3.py \
  --genome benchmark_k12 --fasta data/benchmark/tf_detection/sets.faa \
  --out .scratch/external/predicTF_db/bench/k12.tsv --threads 8
.venv/bin/python scripts/regulatory/18_benchmark_predicTF.py \
  --sets-tsv data/benchmark/tf_detection/k12_sets.tsv \
  --pred .scratch/external/predicTF_db/bench/k12.tsv \
  --fasta data/benchmark/tf_detection/sets.faa

# Análogamente para bsu/sets.tsv + bsu/sets.faa y pae/sets.tsv + pae/sets.faa.
```

La métrica principal deduplica por `protein_id`: el set K-12 tiene 576 filas
pero 557 proteínas únicas (19 proteínas aparecen a la vez como `negative` y
`hard_negative`). Se reporta también la métrica por fila para comparar con los
scripts antiguos.

### Resultado con el lote del set

Umbral original `--min-prob 0.8`:

| genoma | n únicas | TP | FN | FP | TN | precision | recall | F1 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| K-12 | 557 | 126 | 102 | 83 | 246 | 0.6029 | 0.5526 | **0.5767** |
| *B. subtilis* | 140 | 33 | 27 | 24 | 56 | 0.5789 | 0.5500 | **0.5641** |
| *P. aeruginosa* | 120 | 36 | 4 | 18 | 62 | 0.6667 | 0.9000 | **0.7660** |

K-12 por fila (576 filas): TP 126, FN 102, FP 90, TN 258,
precision 0.5833, recall 0.5526, F1 0.5676.

Para poner el F1 en contexto, un clasificador trivial que llame TF a todo el
set tendría F1 = 2·prevalencia/(1+prevalencia):

| genoma | F1 "todo positivo" | F1 PredicTF @0.8 |
|---|---:|---:|
| K-12 | 0.581 | 0.577 |
| *B. subtilis* | 0.600 | 0.564 |
| *P. aeruginosa* | 0.500 | 0.766 |

Es decir, en K-12 y *B. subtilis* PredicTF **no supera** el baseline trivial en
F1; en *P. aeruginosa* sí, porque su recall es alto. La precisión es el punto
débil: el modelo asigna familias no-TF con confianza.

### Sensibilidad al umbral (no es validación independiente)

| genoma | F1 @0.3 | F1 @0.5 | F1 @0.8 |
|---|---:|---:|---:|
| K-12 | 0.606 | 0.604 | 0.577 |
| *B. subtilis* | 0.595 | 0.595 | 0.564 |
| *P. aeruginosa* | 0.804 | 0.779 | 0.766 |

Bajar el umbral mejora levemente K-12/*B. subtilis* y algo más
*P. aeruginosa*, pero elegir 0.3 mirando el benchmark sería una calibración
circular. El valor original 0.8 se mantiene como principal.

### Contexto de proteoma completo

La normalización depende del lote. Para comprobar el efecto, también se
ejecutó sobre el proteoma completo de cada genoma y se evaluaron solo los IDs
del set:

| genoma | TP | FN | FP | TN | precision | recall | F1 |
|---|---:|---:|---:|---:|---:|---:|---:|
| K-12 (4300 proteínas) | 126 | 102 | 81 | 248 | 0.6087 | 0.5526 | 0.5793 |
| *B. subtilis* (4329) | 33 | 27 | 23 | 57 | 0.5893 | 0.5500 | 0.5690 |
| *P. aeruginosa* (5572) | 35 | 5 | 16 | 64 | 0.6863 | 0.8750 | 0.7692 |

Las diferencias son pequeñas en F1, pero las probabilidades individuales pueden
cambiar. Ejemplo: el vector cero de una sola query produce `class-II` 0.403
para `NP_414561.1`, no `LysR`. **No ejecutar proteína por proteína**: usar el
proteoma o el set completo como lote.

### Fidelidad contra el ejemplo original

`Examples/predictf_output.txt` de PredicTF contiene 35 predicciones de E. coli.
En el proteoma completo, 34 IDs mapean a proteínas del FASTA; la clase top-1
coincide en **33/34**. La mayoría de las probabilidades son casi idénticas
(p. ej. LysR/GntR/OmpR). Hay dos discrepancias conocidas:

- `NP_418467.1` (LexA): original 0.933, port 0.696 (cruza el umbral 0.8);
- `NP_416697.1` (NarL): original `NarL/FixJ`, port `Rho`.

La causa más probable es el cambio de DIAMOND 0.9.24 → 2.1.11, la
reconstrucción de la base y las 8 secuencias extra; no se dispone de la base
original compatible para una comparación bit a bit. El port es equivalente en
comportamiento, no idéntico bit a bit.

## 6. Límites

1. **No es un detector binario de TF.** No hay clase negativa; `tf` es un
   umbral de confianza sobre una asignación de familia. La salida defendible es
   "familia BacTFDB top-1 + probabilidad", no "TF confirmado".
2. **Familias no-TF dentro del label space.** Los falsos positivos de K-12
   incluyen clases como `peptidase`, `ABC`, `MurCDEF`, `class-I`,
   `D-alanine--D-alanine`. Un filtro por lista curada de familias TF podría
   mejorar la precisión, pero requeriría definir y validar esa lista; no se
   aplicó para no inventar una regla.
3. **Dependencia del lote.** El MinMaxScaler es por lote y por feature. Un
   vector de una sola query colapsa a cero (comportamiento heredado del
   original). Los scores no son comparables entre ejecuciones con distinto
   conjunto de queries. Con 10000 queries la matriz densa puede ocupar ~1 GB;
   si hace falta, bajar `--batch-size` (esto cambia la normalización, igual que
   en el original).
4. **Solapamiento con el entrenamiento.** Hay coincidencia exacta de secuencia
   con BacTFDB en 81/228 positivos de K-12, 19/60 de *B. subtilis* y 31/40 de
   *P. aeruginosa*. Son métricas optimistas para proteínas nuevas; no son un
   test limpio de generalización.
5. **Los negativos difíciles no son gold.** `hard_negative` se definió por
   pliegue/función de unión a ADN no-TF; algunas podrían ser TF no anotados.
6. **Solo tres genomas.** No hay calibración por filo ni por prevalencia; no se
   debe extrapolar el F1 a otro filo.
7. **Modelo de 2019.** BacTFDB y el modelo tienen sesgo taxonómico y de
   anotación. La softmax no está calibrada como probabilidad frecuentista.
8. **La base DIAMOND se reconstruye.** La `.dmnd` original no es compatible con
   DIAMOND 2.1.11. Los alineamientos pueden diferir ligeramente de los del
   artículo original.
9. **Ruta de salida y lector.** La salida está en
   `data/tf_external/predicTF/<genome>.tsv`; `tf_candidates` ya lee
   subcarpetas, pero trata PredicTF como **untrusted**: no rescata candidatos,
   solo conserva la evidencia de familia. DeepTFactor es la única fuente
   trusted.
10. **Solo proteína.** No hace ORF calling ni acepta nucleótidos; el FASTA debe
    ser de aminoácidos.

## 7. Por qué no se usa Theano

El código original es Python 2.7 con Theano 0.8/0.9, Lasagne 0.1, nolearn 0.6
y DeepARG. Esa pila está abandonada y no es instalable de forma limpia con
Python 3.10+, NumPy 1.26 y scikit-learn 1.4. Para **inferencia** no aporta
nada: el modelo guardado son solo matrices NumPy y la red es una secuencia de
productos densos, ReLU y softmax. Reimplementarlo en NumPy:

- elimina dependencias frágiles y la necesidad de GPU;
- evita el modo Python 2;
- hace el cálculo determinista y auditable (sin dropout en inferencia);
- permite validar shapes y features en tests;
- reproduce el ejemplo original en 33/34 clases top-1.

No se pierde entrenamiento: el runner no entrena, solo carga `model_LS.pkl`.
Para reentrenar sí haría falta la pila original o una reimplementación del
training, que queda fuera de este cambio.

## 8. Tests

```bash
.venv/bin/python -m pytest tests/test_predicTF_py3.py -q
```

Cubren:

- forward pass con pesos sintéticos, ReLU y softmax;
- normalización de una sola query (vector cero);
- carga de metadata/modelo y validación de shapes;
- orden de las 11952 features y longitudes reales (si el modelo está presente);
- lectura de FASTA con truncado en el primer espacio y deduplicación;
- filtros de alineamientos (identidad, e-value, cobertura, mejor bitscore);
- contrato del TSV: columnas, `source=PredicTF`, `unclassified` para no-hit.

## 9. Referencias

- PredicTF: <https://github.com/mdsufz/PredicTF>
- PredicTF paper: <https://environmentalmicrobiome.biomedcentral.com/articles/10.1186/s40793-021-00394-x>
- DeepARG: <https://github.com/gaarangoa/deeparg>
- DIAMOND: <https://github.com/bbuchfink/diamond>

## 10. ¿Se pueden ajustar los pesos?

Técnicamente sí; científicamente **no con estos datos**.

### Fine-tuning completo

El modelo tiene ~12 millones de pesos. Los gold sets suman:

```text
K-12 557 únicas · B. subtilis 140 · P. aeruginosa 120
```

Además hay solapamiento exacto con BacTFDB (81/228, 19/60, 31/40). Entrenar o
fine-tunear con esos sets aprendería secuencias de la base de entrenamiento y
sobreajustaría. No se hizo.

### Ajuste post-hoc (sí probado)

En vez de tocar pesos, se probó un filtro por **clase no-TF** (peptidasa, ABC,
Mur, chaperona, etc.) sobre la salida:

| Genoma | PredicTF base F1 | PredicTF + filtro | PredicTF whitelist TF |
|---|---:|---:|---:|
| K-12 | 0,577 | **0,621** | 0,610 |
| *B. subtilis* | 0,564 | **0,673** | 0,696 |
| *P. aeruginosa* | 0,766 | **0,935** | 0,904 |

El filtro por clase mejora, pero sigue por debajo de DeepTFactor y de nuestro
consenso. No se promovió a `TRUSTED_EXTERNAL`.

Filtro reproducible:

```bash
python scripts/regulatory/19_filter_predicTF.py --genome ecoli_k12
```

Escribe en `data/tf_external/predicTF_filtered/`. No cambia `source` a
trusted: sigue siendo evidencia de familia.

### Qué haría falta para reentrenar

1. >10.000 TF curados, sin solapamiento con BacTFDB.
2. Held-out por especie/familia, no aleatorio.
3. Etiqueta negativa real (no hay clase no-TF en el modelo actual).
4. Calibración de probabilidades.
5. Congelar el modelo antes de mirar el test.

Hasta entonces: **no tocar los pesos**.

