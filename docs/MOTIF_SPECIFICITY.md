# Especificidad de motivos TF→operón — modelo simple (E. coli K-12)

## Estado

**Exploratorio, no calibrado, no validado biológicamente.** Este análisis mide
si un hit de PWM ya detectado se parece a una diana curada de RegulonDB. **No
convierte un hit en una arista TF→gen, no alimenta circuitos, no modifica hits,
contexto, umbrales, benchmark, webapp ni tests.** El gold es RegulonDB; los hits
no son gold.

- Script: [`scripts/structure/38_motif_specificity.py`](../scripts/structure/38_motif_specificity.py)
- Tabla: [`data/benchmark/structural_filters/v4/run/motif_specificity.tsv`](../data/benchmark/structural_filters/v4/run/motif_specificity.tsv)
- Entradas (solo lectura): `motif_hits_context_fixed.tsv`,
  `motif_background_ecoli.tsv`, `motif_background_ecoli.json`,
  `NetworkRegulatorConfGene.tsv`, `operons.tsv`, `operon_genes.tsv`.
- Solo CPU, prioridad baja (`nice -n 19`, `os.nice(19)`), sin GPU.

---

## 1. Pregunta y unidad de análisis

Pregunta: **dado un hit del escaneo, ¿el operón es una diana curada de ese TF?**

- Unidad: par `(TF, operón)` con **un** hit del escaneo. El escaneo guarda el
  mejor hit por par en ±250 pb, así que cada fila es un candidato.
- Positivo: el operón contiene al menos un gen con interacción curada para ese
  TF en `NetworkRegulatorConfGene.tsv`. Se usan todos los niveles de confianza
  (C/S/W), igual que en `37_motif_thresholds.py`.
- Negativo: operón con hit para ese TF pero **sin** interacción curada. No es un
  negativo limpio: RegulonDB puede estar incompleto.
- Universo restringido a los **3 TF con PWM** (GntR, CytR, GalR). LacI y Zur
  usan motivo exacto y se reportan aparte (sección 6.6).

Esto no es un sitio de unión: es un hit puntual asignado a un operón por
vecindad. Un hit puede ser un sitio real fuera del gold, y una diana conocida
puede no tener hit.

---

## 2. Datos

| elemento | n |
|---|---:|
| hits PWM brutos | 6578 |
| hits PWM usados | 6573 |
| filas negativas ambiguas descartadas | 5 |
| positivos `(TF, operón)` | **23** |
| GntR / CytR / GalR | 7 / 11 / 5 |
| negativos `(TF, operón)` | 6550 |
| operones candidatos | 2528 |
| folds leave-one-operon-out (LOOO) | 2528 |
| folds leave-one-target-out (LOTO) | 23 |
| hits exactos (LacI/Zur) | 3 (1 + 2) |
| fondo genómico | 300 ventanas de 500 pb, 592 hits (GntR 149, CytR 228, GalR 215) |

Se usa `motif_hits_context_fixed.tsv`, que contiene las 12 columnas originales
de `motif_hits_ecoli_fixed.tsv` más las 59 columnas de contexto de
`36_motif_context.py`.

Los **23 targets PWM tienen hit**: el techo de recall es 100 % si se conserva el
candidato. El problema no es detectar el hit, sino **ordenarlo** frente a 6550
hits en operones no curados.

Se descartan 5 filas negativas cuyo **mismo hit físico** (`tf`, `start`,
`strand`, `hit_sequence`) es positivo en un operón vecino. Son asignaciones
ambiguas, no negativos limpios. En total, 1035 hits físicos aparecen en más de
un operón; por eso la validación agrupa por operón **y** elimina del train
cualquier fila que comparta hit físico con el test.

---

## 3. Features

| feature | transformación | papel |
|---|---|---|
| `score_z` | `(score − media_TF_train) / sd_TF_train` | PWM score comparable entre PWMs de distinto ancho |
| `context_score` | 0–7 ordinal de `36_motif_context.py` (`pos + promoter + element`) | posición/promotor/elemento; **no** es probabilidad |
| `prox_tss` | `1 − min(|dist_to_tss|, 250)/250` | 1 en el TSS, 0 a ≥250 pb; usa distancia absoluta |
| `promoter_consensus` | 1 si `promoter_status == consensus` | estado de anotación del promotor |
| `gc_hit` | GC del footprint del hit | proxy de composición |
| `entropy_hit` | entropía de Shannon del hit (bits) | proxy de composición |

Se evaluaron además como univariantes, sin entrar en el modelo: `gc_flank25`,
`entropy_flank25` y `gc_local_delta`. `score_raw` y `context_score` se comparan
como baselines en las secciones 6.1 y 6.4. **No hay conservación evolutiva**:
`gc_*` y `entropy_*` son composición, no phastCons/phyloP.

Colinealidad relevante (Spearman, sobre los 6573 candidatos): `gc_hit` vs
`entropy_hit` = **0.836**; `gc_hit` vs `gc_flank25` = 0.890. Por eso el modelo
con y sin GC se reporta por separado.

---

## 4. Modelo

Regresión logística con L2, implementada con Newton/IRLS en NumPy:

- `score_z` se calcula **por TF y por fold** con media/sd solo del train.
- Las demás features se estandarizan con media/sd del train de cada fold.
- L2 `λ = 1.0` sobre coeficientes estandarizados, intercepto **no** penalizado.
  La convención es log-loss **sumada** + `(λ/2)·||w||²` (equivale a `C=1` de
  sklearn). No se ajustó λ con las etiquetas.
- Sin pesos de clase. La salida es un **score de ranking**, no una probabilidad
  calibrada. **No se usa un umbral 0.5**; los puntos operativos son presupuestos
  top-k (sección 5).
- Modelo principal `full`: 6 features. Sensibilidad `full_no_gc`: 5 features
  (sin `gc_hit`), por la colinealidad anterior.
- Se agrupan los 3 TF PWM asumiendo coeficientes compartidos, sin interceptos
  por TF. Por eso la comparación principal es **por TF**; el ranking pooled
  entre TF mezcla escalas y tasas base (sección 6.2).
- LacI/Zur quedan fuera del modelo: motivo exacto, scores 21/33 que son largos
  de coincidencia, sin PWM ni fondo comparable.

---

## 5. Validación

### Leave-one-operon-out (LOOO)

- 2528 folds; en cada fold se deja fuera **todo** el operón (sus 1–3 filas de
  TF) y se entrena con el resto.
- **Guarda de fuga:** se eliminan del train las filas que compartan
  `(tf, start, strand, hit_sequence)` con cualquier fila del test. Se quitaron
  2110 filas de train en total, máximo 5 por fold. Ningún hit físico está en
  train y test a la vez.
- `score_z` y la estandarización se recalculan en cada fold con el train.
- Cada fila recibe una predicción **out-of-fold** (OOF). Ningún hit se usa para
  entrenar su propia predicción.

### Leave-one-target-out (LOTO)

- 23 folds, uno por operón diana, para la estabilidad de coeficientes. La
  predicción OOF de cada diana viene de un modelo que nunca vio ese operón.
- El detalle diana por diana está en `loto_target` del TSV.

### Métricas

- **AUC pooled**: todos los pares positivos-negativos, incluyendo pares entre
  TF distintas.
- **AUC macro**: media no ponderada de las AUC por TF. Es la comparación
  principal entre modelos, porque evita que una TF con scores más altos domine
  el ranking.
- **P@R**: top-`R` con `R = n_pos` (23 pooled; 7/11/5 por TF). Es un presupuesto
  de revisión, no un umbral aprendido.
- **P@10 / P@25**: presupuestos fijos pequeños.
- **P@1 %**: top-66 pooled (~19–25 por TF), 1 % de los candidatos.
- **P@fondo**: top-137 pooled (38/65/34 por TF), el mismo número de
  predicciones que produce el umbral de fondo al 1 %.
- **IC 95 %**: bootstrap 2000 réplicas, estratificado por TF, remuestreando
  **solo positivos**; los negativos quedan fijos. Refleja la incertidumbre del
  lado positivo, que es la dominante, y es **optimista** sobre los negativos.
  No es un IC de calibración.

---

## 6. Resultados

### 6.1 Comparación global (candidatos, 23 positivos / 6550 negativos)

| modelo | k | AUC [IC 95 %] | AUC macro [IC 95 %] | P@R pooled (23) | P@1 % pooled (66) | P@fondo pooled (137) |
|---|---:|---|---:|---:|---:|---:|
| `score_raw` (PWM crudo) | 1 | 0.7725 [0.6445, 0.8901] | 0.7567 | 8/23 = 34.8 % | 10/66 = 15.2 % | 10/137 = 7.3 % |
| `score_only` (z por TF) | 1 | 0.7533 [0.6271, 0.8662] | 0.7567 | 6/23 = 26.1 % | 10/66 = 15.2 % | 10/137 = 7.3 % |
| `context_only` | 1 | 0.5554 [0.4608, 0.6457] | 0.5508 | 0/23 | 0/66 | 1/137\* |
| `background` (p-valor) | 1 | 0.7675 [0.6481, 0.8751] | 0.7552 | 3/23 = 13.0 %\* | 8/66 = 12.1 % | 8/137 = 5.8 % |
| `score_context` | 2 | 0.7291 [0.5915, 0.8532] | 0.7328 | 5/23 = 21.7 % | 10/66 = 15.2 % | 10/137 = 7.3 % |
| **`full`** | 6 | 0.7634 [0.6364, 0.8819] | 0.7713 [0.6246, 0.9078] | 6/23 = 26.1 % | 9/66 = 13.6 % | 10/137 = 7.3 % |
| `full_no_gc` | 5 | 0.7676 [0.6438, 0.8835] | 0.7757 [0.6305, 0.9108] | 6/23 = 26.1 % | 9/66 = 13.6 % | 10/137 = 7.3 % |
| `background_threshold` (binario) | 1 | — | — | — | — | 10/137 = 7.3 % (P); R = 43.5 %; F1 = 12.5 % |

\* `context_only` y `background` tienen muchos empates en el corte
(`context_score` es ordinal 0–7; el p-valor de fondo tiene resolución 1/301).
El top-k entre empates es arbitrario; su AUC y su umbral binario sí son
interpretables.

En un top-`R` con `R = n_pos`, precision = recall = F1 = TP/R; por eso la tabla
muestra una sola columna. A presupuesto 1 % (66 candidatos) los tres valores
son:

| modelo | TP/66 | precision | recall | F1 |
|---|---:|---:|---:|---:|
| `score_raw` | 10 | 15.15 % | 43.48 % | 22.47 % |
| `score_only` | 10 | 15.15 % | 43.48 % | 22.47 % |
| `context_only` | 0 | 0.00 % | 0.00 % | 0.00 % |
| `background` | 8 | 12.12 % | 34.78 % | 17.98 % |
| `score_context` | 10 | 15.15 % | 43.48 % | 22.47 % |
| **`full`** | 9 | 13.64 % | 39.13 % | 20.22 % |
| `full_no_gc` | 9 | 13.64 % | 39.13 % | 20.22 % |

El umbral binario de fondo **no** es un top-66: se reporta aparte en la
sección 6.5 (137 predicciones, P 7.30 %, R 43.48 %, F1 12.50 %).

Lectura:

- El **score PWM es el mejor predictor individual** (AUC 0.75–0.77; P@R 6–8/23).
- `context_score` **solo** es casi inútil para especificidad: AUC 0.555 y 0
  aciertos en el top-23. `context_score` alto no implica diana.
- El modelo completo **no mejora el top-k**: 6/23 pooled, igual que `score_only`
  y peor que `score_raw` (8/23); a presupuesto 1 % recupera 9/66 frente a 10/66
  del score.
- `score_context` **empeora** el AUC respecto al score (0.729 vs 0.753): añadir
  contexto a un score ya informativo desplaza hits buenos.
- `full_no_gc` tiene la mejor AUC macro (0.776) pero **no** la mejor P@R
  operativa: en los top-`R` por TF recupera 5 dianas, frente a 7 de `full` y 6
  del score. La mejora de AUC no se traduce en precisión operativa.

### 6.2 Por TF

| TF | n_pos | AUC score | AUC contexto | AUC `full` | AUC `full_no_gc` | AUC fondo | P@R score | P@R `full` | P@R `full_no_gc` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| GntR | 7 | 0.6193 | 0.4724 | 0.6182 | 0.6297 | 0.6177 | 2/7 | **3/7** | 2/7 |
| CytR | 11 | 0.7537 | 0.5679 | **0.8359** | **0.8380** | 0.7523 | 2/11 | 2/11 | 1/11 |
| GalR | 5 | 0.8969 | 0.6122 | 0.8599 | 0.8593 | 0.8955 | 2/5 | 2/5 | 2/5 |
| **macro** | 23 | 0.7567 | 0.5508 | 0.7713 | 0.7757 | 0.7552 | 0.289 | **0.337** | 0.259 |

- La mejora de AUC del modelo se concentra en **CytR** (+0.082), pero **no**
  sube su P@R (sigue 2/11): mejora el ranking medio (ppiA pasa al puesto 22,
  cytR al 47), no el top-11. El AUC de CytR sube porque ordena mejor la zona
  media, no porque acierte más arriba.
- En **GalR** el modelo **empeora** el AUC (−0.037) y no cambia el top-5.
- En **GntR** el AUC queda igual; `full` recupera un target más en el top-7,
  pero `full_no_gc` lo pierde. Es un cambio de un solo hit: ruido.
- La fila `macro` promedia las proporciones por TF (3/7, 2/11, 2/5), **no** es
  `TP/23`. La suma de TP en los top-`R` por TF es 7 (`full`), 6 (score) y 5
  (`full_no_gc`). El ranking pooled entre TF no coincide con esa suma (6/23 para
  `full`) porque las escalas y las tasas base difieren. **La comparación válida
  es por TF.**
- A presupuesto 1 % **por TF**, `full` gana un hit en CytR y pierde uno en GntR
  respecto al score; neto 0. El pooled top-66 pierde además un hit por el
  ranking entre TF (9/66 frente a 10/66 del score).

### 6.3 Deltas de AUC (bootstrap pareado sobre positivos)

| comparación | ΔAUC pooled [IC 95 %] | ΔAUC macro [IC 95 %] |
|---|---|---:|
| `full` − `score_only` | +0.0101 [−0.0352, +0.0515] | +0.0146 [−0.0236, +0.0505] |
| `full_no_gc` − `score_only` | +0.0143 [−0.0296, +0.0569] | +0.0190 [−0.0186, +0.0551] |
| `full` − `score_raw` | −0.0091 [−0.0545, +0.0293] | +0.0147 [−0.0236, +0.0504] |
| `full_no_gc` − `score_raw` | −0.0049 [−0.0500, +0.0344] | +0.0190 [−0.0185, +0.0553] |
| `score_context` − `score_only` | **−0.0242 [−0.0353, −0.0139]** | **−0.0239 [−0.0361, −0.0125]** |
| `full` − `score_context` | +0.0343 [−0.0107, +0.0816] | +0.0385 [+0.0019, +0.0761] |
| `background` − `score_only` | +0.0141 [+0.0031, +0.0254] | −0.0015 [−0.0029, −0.0002] |
| `score_only` − `score_raw` | −0.0191 [−0.0344, −0.0032] | 0.0000 |
| `full` − `full_no_gc` | −0.0042 [−0.0123, +0.0003] | −0.0044 [−0.0123, +0.0001] |

- El único efecto consistente entre modelos con la misma escala (`score_only`,
  `score_context`, `full`) es que **añadir contexto al score empeora** (IC
  excluye 0).
- `full` vs `score_only` y `full` vs `score_raw`: el IC de AUC **cruza 0**. No
  hay evidencia de mejora.
- `background` vs `score_only` pooled +0.014 con IC que excluye 0, pero el macro
  es −0.0015: es un efecto de calibración/empates entre TF, no una mejora por
  TF.

### 6.4 Coeficientes del modelo `full` (por 1 SD de feature)

| feature | coef | OR/SD | SD en LOTO | estabilidad de signo |
|---|---:|---:|---:|---:|
| `score_z` | +0.982 | 2.67 | 0.040 | 1.00 |
| `context_score` | +0.506 | 1.66 | 0.063 | 1.00 |
| `prox_tss` | +0.109 | 1.11 | 0.056 | 0.96 |
| `promoter_consensus` | −0.600 | 0.55 | 0.055 | 1.00 |
| `gc_hit` | −0.080 | 0.92 | 0.059 | 0.96 |
| `entropy_hit` | +0.756 | 2.13 | 0.058 | 1.00 |
| `_intercept` | −6.577 | — | — | — |

`full_no_gc`: `score_z` +0.984, `context_score` +0.511, `prox_tss` +0.111,
`promoter_consensus` −0.598, `entropy_hit` +0.692.

Lectura:

- El score domina (OR 2.67 por SD intra-TF).
- `context_score` y `entropy_hit` aportan positivo; `promoter_consensus` aporta
  **negativo**: las dianas curadas caen más en promotores `unresolved`. Es
  probablemente un **artefacto de anotación**, no biología, y no debería
  transferirse a otro genoma.
- `gc_hit` y `entropy_hit` tienen signos opuestos porque están colineales
  (r = 0.836): es un efecto de supresión, no dos señales independientes.
- La estabilidad de signo en 23 folds LOTO es alta, pero eso solo dice que el
  modelo es estable **en este dataset**; no lo valida.

AUC univariante (pooled / macro; por TF):

| feature | pooled | macro | GntR | CytR | GalR |
|---|---:|---:|---:|---:|---:|
| `score_raw` | 0.7725 | 0.7567 | 0.6193 | 0.7537 | 0.8969 |
| `context_score` | 0.5554 | 0.5508 | 0.4724 | 0.5679 | 0.6122 |
| `prox_tss` | 0.5606 | 0.5556 | 0.5290 | 0.5575 | 0.5803 |
| `promoter_consensus` | 0.4036 | 0.4115 | 0.3766 | 0.3934 | 0.4646 |
| `gc_hit` | 0.5453 | 0.5645 | 0.6465 | 0.5544 | 0.4927 |
| `entropy_hit` | 0.5846 | **0.6243** | 0.6555 | 0.5822 | 0.6351 |
| `gc_flank25` | 0.4545 | 0.4639 | 0.5434 | 0.4619 | 0.3865 |
| `entropy_flank25` | 0.5368 | 0.5626 | 0.5947 | 0.5264 | 0.5668 |

`entropy_hit` es el proxy de composición con mayor AUC macro (0.624) y supera
0.5 en las tres TF; `entropy_flank25` también supera 0.5 en las tres pero con
menor AUC (0.563 macro). `gc_hit` no es consistente (GalR 0.493). Esto explica
que el modelo sin GC tenga mejor AUC macro. Aun así, ninguna composición acerca
la precisión a un nivel utilizable.

### 6.5 Fondo genómico

Umbral por TF: el menor valor de la rejilla 5.0–35.0 (paso 0.5) con ≤ 1 % de las
300 ventanas de fondo con un hit (≤ 3 ventanas). El fondo tiene 592 hits en 274
ventanas; las 26 ventanas restantes no tienen hit y cuentan como por debajo del
umbral.

| TF | umbral | predichos | TP | FP | FN | precision | recall | F1 | tasa fondo | dianas/fondo |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| GntR | 15.0 | 38 | 4 | 34 | 3 | 10.53 % | 57.14 % | 17.78 % | 1.00 % | 57.1× |
| CytR | 15.0 | 65 | 2 | 63 | 9 | 3.08 % | 18.18 % | 5.26 % | 0.67 % | 27.3× |
| GalR | 14.5 | 34 | 4 | 30 | 1 | 11.76 % | 80.00 % | 20.51 % | 0.67 % | 120× |
| **pooled** | — | **137** | **10** | **127** | **13** | **7.30 %** | **43.48 %** | **12.50 %** | — | — |

Los umbrales coinciden con los de `motif_thresholds_fixed.tsv` (GntR 15.0,
CytR 15.0, GalR 14.5). Las predicciones son 38/66/34 en la tabla fija y
38/65/34 aquí: se descartó una fila CytR ambigua (el mismo hit es positivo en
otro operón), de ahí la diferencia de 1.

- Hay **enriquecimiento fuerte** en la cola del score (27–120× sobre el fondo),
  pero la precision es **7.3 %** con 137 predicciones. La razón es el tamaño del
  espacio: 2544 operones por TF y ~6550 candidatos. En GalR, 120× de
  enriquecimiento deja 30 FP por 4 TP (11.8 % de precision), porque hay 2539
  no-dianas.
- El umbral de fondo es **por ventana**, no un FWER sobre 2544 tests. Con 300
  ventanas la resolución mínima es 1/300 ≈ 0.33 %; no se puede exigir
  0.05/2544 ≈ 2×10⁻⁵.
- El fondo está **contaminado**: según `docs/MOTIF_THRESHOLDS.md`, 30.7 % de sus
  hits caen a ≤250 pb de un promotor escaneado y 24.7 % son el mismo hit que ya
  aparece en la tabla real. Las tasas "sin promotor" son 0.347 / 0.523 / 0.497.
- El fondo solo tiene score PWM: **no se puede evaluar el modelo completo**
  (contexto, TSS, GC/entropía) sobre él. La comparación con fondo es solo del
  eje score; el filtro de contexto solo puede reducir FPs, pero no se cuantifica
  aquí.

El modelo al mismo presupuesto (137 predicciones pooled) obtiene 10 TP, igual
que el umbral de fondo. Si se usan los presupuestos por TF (38/65/34, que suman
137), `full` obtiene 12 TP (4/7 GntR, 4/11 CytR, 4/5 GalR) frente a 10 del score
y 10 del fondo. Es una mejora de 2 hits en 137 predicciones, no una mejora de
precisión utilizable (12/137 ≈ 8.8 %).

### 6.6 Diana por diana (LOTO, modelo `full`)

`full` recupera **7 de 23** dianas en el top-`R` de su TF:

| TF | recuperadas (rango / R) | cerca pero fuera | lejos |
|---|---|---|---|
| GntR | gntT (1/7), edd (3/7), idnD (7/7) | idnK (25) | yhgH (1738), nfuA (1696), gntR (1620) |
| CytR | rpoH (2/11), nupG (11/11) | ppiA (22), cytR (47), udp (109), deoC (143) | cdd (482), ycdZ (766), aphA (846), tsx (858), nupC (1176) |
| GalR | galE (1/5), galP (2/5) | galS (7), galR (12) | mglB (1549) |

Los targets con score bajo (~5–12: yhgH, nfuA, gntR, mglB, aphA, tsx, ycdZ,
nupC) quedan en los puestos 766–1738 y **ningún modelo que respete el PWM los
sube al top-`R`**. El modelo no arregla el problema de los hits de bajo score;
solo reordena la zona media.

### 6.7 Modo exacto (LacI/Zur): descriptivo, fuera del modelo

| TF | dianas | hits | TP | FP | FN | precision | recall | F1 | notas |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| LacI | 1 | 1 | 1 | 0 | 0 | 100 % | 100 % | 100 % | lacZYA, +10 pb del TSS, `context_score=3` |
| Zur | 5 | 2 | 2 | 0 | 3 | 100 % | 40 % | 57.1 % | znuCB (−9 pb, contexto 7); znuA/mepM/lpxM (+36 pb, contexto 5) |
| **pooled** | **6** | **3** | **3** | **0** | **3** | **100 %** | **50 %** | **66.7 %** | n = 6 dianas; no comparable con PWM |

- El hit exacto de LacI acierta el operador lacZYA, pero cae **+10 pb aguas
  abajo** del TSS y `context_score` solo le da 3. Es un buen ejemplo de que
  `context_score` no es una probabilidad ni una medida de función: un operador
  real puede tener contexto débil.
- Zur acierta 2 de 5 dianas; el hit de znuA está a +36 pb. Sin PWM ni fondo, no
  hay umbral que calibrar.
- Estos 3 hits son **regla exacta**, no un clasificador. No se mezclan con el
  AUC del modelo.

---

## 7. Veredicto: ¿el modelo supera al baseline?

**No de forma convincente.**

- Frente al score por TF (`score_only`): ΔAUC macro **+0.015**
  (IC 95 % −0.024 a +0.051), P@R pooled **6/23 = 26.1 %** (igual), P@1 %
  **9/66 = 13.6 %** (peor que 10/66 del score).
- Frente al score crudo (`score_raw`): ΔAUC pooled **−0.009**
  (IC −0.055 a +0.029), P@R **6/23** frente a **8/23**. El score crudo gana en
  el top-23 pooled porque su escala entre TF favorece a GntR (4 de sus 7 dianas
  en el top-23; por TF solo 2). Por TF, score crudo y z recuperan las mismas 6
  dianas; el modelo lo iguala solo en macro.
- La sensibilidad sin GC sube el AUC macro a **0.776** (+0.019; IC −0.019 a
  +0.055) pero baja a **5 dianas** en los top-`R` por TF. No hay una versión
  estable que gane en las dos métricas.
- El modelo recupera **7 dianas de 23** en los top-`R` por TF (frente a 6 del
  score), pero pierde dos al quitar GC y no gana en el presupuesto 1 %. Son dos
  hits de diferencia: ruido con n = 23.
- El fondo genómico calibrado al 1 % da **7.3 % de precision / 43.5 % de
  recall / F1 12.5 %** (137 predicciones). Hay enriquecimiento (27–120×), pero
  no precisión suficiente para una arista TF→gen.
- El contexto solo es claramente peor: AUC 0.555, 0/23 en el top-23. Añadirlo
  al score **empeora** el AUC (Δ macro −0.024, IC que excluye 0).

> **Conclusión:** este modelo simple no aporta especificidad demostrable sobre
> el PWM solo. La mejora de AUC macro es pequeña, inestable y no se traduce en
> precisión@R ni en el presupuesto del 1 %. Con 23 dianas y 6550 negativos
> ruidosos no hay potencia para demostrar una mejora pequeña; y la precisión
> está limitada por el tamaño del espacio de búsqueda (2544 operones/TF), no
> solo por el score. Los hits siguen siendo **hipótesis de sitio, no aristas
> TF→gen**. No se alimenta circuitos.

---

## 8. Limitaciones

1. **n mínimo:** 23 positivos (7/11/5); 6 features → ~3.8 eventos por variable.
   Los IC de AUC miden ±0.12–0.15. No se puede calibrar ni estimar un umbral con
   intervalo. Las diferencias de 0.01–0.03 son ruido.
2. **Gold incompleto y heterogéneo:** RegulonDB conf-gene mezcla C/S/W; no
   incluye toda la regulación (p. ej. autoregulación de LacI) y puede no estar
   completo. Un "FP" puede ser un sitio real fuera del gold.
3. **Nivel candidato, no sitio:** el escaneo guarda un solo hit (el mejor) por
   `(TF, operón)` en ±250 pb. No hay sitios múltiples, ni orientación funcional,
   ni estructura del sitio.
4. **Solo 3 PWM + 2 exactas, un genoma:** no es un escaneo genómico ni de todos
   los interespacios. No hay conservación, ni cooperatividad (CytR-CRP, GalR
   dímero), ni estructura del DNA.
5. **Pooling de TF:** se comparten coeficientes y no hay interceptos por TF. El
   ranking pooled entre TF mezcla escalas y tasas base; por eso la comparación
   principal es por TF. Ejemplo: `score_raw` recupera 6 dianas en los top-`R`
   por TF pero 8 en el top-23 pooled; `full` recupera 7 por TF pero 6 pooled.
   El p-valor de fondo añade empates en el corte, así que su top-k es todavía
   menos interpretable; su umbral binario es la comparación válida.
6. **LOOO no es calibración:** las predicciones OOF vienen de 2528 modelos
   distintos; se usan para ranking, no como probabilidades. LOTO tiene 23 folds
   y no corrige el sesgo de selección.
7. **Asignación operón↔hit ambigua:** 1035 hits físicos aparecen en más de un
   operón; se descartaron 5 filas negativas ambiguas y se aplicó la guarda de
   fuga. La definición de operón (`operons.tsv`) cambia los positivos.
8. **Fondo limitado:** 300 ventanas, resolución 1/300, contaminado por
   promotores (30.7 % cerca de promotor, 24.7 % hits idénticos) y solo con score
   PWM. No permite un FWER sobre 2544 tests ni evaluar las features de contexto.
9. **Bootstrap solo de positivos:** los negativos quedan fijos; el IC es
   optimista sobre la incertidumbre negativa. No es un IC de calibración.
10. **L2 fijo:** λ = 1.0 se eligió a priori, no se ajustó. No se reporta barrido
    de λ; con n = 23, ajustarlo sería otra forma de sobreajuste.
11. **`promoter_status` y `context_score` son anotación, no biología:** el
    coeficiente negativo de `promoter_consensus` refleja que las dianas caen más
    en promotores `unresolved`; es un artefacto probable y no debe transferirse
    a otro genoma.
12. **Composición ≠ conservación:** `gc_*`/`entropy_*` son proxies locales. GC y
    entropía están colineales (r = 0.836); el modelo sin GC cambia el resultado.
13. **Modo exacto descriptivo:** LacI/Zur n = 1/5 dianas, sin PWM ni fondo; no
    se puede comparar con el modelo ni calibrar.
14. **La salida no es probabilidad:** es un score de ranking; no se usa umbral
    0.5. Los presupuestos top-k (R, 1 %, fondo) son decisiones de revisión, no
    umbrales biológicos.
15. **Sin uso en producción:** no se toca webapp, tests, benchmark, hits,
    contexto, umbrales ni circuitos.

---

## 9. Reproducción y archivos

```bash
# solo CPU, prioridad baja; ~8 min en máquina descargada, más si hay carga
env OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  nice -n 19 python3 scripts/structure/38_motif_specificity.py
```

El script hace `os.nice(19)`, solo lee las entradas (TSV/JSON) y escribe solo
`data/benchmark/structural_filters/v4/run/motif_specificity.tsv`. No importa
`33/34/36/37` ni modifica sus salidas.

Salidas:

| archivo | contenido |
|---|---|
| [`scripts/structure/38_motif_specificity.py`](../scripts/structure/38_motif_specificity.py) | cálculo completo (features, LOOO/LOTO, baselines, bootstrap) |
| [`data/benchmark/structural_filters/v4/run/motif_specificity.tsv`](../data/benchmark/structural_filters/v4/run/motif_specificity.tsv) | 127 filas × 36 columnas, formato largo con `section` |
| `docs/MOTIF_SPECIFICITY.md` | este documento |

Secciones del TSV:

- `data_summary` (1 fila): conteos, folds, filas de fuga eliminadas, λ, seed.
- `cv_pooled` (8): métricas pooled por modelo (incluye
  `background_threshold`).
- `cv_per_tf` (24): métricas por TF y modelo.
- `delta_auc` (9): deltas pareados con IC.
- `coefficient` (16): coeficientes del modelo `full` (con SD LOTO y
  estabilidad de signo), `score_context` y `full_no_gc` (sin SD LOTO).
- `feature_auc` (10) y `feature_auc_tf` (30): AUC univariante pooled y por TF.
- `loto_target` (23): detalle OOF de cada diana (score, contexto, rango, genes).
- `exact_mode` (3): LacI, Zur y pooled exacto.
- `background_tf` (3): umbral, TP/FP/FN, P/R/F1 y tasa de fondo por TF.

Columnas de métricas: `auc`, `auc_lo`, `auc_hi`, `auc_macro`,
`auc_macro_lo`, `auc_macro_hi`, `precision_at_r`, `recall_at_r`, `f1_at_r`,
`precision_at_10`, `precision_at_25`, `precision_at_1pct`,
`recall_at_1pct`, `f1_at_1pct`, `precision_at_bg`, `recall_at_bg`,
`f1_at_bg`, `tp/fp/fn/n_pred` (solo puntos binarios), `coef`, `odds_ratio`,
`coef_sd_loto`, `sign_stability`, `extra` (JSON con detalles).

---

## 10. Conclusión

> Un modelo logístico simple con PWM, contexto, distancia al TSS, promotor,
> GC y entropía **no supera de forma convincente al score PWM solo** para
> decidir qué hits corresponden a dianas curadas. La mejora de AUC macro es
> +0.015 (IC cruza 0), no hay mejora en precision@R ni en el presupuesto del
> 1 %, y la única señal consistente es que el contexto **solo** es malo y que
> añadirlo al score empeora. El fondo genómico confirma enriquecimiento
> (27–120×) pero deja la precision en 7.3 % a 43.5 % de recall. Con 23 dianas,
> 6550 negativos ruidosos y un espacio de 2544 operones/TF, no hay evidencia
> ni potencia para afirmar especificidad. Los hits siguen siendo hipótesis de
> sitio; este modelo no debe usarse para alimentar circuitos.

---

_Última modificación: 2026-11-27._
