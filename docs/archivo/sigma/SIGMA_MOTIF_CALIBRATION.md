# Calibración de la capa 2 (motivo) para σ54 y σ38

**Estado:** análisis cerrado. No se modificó el núcleo (`scripts/sigma/sigma_annotator.py`),
ni `modules/`, `webapp/`, `app.py` ni `data/regulation/`. Todo lo nuevo está en el
script de análisis, sus tests, este documento y las salidas de
`data/sigma/motif_calibration/`.

- Script: `scripts/sigma/72_motif_calibration.py`
- Tests: `tests/test_sigma_motif_calibration.py`
- Salidas: `data/sigma/motif_calibration/`

## Resumen ejecutivo

1. **Se reprodujo la línea base**: con el criterio de soporte de la capa 2
   (`pct_decoy >= 0,95` y `z >= 1`), σ54 queda en **28,3 %** (28/99) y σ38 en
   **49,4 %** (119/241) en K-12. Ese porcentaje es **recall**, no precisión: al
   mismo criterio, la precisión es 18,4 % y 16,0 % respectivamente.
2. **Recortar el PWM a 6/7/8 posiciones no mejora**: ninguna variante mejora a la
   vez AUC, recall y precisión en K-12 y en B. subtilis. En σ54 hay un ΔAUC de
   +0,006 en K-12 con `joint_k8`, pero el recall de soporte cae de 28,3 % a 16,2 %
   y el AUC en B. subtilis cae de 0,811 a 0,760.
3. **Los umbrales de z y p calibrados en K-12 no transfieren**: para σ54 el
   umbral óptimo de F1 deja **0 verdaderos positivos** en B. subtilis. El margen
   es el único umbral simple que transfiere algo (1 TP), pero con precisión 4,3 %.
   Para σ38 ningún umbral calibrado supera al top-1 en B. subtilis.
4. **La única mejora real es una regla de dos features para σ54**:
   `margin >= 0,5 AND dist_to_start <= 30`. En K-12 sube el F1 de 0,233 (top-1) a
   0,333 y la precisión de 0,182 a 0,533; en B. subtilis sube el F1 de 0,048 a
   0,200 y la precisión de 0,027 a 0,158. Son solo 19 predicciones y 3 TP en
   B. subtilis: es un candidato, no una verdad establecida.
5. **σ38 no se arregla con umbrales ni con recortes.** El AUC del PWM completo en
   B. subtilis es **0,276 (< 0,5)**, es decir, el score se comporta como
   anticorrelacionado con las etiquetas SigB de B. subtilis. La explicación más
   probable es que el PWM de σ38 de RegulonDB es el RpoS de *E. coli* y no el SigB
   de *B. subtilis*. Hace falta un PWM específico de la especie.

## Protocolo

- **Unidad de análisis:** una fila TSS × sigma de
  `data/sigma/layers/<genoma>/layer_sigma_features.tsv`, la misma tabla que usa
  el evaluador por capas.
- **Etiqueta:** `true = yes/no`. No se usan `n_true`, `gold_confidence` ni
  `source` como señales. `n_true` aparece solo como conteo de soporte en las
  métricas; no entra en ninguna regla.
- **Features permitidas en reglas:** `z`, `pvalue`, `margin` y `dist_to_start`.
  `margin = z(sigma) − max z(otros sigma)`. `spacer_dev` e `inventory` se
  descartaron porque son constantes en estas dos sigmas (ver Límites).
- **Baseline top-1:** la asignación actual del núcleo (`is_top1 = yes`). El
  `lift` se calcula como precisión de la regla / precisión del top-1 en el mismo
  genoma.
- **Criterio de soporte (capa 2):** `pct_decoy >= 0,95` y `z >= 1`, con 200
  señuelos genómicos aleatorios y semilla 17. Reproduce los porcentajes que
  reporta `50_eval_layers.py`.
- **Ventana:** `[-80, +20]` alrededor del TSS (101 pb).
- **Calibración/transferencia:** todos los umbrales y reglas se eligen **solo**
  con K-12. B. subtilis se evalúa con esos valores, sin reajustar.
- **Selección de umbral:** grilla fija (`z` de −1 a 5 cada 0,25; `p` de 0,20 a
  0,005; `margin` de −1 a 3 cada 0,25), exigiendo al menos 5 predicciones y 3 TP.
  Objetivo principal: F1. Entre umbrales empatados se prefiere el más exigente.
  Objetivo secundario: máxima precisión con recall ≥ 0,20.
- **Métrica de ranking:** AUC ROC por rangos (Mann-Whitney), con corrección de
  empates. La AUC es independiente de la escala del score y no depende de un
  umbral.

## Línea base

| Genoma | σ | n_true | top-1 P | top-1 R | top-1 F1 | soporte R (capa 2) | soporte P | soporte F1 | tasa base |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| K-12 | σ54 | 99 | 0,182 | 0,323 | 0,233 | 0,283 (28/99) | 0,184 (28/152) | 0,223 | 0,031 |
| K-12 | σ38 | 241 | 0,188 | 0,531 | 0,278 | 0,494 (119/241) | 0,160 (119/746) | 0,241 | 0,076 |
| B. subtilis | σ54 | 11 | 0,027 | 0,273 | 0,048 | 0,364 (4/11) | 0,062 (4/65) | 0,105 | 0,005 |
| B. subtilis | σ38 | 182 | 0,050 | 0,154 | 0,075 | 0,038 (7/182) | 0,019 (7/376) | 0,025 | 0,082 |

Lectura: el 49,4 % de σ38 en K-12 es recall del soporte, no precisión. La
precisión del soporte es 16,0 %. En B. subtilis, el top-1 de σ38 tiene precisión
0,050, por debajo de la tasa base 0,082; el de σ54 tiene precisión 0,027, muy por
encima de su tasa base 0,005.

## 1. Recorte del PWM al core de 6/7/8 posiciones

### Método

Para cada PWM se calculó la información por posición:

```
I_i = Σ_b p_b · log2(p_b / 0,25)
```

donde `p_b = 0,25 · 2^(pwm_b)` (el PWM de entrada está en log-odds contra
uniforme). Se conservaron las `k` posiciones de mayor información y las
restantes se enmascararon a log-odds 0. Enmascarar no cambia el ancho de caja ni
el espaciador: la geometría se mantiene y solo se suma sobre las columnas
elegidas. Se probaron dos modos:

- `box`: top-k dentro de cada caja (si `k >= ancho`, la caja queda intacta).
- `joint`: top-k entre las dos cajas juntas.

Para σ54 las cajas miden 6 (`-35`, en realidad `-24`) y 5 (`-10`, en realidad
`-12`) posiciones. Por eso `box_k6`, `box_k7` y `box_k8` son idénticas al PWM
completo; el modo informativo para σ54 es `joint`. Para σ38 la caja `-10` mide 11
posiciones, así que `box` sí recorta.

Cada variante se compara con el mismo criterio de soporte, recalculando el null
de señuelos para esa variante. `P sop.` y `R sop.` son precisión y recall de ese
criterio; `R sop.` es el equivalente al “% soportado” de la capa 2.

### σ54

| variante | pos | AUC K-12 | P sop. K-12 | R sop. K-12 | F1 sop. K-12 | AUC B. sub. | P sop. B. sub. | R sop. B. sub. |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| full | 11 | 0,767 | 0,184 | 0,283 | 0,223 | 0,811 | 0,061 | 0,364 |
| box_k6 | 11 | 0,767 | 0,184 | 0,283 | 0,223 | 0,811 | 0,061 | 0,364 |
| box_k7 | 11 | 0,767 | 0,184 | 0,283 | 0,223 | 0,811 | 0,061 | 0,364 |
| box_k8 | 11 | 0,767 | 0,184 | 0,283 | 0,223 | 0,811 | 0,061 | 0,364 |
| joint_k6 | 6 | 0,747 | — | 0,000 | — | 0,725 | 0,000 | 0,000 |
| joint_k7 | 7 | 0,737 | 0,237 | 0,141 | 0,177 | 0,731 | 0,000 | 0,000 |
| joint_k8 | 8 | 0,773 | 0,176 | 0,162 | 0,168 | 0,760 | 0,053 | 0,182 |

### σ38

| variante | pos | AUC K-12 | P sop. K-12 | R sop. K-12 | F1 sop. K-12 | AUC B. sub. | P sop. B. sub. | R sop. B. sub. |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| full | 17 | 0,658 | 0,160 | 0,494 | 0,241 | 0,276 | 0,019 | 0,038 |
| box_k6 | 12 | 0,632 | 0,130 | 0,427 | 0,199 | 0,300 | 0,025 | 0,038 |
| box_k7 | 13 | 0,640 | 0,139 | 0,407 | 0,207 | 0,283 | 0,021 | 0,033 |
| box_k8 | 14 | 0,651 | 0,142 | 0,456 | 0,217 | 0,267 | 0,015 | 0,028 |
| joint_k6 | 6 | 0,622 | 0,179 | 0,340 | 0,234 | 0,344 | 0,041 | 0,060 |
| joint_k7 | 7 | 0,620 | 0,126 | 0,336 | 0,184 | 0,337 | 0,031 | 0,033 |
| joint_k8 | 8 | 0,634 | 0,120 | 0,344 | 0,178 | 0,300 | 0,012 | 0,022 |

### Lectura

- **σ54:** el único ΔAUC positivo en K-12 es `joint_k8` (+0,006), pero el recall
  de soporte cae de 0,283 a 0,162 y el AUC en B. subtilis cae 0,050. `joint_k6`
  y `joint_k7` directamente pierden recall y no predicen ningún TP en B. subtilis.
- **σ38:** ninguna variante supera al PWM completo en AUC de K-12. `joint_k6`
  mejora la AUC en B. subtilis (0,276 → 0,344) y la precisión de soporte
  (0,019 → 0,041), pero sigue por debajo de 0,5 y en K-12 la AUC cae 0,035 y el
  recall cae de 0,494 a 0,340.
- **Conclusión:** el recorte al core no es una mejora adoptable. No hay una
  variante que gane en las dos especies y en las dos familias de métricas.

## 2. Calibración de umbrales en K-12 y transferencia a B. subtilis

Se calibró un umbral por sigma y por feature (`z`, `p`, `margin`) en K-12. La
tabla siguiente usa el objetivo F1. “Lift” es precisión de la regla / precisión
del top-1 del mismo genoma.

### K-12 (calibración)

| σ | feature | umbral | P | R | F1 | lift vs top-1 |
|---|---|---:|---:|---:|---:|---:|
| σ54 | z | ≥ 2,750 | 0,559 | 0,192 | 0,286 | 3,07 |
| σ54 | p | ≤ 0,015 | 0,455 | 0,202 | 0,280 | 2,50 |
| σ54 | margin | ≥ 1,000 | 0,478 | 0,222 | 0,303 | 2,63 |
| σ38 | z | ≥ 1,750 | 0,166 | 0,444 | 0,241 | 0,88 |
| σ38 | p | ≤ 0,050 | 0,166 | 0,485 | 0,247 | 0,88 |
| σ38 | margin | ≥ 0,500 | 0,246 | 0,403 | 0,305 | 1,30 |

### B. subtilis (transferencia, sin reajustar)

| σ | feature | umbral | n_pred | TP | P | R | F1 | lift vs top-1 |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| σ54 | z | ≥ 2,750 | 11 | 0 | 0,000 | 0,000 | — | 0,00 |
| σ54 | p | ≤ 0,015 | 6 | 0 | 0,000 | 0,000 | — | 0,00 |
| σ54 | margin | ≥ 1,000 | 23 | 1 | 0,043 | 0,091 | 0,059 | 1,64 |
| σ38 | z | ≥ 1,750 | 413 | 9 | 0,022 | 0,050 | 0,030 | 0,44 |
| σ38 | p | ≤ 0,050 | 369 | 7 | 0,019 | 0,038 | 0,025 | 0,38 |
| σ38 | margin | ≥ 0,500 | 292 | 12 | 0,041 | 0,066 | 0,051 | 0,82 |

### Variante de alta precisión (máxima P con R ≥ 0,20 en K-12)

| σ | feature | umbral | K-12 P | K-12 R | B. sub. n | B. sub. TP | B. sub. P | B. sub. R | B. sub. lift |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| σ54 | z | ≥ 2,500 | 0,377 | 0,202 | 20 | 1 | 0,050 | 0,091 | 1,88 |
| σ54 | p | ≤ 0,015 | 0,455 | 0,202 | 6 | 0 | 0,000 | 0,000 | 0,00 |
| σ54 | margin | ≥ 1,000 | 0,478 | 0,222 | 23 | 1 | 0,043 | 0,091 | 1,64 |
| σ38 | z | ≥ 2,500 | 0,200 | 0,212 | 108 | 1 | 0,009 | 0,005 | 0,19 |
| σ38 | p | ≤ 0,010 | 0,203 | 0,203 | 93 | 1 | 0,011 | 0,005 | 0,22 |
| σ38 | margin | ≥ 1,250 | 0,333 | 0,207 | 91 | 2 | 0,022 | 0,011 | 0,44 |

### Lectura

- **σ54:** los umbrales que mejoran el F1 en K-12 (z ≥ 2,75, p ≤ 0,015) son
  demasiado estrictos para B. subtilis: dejan **0 TP**. `margin ≥ 1` es el único
  que transfiere algo (1 TP, P 0,043), y la variante de alta precisión
  `z ≥ 2,5` también deja 1 TP (P 0,050). Ninguno es confiable.
- **σ38:** ningún umbral calibrado supera al top-1 en B. subtilis: todos los
  lift son < 1 (0,19–0,82). El mejor en K-12 (`margin ≥ 0,5`, F1 0,305) cae a
  F1 0,051 en B. subtilis, por debajo del top-1 (0,075).
- **Por qué falla:** el umbral F1 óptimo se elige con la prevalencia y la
  separabilidad de K-12. En B. subtilis cambian ambas, y en σ38 además el PWM es
  el modelo equivocado. Un umbral más exigente no “arregla” un ranking invertido.

## 3. Regla simple de dos features

Se enumeraron todos los pares entre `z`, `p`, `margin` y `dist_to_start`, con
grillas fijas de umbrales (`dist` en 30, 40, 50, 60, 70, 80 pb). La regla se
elige por F1 en K-12 (objetivo principal) o por máxima precisión con recall
≥ 0,20 (objetivo secundario). Se incluyen dos referencias: la regla de dos
features que ya se usaba (`margin ≥ 1 AND dist ≤ 60`) y la regla de tres features
del contexto (`p ≤ 0,05 AND margin ≥ 1 AND dist ≤ 60`).

| σ | objetivo | regla | K-12 P | K-12 R | K-12 F1 | lift K-12 | B. sub. n | B. sub. TP | B. sub. P | B. sub. R | B. sub. F1 | lift B. sub. |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| σ54 | F1 | margin ≥ 0,5 AND dist ≤ 30 | 0,533 | 0,242 | 0,333 | 2,93 | 19 | 3 | 0,158 | 0,273 | 0,200 | 5,95 |
| σ54 | precisión | margin ≥ 1 AND dist ≤ 30 | 0,741 | 0,202 | 0,318 | 4,07 | 6 | 1 | 0,167 | 0,091 | 0,118 | 6,28 |
| σ54 | referencia 2f | margin ≥ 1 AND dist ≤ 60 | 0,524 | 0,222 | 0,312 | 2,88 | 17 | 1 | 0,059 | 0,091 | 0,071 | 2,22 |
| σ54 | referencia 3f | p ≤ 0,05 AND margin ≥ 1 AND dist ≤ 60 | 0,600 | 0,212 | 0,313 | 3,30 | 15 | 1 | 0,067 | 0,091 | 0,077 | 2,51 |
| σ38 | F1 | margin ≥ 0,5 AND dist ≤ 40 | 0,280 | 0,386 | 0,325 | 1,49 | 247 | 8 | 0,032 | 0,044 | 0,037 | 0,65 |
| σ38 | precisión | margin ≥ 1,25 AND dist ≤ 50 | 0,357 | 0,207 | 0,263 | 1,90 | 82 | 1 | 0,012 | 0,005 | 0,008 | 0,24 |
| σ38 | referencia 2f | margin ≥ 1 AND dist ≤ 60 | 0,314 | 0,249 | 0,278 | 1,67 | 131 | 2 | 0,015 | 0,011 | 0,013 | 0,31 |
| σ38 | referencia 3f | p ≤ 0,05 AND margin ≥ 1 AND dist ≤ 60 | 0,321 | 0,245 | 0,278 | 1,70 | 108 | 1 | 0,009 | 0,005 | 0,007 | 0,19 |

### Lectura

- **σ54:** `margin ≥ 0,5 AND dist ≤ 30` es la mejor regla de dos features por
  F1. En K-12 mejora el F1 (0,333 vs 0,313 de la referencia 3f) y el recall
  (0,242 vs 0,212); en B. subtilis mejora el F1 (0,200 vs 0,077), la precisión
  (0,158 vs 0,067) y el recall (0,273 vs 0,091). La referencia 3f conserva mayor
  precisión en K-12 (0,600 vs 0,533), pero transfiere mucho peor.
- **σ54, variante de precisión:** `margin ≥ 1 AND dist ≤ 30` sube la precisión
  en K-12 a 0,741 (frente a 0,600 de la referencia 3f) y en B. subtilis a 0,167,
  a costa de un recall bajo (0,202 en K-12, 0,091 en B. subtilis).
- **σ38:** la regla elegida por F1 mejora el F1 en K-12 (0,325 vs 0,278) pero en
  B. subtilis cae a 0,037, por debajo del top-1 (0,075); el lift es 0,65. La
  variante de precisión tampoco: 1 TP en B. subtilis. Ninguna regla de dos
  features es adoptable para σ38.

## Qué mejora de verdad y qué no

### Mejora de verdad

- **σ54, regla de dos features `margin ≥ 0,5 AND dist_to_start ≤ 30`.** Es la
  única intervención que mejora el F1 en K-12 y en B. subtilis a la vez, y la
  única que supera claramente al top-1 en B. subtilis (precisión 0,158 vs 0,027;
  F1 0,200 vs 0,048). También supera a las dos referencias en F1 y transferencia.
  La variante `margin ≥ 1 AND dist ≤ 30` es preferible si el objetivo es
  precisión (K-12 P 0,741; B. subtilis P 0,167).
- El recorte del PWM **no** forma parte de esta mejora: la regla usa el PWM
  completo.

### No mejora

- **Recorte al core (σ54 y σ38):** no hay ganancia consistente. En σ54 el
  `joint_k8` gana 0,006 de AUC en K-12 pero pierde 12 puntos de recall de soporte
  y 0,050 de AUC en B. subtilis. En σ38 todas las variantes pierden AUC en K-12;
  `joint_k6` sube la AUC en B. subtilis de 0,276 a 0,344 pero sigue siendo < 0,5.
- **Calibración de z y p:** no transfiere. En σ54 los umbrales F1-óptimos dejan
  0 TP en B. subtilis. En σ38 todos los umbrales calibrados tienen lift < 1.
- **Calibración de margin:** es el único feature simple que transfiere algo en
  σ54 (1 TP), pero con precisión 4,3 %. No es suficiente para una decisión.
- **σ38 en general:** ningún umbral ni regla de dos features supera al top-1 en
  B. subtilis. El problema no es el umbral: la AUC 0,276 del PWM completo indica
  que el ranking está invertido respecto de las etiquetas SigB.
- **`spacer_dev` e `inventory`:** no sirven como features en este análisis.
  `spacer_dev` es 0 en todas las filas de σ54 y σ38 porque el núcleo busca
  únicamente dentro del rango de espaciador permitido; `inventory` es constante
  por genoma (`yes` en K-12, `no` en B. subtilis). Por eso no se incluyeron en las
  reglas.
- **La regla de tres features del contexto (`p ≤ 0,05 AND margin ≥ 1 AND dist ≤
  60`):** reproduce la precisión 0,600/lift 3,30 en K-12 para σ54, pero en
  B. subtilis queda en P 0,067 y F1 0,077, peor que la nueva regla de dos
  features. Para σ38 también transfiere mal (lift 0,19).

## Recomendación

1. **No cambiar el núcleo ni la GUI con este análisis.** La capa 2 debe seguir
   usando el PWM completo: el recorte no mejora y complica la explicación.
2. **σ54:** dejar preparada, fuera del camino por defecto, una regla opcional de
   post-filtrado `margin >= 0,5 AND dist_to_start <= 30` para un modo
   “estricto/precisión”. No activarla por defecto todavía: en B. subtilis son 19
   predicciones y 3 TP (precisión 0,158; IC95 % aproximado 0,055–0,376). Si se
   prioriza precisión sobre recall, la variante es `margin >= 1 AND dist <= 30`
   (K-12 P 0,741; B. subtilis 1/6 TP).
3. **σ38:** no aplicar umbrales derivados del PWM de *E. coli*. Antes de seguir
   calibrando, reemplazar el PWM de σ38 por uno específico de *B. subtilis*
   (SigB; DBTBS/SubtiCyc/BSGatlas) y repetir este análisis. Mientras la AUC en
   B. subtilis sea < 0,5, cualquier umbral es engañoso.
4. **Reporte:** separar siempre “% soportado” (recall del criterio de soporte) de
   la precisión del soporte. El 49,4 % de σ38 en K-12 no significa que el 49,4 %
   de las predicciones sean correctas: la precisión es 16,0 %.
5. **Próximo experimento mínimo:** incorporar el PWM de SigB de *B. subtilis* y
   volver a correr `72_motif_calibration.py` con esa biblioteca. Si el AUC de σ38
   en B. subtilis sube por encima de 0,5, recién ahí tiene sentido calibrar
   umbrales y reglas.

## Límites

- **Tamaño y origen del gold.** K-12 tiene 99 TSS σ54 y 241 σ38; B. subtilis
  tiene 11 σ54 y 182 σ38. Las precisiones de σ54 en B. subtilis son muy
  inestables: 3/19 TP tiene IC95 % aproximado 0,055–0,376; 1/6, 0,030–0,564.
- **El PWM es de *E. coli*.** `data/regulondb/gt/promoter_pwms.tsv` es la
  biblioteca de RegulonDB. El mapeo funcional B → σ38 (SigB) es razonable, pero
  el motivo de SigB no tiene por qué coincidir con RpoS. El AUC 0,276 es
  evidencia de que no coincide en este gold.
- **Calibración sin validación cruzada interna.** El umbral se elige sobre todo
  K-12 y se evalúa en B. subtilis. B. subtilis es held-out para el umbral, pero
  ambos gold son curados y pequeños; además, la selección de reglas prueba
  muchos pares/umbrales, así que el F1 de K-12 está optimistamente sesgado.
- **`dist_to_start` no es una medida independiente.** Es la geometría de la
  mejor alineación del PWM, calculada por el núcleo; puede cambiar con la ventana
  y con la maximización del score. La regla `dist <= 30` es, en parte, una forma
  de exigir la geometría canónica `-24/-12`, no una medida experimental.
- **Recorte operacionalizado por enmascarado.** Se conservan las posiciones
  top-k y se ponen las demás a log-odds 0, sin cambiar anchos ni espaciador. Otras
  formas de recortar (contiguas, renormalizando, reajustando el espaciador)
  podrían dar resultados distintos.
- **Señuelos empíricos.** El z y el p dependen de 200 ventanas genómicas
  aleatorias y de la semilla 17. Se verificó que el PWM completo reproduce los
  conteos de la capa 2 (28/99 y 119/241), pero las colas de p son discretas.
- **No se usó contexto** (expresión, ruta, inventario) para predecir; el análisis
  es solo de motivo/geometría. No se entrenó ningún modelo.

## Reproducibilidad

```bash
.venv/bin/python scripts/sigma/72_motif_calibration.py
.venv/bin/python -m pytest tests/test_sigma_motif_calibration.py -q
```

El script tarda alrededor de 1 minuto (dos genomas, siete variantes de PWM por
sigma, 200 señuelos). Los tests son rápidos (< 2 s) y no corren el análisis
completo.

Salidas generadas:

| Archivo | Contenido |
|---|---|
| `data/sigma/motif_calibration/core_truncation.tsv` | 28 filas: 2 genomas × 2 sigma × 7 variantes, con AUC/P/R/F1 de soporte |
| `data/sigma/motif_calibration/core_truncation.json` | Lo mismo, con la configuración y las posiciones conservadas |
| `data/sigma/motif_calibration/threshold_calibration.tsv` | 12 filas: 2 sigma × 3 features × 2 objetivos, K-12 y B. subtilis |
| `data/sigma/motif_calibration/threshold_calibration.json` | Lo mismo, con la regla y los umbrales |
| `data/sigma/motif_calibration/two_feature_rules.tsv` | 8 filas: reglas elegidas y referencias 2f/3f para cada sigma |
| `data/sigma/motif_calibration/two_feature_rules.json` | Reglas elegidas, referencias y top-10 de candidatos por sigma |
| `data/sigma/motif_calibration/summary.json` | Línea base, hallazgos por sigma, transferencia de cada variante y configuración |

---

_Última modificación: 2026-11-26._
