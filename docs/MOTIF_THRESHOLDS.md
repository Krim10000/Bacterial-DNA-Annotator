# Umbrales por TF y comparación con fondo genómico

Estado: **exploratorio, no calibrado**. Este análisis **no alimenta circuitos** y
**no usa los hits como gold**: el gold son las interacciones curadas de RegulonDB.

- Script: `scripts/structure/37_motif_thresholds.py`
- Tabla completa: `data/benchmark/structural_filters/v4/run/motif_thresholds.tsv`
- Entradas: `motif_hits_ecoli.tsv`, `motif_background_ecoli.tsv`,
  `NetworkRegulatorConfGene.tsv`, `operons.tsv`, `operon_genes.tsv`
- Solo CPU, prioridad baja (`nice -n 19`), ~5 s.

---

## 1. Qué se calculó y qué no

Unidad de evaluación: **operón**, no sitio individual.

1. Universo: los 2544 operones/promotores escaneados por `33_scan_tf_motifs.py`.
2. Positivo por TF: operón que contiene ≥1 gen con interacción curada en
   `NetworkRegulatorConfGene.tsv`. Se usan todos los niveles de confianza
   (C/S/W). Un subconjunto solo con nivel C dejaría 0–3 operones por TF, así
   que no se usa como análisis de sensibilidad (sección 8).
3. Predicción a umbral `t`: el operón tiene ≥1 hit para esa TF con
   `score >= t`. El escaneo emite **un solo hit (el mejor) por operón y TF**
   en ±250 pb del inicio del operón.
4. Métricas: TP/FP/FN, precision = TP/(TP+FP), recall = TP/(TP+FN),
   F1 = 2PR/(P+R). `precision@k` se calcula sobre el ranking de operones por
   score (k = 1, 5, 10).
5. Fondo: 300 ventanas aleatorias de 500 pb, 592 hits (solo GntR/CytR/GalR,
   porque LacI/Zur solo tienen motivo exacto, sin PWM).
6. Umbral "de fondo": el menor `t` con tasa de ventanas de fondo con hit
   ≤ 1 % (no usa el gold). Se reporta como punto operativo alternativo.
7. Estabilidad: jackknife *leave-one-target-out* (LOTO): se recalcula el umbral
   F1 óptimo dejando fuera cada diana; se reporta la fracción de folds que
   coincide con el umbral y el rango.
8. AUC por TF: score del operón (0 si no hay hit) frente a la etiqueta
   RegulonDB, con corrección de empates y p unilateral aproximada.

**No es**: un sitio de unión, una arista TF→gen, ni una probabilidad. Un hit
significa "la PWM puntúa alto en algún punto de la ventana"; nada más.

---

## 2. Dianas conocidas por TF

| TF | pares RegulonDB | genes únicos | operones diana | con ≥1 hit | operones nivel C | hits (todos) |
|---|---:|---:|---:|---:|---:|---:|
| GntR | 12 | 12 | 7 | 6 | 2 | 1756 |
| CytR | 14 | 14 | 11 | 10 | 3 | 2369 |
| GalR | 15 | 10 | 5 | 5 | 2 | 2136 |
| LacI | 3 | 3 | 1 | 0 | 1 | 1 |
| Zur | 7 | 7 | 5 | 1 | 0 | 1 |

GalR tiene 15 pares pero solo 10 genes únicos (RegulonDB repite pares) y 5
operones. Los conjuntos son **muy pequeños**: entre 1 y 11 operones por TF
(5–11 en las tres con PWM). Restringir a nivel C deja 2/3/2/1/0 operones, sin
potencia para repetir el análisis.

Scores del mejor hit por operón diana (0.00 = ningún hit ≥ 5.0):

- **GntR**: gntT 34.52; idnK 17.50; idnD/idnO/idnT/idnR 7.88; edd/eda 7.35;
  yhgH 5.68; nfuA 5.31; gntR/gntK/gntU 0.00.
- **CytR**: nupG 14.70; deoC/deoA/deoB/deoD 12.08; tsx 11.95; aphA 11.94;
  rpoH 11.26; udp 11.10; nupC 10.45; cdd 10.21; ycdZ 8.12; ppiA 5.89;
  cytR/ftsN 0.00.
- **GalR**: galP 24.43; galS 17.21; galR 16.13; galE/galT/galK/galM 8.23;
  mglB/mglA/mglC 5.81.
- **LacI**: lacZ/lacY/lacA 0.00 (el único hit exacto cae en el promotor de
  lacI/mhpR, no en el operón lacZYA).
- **Zur**: znuC/znuB 33.00; znuA/mepM/lpxM, ykgM/ykgO, pliG y zinT 0.00.

---

## 3. Barrido por TF y umbral

Umbrales en unidades de score PWM (no comparables entre PWMs distintas).
`bg rate` = fracción de las 300 ventanas de fondo con ≥1 hit a ese umbral.
`fp rate` = FP / (operones no-diana). La tabla completa (paso 0.5, 61 filas
por TF PWM) está en el TSV.

| TF | umbral | pred | TP | FP | FN | precision | recall | F1 | bg rate | tasa dianas/bg | fp rate | fp rate/bg |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| GntR | 5.0 | 1756 | 6 | 1750 | 1 | 0.34 % | 85.7 % | 0.0068 | 0.4967 | 1.73 | 0.6898 | 1.39 |
| GntR | 10.0 | 307 | 2 | 305 | 5 | 0.65 % | 28.6 % | 0.0127 | 0.0933 | 3.06 | 0.1202 | 1.29 |
| GntR | 14.5 | 36 | 2 | 34 | 5 | 5.56 % | 28.6 % | 0.0930 | 0.0133 | 21.43 | 0.0134 | 1.01 |
| GntR | 15.0 | 28 | 2 | 26 | 5 | 7.14 % | 28.6 % | 0.1143 | 0.0100 | 28.57 | 0.0102 | 1.02 |
| GntR | 16.0 | 19 | 2 | 17 | 5 | 10.53 % | 28.6 % | 0.1538 | 0.0067 | 42.86 | 0.0067 | 1.01 |
| GntR | 17.0 | 8 | 2 | 6 | 5 | 25.00 % | 28.6 % | 0.2667 | 0.0067 | 42.86 | 0.0024 | 0.35 |
| GntR | 20.0 | 3 | 1 | 2 | 6 | 33.33 % | 14.3 % | 0.2000 | 0.0033 | 42.86 | 0.0008 | 0.24 |
| GntR | 24.0 | 1 | 1 | 0 | 6 | 100.00 % | 14.3 % | 0.2500 | 0.0000 | - | 0.0000 | - |
| CytR | 5.0 | 2369 | 10 | 2359 | 1 | 0.42 % | 90.9 % | 0.0084 | 0.7600 | 1.20 | 0.9313 | 1.23 |
| CytR | 10.0 | 861 | 8 | 853 | 3 | 0.93 % | 72.7 % | 0.0183 | 0.1700 | 4.28 | 0.3368 | 1.98 |
| CytR | 14.5 | 79 | 1 | 78 | 10 | 1.27 % | 9.1 % | 0.0222 | 0.0133 | 6.82 | 0.0308 | 2.31 |
| CytR | 15.0 | 52 | 0 | 52 | 11 | 0.00 % | 0.0 % | 0.0000 | 0.0067 | 0.00 | 0.0205 | 3.08 |
| CytR | 16.0 | 23 | 0 | 23 | 11 | 0.00 % | 0.0 % | 0.0000 | 0.0033 | 0.00 | 0.0091 | 2.72 |
| CytR | 17.0 | 5 | 0 | 5 | 11 | 0.00 % | 0.0 % | 0.0000 | 0.0033 | 0.00 | 0.0020 | 0.59 |
| CytR | 20.0 | 0 | 0 | 0 | 11 | - | 0.0 % | 0.0000 | 0.0000 | - | 0.0000 | - |
| CytR | 24.0 | 0 | 0 | 0 | 11 | - | 0.0 % | 0.0000 | 0.0000 | - | 0.0000 | - |
| GalR | 5.0 | 2136 | 5 | 2131 | 0 | 0.23 % | 100.0 % | 0.0047 | 0.7167 | 1.40 | 0.8393 | 1.17 |
| GalR | 10.0 | 433 | 3 | 430 | 2 | 0.69 % | 60.0 % | 0.0137 | 0.1167 | 5.14 | 0.1694 | 1.45 |
| GalR | 14.5 | 27 | 3 | 24 | 2 | 11.11 % | 60.0 % | 0.1875 | 0.0067 | 90.00 | 0.0095 | 1.42 |
| GalR | 15.0 | 20 | 3 | 17 | 2 | 15.00 % | 60.0 % | 0.2400 | 0.0067 | 90.00 | 0.0067 | 1.00 |
| GalR | 16.0 | 11 | 3 | 8 | 2 | 27.27 % | 60.0 % | 0.3750 | 0.0033 | 180.00 | 0.0032 | 0.95 |
| GalR | 17.0 | 7 | 2 | 5 | 3 | 28.57 % | 40.0 % | 0.3333 | 0.0033 | 120.00 | 0.0020 | 0.59 |
| GalR | 20.0 | 2 | 1 | 1 | 4 | 50.00 % | 20.0 % | 0.2857 | 0.0033 | 60.00 | 0.0004 | 0.12 |
| GalR | 24.0 | 2 | 1 | 1 | 4 | 50.00 % | 20.0 % | 0.2857 | 0.0033 | 60.00 | 0.0004 | 0.12 |

Lectura rápida: a umbral 5 las PWMs marcan el 69 % (GntR), 93 % (CytR) y 84 %
(GalR) de los 2544 operones. La precision solo pasa del 10 % cuando quedan
≤27 predicciones (GntR 16–17, GalR 14.5–16), y ahí el recall es 28.6–60 %.
CytR no pasa del 1.3 % en ningún umbral.

---

## 4. Mejor umbral por TF y veredicto de calibración

"Mejor umbral" = el que maximiza F1 **en los mismos datos** (in-sample). No es
un umbral validado. Criterios para declarar un umbral calibrado (todos):

1. ≥10 operones diana;
2. AUC ≥ 0.70 y p < 0.05;
3. F1 ≥ 0.30 en el umbral elegido;
4. LOTO: ≥60 % de los folds eligen el mismo umbral;
5. tasa de fondo en el umbral elegido ≤ 1 %.

| TF | umbral F1 | pred | TP | FP | FN | precision | recall | F1 | P@1 | P@5 | P@10 | AUC | p AUC | LOTO coincide | rango LOTO | umbral fondo 1 % | calibrado |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|---:|---:|---|
| GntR | 17.0 | 8 | 2 | 6 | 5 | 25.0 % | 28.6 % | 0.267 | 1.00 | 0.40 | 0.20 | 0.606 | 0.162 | 0.86 | 17.0–21.5 | 15.0 | **no** |
| CytR | 14.5 | 79 | 1 | 78 | 10 | 1.3 % | 9.1 % | 0.022 | 0.00 | 0.00 | 0.00 | 0.649 | 0.043 | 0.91 | 11.0–14.5 | 15.0 | **no** |
| GalR | 16.0 | 11 | 3 | 8 | 2 | 27.3 % | 60.0 % | 0.375 | 0.00 | 0.20 | 0.20 | 0.781 | 0.015 | 0.60 | 16.0–19.0 | 14.5 | **no** |
| LacI | exacto 21 | 1 | 0 | 1 | 1 | 0.0 % | 0.0 % | 0.000 | 0.00 | - | - | - | - | - | - | - | **no** |
| Zur | exacto 33 | 1 | 1 | 0 | 4 | 100 % | 20.0 % | 0.333 | 1.00 | - | - | - | - | - | - | - | **no** |

Para LacI/Zur el "umbral" es el largo de la secuencia exacta (todo o nada); no
hay barrido de score ni fondo comparable.

### GntR — sobreajustado

- 7 dianas (12 pares), 6 con hit. F1 óptimo 17.0: 2 TP (gntT 34.52 e idnK
  17.50) y 6 FP → precision 25 %, recall 28.6 %.
- **Inestable**: 6/7 folds LOTO dan 17.0, pero al quitar idnK el óptimo salta a
  21.5 (solo queda gntT como TP). El umbral lo definen 2 hits.
- AUC 0.606 (p = 0.162): no separa dianas de no-dianas.
- A 24.0 queda 1 hit (gntT) con precision 100 % y recall 14.3 %; no es un
  umbral, es una anécdota.

### CytR — inestable y sin señal en el umbral elegido

- 11 dianas (14 pares), 10 con hit. F1 óptimo 14.5: 1 TP (nupG 14.70) y 78 FP
  → precision 1.3 %, recall 9.1 %, F1 0.022.
- **Cuchillo**: a 15.0 el TP desaparece (0 TP / 52 pred). El LOTO "coincide" en
  10/11 folds, pero el fold que quita nupG baja el umbral a 11.0: un solo gen
  sostiene la elección.
- AUC 0.649 (p = 0.043, limítrofe). La señal de enriquecimiento está en t≈10
  (p binomial 7e-5), no en 14.5 (p = 0.14): el umbral de F1 tira la señal.
- Es la TF con peor relación precision/recall; su regulación depende de
  cooperatividad con CRP, contexto que un PWM aislado no captura.

### GalR — el más prometedor, pero n = 5

- 5 dianas (15 pares, 10 genes). F1 óptimo 16.0: 3 TP (galP 24.43, galS 17.21,
  galR 16.13) y 8 FP → precision 27.3 %, recall 60 %, F1 0.375.
- AUC 0.781 (p = 0.015): la mejor separación de las tres.
- **Inestable en el umbral**: LOTO 3/5 folds en 16, el resto en 17 y 19; rango
  16–19. Con 5 dianas no se puede calibrar.
- El hit de mayor score (33.79, operón modEF) **no** es diana conocida; el
  ranking por score no equivale a ranking por evidencia.

### LacI — no evaluable como clasificador

- 1 operón diana (lacZYA), 0 hits. El único hit exacto (21 pb) cae en el
  promotor de lacI/mhpR, no en lacZYA → se cuenta FP.
- Sin PWM, sin barrido, sin fondo: no hay umbral que estimar.

### Zur — 1 hit, sin fondo

- 5 dianas (7 pares), 1 hit: contacto exacto de PDB en znuCB (score 33) →
  precision 100 %, recall 20 %.
- No hay PWM ni fondo de Zur; no hay barrido ni AUC.

**Ningún TF cumple los cinco criterios.** GntR falla n, AUC, p y F1; CytR falla
AUC, F1 y tasa de fondo; GalR solo falla n (5 < 10); LacI/Zur fallan por
construcción (exacto, 1 hit). Todos quedan como **no calibrados**.

---

## 5. Comparación con el fondo genómico

Fondo (`34_motif_background.py`): 300 ventanas de 500 pb, 592 hits. Las tasas
de la tabla son al umbral mínimo 5.0.

| TF | hits fondo | ventanas con hit | tasa/ventana | tasa sin promotor | cerca de promotor (±250 pb) | idénticos a un hit real | score máx fondo |
|---|---:|---:|---:|---:|---:|---:|---:|
| GntR | 149 | 149 | 0.497 | 0.347 | 45 | 35 | 20.51 |
| CytR | 228 | 228 | 0.760 | 0.523 | 71 | 56 | 18.14 |
| GalR | 215 | 215 | 0.717 | 0.497 | 66 | 55 | 24.43 |
| total | 592 | - | - | - | 182 | 146 | - |

Hallazgos:

1. **El fondo no es un negativo limpio.** 182/592 hits (30.7 %) caen a ≤250 pb
   de un promotor escaneado y 146/592 (24.7 %) son el **mismo hit** (misma TF,
   coordenada y secuencia) que ya aparece en `motif_hits_ecoli.tsv`. El máximo
   de GalR en el fondo (24.43, posición 3088175) es exactamente el hit real del
   promotor de galP: es un verdadero sitio GalR, no ruido. La tasa de fondo
   está inflada por regiones que el escaneo también evalúa.
   La columna "tasa sin promotor" excluye los hits a ≤250 pb de un promotor y
   es la referencia más limpia: 0.347 / 0.523 / 0.497.
2. **Las dianas conocidas sí están enriquecidas en la cola del score.** La tasa
   de detección de dianas supera la del fondo: 42.9× (GntR, t=16–17), 180×
   (GalR, t=16), 6.8× (CytR, t=14.5). El p binomial (dianas detectadas vs tasa
   de fondo) es 9e-4 para GntR, 3.7e-7 para GalR; para CytR es 7e-5 en t=10 y
   no significativo en t=14.5.
3. **Los operones no-diana se comportan como el fondo.** En los umbrales
   elegidos, `fp rate/bg` va de 0.35 (GntR) a 2.3 (CytR); en todo el barrido,
   de 0.12 a 3.1. No hay una separación global promoter-vs-genoma que suba la
   precision: en GntR t=15–16 la tasa de FP en no-dianas (0.67–1.02 %) es
   prácticamente la del fondo (0.67–1.00 %; ratio 1.01–1.02).
4. **La precision la fija el número de tests, no el score.** Con 2539
   no-dianas (GalR), una tasa de fondo del 0.33 % en t=16 implica ~8 FP
   esperados; por eso, incluso con 3 TP, la precision máxima ronda el 27 %.
5. **El fondo de 300 ventanas no tiene resolución para calibrar el espacio de
   búsqueda.** Para un FWER del 5 % sobre 2544 tests haría falta una tasa
   por-test < 0.05/2544 ≈ 2e-5. La tasa no nula más pequeña medible con 300
   ventanas es 1/300 ≈ 3.3e-3, ~170× más grande. Con este fondo solo se puede
   afirmar "≤1 % por ventana", no "≤1 % por operón con FWER".

Punto operativo alternativo (umbral de fondo ≤1 %, **sin usar el gold**):

| TF | umbral fondo | pred | TP | FP | precision | recall | F1 |
|---|---:|---:|---:|---:|---:|---:|---:|
| GntR | 15.0 | 28 | 2 | 26 | 7.1 % | 28.6 % | 0.114 |
| CytR | 15.0 | 52 | 0 | 52 | 0.0 % | 0.0 % | 0.000 |
| GalR | 14.5 | 27 | 3 | 24 | 11.1 % | 60.0 % | 0.188 |

Controlar el fondo al 1 % deja a CytR sin ningún TP. No existe un umbral que
sea a la vez defendible contra el fondo y útil para recuperar dianas.

---

## 6. Estabilidad: ¿estable o sobreajustado?

| TF | n dianas | F1 | LOTO | AUC (p) | diagnóstico |
|---|---:|---:|---|---:|---|
| GntR | 7 | 0.267 | 0.86 (17.0–21.5) | 0.606 (0.162) | **sobreajustado**: lo definen 2 hits |
| CytR | 11 | 0.022 | 0.91 (11.0–14.5) | 0.649 (0.043) | **inestable de facto**: 1 hit sostiene el umbral; F1 ~0 |
| GalR | 5 | 0.375 | 0.60 (16.0–19.0) | 0.781 (0.015) | **no calibrable**: señal real, n insuficiente |
| LacI | 1 | - | - | - | no evaluable |
| Zur | 5 | 0.333 | - | - | 1 hit, sin fondo |

Matices:

- El acuerdo LOTO alto de CytR (0.91) es engañoso: un solo fold cambia 14.5 →
  11.0 y multiplica las predicciones por 7. Con n pequeño, la "estabilidad"
  modal no mide robustez.
- El umbral F1 óptimo de GntR (17.0) y GalR (16.0) cae donde quedan 2–3 TP:
  quitar una diana mueve el umbral varios puntos.
- El umbral de F1 se elige y se evalúa con las mismas etiquetas. No hay holdout
  posible con 5–11 positivos; el LOTO es el único control y es débil.
- Ningún umbral debe transferirse a otra TF ni a otro genoma: los scores PWM
  dependen del ancho y de la información del motivo.

---

## 7. Un hit no es una arista TF→gen

Este análisis refuerza la conclusión de `docs/MOTIF_VALIDATION.md`, con casos
concretos:

- **LacI**: el único hit exacto (`AATTGTTATCCGCTCACAATT`, score 21) está a
  106 pb del inicio del operón lacI/mhpR. Es el operador lac O1 en el promotor
  de lacI, biológicamente plausible como autorregulación. Pero el gold
  (RegulonDB conf-gene) solo lista lacZ/lacY/lacA, así que el pipeline lo
  cuenta **FP** y el operón lacZYA queda **FN**. Un hit correcto puede ser FP
  por definición del gold, y una arista conocida puede no tener hit.
- **Zur**: el contacto exacto de PDB acierta 1 de 5 dianas (znuCB). Precision
  100 % con n = 1 no valida nada.
- **GalR**: el hit de mayor score (33.79, modEF) no es diana; el de galP
  (24.43) sí. El ranking por score no es un ranking de aristas.
- Además, los hits se asignan a operones por vecindad (±250 pb): 477/6263
  hits (7.6 %) caen dentro de la ventana de ≥2 inicios de operón, y el score
  es el máximo de la ventana, no un sitio puntual. La asignación operón→hit es
  ambigua en esos casos.

Por tanto:

> Un hit es una **hipótesis de sitio**, no una arista TF→gen ni una prueba de
> regulación. No se usa como gold ni se inyecta en circuitos.

Nota de terminología: en `docs/MOTIF_VALIDATION.md` la columna "precision @5"
es en realidad **precision en el umbral de score 5** (TP/n_pred): GntR 6/1756 =
0.34 %, CytR 10/2369 = 0.42 %, GalR 5/2136 = 0.23 %. No es `precision@5` de un
ranking. Aquí se reportan las dos cosas por separado (`precision` por umbral y
`precision_at_1/5/10` en el TSV).

---

## 8. Limitaciones

1. **n mínimo**: 1–11 operones diana por TF (5–11 en las tres con PWM); 0–3
   si se restringe a nivel C. No alcanza para calibrar ni para estimar un
   umbral con intervalo.
2. **Un hit por operón y TF**: el escaneo guarda solo el mejor hit en ±250 pb;
   no hay sitios múltiples, ni distancia al TSS, ni orientación funcional.
3. **Solo promotores**: 2544 regiones, no todo el genoma ni todos los
   interespacios. El fondo sí es genómico, así que la comparación mezcla
   espacios distintos (aunque ambos son ~500 pb).
4. **Umbral mínimo 5.0**: el escaneo corta en 5.0; los umbrales <5 no son
   observables. 5.0 es el mínimo del pipeline, no un umbral biológico.
5. **Fondo contaminado y de baja resolución**: 30.7 % de sus hits caen en
   ventanas de promotores escaneados y 24.7 % son hits idénticos; 300 ventanas
   solo resuelven tasas ≥3.3e-3. No sirve para FWER genómico.
6. **Fondo solo para 3 TF**: LacI/Zur no tienen PWM (motivo exacto) y no tienen
   comparación con fondo.
7. **Gold incompleto y heterogéneo**: RegulonDB conf-gene mezcla evidencia
   C/S/W, no incluye autoregulación de LacI y no tiene por qué estar completo.
   El "FP" puede ser un sitio real fuera del gold.
8. **Definición de operón**: depende de `operons.tsv`; otras definiciones
   cambian los positivos (p. ej. lacI vs lacZYA, galR como operón propio).
9. **F1 in-sample**: el umbral se elige con las mismas etiquetas que se evalúan;
   el LOTO es un control débil con n = 5–11 y no corrige el sesgo de selección.
10. **p-valores aproximados**: AUC con aproximación normal y n pequeño;
    p binomial asume independencia entre dianas y una tasa de fondo común.
    No hay corrección por múltiples umbrales/TF.
11. **Sin conservación, sin estructura, sin contexto**: no se usa filogenia,
    ni geometría del sitio, ni cooperatividad (CytR-CRP, GalR dímero).
12. **Scores no comparables entre TF**: no son probabilidades ni bits; el
    umbral de una TF no se transfiere a otra.

---

## 9. Archivos y reproducibilidad

```bash
# solo CPU, prioridad baja; ~5 s
nice -n 19 python3 scripts/structure/37_motif_thresholds.py
```

Salidas:

- `data/benchmark/structural_filters/v4/run/motif_thresholds.tsv` — 185 filas:
  61 umbrales × 3 TF PWM (paso 0.5, 5.0–35.0) + 2 filas de modo exacto
  (LacI, Zur). Columnas: TP/FP/FN, precision/recall/F1, precision@1/5/10,
  fondo (rate, rate sin promotor, FP rate, folds, p binomial), AUC, LOTO,
  veredicto y razones.
- Resumen por TF en JSON por stdout (conteos, umbral F1, umbral de fondo,
  dianas con score, top hits, contaminación del fondo).

El script no importa ni modifica `33_scan_tf_motifs.py` ni
`34_motif_background.py`, no toca el benchmark principal y no escribe fuera de
`data/benchmark/structural_filters/v4/run/motif_thresholds.tsv`.

## 10. Conclusión

> Las PWMs recuperan parte de las dianas curadas (GalR 60 % a score ≥16,
> GntR 29 % a ≥17, CytR 9 % a ≥14.5), pero **ningún umbral por TF es
> calibrado**: n = 5–11, AUC 0.61–0.78, F1 0.02–0.38, LOTO frágil y fondo
> contaminado. La mejor precision alcanzable con recall razonable es 27 %
> (GalR), y ese umbral lo definen 3 hits.
>
> Un hit sigue siendo una hipótesis de sitio, **no una arista TF→gen**.
> No se alimenta circuitos y los hits no se usan como gold. Para avanzar haría
> falta: escaneo de todos los interespacios, ventana posicional respecto al TSS,
> conservación, modelo de especificidad (no solo PWM) y un fondo independiente
> con suficiente resolución.

## Corrección de anclaje

Los umbrales de este documento se recalcularon con:

```text
motif_hits_ecoli_fixed.tsv
```

Mejor F1 in-sample:

| TF | umbral | TP/FP/FN | precision | recall | F1 |
|---|---:|---|---:|---:|---:|
| GntR | 21,0 | 2/0/5 | 1,000 | 0,286 | 0,444 |
| CytR | 17,5 | 2/5/9 | 0,286 | 0,182 | 0,222 |
| GalR | 20,5 | 2/0/3 | 1,000 | 0,400 | 0,571 |
| LacI | 21 | 1/0/0 | 1,000 | 1,000 | 1,000 |
| Zur | 33 | 2/0/3 | 1,000 | 0,400 | 0,400 |

Siguen siendo n=1–11 dianas. No calibrado.
El archivo actualizado es `motif_thresholds_fixed.tsv`.

---

_Última modificación: 2026-11-27._
