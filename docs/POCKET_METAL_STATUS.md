# Estado de la hipótesis "muchos pockets son sitios metálicos"

> **Módulo:** la lectura por bolsillo de esta evidencia está en
> [`modules/pocket_metals`](../modules/pocket_metals/README.md). Este documento
> conserva la investigación y el veredicto científico.

> **Fecha:** 2026-11-27. **Insumos:** Fase 2 A (bases curadas) y Fase 2 B
> (herramientas locales CPU). **Integración:** `pocket_multievidence.tsv`.
>
> **Veredicto corto:** la hipótesis **no queda confirmada** con la evidencia
> actual. La geometría de BioMetAll no separa metales de controles
> (45,0 % vs 42,9 % de pockets con sitio) y el join curado solo es posicional en
> 1 pocket. Hay una señal débil a nivel de residuo (3,8× de enriquecimiento),
> pero con 9 % de precisión. No se sube el score por BioMetAll.

---

## 1. Qué se ejecutó

### 1.1 Datos curados (agente A)

| Métrica | Valor |
|---|---:|
| Descarga | 164 MB (MetalPDB flat + esferas, BioLiP3, SIFTS, UniProt, CCD) |
| Residuos de metal | 421 en 60 accesiones (296 únicos) |
| Fuentes | UniProt 233 (55 acc.) · MetalPDB 127 (4) · BioLiP 61 (3) |
| Iones | Zn 154 · Na 90 · Ca 78 · Mn 51 · Mg 28 · Sr 15 · Ni 5 |
| Pockets con metal curado (join posicional) | **1 / 12.371** (`P77539`, Zn) |

El límite no es la base de datos: es el **mapeo estructura↔UniProt**
(ver `docs/STRUCTURE_IDENTITY_CRITERION.md`). Solo 10 estructuras permiten join
posicional; los ceros son dato faltante.

### 1.2 BioMetAll (agente B, CPU)

| Métrica | Valor |
|---|---:|
| Estructuras | 72 (24 con metal AlphaFill, 33 controles, 15 referencia curada) |
| Sitios | 2.644 |
| Filas residuo | 8.870 |
| Sitios mapeados a P2Rank | 1.505 (56,9 %) |
| Pockets con ≥1 sitio | **182 / 423 (43,0 %)** |
| Coste | mediana 101 s, media 191 s, máx 1.076 s/estructura; RAM pico 2,5 GB |
| Lote | 3,81 h CPU en 1 h 45 min de reloj (3 workers × 3 cores) |
| Proyección 275 | ~4 h de reloj con 3 workers |

### 1.3 Test de discriminación

| Comparación | Resultado |
|---|---:|
| Pockets con sitio en estructuras **con metal** | 45,0 % |
| Pockets con sitio en **controles** | 42,9 % |
| **Diferencia** | **+2,1 puntos (nula)** |
| Recall de residuos curados | 38,4 % vs línea base 10,1 % (**3,8×**) |
| Precisión | 9,0 % |
| MetalPDB | 9/11 (82 %) |
| UniProt | 24/75 (32 %) |
| Solo sitios `high` | recall 15,1 % |

Lectura: BioMetAll detecta **preorganización de backbone**, no especificidad
metálica. Acierta más que el azar en residuos curados, pero no distingue un
pocket metálico de un control.

---

## 2. Herramientas descartadas o pendientes

| Herramienta | Estado | Motivo |
|---|---|---|
| **AllMetal3D** | **descartada** | bloquea CPU por diseño; con 3 parches tardó >17 min en la estructura más pequeña ⇒ >78 h para 275 |
| **LMetalSite** | **instalada y smoke test OK** | Python 3.8.20 + torch 1.7.1 + ProtT5 11,28 GB; licencia **CC BY-NC-ND 4.0**; 5 secuencias en 221 s, pico 19,7 GB RAM; ver §7 |
| **MIB2 / IonCom / COACH** | **no enviadas** | web-only, cola; reservadas para validar 10–20 casos a mano |
| **MetalNet / MetalTrans** | no probadas | MSA pesada / puntúa mutaciones, no sitios |

---

## 3. Cómo entra en el pipeline

`scripts/sigma/126_pocket_multievidence.py` produce
`data/sigma/structures/pocket_multievidence.tsv`:

- `metal` **solo** si hay metal curado y `curated_join_allowed=True`;
- BioMetAll y LMetalSite entran como **`metal_weak`**, sin subir el score;
- `allosteric` solo si PASSer y AlloPred están `high` **y** hay consenso
  estructura-level; un solo método queda como `allosteric_candidate`;
- `ligand` es AlphaFill a nivel proteína;
- `evidence_tier` A/B/C/D con D = pLDDT local bajo.

Resultado del corte:

| tier | pockets |
|---|---:|
| A | 211 |
| B | 239 |
| C | 10.297 |
| D | 1.624 |

| clase primaria | pockets |
|---|---:|
| `metal` (curado) | 1 |
| `catalytic` | 386 |
| `allosteric` | 10 |
| `allosteric_candidate` | 90 |
| `metal_weak` (BioMetAll ∪ LMetalSite) | **1.176** |
| `ligand` | 78 |
| `unknown` | 10.630 |

Con clase `metal_weak` hay **1.438 pockets** (BioMetAll 182, LMetalSite
1.326, solape 70). Los tiers no cambian: la evidencia débil no sube a A/B.
LMetalSite ya está corrido sobre las **2.187** estructuras, no solo las 275.

---

## 4. Opciones para cerrar la hipótesis

| Opción | Coste | Qué aporta | Riesgo |
|---|---|---|---|
| **A. MIB2 en 18 casos** (9 aciertos + 9 fallos de BioMetAll) | 1–2 días manual, 0 instalación | contraste independiente homolog-based | web-only, lento, sesgo de plantillas |
| **B. LMetalSite local** | ya instalada + 11,3 GB | predictor sequence-based, residuo-level; 275 en ~2,5-3,5 h CPU | licencia CC BY-NC-ND; RAM 19,7 GB pico |
| **C. MetalNet** | incierto | coevolución, proteoma | MSA pesada, no probado |
| **D. Parar la línea metal** | 0 | no gastar más sin señal | deja la sospecha sin resolver |

**Recomendación actualizada:** LMetalSite está instalada y acierta en `P77539`
(7/7), pero la validación de 57 **no muestra enriquecimiento** (14,0 % metal vs
18,7 % control; estructuras 54,2 % vs 87,9 %, p=0,0063 en contra). No correr las
275 como validación. Opciones: (a) construir un negativo real (anotación
UniProt/MetalPDB ausente y sin AlphaFill), (b) validar 18 casos con MIB2, o
(c) usar LMetalSite solo como **mapa de candidatos** (evidencia débil) y no
como prueba.

---

## 5. Lo que no se toca

- No se borran tablas ni estructuras.
- `pocket_metal_curated.tsv` y `metal_reference.tsv` se conservan con su
  advertencia de identidad.
- BioMetAll se queda como evidencia débil; no se convierte en `metal`.
- No se envió nada a servicios web.

---

## 6. Smoke test de LMetalSite (5 secuencias)

Instalado en `.scratch/venvs/lmetalsite` (Python 3.8.20, torch 1.7.1,
transformers 4.17) y ejecutado con el wrapper
`scripts/structure/29_lmetalsite_predict.py` sobre 5 secuencias:

| Métrica | Valor |
|---|---:|
| Secuencias | 5 |
| Tiempo | **221 s** |
| Pico de RAM | **19,7 GB** (sin swap) |
| CPU media | 171 % |
| `low_cpu_mem_usage` | no disponible (exige torch≥1.9); se cargó sin él |

Resultados:

| Secuencia | Predicciones | Lectura |
|---|---|---|
| `P77539` | Zn en 39, 61, 62, 92, 95, 98, 106, 157 | **7/7 residuos Zn curados** (recall 100 %) |
| `O32133` | Zn/Mn en 12, 14, 48, 81, 179, 202, 204 | incluye los residuos catalíticos de la metalofosfoesterasa (14, 48, 81, 179, 202) |
| `P0AAW3` | 11, 44, 138, 172, 238 | coincide con residuos catalíticos (44, 138, 172, 238) |
| `P0AF57` | ninguna | control sin metal |
| `O06484` | 106, 108, 258 | 3 posiciones |

El smoke test **sí separa** los casos conocidos, a diferencia de BioMetAll. La
proyección a 275 es ~2,5-3,5 h en este equipo (no 20 min: el benchmark del
README es de hardware de servidor). El pico de 19,7 GB deja poco margen: hay
que correrlo sin otras aplicaciones pesadas.

Archivos: `data/sigma/structures/lmetalsite_smoke_predictions.csv` y
`lmetalsite_smoke_summary.json`.

---

## 7. Validación de 57 (24 con metal AlphaFill + 33 controles)

| Métrica | Valor |
|---|---:|
| Secuencias | 57 |
| Tiempo | **998 s** (16,6 min) |
| Pico de RAM | **18,65 GB** (sin swap) |
| CPU media | 323 % |

### Pockets (P2Rank) con ≥1 residuo predicho

| grupo | con sitio | sin sitio | % |
|---|---:|---:|---:|
| metal AlphaFill | 18 | 111 | **14,0 %** |
| control (sin metal AlphaFill) | 47 | 205 | **18,7 %** |

Fisher: **p = 0,31** (sin diferencia; los controles tienen algo más).

### Estructuras con ≥1 sitio

| grupo | con sitio | sin sitio | % |
|---|---:|---:|---:|
| metal | 13 | 11 | **54,2 %** |
| control | 29 | 4 | **87,9 %** |

Fisher: **p = 0,0063**, en la dirección **contraria** a la hipótesis.

### Por tipo de ion

| subgrupo | n | predichos/100 aa |
|---|---:|---:|
| metal funcional (Zn/Fe/Mn/Ni/Co…) | 18 | 2,52 |
| ion estructural (Na/Ca/Mg/K) | 6 | 0,52 |
| control | 33 | 3,58 |

### Referencia curada: no evaluable en este set

De las 57, cinco tenían filas en `metal_reference.tsv`, pero **ninguna es
posicional** (`curated_join_allowed=False`; identidad 0,27–0,45). El analizador
las excluye: **0 estructuras con referencia posicional**, recall no calculable.
El 46,4 % de recall que se vio en una primera pasada era un artefacto de mapeo
posicional inválido y **queda retirado**. La única validación posicional válida
sigue siendo el smoke test de `P77539` (7/7 Zn).

### Lectura

- LMetalSite **funciona** y recupera el sitio Zn curado de `P77539` (7/7); es
  mucho mejor que BioMetAll en ese caso.
- Pero **no separa** el set AlphaFill del set control: los controles tienen más
  predicciones. La causa más probable es que el set control **no es un negativo
  real** (ausencia de ion en AlphaFill ≠ no unir metales) y que LMetalSite
  predice unión metálica en muchas proteínas.
- Los iones estructurales (Na/Ca/Mg) muestran menos señal (0,52/100 aa), como
  se espera de sitios poco codificados en secuencia.
- **No se debe correr las 275 como validación**: no hay etiqueta limpia contra
  la que comparar. Sí puede correrse como **mapa de candidatos** (evidencia
  débil), no como prueba.

---

## 8. Validación posicional 10 (la única limpia)

Set: `P77539` (metal, identidad posicional) + los **9 `strict` negativos**
(todos posicionales). 10 secuencias en 202 s, pico 19,3 GB.

| Métrica | Valor |
|---|---:|
| `P77539`: residuos Zn curados recuperados | **7/7** (recall 100 %) |
| `P77539`: precisión | **87,5 %** (7/8) |
| `P77539`: enriquecimiento vs azar | **44,8×** |
| Negativos con ≥1 sitio | **2/9** estructuras (Q7U6V8, Q8XIK5) |
| Negativos: pockets con sitio | **4/64 (6,2 %)** |
| Pockets metal vs control | 20,0 % vs 6,2 % (p=0,32; n=1 positivo) |
| Estructuras metal vs control | 100 % vs 22,2 % (p=0,30) |

Es el único test **residuo a residuo válido** (identidad posicional en los 10).
El n es pequeño (1 positivo), así que el p-valor no es concluyente; la señal es
direccional y coherente: el positivo se recupera entero y los negativos casi no
tienen sitios. Archivos: `lmetalsite_positional10_*`.

---

## 9. Set negativo (ausencia de evidencia)

`scripts/sigma/128_metal_negative_set.py` construye tres niveles sobre las
2.187 estructuras:

| nivel | n | condición |
|---|---:|---|
| `strict` | **9** | identidad posicional + sin metal curado + sin metal AlphaFill + sin ligando + sin keyword |
| `clean` | **2.059** | sin metal curado + sin metal AlphaFill + sin ligando + sin keyword |
| `broad` | **2** | sin metal curado + sin metal AlphaFill + sin keyword; puede tener otros ligandos |

Excluidas: 60 con metal curado, 24 con metal AlphaFill y 34 con palabra clave
de metal (con solapamientos: 117 estructuras fuera).

`strict` (identidad posicional, el único set válido para comparar residuo a
residuo):

```text
O51073 P0ADU9 P26834 P39357 P64543 Q5KWV8 Q6APL9 Q7U6V8 Q8XIK5
```

**No es un negativo demostrado**: es ausencia de evidencia. `clean`/`broad` no
exigen identidad posicional y sirven para priorizar, no para validar. Detalle
en [`POCKET_METAL_NEGATIVE_SET.md`](POCKET_METAL_NEGATIVE_SET.md).

---

## 10. Cruce de candidatos LMetalSite (1.326)

`scripts/sigma/130_lmetalsite_candidates.py` cruza los 1.326 pockets con
`has_lmetalsite_site=True` contra catálisis y alostería:

| categoría | pockets |
|---|---:|
| `catalitico` | 121 |
| `catalitico+alosterico` | 114 |
| `solo_metal` | 1.081 |
| `alosterico` | 10 |

| prioridad | pockets |
|---|---:|
| high | **129** |
| medium | 469 |
| low | 728 |

El subset **high sigue siendo 129** (las 275 con catálisis/alostería);
lo nuevo son 1.081 pockets `solo_metal` de estructuras sin esa evidencia.
Top: Q9ZFU6 p2 (Zn, 0.998, cat 3), P76162 p3 (Mn/Zn, cat 3), P76463 p1
(cat 6), P10426 p1 (cat+alostérico, tier A), Q57517 p1 (Ca/Mg/Mn/Zn), O35045
p1 (alostérico), O31596 p1 y P73079 p1 (cat+alostérico).

Archivos: `lmetalsite_candidates.tsv` (1.326 filas), su summary y
[`POCKET_LMETALSITE_CANDIDATES.md`](POCKET_LMETALSITE_CANDIDATES.md).

---

## 11. MIB2: estado (2026-11-28 14:55)

- **8/18 con resultados**: O32133, P0AAW3, P38423, Q60344, O35045,
  Q4L3L8, O51044 y P94396 (18 iones, 4.752 sitios).
- **10/18 enviadas**: se suman los controles **P9WKQ4** y **Q60348**
  (`bg=Submit successfully`); resultados aún en cola.
- **8 bloqueadas**: quedan Q57597, Q58769, P40982, P77318, P9WLT2,
  P67700, Q99342 y Q9ZFU6. El servidor aceptó 2 controles al abrirse la
  ventana (14:29-14:42) y cortó al tercero; el patrón encaja con un cupo de 8
  trabajos por ventana de 24 h. Reintentos parados; las 8 quedan en
  `mib2_unconfirmed.tsv`.
- Sitios por ion (total 4.752): Cd²⁺, Zn²⁺ y Cu⁺ dominan; el resto <300.

### Comparación MIB2 vs LMetalSite/BioMetAll (5 estructuras)

| Métrica | Valor |
|---|---:|
| Residuos MIB2 | 1.320 (106–242 por proteína) |
| Residuos LMetalSite cubiertos | **44/44 (100 %)** |
| Residuos BioMetAll cubiertos | **192/332 (58 %)** |
| Pockets con MIB2 | **57/58** |
| Pockets con LMetalSite | 8/58 |
| Jaccard MIB2–LMetalSite | 0–0,075 |

MIB2 es un **superset**: cubre todo LMetalSite y la mayoría de BioMetAll, pero
predice cientos de residuos. No discrimina ni sirve como prueba de
especificidad; sí como chequeo de recall. Además, las 5 completadas son todas
positivas (no se enviaron controles), así que no hay test de falsos positivos.
Detalle: `mib2_compare.tsv`, `mib2_compare_summary.json`,
[`POCKET_MIB2_COMPARISON.md`](POCKET_MIB2_COMPARISON.md).

### Confiabilidad preliminar (2026-11-28)

- **MIB2**: 8 positivos, **0 controles** completados → la tasa real de falsos
  positivos **no es estimable**. Como proxy: cubre 44/44 residuos LMetalSite
  (100 %) y 192/332 de BioMetAll (58 %), pero solo 281/1.320 residuos (21 %)
  corresponden a iones que AlphaFill sí tiene, y cubre 57/58 pockets. Es un
  superset, no un discriminador.
- **LMetalSite**: en los 9 negativos estrictos, 3/9 estructuras con algún
  residuo, 2/9 con sitio en pocket, 4/64 pockets y **12/2.630 residuos
  (0,46 %)**; `P77539` 7/7, precisión 87,5 %, 44,8×. n pequeño.
- **BioMetAll**: no evaluable en los 9 estrictos (su tabla solo cubre 72
  accesiones del set de metales).
- Para FP/FN reales de MIB2 faltan los **9 controles** + Q9ZFU6, que se pueden
  enviar en las próximas ventanas de 8/día.

Detalle: [`POCKET_RELIABILITY_PRELIM.md`](POCKET_RELIABILITY_PRELIM.md).

---

## 12. Pipeline v3 implementado (2026-11-28)

`scripts/sigma/134_pocket_metal_v3.py` aplica las reglas de
[`POCKET_PIPELINE_V3.md`](POCKET_PIPELINE_V3.md):

| Nivel | Pockets |
|---|---:|
| confirmed | 1 |
| strong | 394 |
| moderate | 343 |
| weak | 770 |
| none | 10.863 |

| Prioridad | Pockets |
|---|---:|
| P1 | 1 |
| **P2** | **113** |
| P3 | 143 |
| P4 | 196 |
| P5 | 1.055 |

- **453 candidatos P1–P4** en `metal_candidates_v3.tsv`.
- Clases: metal_catalytic 95, metal_both 85, metal_allosteric 7,
  metal_only 550, metal_weak 770.
- GUI: `metal_evidence_level`, `candidate_priority`, `candidate_class`,
  `functional_support`, `lmetalsite_n_residues`, `lmetalsite_metals`, con
  filtros “Evidencia metálica” y “Prioridad metálica”.
- MIB2 no entra como evidencia positiva; sigue en 10/18 enviadas
  (controles P9WKQ4 y Q60348).

---

## 13. Coordinación + conservación (136)

`scripts/sigma/136_coordination_conservation.py` se corrió en dos escalas:

| Conjunto | Pockets | Proteínas | Genomas | A | B | C |
|---|---:|---:|---:|---:|---:|---:|
| P2 | 113 | 105 | 85 | **6** | 106 | 1 |
| **P1–P4** | **453** | **369** | **196** | **31** | 408 | 14 |

- Clases en P1–P4: Cys/His (Zn/Ni/Co-like) 103, O-rich (Ca/Mg) 125,
  mixed 225.
- 313 pockets con ≥2 Cys/His; 345 con ≥4 O-dadores.
- Conservación con DIAMOND contra `all_proteomes` (1.337.745 secuencias);
  hasta 20 homólogos; se exige **n≥3** para A.
- A en P2: P9WLH6, Q68XF0, Q04223, O31432, Q8CQE3, P73341.

Es plausibilidad, no prueba: un CxxC no confirma metal y la conservación puede
reflejar plegamiento. Salidas: `coordination_conservation_p1p4.tsv` y
[`POCKET_COORDINATION_CONSERVATION_p1p4.md`](POCKET_COORDINATION_CONSERVATION_p1p4.md).

---

## 14. Contexto genómico/funcional (137)

`scripts/sigma/137_functional_context.py` analiza los **453 P1–P4**:

| Prioridad | Pockets |
|---|---:|
| A | **19** |
| B | 16 |
| C | 418 |

| Clase funcional | Pockets |
|---|---:|
| hypothetical | 329 |
| enzyme_other | 49 |
| metal_enzyme | 27 |
| ribosomal | 26 |
| metal_transporter | 8 |
| regulator_other | 7 |
| transporter_other | 7 |

| Contexto | Pockets |
|---|---:|
| no_metal_context | 418 |
| metal_gene_in_operon | 19 |
| isolated_metal_gene | 16 |

Reutiliza `protein_context_evidence.tsv` (operón/vecinos), `protein_class`,
`kaggler_catalog` y `structure_features`; **no** vuelve a parsear GFF ni a
correr predictores. Limitación: la clase es por palabras clave y
`protein_class` falta para 188/453; el contexto de operón puede subestimar
genes sin descripción.

Salida: `candidate_context_p1p4.tsv` y
[`POCKET_CANDIDATE_CONTEXT.md`](POCKET_CANDIDATE_CONTEXT.md).

---

## 15. Matriz 138 y GUI (2026-11-28)

`scripts/sigma/138_decision_matrix.py` cruza los 453 P1–P4 con
coordinación (136), contexto (137) y curación de ecología/riesgo (139):

| Bucket | Candidatos |
|---|---:|
| `ready` | **7** |
| `review_risk` | 248 |
| `exclude_risk` | 45 |
| `exploratory` | 153 |

- `ready` = riesgo bajo + cultivable + P2/P3 + coordinación/contexto metálico.
- `review_risk` = BSL desconocido o discrepante; no asumir BSL-1.
- `exclude_risk` = BSL≥2; solo metadatos, sin protocolo.
- `decision` queda vacía: **el usuario decide**.
- La matriz incluye `unknowns`, `assay_options` y `sources`.

GUI integrada:

- **Herramientas → Mapa de metales** (global, 453).
- **Especie activa → Estructura → Metales** (genoma activo).
- Columnas: prioridad, función, contexto, coordinación, conservación,
  cultivo, riesgo, BSL, bucket e hipótesis; descarga filtrada.

Curación (139): 401 filas (400 genomas + *B. subtilis* como especie sin
accesión), 401/401 con fuente; 344 con cultivo conocido; 119 con riesgo
conocido; **0 BSL≥2 con cultivo directo**. `Bacillus subtilis` se conserva
como fila de especie, no como accesión inválida.

---

## 16. Escaneo de sustratos 140 (piloto)

`scripts/sigma/140_substrate_scan.py` se corrió sobre **Q68XF0 pocket 4**
(metal_enzyme, HExxH, coordinación A):

- 2.052 proteínas de *P. marina*, 609.530 ventanas de 9 aa.
- Top 50 **proteínas** (mejor ventana por proteína).
- Score de compatibilidad fisicoquímica global: hidrofobicidad, carga,
  aromaticidad, volumen y motivo S1/S1′.

**No es docking ni predicción de corte.** No hay Vina/Rosetta; no se modeló el
Zn. Los scores son heurísticos y many ties; sirve para generar hipótesis, no
para afirmar sustrato. Próximo paso experimental: peptidómica ± proteasa y
mutantes HExxH.

Salida: `substrate_scan_Q68XF0_p4.tsv` y
[`POCKET_SUBSTRATE_SCAN.md`](POCKET_SUBSTRATE_SCAN.md).

---

## 17. Embudo catalítico 141 y benchmark (2026-11-29)

`scripts/sigma/141_catalytic_funnel.py` formaliza el motor con adaptadores:
`protease` implementado (motivo), y stubs explícitos para esterasas,
glicosidasas, oxidorreductasas y transferasas.

Benchmark con etiquetas oficiales locales (`motif_gate`, no clasificador):

| Dataset | n | TP | FP | FN | TN | precision | recall | F1 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `labels80` | 80 | 14 | 5 | 26 | 35 | 0,737 | 0,350 | 0,475 |
| `labels_audited60` | 50 | 3 | 4 | 17 | 26 | 0,429 | 0,150 | 0,222 |
| `protease_ec34_subset` | 41 | 0 | 5 | 1 | 35 | 0,000 | 0,000 | 0,000 |
| PWM M16 (MEROPS) | 177 | — | — | — | — | — | — | AUC 0,786 |

- Solo **1 proteasa EC 3.4** con secuencia; **no calibrable**.
- **No hay etiquetas oficiales de sustrato** en local: el benchmark mide el
  gate de motivo y el PWM retrospectivo, no la especificidad held-out.
- MEROPS M16 usa **HXXEH**; Q68XF0 lo tiene.
- Funnel Q68XF0 con PWM: 2.053 proteínas → 2.052 puntuadas → **top 50**.
  Sin PWM: 185 por HxxxH (prefiltro).
- El 141 sigue siendo un **marco**; faltan dominio, localización y exposición
  antes de llamarlo predicción.

Detalle: [`CATALYTIC_FUNNEL.md`](CATALYTIC_FUNNEL.md).

---

## 18. Archivos

```text
data/sigma/structures/metal_reference.tsv
data/sigma/structures/pocket_metal_curated.tsv
data/sigma/structures/pocket_metal_predictions.tsv
data/sigma/structures/pocket_metal_predictions_by_pocket.tsv
data/sigma/structures/pocket_multievidence.tsv
data/sigma/structures/pocket_multievidence_summary.json
data/sigma/structures/pocket_multievidence_v3.tsv
data/sigma/structures/metal_candidates_v3.tsv
data/sigma/structures/coordination_conservation.tsv
data/sigma/structures/coordination_conservation_p1p4.tsv
data/sigma/structures/candidate_context_p1p4.tsv
docs/POCKET_PIPELINE_V3.md
docs/POCKET_COORDINATION_CONSERVATION.md
docs/POCKET_COORDINATION_CONSERVATION_p1p4.md
docs/POCKET_CANDIDATE_CONTEXT.md
docs/CATALYTIC_FUNNEL.md
docs/BENCHMARK_REGISTRY.md
data/reference/merops_m16_sites.tsv
data/reference/merops_m16_pwm.tsv
docs/POCKET_METAL_CURATED.md
docs/POCKET_METAL_TOOLS_RUN.md
docs/STRUCTURE_IDENTITY_CRITERION.md
```

---

_Última modificación: 2026-11-28._
