# Loops de ADN en bacterias: casos documentados y métodos de descubrimiento ab initio

> **Última modificación:** 2026-11-30
> **Qué es:** corpus de casos de loops de ADN mediados por proteínas en bacterias (represores, activadores, activadores σ54, NAPs) con distancias, orientación, evidencia y PMID/DOI, más una tabla de métodos y recomendaciones para un pipeline ab initio que use solo genoma + proteoma + anotación.
> **Qué no es:** no es loop extrusion eucariota (cohesina/CTCF), no es un catálogo de ciclos regulatorios (feedback), no es un benchmark nuevo y no propone loops demostrados. `candidate` / `inferred` no equivalen a loop demostrado.
> **Datos:** [`docs/examples/dna_loop_literature/cases.tsv`](examples/dna_loop_literature/cases.tsv) (31 casos) y [`docs/examples/dna_loop_literature/methods.tsv`](examples/dna_loop_literature/methods.tsv) (18 métodos + 10 datasets/benchmarks).
> **Fecha de consulta de fuentes:** 2026-11-30. Se usaron PubMed E-utilities, Europe PMC REST y PMC OA. No se inventaron PMIDs, DOIs, coordenadas, secuencias ni distancias.
> **Convención de tablas:** `cases.tsv` es la tabla completa (18 columnas; incluye `distance_status`, `distance_basis`, `phase_calc_note` y `notes`); las tablas de §3 son vistas resumidas. `methods.tsv` es la tabla completa (10 columnas; incluye 18 métodos `M01–M18` y 10 datasets/benchmarks `D01–D10`); §4.1, §4.3 y §7.1 la resumen. Los encabezados de los TSV están en inglés para facilitar el parseo; el texto del documento está en español.

## 0. Resumen ejecutivo

| Métrica | Valor |
|---|---:|
| Casos tabulados | 31 |
| Especies/sistemas | *E. coli* K-12, *E. coli*/*S. enterica*, *B. subtilis*, *P. aeruginosa*, *P. putida*, *H. pylori*, *V. cholerae*, *C. crescentus*, *M. tuberculosis*, *S. coelicolor*, *C. glutamicum*, *M. xanthus*, fago λ |
| Casos con distancia en pb | 15 (12 reportadas + 3 derivadas) |
| Casos con distancia reportada solo en giros | 2 (NagC, NtrC natural) |
| Casos sin distancia en pb (NAPs, candidatos o loop no demostrado) | 14 |
| `same_face` (período ideal 10.5 pb) | 7/15 |
| `intermediate` (período ideal 10.5 pb) | **5/15 (33.3%)** |
| `opposite_face` (período ideal 10.5 pb) | 3/15 (20.0%) |
| `intermediate` entre los 9 casos con pb y estado `demonstrated` | **5/9 (55.6%)** |
| Casos no-E. coli con pb y fase `intermediate` | **0/5** |
| Caso negativo explícito (no loop) | 1 (TrpR, difusión 1D) |
| Métodos + datasets tabulados | 18 métodos + 10 datasets |

**Hallazgo central:** con el período ideal de 10.5 pb, 5 de 15 distancias en pb (12 reportadas + 3 derivadas) caen en fase intermedia; entre los loops con evidencia física o genética fuerte y distancia en pb, 5 de 9. Hay 3/15 `opposite_face`, todos en especies no-E. coli (AmrZ, Fur, CRP), aunque dos distancias son derivadas y una es activador–RNAP. **No se encontró un caso no-E. coli con pb y fase intermedia.** Eso no refuta la existencia de fase helicoidal; refuta usar 10.5 pb como filtro rígido y muestra que el corpus multi-especie todavía es demasiado chico y sesgado. El período medido varía (11.1 pb en AraC; ~10.3 pb implícito en GalR), y las proteínas pueden doblar/desenrollar el ADN. La fase debe ser una capa blanda, con período local estimable y sensibilidad reportada.

## 1. Alcance, definiciones y semántica

### 1.1 Qué cuenta como loop

Un **loop de ADN** es un segmento de ADN que queda fuera de la doble hélice lineal porque una proteína (o un complejo) se une simultáneamente a dos sitios no contiguos y los acerca. En este documento se incluyen:

- represores que puentean operadores (`lac`, `ara`, `gal`, `deo`, `mel`, `nag`, `pur`);
- activadores que contactan a RNAP desde un enhancer (`NtrC`, familia σ54);
- represores de fago λ que forman octámeros y puentean operadores distales;
- NAPs que puentean ADN de forma no secuencia-específica (H-NS, StpA) o que actúan como arquitectos en el ápice de un loop (HU, IHF, Fis).

Quedan **fuera**:

- loop extrusion eucariota (cohesina, CTCF, condensinas eucariotas);
- ciclos regulatorios de retroalimentación (p. ej. un TF que regula su propio gen) sin puente físico entre dos sitios;
- conformación global del nucleoide o dominios de replicación que no se explican por un puente proteico con dos sitios identificables;
- "loops" inferidos solo por coexpresión o por topología de red.

### 1.2 Estados de loop

| Estado | Significado operativo |
|---|---|
| `demonstrated` | El trabajo citado visualiza el loop (EM/AFM/3C/single-molecule) o demuestra dependencia funcional de fase/espaciado con conclusión explícita de loop. |
| `inferred` | El loop es el modelo propuesto a partir de genética/bioquímica, sin visualización directa ni prueba de fase completa. |
| `not_demonstrated` | La proteína se une y dobla ADN, pero no hay loop puente demostrado con distancia definida. |
| `accessory` | La proteína participa en el loop de otro factor (p. ej. HU en el loop de GalR) sin ser el puente principal. |
| `negative` | Caso de control en el que se propuso loop y la evidencia apunta a otro mecanismo. |

### 1.3 Evidencia

Se usa la taxonomía pedida: `experimental`, `genetic`, `structural`, `review`, `computational`, `uncertain`. Un caso puede tener más de una etiqueta. La fase calculada es siempre `computational` (geometría ideal) y se separa de la evidencia del loop.

### 1.4 Advertencia de lectura

Varios trabajos primarios son paywalled; en esos casos se usó el abstract verificado por PubMed/Europe PMC y, cuando estuvo disponible, el texto completo OA. Si un dato no estaba en la fuente consultada, se escribe `not_reported`. No se infirieron distancias a partir de figuras ni de mapas no numéricos. La distancia derivada de PurR (*B. subtilis*) está marcada como `derived` y explicada.

## 2. Fase helicoidal: método y cálculo

### 2.1 Fórmula

Para una distancia centro-a-centro `d` (pb):

```text
turns      = d / 10.5
frac       = turns - floor(turns)
phase_deg  = frac * 360
```

Clases:

- `same_face`: `d` está a ≤1.5 pb de un número entero de giros;
- `opposite_face`: `d` está a ≤1.5 pb de un semientero de giros;
- `intermediate`: no cumple ninguna de las dos.

La distancia a un entero es `|turns - round(turns)| * 10.5`; la distancia a un semientero es `|turns - (floor(turns)+0.5)| * 10.5`.

**Es geometría ideal, no bending.** Asume B-DNA recto, período constante y distancia centro-a-centro. No modela doblado, untwisting, supercoiling ni el hecho de que el período helicoidal varía con la secuencia y las condiciones. Por eso la fase se reporta como característica y no como filtro. Si la fuente da distancia entre bordes y no entre centros, la fase cambia por la longitud del operador (~16–21 pb, es decir ~1.5–2 giros).

### 2.2 Tabla de cálculo

| `case_id` | d (pb) | Estado de d | turns | phase (°) | Clase | Desvío (pb) |
|---|---:|---|---:|---:|---|---|
| `lac_O1_O3` | 92 | reportada | 8.762 | 274.3 | `intermediate` | entero 2.50 / semientero 2.75 |
| `lac_O1_O2` | 401 | reportada | 38.190 | 68.6 | `intermediate` | entero 2.00 / semientero 3.25 |
| `araC_I1_O2` | 211 | reportada | 20.095 | 34.3 | `same_face` | entero 1.00 / semientero 4.25 |
| `galR_OE_OI` | 113 | reportada | 10.762 | 274.3 | `intermediate` | entero 2.50 / semientero 2.75 |
| `deoR_O1_O2` | 280 | reportada | 26.667 | 240.0 | `intermediate` | entero 3.50 / semientero 1.75 |
| `deoR_O2_O3` | 600 | reportada | 57.143 | 51.4 | `same_face` | entero 1.50 / semientero 3.75 |
| `deoR_O1_O3` | 880 | reportada | 83.810 | 291.4 | `intermediate` | entero 2.00 / semientero 3.25 |
| `melR_repression` | 177 | reportada | 16.857 | 308.6 | `same_face` | entero 1.50 / semientero 3.75 |
| `purR_Bsub` | 32 | derivada | 3.048 | 17.1 | `same_face` | entero 0.50 / semientero 4.75 |
| `ntrC_engineered` | 390 | reportada | 37.143 | 51.4 | `same_face` | entero 1.50 / semientero 3.75 |
| `lambda_CI` | 2300 | reportada | 219.048 | 17.1 | `same_face` | entero 0.50 / semientero 4.75 |
| `rco_pLS20` | 75 | reportada | 7.143 | 51.4 | `same_face` | entero 1.50 / semientero 3.75 |
| `amrZ_PalgD` | 152 | derivada aprox. | 14.476 | 171.4 | `opposite_face` | entero 5.00 / semientero 0.25 |
| `fur_Hpylori_arsR` | 68.5 | derivada | 6.524 | 188.6 | `opposite_face` | entero 5.00 / semientero 0.25 |
| `crp_Vcholerae_ompT` | 310 | reportada | 29.524 | 188.6 | `opposite_face` | entero 5.00 / semientero 0.25 |

No entran en la tabla: `nagC_nagE_nagB` (9 giros reportados, sin pb), `ntrC_natural` (3 giros reportados, sin pb), `nagC_glmUS`, `trpR_no_loop`, `xylR_Pputida_Pu`, `flaNQ_Ccrescentus`, `bldD_Scoelicolor`, `glxR_Cglutamicum`, `carD_Mxanthus` y los siete NAPs (sin distancia en pb).

### 2.3 Lectura de la fase

1. **5/15 (33.3%) de las distancias en pb son `intermediate`** con el período ideal 10.5 pb. Si se restringe a los 9 casos con pb y estado `demonstrated`, son **5/9 (55.6%)**. Si se excluye el constructo engineered de NtrC, son **5/8 (62.5%)**. La fracción bajó respecto de la primera pasada (5/11) porque se agregaron cuatro distancias no-E. coli y ninguna es intermedia; el mensaje robusto sigue siendo que una fracción grande de loops documentados no cae en fase entera.
2. **3/15 `opposite_face` (20%):** `amrZ_PalgD` (152 pb, derivada aproximada), `fur_Hpylori_arsR` (68.5 pb, derivada) y `crp_Vcholerae_ompT` (310 pb, reportada). Los tres son no-E. coli; en *E. coli* no hay `opposite_face` en este corpus. Dos distancias son derivadas y una es activador–RNAP, así que no debe convertirse en regla.
3. **Cuatro `same_face` son borderline:** `deoR_O2_O3` (600 pb), `melR_repression` (177 pb), `ntrC_engineered` (390 pb) y `rco_pLS20` (75 pb) están exactamente a 1.5 pb de un entero. Con el umbral pedido entran como `same_face`, pero un cambio mínimo de período o de longitud del operador los mueve a `intermediate`. Si se usara un umbral estricto (<1.5 pb en lugar de ≤1.5 pb), los cuatro pasarían a `intermediate` y la fracción global sería 9/15 (60%).
4. **La clase depende del período asumido.** Ejemplos:
   - AraC: con el período medido *in vivo* de 11.1 pb, 211 pb da 19.01 giros → 3.2° → `same_face` (ya era `same_face` con 10.5).
   - GalR: 113 pb son ~11 giros según los autores; con período ~10.3 pb, 113 pb da 10.97 giros → ~349.5° → `same_face` (con 10.5 era `intermediate`).
   - LacI O1–O3: con período 10.2 pb, 92 pb da 9.02 giros → 7.1° → `same_face` (con 10.5 era `intermediate`).
   - DeoR 280 pb: con período 10.0 pb, 280 pb da 28.0 giros → 0° → `same_face` (con 10.5 era `intermediate`).
   - LacI O1–O2: con período 10.55 pb, 401 pb da 38.01 giros → 3.4° → `same_face` (con 10.5 era `intermediate`).
   - AmrZ: con período ~10.9 pb, 152 pb da 13.94 giros → `same_face` (con 10.5 era `opposite_face`); la distancia es aproximada.
   - Fur: con período ~10.9 pb, 68.5 pb da 6.28 giros → ~102° → `intermediate` (con 10.5 era `opposite_face`); el par funcional no está resuelto.
   - CRP *V. cholerae*: con período ~10.7 pb, 310 pb da 28.97 giros → `same_face` (con 10.5 era `opposite_face`).
   Solo los períodos de AraC (11.1) y GalR (~10.3) están respaldados por las fuentes; los demás son ilustrativos de sensibilidad, no medidas.
5. **Resultado multi-especie:** hay 5 distancias no-E. coli (PurR 32, Rco 75, AmrZ 152, Fur 68.5, CRP 310), **0 intermedias**. Los casos no-E. coli con evidencia de loop/bridging son 8 (Rco, AmrZ, Fur, CRP, XylR, Caulobacter, Lsr2, MvaT); de esos 8, solo 4 tienen pb, y sumando PurR (32 pb, §3.1) hay 5 distancias no-E. coli. La mayoría son inferidos. **El corpus no permite todavía un test balanceado de fase multi-especie.**
6. **Conclusión operativa:** la fase no contradice el modelo de fase rígida; lo que contradice es un **filtro rígido con período 10.5**. La rigidez es una aproximación: el ADN real tiene período variable y las proteínas lo deforman. Usar fase como score continuo, estimar el período local si hay datos, y reportar la sensibilidad al período.

## 3. Casos

### 3.1 Casos con distancia o estado de loop

| `case_id` | TF | Sistema | Especie | Distancia | turns / phase | Clase | Orientación | Estado | Evidencia | Refs |
|---|---|---|---|---|---:|---|---|---|---|---|
| `lac_O1_O3` | LacI | `lacZYA` | *E. coli* K-12 | 92 pb (reportada) | 8.762 / 274.3° | `intermediate` | `not_reported` | `demonstrated` | `experimental`; `genetic` | PMID 8045263, 9701798, 26878689; DOI 10.1002/j.1460-2075.1994.tb06637.x |
| `lac_O1_O2` | LacI | `lacZYA` | *E. coli* K-12 | 401 pb (reportada) | 38.190 / 68.6° | `intermediate` | `not_reported` | `demonstrated` | `experimental`; `genetic` | PMID 9701798, 8045263; DOI 10.1046/j.1365-2958.1998.00870.x |
| `araC_I1_O2` | AraC | `araBAD` | *E. coli* K-12 | 211 pb (reportada) | 20.095 / 34.3° | `same_face` | `orientation_dependent` | `demonstrated` | `experimental` | PMID 2643114, 9600836; DOI 10.1073/pnas.86.2.476 |
| `galR_OE_OI` | GalR | `galETKM` | *E. coli* K-12 | 113 pb (reportada) | 10.762 / 274.3° | `intermediate` | `antiparallel` | `demonstrated` | `experimental` | PMID 11700313, 26501343; DOI 10.1074/jbc.M108456200 |
| `deoR_O1_O2` | DeoR | `deo` | *E. coli* K-12 | 280 pb (reportada) | 26.667 / 240.0° | `intermediate` | `not_reported` | `demonstrated` | `experimental` | PMID 2667765; DOI 10.1016/0092-8674(89)90435-2 |
| `deoR_O2_O3` | DeoR | `deo` | *E. coli* K-12 | 600 pb (reportada) | 57.143 / 51.4° | `same_face` | `not_reported` | `demonstrated` | `experimental` | PMID 2667765; DOI 10.1016/0092-8674(89)90435-2 |
| `deoR_O1_O3` | DeoR | `deo` | *E. coli* K-12 | 880 pb (reportada) | 83.810 / 291.4° | `intermediate` | `not_reported` | `demonstrated` | `experimental` | PMID 2667765; DOI 10.1016/0092-8674(89)90435-2 |
| `melR_repression` | MelR | `melR`/`melAB` | *E. coli* K-12 | 177 pb (reportada) | 16.857 / 308.6° | `same_face` | `direct_repeat` (activación); `not_reported` (represión) | `inferred` | `genetic` | PMID 10760179; DOI 10.1046/j.1365-2958.2000.01850.x |
| `nagC_nagE_nagB` | NagC | `nagE`-`nagBACD` | *E. coli* K-12 | 9 giros (reportada como giros) | 9 / 0.0° | `same_face` | `divergent_promoters` | `demonstrated` | `genetic`; `experimental` | PMID 7934873, 1848637; DOI 10.1111/j.1365-2958.1993.tb00969.x |
| `nagC_glmUS` | NagC | `glmUS` | *E. coli* K-12 | `not_reported` | `not_computable` | `not_computable` | `not_reported` | `inferred` | `genetic` | PMID 7545108; DOI 10.1002/j.1460-2075.1995.tb00067.x |
| `purR_Bsub` | PurR | `pur` | *B. subtilis* 168 | 32 pb (derivada) | 3.048 / 17.1° | `same_face` | `inverted_repeat_within_box` | `inferred` | `genetic`; `structural`; `uncertain` | PMID 12837784; DOI 10.1128/jb.185.14.4099-4109.2003 |
| `trpR_no_loop` | TrpR | `trpEDCBA` | *E. coli* K-12 | `not_applicable` | `not_computable` | `not_computable` | `not_applicable` | `negative` | `experimental` | PMID 33608564, 10518785; DOI 10.1038/s41598-021-83156-6 |
| `ntrC_engineered` | NtrC | `glnA` | *E. coli* K-12 / *S. enterica* | 390 pb (reportada) | 37.143 / 51.4° | `same_face` | `orientation_independent` | `demonstrated` | `experimental` | PMID 2164685; DOI 10.1073/pnas.87.14.5504 |
| `ntrC_natural` | NtrC | `glnA` | *E. coli* K-12 / *S. enterica* | 3 giros (reportada como giros; enhancer ~100 pb aguas arriba) | 3 / 0.0° | `same_face` | `orientation_independent` | `inferred` | `genetic`; `review` | PMID 7901122; DOI 10.1101/gad.7.11.2258 |
| `lambda_CI` | CI (λ) | λ `pRM`/`pR` (`OL`-`OR`) | Fago λ (*E. coli*) | 2300 pb (reportada; 2.3–2.4 kb) | 219.048 / 17.1° | `same_face` | `not_reported` | `demonstrated` | `experimental`; `genetic` | PMID 23853547, 14871931; DOI 10.1371/journal.pbio.1001591 |

### 3.2 NAPs y casos sin distancia en pb

| `case_id` | Proteína | Sistema | Distancia | Estado | Evidencia | Refs | Nota |
|---|---|---|---|---|---|---|---|
| `hns_bridging` | H-NS | nucleoide / regulón H-NS | `not_reported`; puentes AFM ~65–75 nm según arreglo de secuencia | `demonstrated` | `experimental`; `structural` | PMID 28316324, 36264101; DOI 10.1074/jbc.M117.780239 | Oligomeriza y puentea ADN; motivo AT-rich; sin espaciado fijo de operadores. |
| `fis_architectural` | Fis | nucleoide / arquitectura de promotores | `not_reported` | `not_demonstrated` | `experimental`; `structural`; `review` | PMID 35483960, 15853876; DOI 10.1101/gr.276544.121 | Dobla ADN y tiene sitios específicos (ChIP-exo), pero no hay distancia de loop Fis puente demostrada en este corpus. |
| `ihf_architectural` | IHF | nucleoide / arquitectura de promotores | `not_reported` | `not_demonstrated` | `experimental`; `structural`; `review` | PMID 15853876; DOI 10.1111/j.1365-2958.2005.04598.x | Une sitios específicos y dobla el ADN ~160°; frecuente en ápices de loops, sin distancia fija reportada. |
| `hu_gal_apex` | HU | `gal` `hbs` / nucleoide | `not_reported` | `accessory` | `structural`; `experimental` | PMID 26501343, 15853876; DOI 10.3390/biom5042782 | Se une al `hbs` en el ápice del loop GalR; requerido para el loop; dobla ADN ~105–140°. |
| `stpa_bridging` | StpA | nucleoide (parálogo de H-NS) | `not_reported` | `demonstrated` | `experimental` | PMID 36264101; DOI 10.1128/mbio.02662-22 | Puentea ADN y forma filamentos con H-NS; RfaH contrarresta el bloqueo de elongación. |

### 3.3 Notas por caso

- **`lac_O1_O3` (92 pb) y `lac_O1_O2` (401 pb).** Los tres operadores son 21 pb y están degenerados: O1 es el más fuerte, O2 y O3 son mucho más débiles. O2 está dentro de `lacZ`; O1–O2 es un loop de largo alcance. Ambos pares quedan `intermediate` con 10.5 pb; un filtro de fase entera descartaría dos loops documentados. Un AFM observó directamente un loop LacI de 91 pb en un constructo que imita O1–O3 (PMID 26878689); la distancia natural reportada es 92 pb. La tabla de secuencias y afinidades está en §3.4. La distancia 401/92 se toma de la revisión de Müller-Hill y del trabajo de Oehler; O1–O2 es +401 y O1–O3 es −92.
- **`araC_I1_O2` (211 pb).** AraC puentea `araI` y `araO2` en ausencia de arabinosa. La represión desaparece con espaciados >500 pb y no se encontró límite inferior; la actividad oscila con periodicidad de 11.1 pb *in vivo*. Invertir `araO2` elimina la preferencia por loop, lo que muestra dependencia de orientación. Es el mejor ejemplo de período medido distinto de 10.5.
- **`galR_OE_OI` (113 pb).** El loop es de ~11 giros, con trayectoria antiparalela (A1/A2), HU en el ápice (`hbs`) y supercoiling negativo requerido. La fuente principal dice 113 pb centro-a-centro; otra fuente describe 114 pb, lo que ilustra la ambigüedad centro/borde. Con 10.5 pb la fase es `intermediate`; con el período implícito de ~10.3 pb es `same_face`.
- **`deoR_*` (280/600/880 pb).** DeoR une tres operadores a distancias cromosómicas y forma loops simples de 280, 600 y 880 pb, además de un doble loop 280+600. Es el conjunto con más distancias cuantitativas en un solo sistema. 600 pb cae exactamente a 1.5 pb de un entero; 280 y 880 son `intermediate`.
- **`melR_repression` (177 pb).** El loop de represión se forma entre el sitio que solapa el promotor `melR` y uno de los cuatro sitios de `melAB`; se rompe con melibiosa. La activación usa dos sitios adyacentes centrados en −42.5 y −62.5 (20 pb, repetición directa), que no es un loop y por eso no se cuenta como caso. El loop de represión es `inferred` por genética, sin EM en la fuente citada.
- **`nagC_nagE_nagB` (9 giros).** Los centros de los dos sitios NagC están separados por nueve giros de B-DNA; mutaciones que cambian la fase desreprimen ambos genes y una mutación compensatoria restaura la represión. Hay sitios hipersensibles a DNasa I cada 9–11 pb y un sitio CAP entre los operadores. No se reporta la distancia en pb.
- **`nagC_glmUS`.** NagC activa `glmUS` y requiere dos sitios separados; el loop es inferido, sin distancia reportada.
- **`purR_Bsub` (32 pb derivados).** PurR de *B. subtilis* une dos PurBoxes de 14 nt en repetición invertida: PurBox1 fuerte (−81..−68) y PurBox2 débil (−49..−36). Dos dimeros de PurR cooperan; los autores proponen interacción proteína-proteína o deformación del ADN, no demuestran un loop. La distancia de 32 pb se deriva de los centros de las cajas reportadas, no es una distancia centro-a-centro publicada. En *E. coli*, PurR suele unir un solo palíndromo imperfecto de 16 pb por promotor y reprimir por exclusión estérica; no es un paradigma de looping.
- **`trpR_no_loop`.** Caso negativo/contraste. TrpR tiene cinco operadores variantes, pero el efecto de antena se atribuye a difusión 1D a lo largo del ADN, no a looping. Los complejos 2:1 a alta concentración de TrpR no se interpretan como loop. Es útil como control negativo de un pipeline que tiende a llamar "loop" a cualquier par de motivos.
- **`ntrC_engineered` (390 pb) y `ntrC_natural` (3 giros).** NtrC es un activador σ54 que une sitios tipo enhancer y contacta a RNAP por looping. En el constructo de EM, ~15% de las moléculas que contenían ambos complejos (NtrC y RNAP-promotor) formaron estructuras looped con la longitud esperada (390 pb); el enhancer natural está ~100 pb aguas arriba y sus dos sitios están a tres giros. La acción es independiente de orientación. 390 pb es borderline `same_face`. Otros activadores σ54 comparten la arquitectura enhancer–σ54-RNAP, pero en este corpus no se encontró un segundo caso con distancia cuantitativa comparable; NtrC es el representante cuantitativo.
- **`lambda_CI` (2300 pb).** El represor λ forma un octámero que puentea `OL1-OL2` y `OR1-OR2`; se reportaron loops *in vitro* y hasta 3.8 kb. La separación `OL`-`OR` es ~2.3 kb (2.4 kb en otros trabajos). La fase es `same_face` con 2300/10.5 pero cambiaría a `opposite_face` con 2400/10.5, lo que muestra la sensibilidad al valor exacto.

### 3.4 Operadores degenerados y su representación

| TF | Operador(es) | Longitud / arquitectura | Degeneración | Representación | Refs |
|---|---|---|---|---|---|
| LacI | O1, O2, O3 | 21 pb; casi palindrómicos pero asimétricos; O2 dentro de `lacZ`, O3 aguas arriba | O1 es el más fuerte (Kd ~0.5–0.7 nM); O2 ~7–12 nM; O3 ~200–260 nM; O2/O3 difieren de O1 en varias posiciones | PWM / energy matrix (Spec-seq, Sort-seq); logo de energía | PMID 30716072; DOI 10.1371/journal.pcbi.1006226; PMID 26752632 |
| NagC / Mlc | sitios NagC (nagE, nagB, glmUS) y sitios Mlc | casi-palíndromo ~20–21 pb | Solo TT/AA en ±5,6 están conservados; ±11 es C/G en NagC y A/T en Mlc; el linker, no el HTH, discrimina | Logo + PWM derivado de sitios nativos y seleccionados | PMID 25452338; DOI 10.1093/nar/gku1265; PMID 11139621 |
| PurR (*B. subtilis*) | PurBox1 y PurBox2 | 14 nt en repetición invertida; PurBox1 fuerte, PurBox2 débil | Dos cajas de afinidad muy distinta; ambas necesarias para alta afinidad | Consenso + modelo de dos sitios; no PWM único | PMID 12837784; DOI 10.1128/jb.185.14.4099-4109.2003 |
| PurR (*E. coli*) | PUR box | 16 pb; palíndromo imperfecto | Un solo sitio por promotor en la mayoría de los casos; no loop | Consenso/PWM; represión por exclusión estérica | PMID 14741201; DOI 10.1016/j.jmb.2003.12.024 |
| AraC | `araI1`, `araI2`, `araO2` | half-sites de ~17–18 pb; repeticiones directas | `araI1`/`araI2` comparten `TAGCxxxTxxxxCCxxA`; `araI1`/`araO2` comparten `xAxxxxxxxxxTCCATA`; posiciones degeneradas | PWM/consenso de half-sites; modelos de ocupación | PMID 40210244; DOI 10.1093/nar/gkaf224; PMID 9600836 |
| MelR | cuatro sitios en `melAB` | 18 pb; repetición directa | Sitios no idénticos; la ocupación de dos sitios es suficiente para activar | Consenso de 18 pb; no PWM publicado en las fuentes consultadas | PMID 14982625; DOI 10.1111/j.1365-2958.2003.03929.x |
| GalR | `OE`, `OI` | 16 pb; díada aproximada | `OE`/`OI` homólogos pero no idénticos; half-site consenso `GTG(G/T)AA-C` | Consenso de half-site; no PWM publicado en las fuentes consultadas | PMID 3308875; DOI 10.1016/s0021-9258(18)45195-2; PMID 26501343 |
| TrpR | cinco operadores | longitudes/variantes no reportadas aquí | Cinco operadores con secuencias similares pero no idénticas | No PWM en las fuentes consultadas; se usan variantes | PMID 10518785; DOI 10.1046/j.1432-1327.1999.00792.x |
| AmrZ (*P. aeruginosa*) | cuatro ZBS (ZBS1–ZBS4) | ~18 pb; cuatro sitios no idénticos | Consenso degenerado; los cuatro ZBS difieren | PWM/consenso de ZBS + geometría de fase | PMID 27185826; DOI 10.1128/JB.00259-16 |
| Fur (*H. pylori*) | fOPI, fOPII, fOPIII | Fur box; operadores múltiples con afinidades hierro-dependientes | Degenerado; la afinidad cambia entre apo- y holo-Fur | PWM/posición específica + footprints | PMID 27558202; DOI 10.1038/ncomms12593 |
| BldD (*S. coelicolor*) | BldD box | repetición invertida incompleta; dos sitios por diana | Baja conservación; afinidades distintas | Consenso/PWM; sin loop demostrado | PMID 16689794; DOI 10.1111/j.1365-2958.2006.05176.x |

**Secuencias LacI verificadas** (21 pb cada una; PMID 30716072):

```text
O1  AATTGTGAGCGGATAACAATT
O2  AAATGTGAGCGAGTAACAACC
O3  GGCAGTGAGCGCAACGCAATT
```

Lectura:

- **Un consenso único no alcanza.** O2 y O3 se desvían de O1 en varias posiciones y aun así funcionan; un escáner de consenso estricto los perdería. El PWM/energy matrix es la representación mínima para degeneración.
- **La degeneración no es solo de bases:** NagC/Mlc muestran que dos proteínas con HTH casi idénticos pueden tener especificidades distintas por el linker. La representación del motivo no puede separar ambas si el modelo de proteína no incluye ese contexto.
- **Los sitios débiles importan.** PurR PurBox2 es débil pero necesario para la cooperatividad; O3 de LacI es débil pero contribuye a la represión. Un pipeline que solo retiene sitios de alta afinidad pierde la arquitectura del loop.
- **Combinación buscada:** LacI es el caso mejor documentado que combina operadores degenerados (O2/O3) y fase intermedia (O1–O3, O1–O2) en el mismo sistema. En este corpus no se encontró otro caso con secuencias de operador degeneradas verificadas, distancia en pb y fase intermedia en la misma pareja. NagC combina degeneración con fase entera (9 giros), lo que sirve de contraste. Fuera de *E. coli*, AmrZ y Fur tienen operadores degenerados pero caen en `opposite_face` (o dependen del par/período), y BldD tiene un motivo degenerado pero sin distancia; no hay un caso no-E. coli que combine las tres condiciones.

### 3.5 Casos no-E. coli con evidencia de loop o puente

| `case_id` | TF | Sistema | Especie | Distancia | turns / phase | Clase | Orientación | Estado | Evidencia | Refs |
|---|---|---|---:|---|---:|---|---|---|---|---|
| `rco_pLS20` | Rco | pLS20 `Pc`/`Pr` | *B. subtilis* (plásmido pLS20) | 75 pb (reportada) | 7.143 / 51.4° | `same_face` | `convergent` | `inferred` | `experimental`; `genetic`; `structural` | PMID 25340403, 33816561; DOI 10.1371/journal.pgen.1004733 |
| `amrZ_PalgD` | AmrZ | `algD` (`PalgD`) | *P. aeruginosa* | 152 pb (derivada aprox.) | 14.476 / 171.4° | `opposite_face` | `not_reported` | `inferred` | `experimental`; `genetic` | PMID 27185826; DOI 10.1128/JB.00259-16 |
| `fur_Hpylori_arsR` | Fur | `arsRS`/`arsR` | *H. pylori* | 68.5 pb (derivada) | 6.524 / 188.6° | `opposite_face` | `not_reported` | `inferred` | `experimental` | PMID 27558202; DOI 10.1038/ncomms12593 |
| `crp_Vcholerae_ompT` | CRP | `ompT` | *V. cholerae* | 310 pb (reportada) | 29.524 / 188.6° | `opposite_face` | `not_applicable` | `inferred` | `genetic` | PMID 11952906; DOI 10.1046/j.1365-2958.2002.02845.x |
| `xylR_Pputida_Pu` | XylR | `Pu` (TOL) | *P. putida* | `not_reported` | `not_computable` | `not_computable` | `not_reported` | `inferred` | `experimental` | PMID 10559273; DOI 10.1074/jbc.274.47.33790 |
| `flaNQ_Ccrescentus` | Ftr/IHF (σ54) | `flaNQ` | *C. crescentus* | `not_reported` | `not_computable` | `not_computable` | `not_reported` | `inferred` | `genetic` | PMID 1392079; DOI 10.1091/mbc.3.8.913 |
| `lsr2_Mtb` | Lsr2 | nucleoide / ADN AT-rich | *M. tuberculosis* | `not_reported` | `not_computable` | `not_computable` | `not_applicable` | `demonstrated` (bridging) | `experimental`; `structural` | PMID 18187505; DOI 10.1093/nar/gkm1162 |
| `mvaT_Paeruginosa` | MvaT/MvaU | nucleoide / ADN AT-rich | *P. aeruginosa* | `not_reported` | `not_computable` | `not_computable` | `not_applicable` | `demonstrated` (bridging) | `experimental` | PMID 25372370; DOI 10.1371/journal.pone.0112246 |

**Notas de la tabla 3.5**

- **`rco_pLS20` (75 pb).** Rco une dos clusters de octámeros, OI (4 cajas) y OII (6 cajas), con orientación convergente y un espaciador de 75 pb intrínsecamente curvado. La revisión concluye que el looping es “most likely”; no hay EM/3C directo en las fuentes consultadas. 75 pb es `same_face` borderline (1.5 pb de 7 giros).
- **`amrZ_PalgD` (152 pb derivados).** AmrZ une cuatro ZBS de ~18 pb en `PalgD`; FRET entre ZBS1 y ZBS4 y experimentos de fase (inversión de 5 pb altera, inserción de 10 pb restaura) apoyan un loop. La distancia se deriva de una deleción de 105 pb que deja ~47 pb de ADN intermedio; es aproximada. A 10.5 pb la fase es `opposite_face`, pero con período ~10.9 pb sería `same_face`.
- **`fur_Hpylori_arsR` (68.5 pb derivados).** Fur tiene tres operadores (fOPI −49..−82, fOPII −114..−154, fOPIII +5..+40) con afinidades dependientes de hierro; AFM y footprinting muestran compactación del promotor que encaja el TSS. No es un loop simple de dos operadores: el par fOPI–fOPII da 68.5 pb (`opposite_face`), pero fOPII–fOPIII daría 156.5 pb (`same_face`). La asignación del par funcional no está resuelta.
- **`crp_Vcholerae_ompT` (310 pb).** CRP activa desde un sitio centrado en −310; mutantes en AR1/AR2 de CRP abolen la activación, lo que sugiere contacto CRP–RNAP por looping. Es un loop activador–RNAP, no un loop entre dos operadores; la fase se reporta como ejercicio geométrico.
- **`xylR_Pputida_Pu` y `flaNQ_Ccrescentus`.** Son activadores σ54 con enhancer/IHF; el loop está inferido, pero no hay distancia en pb. No se cuentan como loops demostrados con distancia.
- **`lsr2_Mtb` y `mvaT_Paeruginosa`.** Son NAPs que puentean ADN (AFM y single-molecule, respectivamente); el puente está demostrado, pero no hay distancia fija ni operador específico. No son loops de dos operadores.

### 3.6 Candidatos no-E. coli sin loop demostrado

| `case_id` | TF | Sistema | Especie | Distancia | Estado | Evidencia | Refs | Nota |
|---|---|---|---|---|---|---|---|---|
| `bldD_Scoelicolor` | BldD | `bldN`/`whiG` | *S. coelicolor* A3(2) | `not_reported` | `not_demonstrated` | `structural`; `genetic` | PMID 16689794; DOI 10.1111/j.1365-2958.2006.05176.x | BldD ocupa dos sitios por diana con unión cooperativa y dobla ADN; no hay loop ni distancia demostrados. |
| `glxR_Cglutamicum` | GlxR | regulón global | *C. glutamicum* | `not_reported` | `not_demonstrated` | `experimental` | PMID 23103979; DOI 10.1099/mic.0.062059-0 | ChIP-seq de ocupación; no hay evidencia de loop. |
| `carD_Mxanthus` | CarD/CarG | `carQRS`/`PQRS` | *M. xanthus* | `not_reported` | `not_demonstrated` | `genetic`; `uncertain` | PMID 16879646; DOI 10.1111/j.1365-2958.2006.05289.x | CarD/CarG/IHF y topología del ADN son importantes; se propusieron estructuras looped, sin demostración ni distancia. |

**Lectura multi-especie**

- Se agregaron **11 casos no-E. coli**: 8 con evidencia de loop o puente (Rco, AmrZ, Fur, CRP, XylR, Caulobacter, Lsr2, MvaT) y 3 candidatos sin loop demostrado (BldD, GlxR, CarD).
- De esos 8, solo **4** tienen distancia en pb: Rco 75 (`same_face`), AmrZ 152 (`opposite_face`, aproximada), Fur 68.5 (`opposite_face`, derivada) y CRP 310 (`opposite_face`). Sumando PurR (32 pb, §3.1), hay 5 distancias no-E. coli y **ninguna es `intermediate`**.
- **Operadores degenerados + fase intermedia fuera de E. coli:** no se encontró un caso limpio. AmrZ y Fur tienen operadores degenerados y fase `opposite_face` (o dependiente del par/período); BldD tiene un motivo degenerado pero no distancia; Rco tiene cajas casi idénticas y fase `same_face`.
- Por lo tanto, el corpus **sí** permite un test multi-especie de descubrimiento de motivos/ocupación (ver §7.1), pero **todavía no** un test balanceado de distancias/fase de loops físicos. La conclusión multi-especie sobre fase debe presentarse como exploratoria, no como validación.

## 4. Métodos

### 4.1 Tabla de métodos

| ID | Método | Qué mide | Resolución / throughput | ¿Ab initio? | Salida | Evidencia | Refs |
|---|---|---|---|---|---|---|---|
| M01 | 3C | Frecuencia de ligación entre segmentos de ADN entrecruzados; proximidad física | Baja; uno o pocos pares; qPCR; promedio poblacional | No; testea pares candidatos | Frecuencia de contacto | `experimental` | PMID 11847345; DOI 10.1126/science.1067799 |
| M02 | 4C / 3C-seq | Contactos de genoma completo desde un punto de vista | Media-alta; ~kb | Parcial; descubre socios de un señuelo | Perfil de contactos | `experimental` | PMID 17033623; DOI 10.1038/ng1896 |
| M03 | Hi-C / Micro-C | Contactos all-vs-all | Alta; 5–10 kb (Hi-C), más fina en Micro-C | Parcial; dominios/contactos, no motivos | Matrices de contacto | `experimental` | PMID 19815776; DOI 10.1126/science.1181369; PMID 29358050 |
| M04 | ChIP-seq | Ocupación de TF en genoma completo | Alta; 100–300 pb | Sí para descubrir motivos desde picos; requiere anticuerpo/tag | Picos, regiones unidas, enriquecimiento de motivos | `experimental` | PMID 17540862; DOI 10.1126/science.1141319 |
| M05 | ChIP-exo | Ocupación a resolución casi bp; footprints de exonucleasa | Alta; ~1–10 pb | Sí; alta resolución para descubrir motivos de novo | Footprints y motivos | `experimental` | PMID 22153082; DOI 10.1016/j.cell.2011.11.013; PMID 35483960 |
| M06 | Loop-seq | Cyclizability/bendability intrínseca de fragmentos de ~50 pb | Muy alta; ~270,000 fragmentos de 50 pb | No; mide mecánica del ADN, no loops mediados por TF | Scores de cyclizability | `experimental` | PMID 33328628; DOI 10.1038/s41586-020-03052-3 |
| M07 | FRET | Cambios conformacionales a escala nanométrica; looping | Baja; single-molecule o bulk | No; testea constructos específicos | Eficiencia FRET, distancias, cinética | `experimental` | PMID 26501343; DOI 10.3390/biom5042782 |
| M08 | DNase I footprinting | Regiones protegidas por unión de proteína | Baja; una región por vez | No; valida sitios candidatos | Coordenadas de footprint | `experimental` | PMID 212715; DOI 10.1093/nar/5.9.3157 |
| M09 | Genética de fase / reporteros | Consecuencia funcional de espaciado y fase in vivo | Baja-media; constructos dirigidos | No; testea hipótesis de loop | Represión/activación vs espaciado; periodicidad | `genetic` | PMID 7934873; DOI 10.1111/j.1365-2958.1993.tb00969.x; PMID 11700313 |
| M10 | EM / AFM | Visualización directa de loops y puentes | Baja; decenas a cientos de moléculas | No; confirma formación de loop | Longitudes de contorno, frecuencias de puente | `experimental` | PMID 2667765; DOI 10.1016/0092-8674(89)90435-2; PMID 28316324 |
| M11 | Magnetic tweezers / TPM | Distancia extremo-extremo; cinética y fuerzas de looping | Baja; single-molecule | No; testea sistemas específicos | Transiciones loop/unloop, tiempos de vida | `experimental` | PMID 26501343; DOI 10.3390/biom5042782 |
| M12 | MEME / STREME | Motivos enriquecidos en un conjunto positivo | Media; miles de secuencias | Sí; devuelve PWM sin motivo curado | PWM, E-values, sitios | `computational` | PMID 25953851; DOI 10.1093/nar/gkv416; PMID 33760053 |
| M13 | TESA (ChIP-exo) | Motivos desde ChIP-exo con alineamiento ponderado en dos etapas | Alta; conjuntos ChIP-exo | Sí; reporta mejor precisión que herramientas establecidas | PWM/motivos | `computational` | PMID 38487805; DOI 10.1016/j.patter.2024.100927; PMID 34791440 |
| M14 | DNA shape | Minor groove width, roll, propeller twist | Alta; por secuencia | Sí; features para modelos de unión | Features de forma | `computational` | PMID 19865164; DOI 10.1038/nature08473 |
| M15 | Estructuras proteína-ADN | Contactos atómicos y deformación del ADN | Baja; un complejo por vez | No; explica especificidad y geometría | Estructuras, contactos, ángulos de bending | `structural` | PMID 7973627; DOI 10.1126/science.7973627; PMID 8638105 |
| M16 | AlphaFold3 | Predicción de estructura de complejos proteína-ADN | Media; por complejo | Parcial; prior estructural, no especificidad | Modelos 3D y métricas de confianza | `computational` | PMID 38718835; DOI 10.1038/s41586-024-07487-w |
| M17 | HTH / Pfam | Asignación de dominio y familia | Alta; escala proteoma | Parcial; prior de familia | Dominios HTH, familia | `computational` | PMID 33125078; DOI 10.1093/nar/gkaa913; limitación PMID 25452338 |
| M18 | Genómica comparada / footprinting filogenético | Motivos y regulones conservados entre ortólogos | Media-alta; multi-genoma | Sí; footprinting filogenético | Regulones y motivos candidatos | `computational` | PMID 19884135; DOI 10.1093/nar/gkp894; PMID 24175918 |

### 4.2 Ruta ab initio recomendada (sin PWM curado en runtime)

1. **Si hay ChIP-exo:** TESA o MEME/STREME sobre los footprints; es la ruta con mejor resolución y la que reporta resultados cuantitativos en procariotas (90 conjuntos de proChIPdb, mejor precisión que herramientas establecidas).
2. **Si hay ChIP-seq:** MEME-ChIP/STREME sobre peaks; usar el PWM con E-value y estabilidad como criterio, no un consenso.
3. **Si no hay ChIP pero hay genomas relacionados:** footprinting filogenético/RegPrecise; buscar motivos conservados en regiones upstream de ortólogos y mapear el regulón.
4. **Si solo hay genoma + proteoma:** usar HTH/Pfam para priorizar familia y longitud; no prometer especificidad. Declarar `motif_prior_only` y `specificity_unknown`.
5. **En todos los casos:** DNA shape y estructura como *rerank*, no como fuente de PWM; el loop se propone por pares motivo–motivo y se valida aparte.
6. **Para benchmark multi-especie:** usar los datasets D01–D10 (§7.1); proChIPdb/CollecTF/RegPrecise tienen coordenadas de sitios, los Hi-C solo contactos, y ningún dataset resuelve loops TF por sí solo.

### 4.3 Límites por método

- **3C/4C/Hi-C:** sesgo de digestión/ligación, promedio poblacional, no resuelven el TF ni el motivo; en bacterias la señal de contacto específico es baja frente al fondo de organización del nucleoide.
- **ChIP-seq/ChIP-exo:** dependen de anticuerpo/tag; pueden capturar unión indirecta; ChIP-exo da resolución casi bp pero sigue siendo población; no prueban que el loop sea funcional.
- **Loop-seq:** mide bendability intrínseca de ADN desnudo; no mide loops mediados por proteínas; los datos publicados son mayormente de levadura, no de bacterias.
- **FRET/tweezers/EM/AFM:** in vitro, constructo-específicos, baja escala; las longitudes de contorno de EM no son distancias genómicas.
- **Footprinting:** in vitro; un footprint no es afinidad ni loop.
- **Genética de fase:** es la prueba funcional más directa, pero indirecta; confundida por fuerza del promotor/operador; requiere controles de espaciado y orientación.
- **MEME/STREME/TESA:** necesitan un conjunto positivo enriquecido; no son loop-aware; pueden devolver motivos de cofactores; TESA está benchmarkeado en 90 conjuntos procariotas de ChIP-exo y reporta mejor precisión, pero no reemplaza validación.
- **DNA shape:** no es un motivo por sí sola; su aporte depende del contexto y de la disponibilidad de estructuras.
- **AlphaFold3:** predice estructura, no PWM ni Kd; la deformación del ADN y la topología de loops están limitadas; puede dar falsa confianza en interfaces proteína-ADN.
- **HTH/Pfam:** mismo fold no implica misma especificidad; NagC/Mlc es el contraejemplo más claro.
- **Genómica comparada:** depende de ortólogos, mapas de operones y alineamientos; no detecta loops.

## 5. Preguntas clave

### P1. ¿Qué casos bacterianos tienen evidencia cuantitativa de looping y a qué distancias?

Los casos con distancia en pb y evidencia física o genética fuerte son:

| Sistema | TF | Distancia | Evidencia del loop |
|---|---|---:|---|
| `lacZYA` | LacI | 92 pb (O1–O3), 401 pb (O1–O2) | Genética de represión cooperativa; mutantes de operador; AFM de un loop de 91 pb (PMID 26878689); EM clásica (revisión PMID 9701798) |
| `araBAD` | AraC | 211 pb (araI–araO2) | Represión in vivo, dependencia de espaciado, periodicidad 11.1 pb, inversión de `araO2` |
| `galETKM` | GalR | 113 pb (OE–OI) | Transcripción in vitro, FRET, magnetic tweezers, AFM, genética de fase |
| `deo` | DeoR | 280, 600, 880 pb | EM de loops simples y dobles |
| `melR`/`melAB` | MelR | 177 pb | Genética de represión; loop inferido |
| `nagE`-`nagBACD` | NagC | 9 giros (sin pb) | Genética de fase; DNase I hipersensible |
| `glnA` | NtrC | 390 pb (constructo), 3 giros (natural) | EM de loops NtrC–RNAP; genética de oligomerización |
| λ `pRM`/`pR` | CI | ~2.3–2.4 kb | EM, single-molecule imaging, genética |

Los NAPs (H-NS, StpA, Lsr2, MvaT) tienen evidencia física de puentes, pero **no una distancia de operador fija**: H-NS/Lsr2/MvaT puentean regiones AT-rich y StpA forma filamentos con H-NS; HU/IHF/Fis son arquitectos, no loops de dos sitios con distancia definida. Fuera de *E. coli*, los casos con pb son PurR (32 pb, *B. subtilis*), Rco (75 pb, *B. subtilis*), AmrZ (152 pb, *P. aeruginosa*), Fur (68.5 pb, *H. pylori*) y CRP (310 pb, *V. cholerae*); XylR, Caulobacter, Lsr2, MvaT, BldD, GlxR y CarD no reportan distancia.

### P2. ¿Qué fracción tiene fase intermedia? ¿Eso contradice el modelo de fase rígida?

- **5/15 (33.3%)** de las distancias en pb; **5/9 (55.6%)** de los casos con pb y estado `demonstrated`; **5/8 (62.5%)** si se excluye el constructo engineered de NtrC.
- **3/15 `opposite_face`:** `amrZ_PalgD` (152 pb, derivada aprox.), `fur_Hpylori_arsR` (68.5 pb, derivada) y `crp_Vcholerae_ompT` (310 pb). Los tres son no-E. coli; no hay `opposite_face` en *E. coli* en este corpus.
- **0/5** casos no-E. coli con pb son `intermediate`.
- Los `intermediate` con pb son: `lac_O1_O3` (92), `lac_O1_O2` (401), `galR_OE_OI` (113), `deoR_O1_O2` (280), `deoR_O1_O3` (880).

No contradice la existencia de fase helicoidal; **contradice un filtro rígido con período 10.5**. Razones:

1. El período helicoidal no es constante: AraC reporta 11.1 pb *in vivo*; GalR describe 113 pb como ~11 giros (período ~10.3). Con esos períodos, casos `intermediate` pasan a `same_face`.
2. Las proteínas inducen bending/untwisting; el modelo de B-DNA recto no lo captura.
3. La distancia puede ser centro-a-centro o borde-a-borde; la longitud del operador (~16–21 pb) desplaza la fase ~1.5–2 giros.
4. Los loops largos (401 pb en lac, 880 pb en deo, 2.3 kb en λ) tienen más margen topológico y no requieren una fase entera estricta.
5. La muestra está sesgada a loops que funcionan y a *E. coli*; la presencia de `opposite_face` en tres casos no-E. coli (dos derivados) tampoco es una regla, es una observación de este corpus.

**Recomendación:** fase como score continuo (`phase_score` tipo gaussiana), con período configurable (10.2–11.1), y reportar la clase bajo varios períodos. No usar `same_face` como requisito.

### P3. ¿Qué TFs tienen operadores degenerados y cómo se representan (PWM/consenso)?

| TF | Tipo de degeneración | Representación recomendada |
|---|---|---|
| LacI | O1/O2/O3 divergen; O2/O3 débiles | PWM/energy matrix (Spec-seq/Sort-seq); no consenso único |
| NagC/Mlc | solo TT/AA en ±5,6 conservados; ±11 discrimina NagC vs Mlc; linker fuera del HTH | Logo/PWM + reglas de linker; no consenso |
| PurR (*B. subtilis*) | PurBox1 fuerte vs PurBox2 débil; repetición invertida de 14 nt | Modelo de dos sitios con afinidades distintas; consenso + PWM |
| PurR (*E. coli*) | palíndromo imperfecto de 16 pb; un sitio por promotor | PWM/consenso; sin loop |
| AraC | half-sites directos degenerados (`araI1`/`araI2`/`araO2`) | PWM de half-sites + geometría de repetición directa |
| MelR | cuatro sitios de 18 pb no idénticos; repetición directa | PWM/consenso de 18 pb; la ocupación de dos sitios basta para activar |
| GalR | OE/OI de 16 pb, díada aproximada | Consenso de half-site + modelo de díada |
| TrpR | cinco operadores variantes | PWM múltiple o modelo de variantes; no un consenso único |
| AmrZ (*P. aeruginosa*) | cuatro ZBS degenerados; FRET y fase | PWM/consenso de ZBS + geometría de repetición |
| Fur (*H. pylori*) | operadores múltiples con afinidades dependientes de metal | PWM/posición + footprints |
| BldD (*S. coelicolor*) | BldD box de baja conservación; dos sitios por diana | Consenso/PWM; sin loop demostrado |

**Mensaje:** el consenso es útil para sembrar la búsqueda, pero no para representar la degeneración. Para un pipeline ab initio, el mínimo es un PWM/energy matrix; si no hay datos de unión, se pueden descubrir varios motivos (no uno) y modelar su afinidad relativa.

### P4. ¿Se puede descubrir el motivo y el loop sin PWM curado? ¿Qué métodos ab initio existen y qué resultados reportan?

**Sí, con datos de unión o señal comparativa; no, solo con genoma + proteoma.**

- **Con ChIP-exo/ChIP-seq:** se pueden llamar picos y correr MEME/STREME o TESA. MEME/STREME devuelven PWM y E-values; TESA reporta mejor precisión que herramientas establecidas en 90 conjuntos procariotas de ChIP-exo (benchmark sobre proChIPdb). Es la ruta más directa a un PWM sin curaduría.
- **Con genómica comparada:** footprinting filogenético entre ortólogos (RegPrecise y similares) descubre motivos conservados y regulones; no requiere PWM curado, pero requiere genomas relacionados y mapas de operones.
- **Con SELEX/Spec-seq/Sort-seq:** se obtiene una energy matrix directamente; es la mejor representación de degeneración, pero es un experimento, no solo secuencia.
- **Sin ninguno de esos datos:** el problema es indeterminado. Con un genoma y un proteoma se puede proponer una familia y una longitud de motivo, pero muchas PWMs explican igual de bien las regiones; no hay señal para elegir bases. Cualquier pipeline que prometa especificidad en ese escenario está inventando.

**Loop:** se puede proponer un par candidato (motivo + distancia + orientación + fase + promotor), pero no demostrarlo. La validación requiere 3C/4C, ChIP-exo, footprinting, genética de fase o single-molecule.

### P5. ¿El proteoma (dominios HTH, familias, estructura) alcanza para predecir especificidad de unión? ¿Con qué límites?

**Alcanza para priorizar, no para predecir bases.**

- **Sí:** Pfam/HMMER detecta dominios HTH y asigna familia; la arquitectura (dímero, tetrámero, dos HTH) sugiere longitud y orientación del motivo (palíndromo vs repetición directa). La estructura puede explicar contactos y geometría.
- **No:** el mismo fold no determina la especificidad. NagC y Mlc tienen HTH casi idénticos pero operadores distintos; la diferencia está en el linker. LacI y GalR comparten familia y fold, pero reconocen operadores distintos (PMID 19269243). AlphaFold3 puede modelar un complejo, pero no devuelve PWM, Kd ni ranking de mutantes.
- **Límite práctico:** el proteoma sirve como prior para restringir el espacio de búsqueda (longitud, simetría, familia) y para descartar TFs sin dominio de unión; no reemplaza datos de unión, genómica comparada o una energy matrix.

### P6. ¿Qué benchmark público o datos de ChIP-exo/3C servirían para evaluar multi-especie?

Ver §7. Los principales: proChIPdb, RegulonDB, CollecTF, PRODORIC y RegPrecise; ChIP-exo de *E. coli* (sigma/RNAP/Fis/IHF); ChIP-seq de AmrZ (*P. aeruginosa*) y GlxR (*C. glutamicum*); Hi-C de *B. subtilis*, *V. cholerae*, *M. tuberculosis* y *Streptomyces*; 3C de GalR y Hi-C de *E. coli*. Para multi-especie, usar RegPrecise para positivos comparativos, proChIPdb/CollecTF para motivos y ocupación, y los Hi-C solo para contexto de organización; los loops físicos con distancia solo existen para unos pocos sistemas (lac, ara, gal, deo, λ, Rco, AmrZ, Fur, CRP).

## 6. Recomendaciones de diseño para un pipeline ab initio

### 6.1 Qué se puede y no se puede inferir solo con ADN + proteoma + anotación

| Inferible | No inferible | Dato mínimo adicional |
|---|---|---|
| Familia/fold del TF; dominio HTH; arquitectura de oligomerización probable | Especificidad de bases; PWM; afinidad relativa | ChIP-exo/seq, SELEX/Spec-seq o genómica comparada |
| Contexto de operón, TSS, regiones intergénicas e intra-operónicas | Estado de efector, cooperatividad, asistencia de NAPs | Bioquímica/estructura, datos de expresión, ensayos de fase |
| Distancias, orientación y fase entre sitios candidatos | Si el par está realmente looped in vivo | 3C/4C, ChIP-exo, single-molecule, genética de fase |
| Prior de familia para longitud/simetría del motivo | Supercoiling local y deformación del ADN | Topología, magnetic tweezers, estructuras |
| Conservación de motivos entre ortólogos | Distancias de NAPs (H-NS, StpA, Lsr2, MvaT) | AFM/EM, Hi-C, single-molecule |

### 6.2 Pipeline propuesto

1. **Entrada:** genoma FASTA, GFF/anotación, proteoma, mapas de operones/TSS si existen. No usar operadores/PWM curados en runtime.
2. **Inventario de TFs:** HMMER/Pfam para HTH y familias; anotar dominio, arquitectura y posible oligomerización. No asignar motivo por fold.
3. **Espacio de búsqueda:** regiones intergénicas aguas arriba (p. ej. −500..+100 respecto del TSS) **y** intra-operónicas. El loop de lac tiene O2 dentro de `lacZ`; el de gal tiene OI dentro de `galE`. Restringir a intergénicas pierde casos documentados.
4. **Prior de motivo:** si hay ChIP-exo/seq, usar peaks; si no, genómica comparada/ortólogos; si no, usar un PWM público solo como *prior* y declararlo (no como verdad). Sin ninguno, el pipeline debe decir "no identificable" en vez de inventar.
5. **Descubrimiento de novo:** MEME/STREME sobre el conjunto positivo; TESA si es ChIP-exo; múltiples anchos de motivo; fondo adecuado (intergénicas o barajado); reportar E-value y estabilidad.
6. **Escaneo:** PWM/energy matrix en ambas hebras; DNA shape; conservación; umbral calibrado con negativos (barajados, reversos, codificantes, regiones no reguladas).
7. **Emparejamiento:** ventana primaria 20–1000 pb; permitir >1 kb solo con prior de enhancer/oligomerización (σ54, λ); orientación directa/invertida; fase como score blando con período 10.2–11.1; no filtrar por `same_face`.
8. **Ranking:** fuerza del motivo × proximidad al promotor × distancia/orientación × conservación × plausibilidad estructural (dímero/tetrámero, linker) × sitios de NAPs (HU/IHF/Fis) × supercoiling. Calibrar pesos contra una referencia multi-TF.
9. **Validación/controles:** positivos retenidos (lac, ara, gal, deo, mel, nag), negativos (TrpR, pares de motivos en tándem sin loop, regiones codificantes), motivos barajados, motivos reversos, TFs señuelo, operones no regulados. Reportar precision@k, no solo sensibilidad.
10. **Salida:** `candidate`, `motif_pair_hypothesis`, `phase_class`, `distance_status`, `evidence`; nunca `loop demonstrated`. Si no hay datos de unión, `motif_prior_only` y `specificity_unknown`.

### 6.3 Reglas concretas anti-falsos-positivos

- No llamar loop a dos motivos cercanos sin promotor/operón en el medio o sin arquitectura de oligomerización.
- No llamar loop a un par de motivos en tándem adyacente (p. ej. MelR −42.5/−62.5, 20 pb) solo porque están cerca; eso es ocupación cooperativa, no puente.
- Exigir que al menos uno de los sitios esté en una región reguladora plausible (promotor, UTR, intra-operón) y que la distancia sea compatible con el tamaño del complejo.
- Penalizar `opposite_face` pero no excluir; hay 3 casos no-E. coli en `opposite_face` (AmrZ, Fur, CRP), pero la muestra es chica y dos distancias son derivadas.
- Si el TF es un represor con un solo sitio por promotor (PurR *E. coli*), no forzar un loop.
- Si el "loop" propuesto es en realidad un ciclo regulatorio (TF regula su propio gen), no mezclarlo: son conceptos distintos.

## 7. Benchmarks y datos públicos

| Recurso | Contenido | Uso recomendado | Límite | Ref |
|---|---|---|---|---|
| **proChIPdb** | ChIP-seq/exo procariota curado | Evaluar ocupación y descubrimiento de motivos multi-especie; TESA usó 90 conjuntos | Cobertura desigual por especie; no es loop | PMID 34791440; DOI 10.1093/nar/gkab1043 |
| **RegulonDB** | Regulación curada de *E. coli* K-12 | Gold de TF–diana y operadores para evaluación, no para runtime | Solo *E. coli*; curaduría | PMID 30395280; DOI 10.1093/nar/gky1077 |
| **CollecTF** | TFBS validados experimentalmente en bacterias | Evaluación de motivos y especificidad multi-especie | Curaduría heterogénea; sesgo a patógenos | PMID 24234444; DOI 10.1093/nar/gkt1123 |
| **PRODORIC** | Regulación procariota y sitios de unión | Comparación/evaluación; no usar PWM curado en runtime | Curaduría; cobertura variable | PMID 34850133; DOI 10.1093/nar/gkab1110 |
| **RegPrecise** | Regulones inferidos por genómica comparada | Positivos multi-especie y comparación de motivos | Inferencia, no validación física | PMID 19884135; DOI 10.1093/nar/gkp894; PMID 24175918 |
| **ChIP-exo *E. coli*** | σ70/σ32/σ54, RNAP, Fis, IHF a resolución bp | Benchmark de motivos y ocupación; DNA shape | Solo *E. coli*; anticuerpos | PMID 35483960; DOI 10.1101/gr.276544.121 |
| **ChIP-exo TFs no caracterizados** | 40 TFs candidatos, ENA PRJNA435923 | Evaluación de descubrimiento en TFs poco estudiados | Cobertura y calidad variable | [PRJNA435923](https://www.ebi.ac.uk/ena/browser/view/PRJNA435923) |
| **3C GalR** | Contactos inter-segmento de operadores GalR | Validación de loops físicos en *E. coli* | Un sistema; población | PMID 22733746; DOI 10.1073/pnas.1208595109 |
| **Hi-C *E. coli*** | Contactos globales; NAPs y MukBEF | Contexto de organización; no resuelve loops TF | Dominios, no pares TF–TF | PMID 29358050; DOI 10.1016/j.cell.2017.12.027 |
| **Loop-seq** | Cyclizability de fragmentos de ADN | Prior de bendability del ADN; no loop de TF | Levadura, ADN desnudo | PMID 33328628; DOI 10.1038/s41586-020-03052-3 |

### 7.1 Datasets multi-especie: coordenadas vs ocupación

| ID | Recurso | Especie(s) / tipo | ¿Coordenadas de sitios? | Uso | Límite | Ref |
|---|---|---|---|---|---|---|
| D01 | proChIPdb | Procariotas; ChIP-seq/exo | **Sí:** sitios curados y visor genómico | Benchmark de motivos/ocupación multi-especie | Cobertura desigual; no loops | PMID 34791440; DOI 10.1093/nar/gkab1043 |
| D02 | RegPrecise | Múltiples bacterias; genómica comparada | **Sí:** sitios predichos (inferidos) | Positivos multi-especie y comparación de motivos | Inferencia, no validación física | PMID 19884135; DOI 10.1093/nar/gkp894 |
| D03 | CollecTF | Múltiples bacterias; TFBS validados | **Sí:** TFBS experimentales | Evaluación de motivos y especificidad | Curaduría heterogénea; sesgo a patógenos | PMID 24234444; DOI 10.1093/nar/gkt1123 |
| D04 | PRODORIC | Múltiples procariotas; curaduría | **Parcial:** sitios/PWM curados | Prior/evaluación; no runtime | Curaduría; cobertura variable | PMID 34850133; DOI 10.1093/nar/gkab1110 |
| D05 | *B. subtilis* Hi-C | *B. subtilis*; Hi-C | **No:** mapas de contacto | Organización del cromosoma | No da sitios de TF ni loops TF | PMID 26295962; DOI 10.1016/j.molcel.2015.07.020 |
| D06 | *V. cholerae* Hi-C/3C | *V. cholerae*; Hi-C/3C | **No:** contactos | Organización; MatP/ter | No da sitios de TF | PMID 33382984; DOI 10.1016/j.molcel.2020.12.013; [GSE273188](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE273188) |
| D07 | *M. tuberculosis* Hi-C | *M. tuberculosis* H37Rv/H37Ra; Hi-C | **No:** contactos/CIDs | Organización y hypoxia | No da sitios de TF | PMID 40192326; DOI 10.1128/msystems.00562-24 |
| D08 | *Streptomyces* Hi-C | *S. venezuelae*; Hi-C | **No:** contactos | Organización durante esporulación | No da sitios de TF | [E-MTAB-16021](https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-16021) |
| D09 | *P. aeruginosa* AmrZ ChIP-seq | *P. aeruginosa*; ChIP-seq | **Sí:** peaks/regiones | Ocupación y motivo de AmrZ | Un solo TF; no loops | PMID 27185826; DOI 10.1128/JB.00259-16 |
| D10 | *C. glutamicum* GlxR ChIP-seq | *C. glutamicum*; ChIP-seq | **Sí:** peaks/regiones | Ocupación y motivo de GlxR | Un solo TF; no loops | PMID 23103979; DOI 10.1099/mic.0.062059-0 |

**Qué se puede y qué no se puede evaluar con estos datasets**

- **Coordenadas de sitios:** proChIPdb (curadas), CollecTF (validadas), RegPrecise (predichas) y los ChIP-seq D09/D10 (peaks). Son suficientes para evaluar recuperación de motivos y ocupación, no para demostrar loops.
- **Solo contactos:** los Hi-C/3C D05–D08 dan mapas de contacto y dominios, pero **no** coordenadas de sitios de TF ni pares TF–TF.
- **Loops físicos:** siguen siendo escasos y no sistemáticos (Rco, AmrZ, Fur, CRP en este corpus); no hay un dataset multi-especie balanceado de distancias de loops.

### 7.2 Diseño de evaluación multi-especie sugerido

1. Entrenar/ajustar en *E. coli* K-12 y evaluar en *B. subtilis* 168, *P. aeruginosa*, *V. cholerae* o *M. tuberculosis*, usando proChIPdb/CollecTF para motivos y RegPrecise para positivos comparativos.
2. Leave-one-species-out: no usar la especie test para elegir umbrales ni pesos.
3. Métricas: recuperación de motivos conocidos (Tomtom/similitud), AUPRC de pares TF–sitio, calibración de fase, recuperación de distancia/orientación, tasa de falsos positivos en controles.
4. Para loops físicos, usar los pocos sistemas con 3C/EM/single-molecule (lac, ara, gal, deo, λ, Rco, AmrZ, Fur, CRP) como test de ranking, no como entrenamiento; los Hi-C D05–D08 solo sirven para contexto de organización.
5. Reportar por separado rendimiento en TFs con PWM conocido vs TFs sin PWM; el segundo es el caso realista del pipeline.

## 8. Límites y amenazas a la validez

- **Sesgo *E. coli*:** 19/31 casos (61%) son *E. coli*, *E. coli*/*S. enterica* o fago λ. Hay 12 casos no-E. coli, pero 3 son candidatos sin loop demostrado y 8 son loops/puentes en su mayoría inferidos; PurR, Rco, AmrZ, Fur y CRP tienen pb. Las conclusiones sobre fase no son poblacionales.
- **N pequeño y cobertura desigual:** 15 distancias en pb; la fracción 5/15 no es una estimación poblacional y está sesgada a sistemas clásicos. Solo 5 distancias son no-E. coli y **ninguna es `intermediate`**; *Streptomyces*, *Corynebacterium* y *Myxococcus* no aportan distancias, y *Mycobacterium*/*Helicobacter* aportan puentes o compactación, no loops de dos operadores con distancia.
- **Datasets con coordenadas vs ocupación:** proChIPdb/CollecTF/RegPrecise/D09–D10 dan coordenadas de sitios o peaks; los Hi-C/3C D05–D08 dan solo contactos. No existe un dataset multi-especie de loops físicos con distancia ni un gold balanceado de fase.
- **Ambigüedad centro/borde:** muchas fuentes no aclaran si la distancia es centro-a-centro. GalR reporta 113 pb y 114 pb en distintas fuentes. La fase cambia ~1.5–2 giros según el criterio.
- **Distancias de EM:** los loops de DeoR son longitudes de contorno en EM, no distancias genómicas exactas; pueden incluir el volumen del complejo.
- **Período variable:** el período 10.5 es un promedio; los datos de AraC (11.1) y GalR (~10.3) muestran variación. Sin medir el período local, la clase de fase es una hipótesis geométrica.
- **Evidencia heterogénea:** algunos loops son `demonstrated` por EM/3C, otros `inferred` por genética. La tabla separa estados, pero el lector debe resistir la tentación de tratarlos como equivalentes.
- **NAPs:** H-NS/StpA/Lsr2/MvaT no tienen distancia fija; HU/IHF/Fis son arquitectos. No se pueden tratar como TFs con dos operadores.
- **Métodos de loop:** baja escala, in vitro, población; no existe una referencia multi-especie de loops físicos con distancia.
- **AlphaFold/HTH:** no sustituyen datos de unión; el contraejemplo NagC/Mlc es directo.
- **Restricción de runtime:** este documento usa operadores/PWM curados solo para literatura/evaluación; el pipeline no debe consumirlos en runtime. Si se usan como prior, declararlo y medir el aporte.
- **No se identificaron loops nuevos:** todas las filas son casos publicados; las distancias derivadas están marcadas.

## 9. Fuentes principales

- Oehler S, Amouyal M, Kolkhof P, von Wilcken-Bergmann B, Müller-Hill B. Quality and position of the three lac operators of E. coli define efficiency of repression. *EMBO J* 1994. PMID [8045263](https://pubmed.ncbi.nlm.nih.gov/8045263/); DOI [10.1002/j.1460-2075.1994.tb06637.x](https://doi.org/10.1002/j.1460-2075.1994.tb06637.x).
- Fulcrand G, Chapagain P, Dunlap D, Leng F. Direct observation of a 91 bp LacI-mediated, negatively supercoiled DNA loop by atomic force microscope. *FEBS Lett* 2016. PMID [26878689](https://pubmed.ncbi.nlm.nih.gov/26878689/); DOI [10.1002/1873-3468.12094](https://doi.org/10.1002/1873-3468.12094).
- Müller-Hill B. The function of auxiliary operators. *Mol Microbiol* 1998. PMID [9701798](https://pubmed.ncbi.nlm.nih.gov/9701798/); DOI [10.1046/j.1365-2958.1998.00870.x](https://doi.org/10.1046/j.1365-2958.1998.00870.x).
- Lee DH, Schleif RF. In vivo DNA loops in araCBAD: size limits and helical repeat. *PNAS* 1989. PMID [2643114](https://pubmed.ncbi.nlm.nih.gov/2643114/); DOI [10.1073/pnas.86.2.476](https://doi.org/10.1073/pnas.86.2.476).
- Seabold RR, Schleif RF. Apo-AraC actively seeks to loop. *J Mol Biol* 1998. PMID [9600836](https://pubmed.ncbi.nlm.nih.gov/9600836/); DOI [10.1006/jmbi.1998.1713](https://doi.org/10.1006/jmbi.1998.1713).
- Lewis DEA, Adhya S. In vitro repression of the gal promoters by GalR and HU depends on the proper helical phasing of the two operators. *J Biol Chem* 2002. PMID [11700313](https://pubmed.ncbi.nlm.nih.gov/11700313/); DOI [10.1074/jbc.M108456200](https://doi.org/10.1074/jbc.M108456200).
- Lewis DEA, Adhya S. Molecular mechanisms of transcription initiation at gal promoters and their multi-level regulation by GalR, CRP and DNA loop. *Biomolecules* 2015. PMID [26501343](https://pubmed.ncbi.nlm.nih.gov/26501343/); DOI [10.3390/biom5042782](https://doi.org/10.3390/biom5042782).
- Amouyal M, Mortensen L, Buc H, Hammer K. Single and double loop formation when deoR repressor binds to its natural operator sites. *Cell* 1989. PMID [2667765](https://pubmed.ncbi.nlm.nih.gov/2667765/); DOI [10.1016/0092-8674(89)90435-2](<https://doi.org/10.1016/0092-8674(89)90435-2>).
- Wade JT, Belyaeva TA, Hyde EI, Busby SJW. Repression of the Escherichia coli melR promoter by MelR: evidence that efficient repression requires the formation of a repression loop. *Mol Microbiol* 2000. PMID [10760179](https://pubmed.ncbi.nlm.nih.gov/10760179/); DOI [10.1046/j.1365-2958.2000.01850.x](https://doi.org/10.1046/j.1365-2958.2000.01850.x).
- Grainger DC, Webster CL, Belyaeva TA, Hyde EI, Busby SJW. Transcription activation at the Escherichia coli melAB promoter: interactions of MelR with its DNA target site and with domain 4 of the RNA polymerase sigma subunit. *Mol Microbiol* 2004. PMID [14982625](https://pubmed.ncbi.nlm.nih.gov/14982625/); DOI [10.1111/j.1365-2958.2003.03929.x](https://doi.org/10.1111/j.1365-2958.2003.03929.x).
- Plumbridge J, Kolb A. DNA loop formation between Nag repressor molecules bound to its two operator sites is necessary for repression of the nag regulon of Escherichia coli in vivo. *Mol Microbiol* 1993. PMID [7934873](https://pubmed.ncbi.nlm.nih.gov/7934873/); DOI [10.1111/j.1365-2958.1993.tb00969.x](https://doi.org/10.1111/j.1365-2958.1993.tb00969.x).
- Plumbridge J, Kolb A. CAP and Nag repressor binding to the regulatory regions of the nagE-B and manX genes of Escherichia coli. *J Mol Biol* 1991. PMID [1848637](https://pubmed.ncbi.nlm.nih.gov/1848637/); DOI [10.1016/0022-2836(91)90524-a](<https://doi.org/10.1016/0022-2836(91)90524-a>).
- Bréchemier-Baey D, Domínguez-Ramírez L, Oberto J, Plumbridge J. Operator recognition by the ROK transcription factor family members, NagC and Mlc. *Nucleic Acids Res* 2015. PMID [25452338](https://pubmed.ncbi.nlm.nih.gov/25452338/); DOI [10.1093/nar/gku1265](https://doi.org/10.1093/nar/gku1265).
- Bera AK, Zhu J, Zalkin H, Smith JL. Functional dissection of the Bacillus subtilis pur operator site. *J Bacteriol* 2003. PMID [12837784](https://pubmed.ncbi.nlm.nih.gov/12837784/); DOI [10.1128/jb.185.14.4099-4109.2003](https://doi.org/10.1128/jb.185.14.4099-4109.2003).
- Devroede N, Thia-Toong TL, Gigot D, Maes D, Charlier D. Purine and pyrimidine-specific repression of the Escherichia coli carAB operon are functionally and structurally coupled. *J Mol Biol* 2004. PMID [14741201](https://pubmed.ncbi.nlm.nih.gov/14741201/); DOI [10.1016/j.jmb.2003.12.024](https://doi.org/10.1016/j.jmb.2003.12.024).
- Kinebuchi T, Shimamoto N. One-dimensional diffusion of TrpR along DNA enhances its affinity for the operator by chemical ratchet mechanism. *Sci Rep* 2021. PMID [33608564](https://pubmed.ncbi.nlm.nih.gov/33608564/); DOI [10.1038/s41598-021-83156-6](https://doi.org/10.1038/s41598-021-83156-6).
- Su W, Porter S, Kustu S, Echols H. DNA-looping and enhancer activity: association between DNA-bound NtrC activator and RNA polymerase at the bacterial glnA promoter. *PNAS* 1990. PMID [2164685](https://pubmed.ncbi.nlm.nih.gov/2164685/); DOI [10.1073/pnas.87.14.5504](https://doi.org/10.1073/pnas.87.14.5504).
- Porter SC, North AK, Wedel AB, Kustu S. Oligomerization of NTRC at the glnA enhancer is required for transcriptional activation. *Genes Dev* 1993. PMID [7901122](https://pubmed.ncbi.nlm.nih.gov/7901122/); DOI [10.1101/gad.7.11.2258](https://doi.org/10.1101/gad.7.11.2258).
- Hensel Z, Weng X, Lagda AC, Xiao J. Transcription-factor-mediated DNA looping probed by high-resolution, single-molecule imaging in live E. coli cells. *PLoS Biol* 2013. PMID [23853547](https://pubmed.ncbi.nlm.nih.gov/23853547/); DOI [10.1371/journal.pbio.1001591](https://doi.org/10.1371/journal.pbio.1001591).
- Dodd IB, Shearwin KE, Perkins AJ, Burr T, Hochschild A, Egan JB. Cooperativity in long-range gene regulation by the lambda CI repressor. *Genes Dev* 2004. PMID [14871931](https://pubmed.ncbi.nlm.nih.gov/14871931/); DOI [10.1101/gad.1167904](https://doi.org/10.1101/gad.1167904).
- Barnes SL, Belliveau NM, Ireland WT, Kinney JB, Phillips R. Mapping DNA sequence to transcription factor binding energy in vivo. *PLoS Comput Biol* 2019. PMID [30716072](https://pubmed.ncbi.nlm.nih.gov/30716072/); DOI [10.1371/journal.pcbi.1006226](https://doi.org/10.1371/journal.pcbi.1006226).
- Zuo Z, Chang Y, Stormo GD. A quantitative understanding of lac repressor's binding specificity and flexibility. *Quant Biol* 2015. PMID [26752632](https://pubmed.ncbi.nlm.nih.gov/26752632/); DOI [10.1007/s40484-015-0044-z](https://doi.org/10.1007/s40484-015-0044-z).
- Swint-Kruse L, Matthews KS. Allostery in the LacI/GalR family: variations on a theme. *Curr Opin Microbiol* 2009. PMID [19269243](https://pubmed.ncbi.nlm.nih.gov/19269243/); DOI [10.1016/j.mib.2009.01.009](https://doi.org/10.1016/j.mib.2009.01.009).
- Japaridze A, et al. Spatial organization of DNA sequences directs the assembly of bacterial chromatin by a nucleoid-associated protein. *J Biol Chem* 2017. PMID [28316324](https://pubmed.ncbi.nlm.nih.gov/28316324/); DOI [10.1074/jbc.M117.780239](https://doi.org/10.1074/jbc.M117.780239).
- Hustmyer CM, Wolfe MB, Welch RA, Landick R. RfaH counter-silences inhibition of transcript elongation by H-NS-StpA nucleoprotein filaments in pathogenic Escherichia coli. *mBio* 2022. PMID [36264101](https://pubmed.ncbi.nlm.nih.gov/36264101/); DOI [10.1128/mbio.02662-22](https://doi.org/10.1128/mbio.02662-22).
- Dame RT. The role of nucleoid-associated proteins in the organization and compaction of bacterial chromatin. *Mol Microbiol* 2005. PMID [15853876](https://pubmed.ncbi.nlm.nih.gov/15853876/); DOI [10.1111/j.1365-2958.2005.04598.x](https://doi.org/10.1111/j.1365-2958.2005.04598.x).
- John J, et al. Genome-wide promoter assembly in E. coli measured at single-base resolution. *Genome Res* 2022. PMID [35483960](https://pubmed.ncbi.nlm.nih.gov/35483960/); DOI [10.1101/gr.276544.121](https://doi.org/10.1101/gr.276544.121).
- Qian Z, Dimitriadis EK, Edgar R, Eswaramoorthy P, Adhya S. Galactose repressor mediated intersegmental chromosomal connections in Escherichia coli. *PNAS* 2012. PMID [22733746](https://pubmed.ncbi.nlm.nih.gov/22733746/); DOI [10.1073/pnas.1208595109](https://doi.org/10.1073/pnas.1208595109).
- Lioy VS, et al. Multiscale structuring of the E. coli chromosome by nucleoid-associated and condensin proteins. *Cell* 2018. PMID [29358050](https://pubmed.ncbi.nlm.nih.gov/29358050/); DOI [10.1016/j.cell.2017.12.027](https://doi.org/10.1016/j.cell.2017.12.027).
- Dekker J, Rippe K, Dekker M, Kleckner N. Capturing chromosome conformation. *Science* 2002. PMID [11847345](https://pubmed.ncbi.nlm.nih.gov/11847345/); DOI [10.1126/science.1067799](https://doi.org/10.1126/science.1067799).
- Simonis M, et al. Nuclear organization of active and inactive chromatin domains uncovered by chromosome conformation capture-on-chip (4C). *Nat Genet* 2006. PMID [17033623](https://pubmed.ncbi.nlm.nih.gov/17033623/); DOI [10.1038/ng1896](https://doi.org/10.1038/ng1896).
- Lieberman-Aiden E, et al. Comprehensive mapping of long-range interactions reveals folding principles of the human genome. *Science* 2009. PMID [19815776](https://pubmed.ncbi.nlm.nih.gov/19815776/); DOI [10.1126/science.1181369](https://doi.org/10.1126/science.1181369).
- Johnson DS, Mortazavi A, Myers RM, Wold B. Genome-wide mapping of in vivo protein-DNA interactions. *Science* 2007. PMID [17540862](https://pubmed.ncbi.nlm.nih.gov/17540862/); DOI [10.1126/science.1141319](https://doi.org/10.1126/science.1141319).
- Rhee HS, Pugh BF. Comprehensive genome-wide protein-DNA interactions detected at single-nucleotide resolution. *Cell* 2011. PMID [22153082](https://pubmed.ncbi.nlm.nih.gov/22153082/); DOI [10.1016/j.cell.2011.11.013](https://doi.org/10.1016/j.cell.2011.11.013).
- Basu A, et al. Measuring DNA mechanics on the genome scale. *Nature* 2021. PMID [33328628](https://pubmed.ncbi.nlm.nih.gov/33328628/); DOI [10.1038/s41586-020-03052-3](https://doi.org/10.1038/s41586-020-03052-3).
- Galas DJ, Schmitz A. DNAse footprinting: a simple method for the detection of protein-DNA binding specificity. *Nucleic Acids Res* 1978. PMID [212715](https://pubmed.ncbi.nlm.nih.gov/212715/); DOI [10.1093/nar/5.9.3157](https://doi.org/10.1093/nar/5.9.3157).
- Bailey TL, Johnson J, Grant CE, Noble WS. The MEME Suite. *Nucleic Acids Res* 2015. PMID [25953851](https://pubmed.ncbi.nlm.nih.gov/25953851/); DOI [10.1093/nar/gkv416](https://doi.org/10.1093/nar/gkv416).
- Bailey TL. STREME: accurate and versatile sequence motif discovery. *Bioinformatics* 2021. PMID [33760053](https://pubmed.ncbi.nlm.nih.gov/33760053/); DOI [10.1093/bioinformatics/btab203](https://doi.org/10.1093/bioinformatics/btab203).
- Li Y, et al. A weighted two-stage sequence alignment framework to identify motifs from ChIP-exo data. *Patterns* 2024. PMID [38487805](https://pubmed.ncbi.nlm.nih.gov/38487805/); DOI [10.1016/j.patter.2024.100927](https://doi.org/10.1016/j.patter.2024.100927).
- Decker KT, et al. proChIPdb: a chromatin immunoprecipitation database for prokaryotic organisms. *Nucleic Acids Res* 2022. PMID [34791440](https://pubmed.ncbi.nlm.nih.gov/34791440/); DOI [10.1093/nar/gkab1043](https://doi.org/10.1093/nar/gkab1043).
- Rohs R, et al. The role of DNA shape in protein-DNA recognition. *Nature* 2009. PMID [19865164](https://pubmed.ncbi.nlm.nih.gov/19865164/); DOI [10.1038/nature08473](https://doi.org/10.1038/nature08473).
- Schumacher MA, Choi KY, Zalkin H, Brennan RG. Crystal structure of LacI member, PurR, bound to DNA: minor groove binding by alpha helices. *Science* 1994. PMID [7973627](https://pubmed.ncbi.nlm.nih.gov/7973627/); DOI [10.1126/science.7973627](https://doi.org/10.1126/science.7973627).
- Lewis M, et al. Crystal structure of the lactose operon repressor and its complexes with DNA and inducer. *Science* 1996. PMID [8638105](https://pubmed.ncbi.nlm.nih.gov/8638105/); DOI [10.1126/science.271.5253.1247](https://doi.org/10.1126/science.271.5253.1247).
- Abramson J, et al. Accurate structure prediction of biomolecular interactions with AlphaFold 3. *Nature* 2024. PMID [38718835](https://pubmed.ncbi.nlm.nih.gov/38718835/); DOI [10.1038/s41586-024-07487-w](https://doi.org/10.1038/s41586-024-07487-w).
- Mistry J, et al. Pfam: the protein families database in 2021. *Nucleic Acids Res* 2021. PMID [33125078](https://pubmed.ncbi.nlm.nih.gov/33125078/); DOI [10.1093/nar/gkaa913](https://doi.org/10.1093/nar/gkaa913).
- Novichkov PS, et al. RegPrecise: a database of curated genomic inferences of transcriptional regulatory interactions in prokaryotes. *Nucleic Acids Res* 2010. PMID [19884135](https://pubmed.ncbi.nlm.nih.gov/19884135/); DOI [10.1093/nar/gkp894](https://doi.org/10.1093/nar/gkp894).
- Santos-Zavaleta A, et al. RegulonDB v 10.5. *Nucleic Acids Res* 2019. PMID [30395280](https://pubmed.ncbi.nlm.nih.gov/30395280/); DOI [10.1093/nar/gky1077](https://doi.org/10.1093/nar/gky1077).
- Kiliç S, White ER, Sagitova DM, Cornish JP, Erill I. CollecTF: a database of experimentally validated transcription factor-binding sites in Bacteria. *Nucleic Acids Res* 2014. PMID [24234444](https://pubmed.ncbi.nlm.nih.gov/24234444/); DOI [10.1093/nar/gkt1123](https://doi.org/10.1093/nar/gkt1123).
- Dudek CA, Jahn D. PRODORIC: state-of-the-art database of prokaryotic gene regulation. *Nucleic Acids Res* 2022. PMID [34850133](https://pubmed.ncbi.nlm.nih.gov/34850133/); DOI [10.1093/nar/gkab1110](https://doi.org/10.1093/nar/gkab1110).

- Ramachandran G, Singh PK, Luque-Ortega JR, Yuste L, Alfonso C, Rojo F, Wu LJ, Meijer WJ. A complex genetic switch involving overlapping divergent promoters and DNA looping regulates expression of conjugation genes of a gram-positive plasmid. *PLoS Genet* 2014. PMID [25340403](https://pubmed.ncbi.nlm.nih.gov/25340403/); DOI [10.1371/journal.pgen.1004733](https://doi.org/10.1371/journal.pgen.1004733).
- Meijer WJJ, Boer DR, Ares S, Alfonso C, Rojo F, Luque-Ortega JR, Wu LJ. Multiple layered control of the conjugation process of the Bacillus subtilis plasmid pLS20. *Front Mol Biosci* 2021. PMID [33816561](https://pubmed.ncbi.nlm.nih.gov/33816561/); DOI [10.3389/fmolb.2021.648468](https://doi.org/10.3389/fmolb.2021.648468).
- Xu B, Soukup RJ, Jones CJ, Fishel R, Wozniak DJ. Pseudomonas aeruginosa AmrZ binds to four sites in the algD promoter, inducing DNA-AmrZ complex formation and transcriptional activation. *J Bacteriol* 2016. PMID [27185826](https://pubmed.ncbi.nlm.nih.gov/27185826/); DOI [10.1128/JB.00259-16](https://doi.org/10.1128/JB.00259-16).
- Roncarati D, Pelliciari S, Doniselli N, Maggi S, Vannini A, Valzania L, Mazzei L, Zambelli B, Rivetti C, Danielli A. Metal-responsive promoter DNA compaction by the ferric uptake regulator. *Nat Commun* 2016. PMID [27558202](https://pubmed.ncbi.nlm.nih.gov/27558202/); DOI [10.1038/ncomms12593](https://doi.org/10.1038/ncomms12593).
- Li CC, Merrell DS, Camilli A, Kaper JB. ToxR interferes with CRP-dependent transcriptional activation of ompT in Vibrio cholerae. *Mol Microbiol* 2002. PMID [11952906](https://pubmed.ncbi.nlm.nih.gov/11952906/); DOI [10.1046/j.1365-2958.2002.02845.x](https://doi.org/10.1046/j.1365-2958.2002.02845.x).
- Carmona M, de Lorenzo V, Bertoni G. Recruitment of RNA polymerase is a rate-limiting step for the activation of the sigma(54) promoter Pu of Pseudomonas putida. *J Biol Chem* 1999. PMID [10559273](https://pubmed.ncbi.nlm.nih.gov/10559273/); DOI [10.1074/jbc.274.47.33790](https://doi.org/10.1074/jbc.274.47.33790).
- Gober JW, Shapiro L. A developmentally regulated Caulobacter flagellar promoter is activated by 3' enhancer and IHF binding elements. *Mol Biol Cell* 1992. PMID [1392079](https://pubmed.ncbi.nlm.nih.gov/1392079/); DOI [10.1091/mbc.3.8.913](https://doi.org/10.1091/mbc.3.8.913).
- Chen JM, Ren H, Shaw JE, Wang YJ, Li M, Leung AS, Tran V, Berbenetz NM, Kocíncová D, Yip CM, Reyrat JM, Liu J. Lsr2 of Mycobacterium tuberculosis is a DNA-bridging protein. *Nucleic Acids Res* 2008. PMID [18187505](https://pubmed.ncbi.nlm.nih.gov/18187505/); DOI [10.1093/nar/gkm1162](https://doi.org/10.1093/nar/gkm1162).
- Winardhi RS, Castang S, Dove SL, Yan J. Single-molecule study on histone-like nucleoid-structuring protein (H-NS) paralogue in Pseudomonas aeruginosa: MvaU bears DNA organization mode similarities to MvaT. *PLoS One* 2014. PMID [25372370](https://pubmed.ncbi.nlm.nih.gov/25372370/); DOI [10.1371/journal.pone.0112246](https://doi.org/10.1371/journal.pone.0112246).
- Kim IK, Lee CJ, Kim MK, Kim JM, Kim JH, Yim HS, Cha SS, Kang SO. Crystal structure of the DNA-binding domain of BldD, a central regulator of aerial mycelium formation in Streptomyces coelicolor A3(2). *Mol Microbiol* 2006. PMID [16689794](https://pubmed.ncbi.nlm.nih.gov/16689794/); DOI [10.1111/j.1365-2958.2006.05176.x](https://doi.org/10.1111/j.1365-2958.2006.05176.x).
- Jungwirth B, Sala C, Kohl TA, von Osten J, Schaffer S, Tauch A. High-resolution detection of DNA binding sites of the global transcriptional regulator GlxR in Corynebacterium glutamicum. *Microbiology* 2013. PMID [23103979](https://pubmed.ncbi.nlm.nih.gov/23103979/); DOI [10.1099/mic.0.062059-0](https://doi.org/10.1099/mic.0.062059-0).
- Peñalver-Mellado M, García-Heras F, Padmanabhan S, García-Moreno D, Murillo FJ, Elías-Arnanz M. Recruitment of a novel zinc-bound transcriptional factor by a bacterial HMGA-type protein is required for regulating multiple processes in Myxococcus xanthus. *Mol Microbiol* 2006. PMID [16879646](https://pubmed.ncbi.nlm.nih.gov/16879646/); DOI [10.1111/j.1365-2958.2006.05289.x](https://doi.org/10.1111/j.1365-2958.2006.05289.x).
- Marbouty M, Le Gall A, Cattoni DI, Cournac A, Koh A, Fiche JB, Mozziconacci J, Murray H, Koszul R, Nollmann M. Condensin- and replication-mediated bacterial chromosome folding and origin condensation revealed by Hi-C and super-resolution imaging. *Mol Cell* 2015. PMID [26295962](https://pubmed.ncbi.nlm.nih.gov/26295962/); DOI [10.1016/j.molcel.2015.07.020](https://doi.org/10.1016/j.molcel.2015.07.020).
- Cockram C, Thierry A, Gorlas A, Lestini R, Koszul R. Euryarchaeal genomes are folded into SMC-dependent loops and domains, but lack transcription-mediated compartmentalization. *Mol Cell* 2021. PMID [33382984](https://pubmed.ncbi.nlm.nih.gov/33382984/); DOI [10.1016/j.molcel.2020.12.013](https://doi.org/10.1016/j.molcel.2020.12.013).
- Mishra M, Arya A, Malik MZ, Mishra A, Hasnain SE, Bhatnagar R, Ahmad S, Chaturvedi R. Differential genome organization revealed by comparative topological analysis of Mycobacterium tuberculosis strains H37Rv and H37Ra. *mSystems* 2025. PMID [40192326](https://pubmed.ncbi.nlm.nih.gov/40192326/); DOI [10.1128/msystems.00562-24](https://doi.org/10.1128/msystems.00562-24).
- Streptomyces venezuelae Hi-C (Lsr2/LsrL deletions): BioStudies [E-MTAB-16021](https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-16021).

## 10. Provenance y control de calidad

- **Consulta:** 2026-11-30, PubMed E-utilities (`efetch`), Europe PMC REST (`search`, `resultType=core/lite`) y PMC OA cuando estuvo disponible. Segunda pasada multi-especie: 2026-11-30.
- **Verificación:** cada PMID/DOI de las tablas se resolvió contra PubMed/Europe PMC. No se usaron identificadores generados por el modelo.
- **Datos no inventados:** las secuencias de LacI se copiaron de la tabla de Barnes et al.; el consenso de half-sites de AraC de Kim et al.; el half-site de GalR de Majumdar & Adhya 1987; las cajas PurBox de Bera et al.; las posiciones ±11 de NagC/Mlc de Bréchemier-Baey et al. Las distancias sin fuente están como `not_reported`; PurR *B. subtilis* (32 pb) y Fur *H. pylori* (68.5 pb) están marcadas `derived`; AmrZ *P. aeruginosa* (152 pb) está marcada `derived_approximate`.
- **Fase:** calculada con Python, período 10.5, umbral 1.5 pb, distancia centro-a-centro cuando la fuente lo permite. Los cálculos están en §2.2 y en `cases.tsv` (`turns`, `phase_deg`, `phase_class`, `phase_calc_note`); las distancias derivadas o aproximadas están marcadas.
- **No se modificaron** archivos existentes, `webapp`, módulos, créditos ni datos. Este documento y los dos TSV son nuevos; la segunda pasada agregó 11 casos y 10 filas de datasets a los mismos archivos, para un total de 31 casos, 15 distancias en pb y 18 métodos + 10 datasets.
- **No se hizo commit.**

## 11. Archivos

- [`docs/DNA_LOOP_LITERATURE_CASES.md`](DNA_LOOP_LITERATURE_CASES.md) — este documento.
- [`docs/examples/dna_loop_literature/cases.tsv`](examples/dna_loop_literature/cases.tsv) — 31 casos × 18 columnas.
- [`docs/examples/dna_loop_literature/methods.tsv`](examples/dna_loop_literature/methods.tsv) — 18 métodos + 10 datasets/benchmarks × 10 columnas.
