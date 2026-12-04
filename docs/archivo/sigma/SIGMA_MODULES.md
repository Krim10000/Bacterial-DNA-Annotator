# Módulos funcionales sigma (sigma + término)

> **Estado:** v1.0.0 · capa derivada · CPU · sin red · sin GPU.
>
> **Qué hace:** agrupa operones de la capa sigma → operón en módulos
> `(sigma, término funcional)`. Los términos salen de `target_functions`
> (producto, EC, RHEA) y, opcionalmente, de
> `data/regulation/<genoma>/genes.tsv`. Calcula tamaño, genes, confianza,
> estados sigma, solapamiento TF, soporte entre genomas y enriquecimiento
> contra el resto de operones del mismo scope.
>
> **Qué no hace:** no confirma función, no asigna KEGG/rutas sin mapa y no
> valida experimentalmente la asignación sigma. Un módulo es una **hipótesis
> priorizada de asociación sigma–función**, no un hecho biológico.

---

## 1. Por qué existe

La capa anterior (`SIGMA_REGULON.md`) responde *qué sigma tiene cada operón y
qué genes/funciones arrastra*. Faltaba una vista agregada que respondiera:

- ¿qué funciones se concentran bajo cada sigma?
- ¿qué módulos tienen soporte en varios genomas?
- ¿qué asociaciones sigma–término están enriquecidas frente al resto del
  genoma, y con qué FDR?
- ¿qué parte del módulo viene de asignaciones fuertes/medias y qué parte de
  asignaciones ambiguas?

Esta capa responde eso sin re-anotar funciones ni inventar rutas.

---

## 2. Uso

### 2.1 Un genoma (scope prioritario)

```bash
.venv/bin/python scripts/sigma/80_build_modules.py --genome ecoli_k12
```

Salida:

```text
data/sigma/modules/ecoli_k12/sigma_modules.tsv
data/sigma/modules/ecoli_k12/sigma_modules_summary.json
data/sigma/modules/ecoli_k12/sigma_modules_report.md
```

Por defecto `--scope core`: solo operones con `confidence_label` en
`sospecha_fuerte`/`sospecha_media` (que en esta base coinciden con
`sigma_status=assigned`). Es el conjunto prioritario.

### 2.2 Todos los genomas (streaming)

```bash
.venv/bin/python scripts/sigma/80_build_modules.py --all
```

Lee `data/sigma/regulon/sigma_regulon_all.tsv` por bloques contiguos de genoma
(sin cargar los 488 MB completos) y escribe, además de las salidas por genoma:

```text
data/sigma/modules/sigma_modules_all.tsv
data/sigma/modules/sigma_modules_all_summary.json
data/sigma/modules/sigma_modules_all_report.md
```

La tabla global tiene **una fila por `(sigma, tipo, término)`**, no una fila
por genoma. `genomes_support` cuenta genomas donde el módulo existe;
`genomes_list` está truncada. Los conteos no están truncados.

Para un lote acotado:

```bash
.venv/bin/python scripts/sigma/80_build_modules.py --all --limit 5
```

### 2.3 Scope alternativo

```bash
# incluye también sospecha_baja, sin_sospecha, ambiguous y unresolved
.venv/bin/python scripts/sigma/80_build_modules.py --genome ecoli_k12 --scope all
```

En la tabla, cada fila declara `scope`, `n_operons_strong/medium/low/none` y
`n_operons_assigned/ambiguous/unresolved`. El `confidence_tier` resume la
mezcla: `alta`, `media` o `baja`.

### 2.4 Modo gold (auxiliar, para genomas sin regulón de predicción)

`subtilis` no tiene `data/sigma/regulon/subtilis/sigma_regulon.tsv` ni
`sigma_promoters.tsv`; por eso no puede procesarse con la red de predicción.
Para no dejar el segundo organismo sin números, existe un modo **auxiliar** que
deriva una red sigma → operón desde TSS curados y operones DBTBS/BSGatlas:

```bash
.venv/bin/python scripts/sigma/80_build_modules.py --genome subtilis --gold
```

- Entrada: `data/sigma/gold/subtilis/tss_sigma.tsv`,
  `data/dbtbs/gt_operons.tsv`, `data/annotations/subtilis.gff.gz` y
  `data/regulation/subtilis/genes.tsv`.
- El producto/EC sale del atributo `comment`/`ec` del GFF de BSGatlas.
- Mapeo TSS → operón: posicional, ventana 500 pb aguas arriba, mismo contig y
  cadena. Un TSS **interno** no se asigna (se cuenta aparte) para no atribuir
  todo un operón a un promotor interno.
- Todas las filas quedan con `source=gold_tss_mapped`,
  `confidence_label=gold_curated`, `detected_by=gold_tss_mapped` y
  `gold_mapping` en el resumen. Se escribe además
  `data/sigma/modules/subtilis/gold_regulon_input.tsv` para auditar el mapeo.

Este modo **no sustituye** la red de predicción y no debe compararse
directamente con los módulos de K-12 sin tener en cuenta la diferencia de
fuente.

### 2.5 Opciones

| Opción | Uso |
|---|---|
| `--genome NOMBRE` | Procesa un genoma desde `data/sigma/regulon/<genoma>/`. |
| `--all` | Procesa el TSV global por streaming y agrega la tabla global. |
| `--limit N` | Máximo de genomas en `--all` (0 = todos). |
| `--offset N` | Desplazamiento de genomas en `--all` (global o fallback). |
| `--out DIR` | Salida. Default: `data/sigma/modules`. |
| `--data-root DIR` | Raíz de datos. Default: `data`. |
| `--scope core\|all` | `core` = fuerte/media (default); `all` = todo operón con sigma. |
| `--min-operons N` | Mínimo de operones para emitir un módulo (default: 2). |
| `--gold` | Modo auxiliar gold TSS + DBTBS (solo por genoma). |
| `--gold-window N` | Ventana aguas arriba del mapeo gold (default: 500 pb). |
| `--selftest` | Autoprueba sin datos reales. |

---

## 3. Esquema de `sigma_modules.tsv`

38 columnas, TSV crudo (sin comillas CSV, sin tabs internos).

| Columna | Tipo | Significado |
|---|---|---|
| `genome` | texto | Genoma. En la tabla global: `ALL`. |
| `module_id` | texto | `<genoma>:<sigma>:<tipo>:<término>` sanitizado. |
| `sigma` | texto | Factor sigma (`sigma70`, `sigma38`, …). |
| `sigma_class` | texto | Clase declarada o fallback (`housekeeping`, `ecf`, …). |
| `term_type` | enum | `ec`, `rhea`, `kw` o `product`. |
| `term` | texto | Término normalizado. |
| `term_label` | texto | Etiqueta legible (`EC 1.1.1.1`, palabra clave, …). |
| `scope` | enum | `core` o `all`. |
| `n_operons` | entero | Operones distintos del módulo. |
| `n_genes` | entero | Unión de genes de esos operones (por genoma). |
| `n_operons_strong` | entero | Operones `sospecha_fuerte`/gold curado. |
| `n_operons_medium` | entero | Operones `sospecha_media`. |
| `n_operons_low` | entero | Operones `sospecha_baja`. |
| `n_operons_none` | entero | Operones `sin_sospecha` u otra etiqueta. |
| `n_operons_assigned` | entero | `sigma_status=assigned`. |
| `n_operons_ambiguous` | entero | `sigma_status=ambiguous`. |
| `n_operons_unresolved` | entero | `sigma_status=unresolved`. |
| `n_operons_status_unknown` | entero | Estado no reconocido. |
| `confidence_tier` | enum | `alta`, `media`, `baja` según la mezcla anterior. |
| `mean_confidence` | flotante | Media ponderada (fuerte 1.0, media 0.66, baja 0.33, sin 0.05). |
| `genomes_support` | entero | Genomas con el módulo (1 por genoma; N en la global). |
| `genomes_list` | texto | Genomas de soporte, truncada en la global. |
| `examples` | texto | Hasta 3 ejemplos `operón(genes)`. |
| `tf_status` | enum | `ok`, `partial` o `not_available`. |
| `tf_overlap` | entero/texto | Suma de `tf_overlap` de los operones; `not_available` si no hay dato. |
| `tf_names` | texto | Unión de `tf_names`; `none` si hay dato y no hay TF. |
| `enrichment_status` | enum | `ok` o `not_available`. |
| `enrich_pvalue` | flotante/texto | Fisher unilateral (mayor enriquecimiento). |
| `enrich_qvalue` | flotante/texto | BH FDR sobre los módulos testeados del scope. |
| `enrich_odds_ratio` | flotante/texto | Odds ratio; `not_available` si no está definido. |
| `enrich_direction` | enum | `enriched_fdr`, `enriched_nominal`, `not_significant`, `not_available`. |
| `n_scope_operons` | entero | Operones del scope con algún término (fondo). |
| `n_scope_sigma` | entero | Operones del scope con ese sigma y algún término. |
| `n_scope_term` | entero | Operones del scope con ese término. |
| `frac_within_sigma` | flotante | `n_operons / n_scope_sigma`. |
| `frac_background` | flotante | `n_scope_term / n_scope_operons`. |
| `evidence` | texto | Resumen legible de fuente, scope y test. |
| `provenance` | JSON | Versión, scope, fuente, léxico y método. |

Los valores ausentes se reportan como `not_available`; nunca se inventa un
término, un EC, un RHEA o una ruta.

---

## 4. Método

### 4.1 Selección de operones

- `scope=core` (default): `confidence_label` ∈ {`sospecha_fuerte`,
  `sospecha_media`}. En la base actual esto coincide con
  `sigma_status=assigned`.
- `scope=all`: todo operón con `sigma` no vacío.
- Operones sin `sigma` se descartan.
- Se conservan los conteos de confianza y estado en cada módulo.

### 4.2 Términos

De cada entrada de `target_functions` (`gen:producto [EC x.y.z.w]`):

1. **EC**: regex `EC x.y.z.w`; normalizado a `ec:<x.y.z.w>`.
2. **RHEA**: `RHEA:n`; normalizado a `rhea:RHEA:n`.
3. **Producto**: texto tras el gen, sin `[EC ...]`/`[RHEA:...]`, en minúsculas
   ASCII y separadores simples. Se descartan genéricos
   (`hypothetical`, `putative`, `uncharacterized`, `conserved`, `duf`, …) y
   elementos móviles (`transposase`, `integrase`, `insertion element`, `ISn`).
   El producto exacto se emite como `product:<texto>`.
4. **Palabra clave** (`kw`): un gen aporta como máximo **una** etiqueta de un
   vocabulario controlado, la primera que coincide en orden específico →
   general. El vocabulario está en el script (`KEYWORD_PATTERNS`, 29
   categorías: flagellar, sporulation, chaperone, protease, ribosomal,
   translation, transcription, DNA replication, DNA repair, cell division,
   cell wall, transport, membrane, oxidative stress, osmotic stress, nitrogen,
   iron, sulfur, phosphorus, carbohydrate, lipid, amino acid, nucleotide,
   metabolism, virulence, biofilm, antibiotic resistance, hydrogenase,
   photosynthesis).

La palabra clave es una **heurística de agrupación**, no una anotación GO ni
una llamada de función. Un producto puede ser genérico para `product` y aun así
aportar `kw` (p. ej., “putative inner membrane protein” → `kw:membrane`).

`genes.tsv` se usa en ambos modos (`--genome` y `--all`) para completar EC
cuando `target_functions` no lo trae; no se usa para reemplazar el producto ni
para inventar términos. En `--all` se lee una vez por genoma, después de
seleccionar sus filas, para que la salida por genoma sea idéntica a la de
`--genome`.

### 4.3 Módulo y confianza

Un módulo es `(sigma, term_type, term)`. `n_operons` es el número de operones
distintos; `n_genes` la unión de sus genes. `confidence_tier`:

- `alta`: hay al menos un operón fuerte y los fuertes son ≥50 % (o el módulo
  tiene ≤2 operones con un fuerte);
- `media`: fuertes+medios ≥50 %;
- `baja`: el resto.

`mean_confidence` es la media ponderada, no una probabilidad.

### 4.4 Enriquecimiento

Para cada módulo con `n_operons >= min_operons` y `n_scope_operons >= 10`:

```text
                 término       sin término
sigma S             a               b
otro sigma          c               d
```

- `a = n_operons` del módulo;
- `b = n_scope_sigma - a`;
- `c = n_scope_term - a`;
- `d = n_scope_operons - a - b - c`;
- `p = Fisher exacto unilateral (greater)`;
- `q = Benjamini-Hochberg` sobre **todos** los módulos testeados del scope;
- `enrich_direction = enriched_fdr` si `q <= 0.05` y `OR > 1`;
  `enriched_nominal` si `p <= 0.05` y `OR > 1`; si no,
  `not_significant`.

El fondo son los operones del **mismo scope** que tienen al menos un término.
No es un fondo de genes ni un modelo nulo de composición; los términos de un
mismo operón no son independientes y el test no controla esa dependencia. En la
tabla global el test es *pooled* entre genomas y no controla estratificación.

Si no hay términos, o el scope tiene menos de 10 operones con términos, el
enriquecimiento queda `not_available`.

### 4.5 Estados y TF

`tf_overlap` se hereda de la capa anterior. Si todos los operones del módulo
traen `not_available`, el módulo queda `tf_status=not_available`; si solo
algunos, `partial`. No se infiere TF fuera de `regulon.json`.

---

## 5. Números reales

### 5.1 K-12 (scope core, default)

Entrada: `data/sigma/regulon/ecoli_k12/sigma_regulon.tsv` (2.544 operones;
2.544 con sigma). Salida: `data/sigma/modules/ecoli_k12/`.

| métrica | valor |
|---|---:|
| operones totales | 2.544 |
| operones seleccionados (fuerte/media) | 365 |
| operones con términos | 355 |
| módulos crudos | 816 |
| módulos emitidos (`n_operons >= 2`) | 51 |
| módulos testeados | 51 |
| módulos con FDR ≤ 0,05 | **0** |
| módulos con p nominal ≤ 0,05 | 4 |
| módulos por tipo | `kw` 47, `ec` 4 |
| módulos por sigma | sigma38 17, sigma70 13, sigma28 9, sigma32 8, sigma54 4 |
| tiers | `alta` 4, `media` 47 |

Módulos con p nominal más bajo (ninguno sobrevive BH):

| sigma | término | operones | genes | p | q |
|---|---|---:|---:|---:|---:|
| sigma32 | `ec:3.6.4.10` | 2 | 3 | 0,00477 | 0,243 |
| sigma28 | `kw:amino acid` | 4 | 16 | 0,0171 | 0,437 |
| sigma32 | `kw:chaperone` | 3 | 5 | 0,0267 | 0,454 |
| sigma32 | `kw:virulence` | 2 | 6 | 0,0418 | 0,533 |

El siguiente candidato, `sigma28:kw:flagellar` (2 operones, 13 genes), queda en
p=0,0552 y q=0,563.

Lectura correcta: en K-12 **no hay evidencia FDR de enriquecimiento** con este
diseño y este tamaño. Los p nominales son compatibles con ruido; no se debe
afirmar que sigma32 “regula” chaperonas a partir de esta tabla. El módulo
`sigma32:kw:chaperone` (dnaKJ, groSL, htpG) es la hipótesis más coherente
con la biología conocida, pero **no** alcanza FDR.

Limitación concreta de la entrada: `dnaK`/`htpG` traen `[EC 3.6.4.10]` en
`target_functions`; esta capa no re-anota EC y por eso el módulo
`sigma32:ec:3.6.4.10` hereda ese EC. Es un ejemplo de por qué no se debe leer
un EC como función validada.

### 5.2 K-12 (scope all, sensibilidad)

Misma entrada, `--scope all`:

| métrica | valor |
|---|---:|
| operones seleccionados | 2.544 |
| operones con términos | 2.366 |
| módulos crudos | 4.772 |
| módulos emitidos | 190 |
| módulos con FDR ≤ 0,05 | **0** |
| módulos con p nominal ≤ 0,05 | 22 |
| tiers | `baja` 163, `media` 26, `alta` 1 |

El scope `all` aumenta el poder aparente pero incorpora `sin_sospecha`
(1.249 filas `sospecha_baja` y 930 `sin_sospecha` en K-12); los módulos quedan
mayoritariamente en tier `baja`. No se usa como resultado principal.

### 5.3 *B. subtilis* (modo gold auxiliar)

Entrada: 2.226 TSS curados (`data/sigma/gold/subtilis/tss_sigma.tsv`),
2.266 operones DBTBS/BSGatlas y anotaciones GFF. Salida:
`data/sigma/modules/subtilis/`.

| métrica | valor |
|---|---:|
| TSS gold | 2.226 |
| TSS mapeados aguas arriba | 1.384 |
| TSS internos (no asignados) | 784 |
| TSS sin operón | 58 |
| operones con TSS | 1.384 |
| operones con sigma (1 TSS elegido) | 1.378 |
| operones con términos | 1.138 |
| módulos crudos | 2.334 |
| módulos emitidos | 160 |
| módulos con FDR ≤ 0,05 | **4** |
| módulos con p nominal ≤ 0,05 | 4 |
| módulos por tipo | `ec` 76, `kw` 47, `product` 37 |
| módulos por sigma | sigma70 137, sigma38 11, sigma28 6, sigma54 5, sigma32 1 |

Módulos con FDR ≤ 0,05:

| sigma | término | operones | genes | p | q |
|---|---|---:|---:|---:|---:|
| sigma28 | `kw:flagellar` | 11 | 47 | 1,4e-14 | 2,3e-12 |
| sigma28 | `product:methyl accepting chemotaxis protein` | 3 | 4 | 3,7e-05 | 0,0030 |
| sigma54 | `ec:1.8.1.4` | 2 | 11 | 6,9e-05 | 0,0037 |
| sigma70 | `kw:transcription` | 214 | 539 | 2,3e-04 | 0,0091 |

Estos cuatro módulos son consistentes con la biología de *B. subtilis*
(sigma28/flagelar-quimiotaxis, sigma54/metabolismo de aminoácidos de cadena
ramificada y sigma70/transcripción),
pero **no** son validación experimental de esta capa: la entrada sigma es gold
curado y el mapeo TSS→operón es posicional. El módulo `sigma70:kw:transcription`
es muy grande (214 operones) y refleja que sigma70 es el sigma housekeeping;
no debe leerse como un módulo específico.

### 5.4 Tabla global (`--all`)

La tabla global agrega 401 genomas (400 GCF + `ecoli_k12`) por
`(sigma, tipo, término)`; el test es pooled y los conteos de genes son suma de
uniones por genoma, no genes únicos globales. Corrida completa en este
checkout: **~87 s** de pared, streaming del TSV de 488 MB y lectura de
`genes.tsv` por genoma.

| métrica | valor |
|---|---:|
| genomas procesados | 401 |
| genomas con al menos un módulo | 387 |
| operones totales | 786.389 |
| operones seleccionados (core) | 73.202 |
| operones con términos | 71.574 |
| módulos crudos | 141.759 |
| módulos globales emitidos | 1.081 |
| módulos testeados | 1.081 |
| módulos con FDR ≤ 0,05 | **12** |
| módulos con p nominal ≤ 0,05 | 29 |
| módulos por tipo | `product` 809, `rhea` 143, `kw` 125, `ec` 4 |
| módulos por sigma | sigma70 853, sigma54 83, sigma38 60, sigma28 46, sigma32 39 |
| tiers | `media` 1.067, `alta` 14 |

Catorce genomas no produjeron módulos core (no tenían operones
fuerte/media con términos, o ningún término informativo).

Módulos globales con FDR ≤ 0,05 (8 con soporte ≥2 genomas):

| sigma | término | operones | genes | genomas | OR | q |
|---|---|---:|---:|---:|---:|---:|
| sigma70 | `kw:transcription` | 3.187 | 8.063 | 321 | 1,52 | 9,6e-20 |
| sigma70 | `kw:ribosomal` | 1.921 | 7.940 | 324 | 1,61 | 5,5e-15 |
| sigma70 | `kw:transport` | 3.634 | 10.794 | 338 | 1,28 | 1,8e-08 |
| sigma28 | `kw:flagellar` | 45 | 131 | 18 | 2,15 | 1,5e-03 |
| sigma70 | `kw:metabolism` | 9.828 | 28.753 | 375 | 1,11 | 2,5e-03 |
| sigma32 | `kw:chaperone` | 36 | 66 | 12 | 2,15 | 6,6e-03 |
| sigma70 | `kw:phosphorus` | 2.103 | 7.150 | 317 | 1,18 | 4,3e-02 |
| sigma38 | `product:3 3 cgamp specific phosphodiesterase 2` | 4 | 2 | 2 | 15,07 | 4,3e-02 |

Cuatro módulos con FDR ≤ 0,05 tienen **soporte de un solo genoma** y se
reportan como casos locales, no como señal global:

| sigma | término | operones | genoma | q |
|---|---|---:|---|---:|
| sigma38 | `product:outer membrane protein pagn` | 4 | `GCF_019048105.1_ASM1904810v1` | 4,8e-04 |
| sigma38 | `ec:2.7.7.65` | 3 | `ecoli_k12` | 6,6e-03 |
| sigma28 | `product:tyrosine recombinase xera` | 4 | `GCF_029023725.1_ASM2902372v1` | 2,8e-02 |
| sigma32 | `ec:3.6.4.10` | 2 | `ecoli_k12` | 4,3e-02 |

Lectura: la señal global está dominada por sigma70 housekeeping
(transcripción, ribosoma, transporte, metabolismo) y por asociaciones
esperables (sigma28/flagelar, sigma32/chaperonas). Las asociaciones de un solo
genoma y las de `product` con `n_operons` pequeño son las más frágiles; el
`genomes_support` de la tabla permite filtrarlas. La tabla global **no**
demuestra conservación: solo cuenta genomas donde el módulo aparece.

---

## 6. Ejemplos de módulos

K-12 (core, sin FDR):

- `sigma32:kw:chaperone` — 3 operones, 5 genes: `dnaKJ(dnaK,dnaJ)`,
  `groSL(groS,groL)`, `htpG(htpG)`; p=0,0267, q=0,454, OR=6,29.
- `sigma28:kw:flagellar` — 2 operones, 13 genes: `flgBCDEFGHIJKL(flgB,flgC,flgD)`,
  `trg(trg)`; p=0,0552, q=0,563.
- `sigma70:kw:ribosomal` — 7 operones, 34 genes; p=0,0718, q=0,589.

*B. subtilis* (gold, FDR ≤ 0,05):

- `sigma28:kw:flagellar` — 11 operones, 47 genes; ejemplos
  `BSGatlas-operon-1071(yoaH)`, `BSGatlas-operon-164(tlpC)`,
  `BSGatlas-operon-1759(tlpB)`; q=2,3e-12.
- `sigma54:ec:1.8.1.4` — 2 operones, 11 genes: `bkdB,bkdAB,bkdAA` y
  `acoA,acoB,acoC`; q=0,0037.
- `sigma70:kw:transcription` — 214 operones, 539 genes; q=0,0091.

---

## 7. Límites

- **No es una llamada de función.** Es una agrupación de operones por sigma y
  término; un módulo enriquecido no demuestra regulación ni función.
- **EC/RHEA/producto se heredan de la entrada.** No se re-anotan ni se corrigen
  EC erróneos. En K-12, `dnaK`/`htpG` heredan `EC 3.6.4.10`.
- **La palabra clave es heurística.** Un producto puede caer en una categoría
  amplia (`metabolism`, `membrane`) y agrupar genes no relacionados. El
  vocabulario es fijo y está en el script; cambiarlo cambia los módulos.
- **Un gen aporta como máximo una keyword.** Se pierden categorías secundarias
  (p. ej., una proteína de membrana con actividad kinasa).
- **El fondo es operón-level y del mismo scope.** No corrige composición de
  genes, longitud de operón ni dependencia entre términos del mismo operón.
- **Sin KEGG.** No hay mapa de rutas en esta capa; `pathway_context` no se usa
  para asignar rutas. Si se necesita KEGG, se debe construir un mapa explícito
  en otra capa.
- **FDR no significativo no es “no hay biología”.** En K-12 el scope core tiene
  355 operones con términos y 51 módulos; el poder es bajo. La ausencia de
  FDR≤0,05 se reporta como ausencia de evidencia en este diseño, no como
  evidencia de ausencia.
- **La tabla global no es conservación.** `genomes_support` cuenta genomas
  donde el módulo existe; no implica ortología ni conservación funcional.
- **El modo gold no es la red de predicción.** En *B. subtilis* la entrada
  sigma es curada y el TSS→operón es posicional; no mezclar sus números con
  K-12 como si fueran la misma fuente.
- **`n_genes` global es suma de uniones por genoma**, no genes únicos. Dentro
  de un genoma, `n_genes` es una unión de **nombres** de gen: copias con el
  mismo nombre colapsan (por eso un módulo de 4 operones puede tener
  `n_genes=1` si todos se llaman igual).
- **Soporte de un genoma no es señal global.** La tabla global incluye módulos
  con `genomes_support=1`; son casos locales. Para afirmar algo entre genomas,
  filtrar `genomes_support >= 2` y revisar los ejemplos.

---

## 8. Cómo se usa en la siguiente etapa

1. **Priorización:** ordenar módulos por `enrich_qvalue`, `genomes_support`,
   `confidence_tier` y `n_operons` para elegir hipótesis. La tabla ya sale
   ordenada con ese criterio.
2. **Comparación entre genomas:** usar la tabla global para ver qué
   `(sigma, término)` aparecen en más genomas; contrastar con
   `SIGMA_GROUPS.md` y con el gold.
3. **Rutas con mapa explícito:** si se agrega KEGG/Mapa, mapear `ec`/`rhea` a
   rutas en una capa separada; esta capa no lo hace.
4. **Validación:** contrastar módulos con gold curado (TSS/RegulonDB/DBTBS) y
   con evidencia de expresión; reportar sensibilidad y especificidad, no solo
   enriquecimiento.
5. **Salida a UI/API:** `sigma_modules.tsv` y el JSON están pensados para
   consumo directo; `module_id` es estable mientras no cambie el término.

---

## 9. Reproducción

```bash
# K-12 (core)
.venv/bin/python scripts/sigma/80_build_modules.py --genome ecoli_k12

# K-12 (sensibilidad all)
.venv/bin/python scripts/sigma/80_build_modules.py --genome ecoli_k12 \
  --scope all --out data/sigma/modules_scope_all

# B. subtilis (auxiliar gold)
.venv/bin/python scripts/sigma/80_build_modules.py --genome subtilis --gold

# Global (streaming)
.venv/bin/python scripts/sigma/80_build_modules.py --all

# Autoprueba y tests
.venv/bin/python scripts/sigma/80_build_modules.py --selftest
.venv/bin/python -m pytest tests/test_sigma_modules.py -q
```

Determinismo: sin red, sin aleatoriedad, sin timestamps en las salidas. El
`summary.json` incluye SHA-256 del TSV y de las entradas.

---

_Última modificación: 2026-11-26._
