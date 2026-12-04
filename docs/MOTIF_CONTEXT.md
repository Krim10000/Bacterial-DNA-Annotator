# Contexto posicional de hits de motivos — E. coli K-12

## Estado

Anotación de contexto para los **6263 hits** de
[`motif_hits_ecoli.tsv`](../data/benchmark/structural_filters/v4/run/motif_hits_ecoli.tsv).
Añade posición/TSS, hebra, promotor, operón, genes vecinos y proxies de
composición.

**No es validación, no es calibración y no convierte un hit en regulación
confirmada.** `context_score` y `context_confidence` son una heurística
ordinal, separada del score PWM y **no una probabilidad**.

## Archivos

| archivo | papel |
|---|---|
| [`scripts/structure/36_motif_context.py`](../scripts/structure/36_motif_context.py) | anotador |
| [`data/benchmark/structural_filters/v4/run/motif_hits_context.tsv`](../data/benchmark/structural_filters/v4/run/motif_hits_context.tsv) | salida (6263 filas × 71 columnas) |
| `docs/MOTIF_CONTEXT.md` | este documento |

Entradas (solo lectura): hits, `promoters.tsv`, `operons.tsv`,
`operon_genes.tsv`, `genes.tsv`, el genoma `data/terminators/ecoli_k12.fna` y
las tablas TSS de RegulonDB. No se modifica ningún archivo de entrada.

## Reproducción

```bash
nice -n 19 python3 scripts/structure/36_motif_context.py
```

Tarda ~3 s en un núcleo, sin GPU. El script imprime un resumen JSON. Opciones
útiles: `--limit N` (pruebas), `--out`, `--tss-max-dist` (150 pb por defecto),
`--coord-base {auto,0,1}`.

## Convenciones

- **`start` de los hits es 0-based** (índice en la secuencia del genoma). Se
  verificó contra `data/terminators/ecoli_k12.fna`: el footprint 0-based es
  `[start, start+len(hit_sequence))`. La salida expone `hit_start_0based`,
  `hit_start`/`hit_end` (1-based) y `hit_center`.
- **`hit_center`** = `floor((hit_start_1based + hit_end_1based) / 2)`; las
  distancias se miden desde ese centro.
- **Ancla del promotor (`promoter_anchor`)**: 5' del primer gen del operón en
  orientación de transcripción, es decir `operons.start` para hebra `+` y
  `operons.end` para hebra `-`.
- **TSS**: se usa el TSS de RegulonDB más cercano aguas arriba del ancla, en
  este orden de prioridad: `tss_k12.tsv` (curado, con evidencia) y
  `tss_k12_union.tsv`. Si no hay TSS a ≤150 pb se usa el ancla del promotor y
  se marca `tss_source=promoter_anchor`. El motivo del límite: un TSS a más de
  150 pb puede pertenecer al promotor de un gen vecino.
- **Distancia firmada** en orientación de transcripción:
  `d = (hit_center - posición) * hebra`. `d < 0` = aguas arriba; `d > 0` = aguas
  abajo. Se calcula `dist_to_tss` y `dist_to_promoter_anchor`; el segundo no
  depende de que exista TSS.
- **`in_promoter_model_window`**: `-150 ≤ dist_to_promoter_anchor < 0`, la
  ventana de 150 pb que usa `12_promoters_sigma.py` para buscar −35/−10. No es
  la ventana de `33_scan_tf_motifs.py` (±250 pb alrededor de `operons.start`).
- **Cajas −10/−35**: la −10 empieza `dist_10_to_start` pb aguas arriba del
  ancla; la −35 queda `spacer + 6 + 2*ext10` pb aguas arriba de la −10. Las
  coordenadas genómicas se derivan con `interval_tx()`. Se reproducen
  exactamente las cajas de los 1677 promotores `consensus` contra el genoma.
- **Hits exactos en hebra `-`**: en el TSV original `hit_sequence` es la
  subcadena de la hebra forward (no el reverso complementario), a diferencia de
  los hits PWM. El anotador lo contempla al verificar secuencia; los 6263 hits
  coinciden con el genoma.

## Columnas

Las 12 primeras columnas son las originales de `motif_hits_ecoli.tsv`, sin
cambios (incluida `confidence=low`, que es la del hit PWM). Las 59 columnas de
contexto se añaden a continuación.

### Coordenadas, TSS y posición relativa

| columna | descripción |
|---|---|
| `promoter_anchor` | 5' del primer gen del operón (1-based) |
| `operon_strand` | `+`/`-` del operón |
| `tss_pos` | TSS usado (1-based); si no hay, igual al ancla |
| `tss_source` | `regulondb:tss_k12`, `regulondb:tss_k12_union` o `promoter_anchor` |
| `tss_offset` | pb del TSS aguas arriba del ancla (0 si no hay TSS) |
| `tss_sigma` | sigma anotado en la tabla TSS (vacío si no hay) |
| `tss_evidence` | evidencia RegulonDB del TSS (solo fuente curada) |
| `hit_start_0based` | `start` original del hit |
| `hit_start`, `hit_end` | footprint en 1-based, cerrado |
| `hit_center` | centro 1-based (floor) |
| `hit_strand` | hebra en la que coincide el motivo (`+`/`-`) |
| `hit_orientation` | `same`/`opposite` respecto a la hebra del operón |
| `dist_to_tss` | pb firmados desde el centro del hit al TSS |
| `dist_to_promoter_anchor` | pb firmados desde el centro del hit al ancla |
| `side` | `upstream`, `downstream` o `at_tss` según `dist_to_tss` |
| `context_zone` | `core_promoter` (−75…+5), `proximal_upstream` (−150…−76), `distal_upstream` (−250…−151), `downstream` (+6…+250), `outside` |
| `in_promoter_model_window` | `yes`/`no`: dentro de −150…−1 pb del ancla |

### Promotor

| columna | descripción |
|---|---|
| `promoter_status` | `consensus`/`unresolved` de `promoters.tsv` |
| `promoter_confidence` | confianza del promotor (`medium`/`low`) |
| `promoter_sigma` | sigma asignado (hoy `sigma70` o vacío) |
| `sigma_status` | `assumed_default`/`unresolved` |
| `box35`, `box10` | cajas posicionales (vacías si `unresolved`) |
| `spacer`, `ext10` | espaciador −35/−10 y flag de −10 extendida |
| `dist_to_minus10` | pb desde el centro del hit al 5' de la caja −10 |
| `dist_to_minus35` | pb desde el centro del hit al 5' de la caja −35 |
| `overlap_minus10_bp` | pb de solape con el elemento −10 (incluye TG si `ext10=1`) |
| `overlap_minus35_bp` | pb de solape con la caja −35 |

### Operón y genes vecinos

| columna | descripción |
|---|---|
| `operon_label`, `operon_status`, `operon_confidence` | de `operons.tsv` |
| `operon_n_genes`, `operon_gene_names` | composición del operón |
| `operon_first_gene`, `operon_last_gene` | extremos en orden de transcripción |
| `gene_overlap` | `yes` si el hit solapa algún gen |
| `nearest_gene` | gen más cercano (`locus_tag:nombre`) |
| `nearest_gene_strand` | hebra de ese gen |
| `nearest_gene_dist` | pb de separación (0 si solapa) |
| `nearest_gene_side` | `overlap`/`left`/`right` |
| `neighbor_left_gene`, `neighbor_left_dist` | gen inmediatamente a la izquierda y hueco en pb |
| `neighbor_right_gene`, `neighbor_right_dist` | gen inmediatamente a la derecha y hueco en pb |

### Composición (proxy, **no** conservación evolutiva)

| columna | descripción |
|---|---|
| `gc_hit` | GC del footprint del hit |
| `gc_flank25` | GC de una ventana de 51 pb centrada en el hit |
| `gc_promoter` | GC de la ventana de 150 pb aguas arriba del ancla |
| `gc_genome` | GC del genoma completo (0.5079) |
| `gc_local_delta` | `gc_flank25 - gc_genome` |
| `entropy_hit` | entropía de Shannon de la composición de bases del hit (bits, 0–2) |
| `entropy_flank25` | entropía de la ventana de 51 pb |
| `composition_class` | `ok`, `at_rich` (GC < 0.25), `gc_rich` (GC > 0.75) o `low_complexity` (entropía < 0.9); **descriptivo**, no entra en el score |

### Score de contexto (heurístico, **no** probabilidad)

| columna | descripción |
|---|---|
| `pos_points` | 3 si −75…+5; 2 si −150…−76; 1 si −250…−151 o +6…+50; 0 resto |
| `promoter_points` | 2 si el promotor es `consensus`; 0 si `unresolved` |
| `element_points` | 2 si el hit solapa la caja −10 o −35 |
| `context_score` | `pos + promoter + element`, rango 0–7 |
| `context_confidence` | `strong` ≥6, `medium` 4–5, `weak` 1–3, `minimal` 0 |

`context_score` **no** usa el score PWM a propósito; tampoco usa la composición (`composition_class` es solo descriptiva): son ejes separados.
Un hit puede tener contexto fuerte y PWM bajo, o al revés (la mediana de PWM
de los 499 hits fuertes es 8.75, sobre un umbral de escaneo de 5.0).

## Conservación evolutiva: búsqueda y resultado

Se buscó en el repo (no en todo el sistema de archivos):

```bash
find data -maxdepth 4 \( -iname '*conserv*' -o -iname '*phylo*' \
  -o -iname '*phast*' -o -iname '*align*' -o -iname '*ortho*' \
  -o -iname '*dnds*' -o -iname '*msa*' -o -iname '*.bw' \
  -o -iname '*.bigwig' \)
grep -rln 'phastCons\|phyloP\|conservation_score' scripts data/regulation docs
```

Resultado: **no hay phastCons, phyloP, bigWig ni alineamiento múltiple de
nucleótidos.** El grep solo encuentra definiciones/planes de un
`conservation_score` proteico (p. ej. en `docs/CENSUS_REPRESSORES.md` y
`docs/K12_BACKTEST.md`), no una pista de nucleótidos. Las únicas tablas con
datos son de homología/sintenía y no describen la región promotora:

| archivo | qué es | por qué no se usa |
|---|---|---|
| `data/regulation/synteny_pairs.tsv` | pares de accesiones con `n_genomes` (amplitud de sintenía) | solo cubre 1268/4212 accesiones K-12 (~30 %), mediana 3 genomas; es nivel gen, no promotor |
| `data/dbtbs/bsu_vs_k12.tsv` | homología proteica *B. subtilis* ↔ K-12 (430 filas, 375 b-numbers) | nivel proteína, ~9 % de los CDS; no es la región promotora |
| `data/sigma/sigma_orthologs.tsv` | grupos ortólogos con `n_genomes` | no hay tabla directa gen K-12 → OG; granularidad de familia |
| `data/metabolism/clustering/case_O07609/pocket_conservation.tsv` | conservación de un pocket proteico | caso aislado, sin relación |

Por tanto:

> **No se anota conservación evolutiva. `gc_*` y `entropy_*` son proxies de
> composición, no conservación.** No se inventan phastCons/phyloP.

## Resultados

Totales: **6263 hits** (6261 PWM + 2 exactos), **2509 operones** con al menos
un hit y **366** con al menos un hit de contexto fuerte.

### Cerca del TSS

| `|dist_to_tss|` | hits | % |
|---:|---:|---:|
| ≤30 pb | 758 | 12.1 |
| ≤50 pb | 1185 | 18.9 |
| ≤75 pb | 1648 | 26.3 |
| ≤100 pb | 1968 | 31.4 |
| ≤150 pb | 2608 | 41.6 |
| ≤250 pb | 3312 | 52.9 |

Hits dentro de la ventana de 150 pb del modelo de promotor:
**1648 (26.3 %)**. Aguas arriba del TSS: 1863 (29.7 %); aguas abajo: 4392
(70.1 %); exactamente en el TSS: 8.

### Por hebra del operón

| hebra | hits | mediana `|d_TSS|` | ≤50 | ≤250 | en ventana 150 pb |
|---|---:|---:|---:|---:|---:|
| `+` | 3235 | 79 pb | 1136 | 3139 | 1593 |
| `-` | 3028 | 1114 pb | 49 | 173 | 55 |

La diferencia no es biológica: es el anclaje del escaneo (ver más abajo).

### `context_confidence`

| nivel | hits | % | criterio |
|---|---:|---:|---|
| `strong` | 499 | 8.0 | `context_score` ≥ 6 |
| `medium` | 727 | 11.6 | 4–5 |
| `weak` | 3721 | 59.4 | 1–3 |
| `minimal` | 1316 | 21.0 | 0 |

Los 499 fuertes están en 366 operones; 457 caen en `core_promoter` y 42 en
`proximal_upstream`. Por TF: CytR 224, GntR 147, GalR 127, Zur 1.

### Por TF

| TF | hits | ≤50 pb | `strong` |
|---|---:|---:|---:|
| CytR | 2369 | 481 | 224 |
| GalR | 2136 | 373 | 127 |
| GntR | 1756 | 330 | 147 |
| Zur | 1 | 1 | 1 |
| LacI | 1 | 0 | 0 |

### Otras señales

- `context_zone`: `core_promoter` 1023, `proximal_upstream` 606,
  `distal_upstream` 309, `downstream` 1374, `outside` 2951.
- Promotor: 4198 hits en promotores `consensus`, 2065 en `unresolved`.
- Solape con elementos: 402 hits con la caja −10, 380 con la −35, 596 con
  alguna.
- TSS: 5342 hits (85.3 %) usan un TSS de RegulonDB; 921 (14.7 %) usan el ancla
  como fallback. Por fuente: `tss_k12` 4235, `tss_k12_union` 1107.
- Composición: GC del hit mediana 0.361 (motivos AT-rich), entropía mediana
  1.885 bits (mínimo 1.146); `composition_class` = 5517 `ok` y 746 `at_rich` (0 `gc_rich`, 0 `low_complexity`).
- `gene_overlap=yes` en 3689 hits (58.9 %): en *E. coli* la región promotora
  suele solapar el 3' del gen vecino; no es un error, pero conviene saberlo.
- Hebra: 3142 hits `same` y 3121 `opposite`; no hay enriquecimiento y la
  orientación **no** se usa en el score (un TF puede unir en ambas
  orientaciones).

## Hallazgo: el escaneo actual no ancla igual las dos hebras

`33_scan_tf_motifs.py` centra la ventana ±250 pb en la posición del
`operon_id`, que es la coordenada **menor** del operón (`operons.start`). En
hebra `+` coincide con el 5' del primer gen (lado promotor); en hebra `-` el 5'
está en `operons.end`, así que la ventana cae ~una longitud de operón aguas
abajo, en el extremo 3'.

Consecuencia medida en esta tabla:

- 3028/6263 hits (48.3 %) están en hebra `-`; su mediana de `|d_TSS|` es
  **1114 pb**, solo 173 quedan a ≤250 pb del TSS y 55 dentro de la ventana de
  150 pb.
- 3235/6263 (51.7 %) están en hebra `+`; mediana 79 pb y 3139 a ≤250 pb.
- 2953 hits quedan a ≥250 pb aguas abajo del TSS (casi todos, el extremo 3' de
  operones `-`).

Esto **no se corrige aquí** (`33_scan_tf_motifs.py` está fuera de alcance). La
tabla de contexto lo hace visible con `dist_to_tss`, `side` y
`context_zone=outside`, y por eso **no hay que leer los hits de hebra `-` como
candidatos de promotor en bloque**: solo los que la tabla marca cerca del TSS
(los 16 `strong` de hebra `-` están en operones cortos, a −15…−88 pb). Un
arreglo futuro debería centrar la ventana en
`anchor = operons.end if strand == -1 else operons.start`. Además, el escaneo
mezcla `pos` 1-based con slicing 0-based, lo que desplaza la ventana 1 pb.

## Ejemplos

| caso | qué muestra |
|---|---|
| Zur exacto en `znuCB` (`+`) | `dist_to_tss=-9`, solapa la −10 6 pb, promotor `consensus`, `context_score=7 strong`. Candidato posicional claro; **no** prueba regulación. |
| GalR en `matP` (`+`) | `dist_to_tss=-1`, solapa la −10 6 pb, `consensus`, `7 strong`. |
| LacI exacto en `mhpR-lacI` (`-`) | `dist_to_tss=+2195`, `context_zone=outside`, `2 weak`, gen más cercano `lacZ` a 17 pb. Está en el cuerpo del operón `lac`, **no** en un promotor; no valida el operador `lac`. |
| CytR en `ycbX` (`-`) | `dist_to_tss=+928`, `outside`, promotor `unresolved`, `0 minimal`: ejemplo del desanclaje de hebra `-`. |
| CytR en `ymgK` (`-`, operón corto) | `dist_to_tss=-65`, solapa la −35 6 pb, `consensus`, `7 strong`: un operón `-` corto sí puede caer cerca del promotor. |

## Límites

- **No es probabilidad.** `context_score` es ordinal, con cortes elegidos a
  mano; no está calibrado ni es comparable con `score` PWM.
- **No es regulación confirmada.** Un hit fuerte sigue siendo una coincidencia
  de secuencia en una posición compatible.
- **El score PWM no está calibrado**: precision @5 de 0.2–0.4 % para
  GntR/CytR/GalR (`docs/MOTIF_VALIDATION.md`).
- **Cobertura TSS limitada**: 5342 hits con TSS real; 921 con fallback al
  ancla. `tss_k12_union` puede incluir TSS predichos sin evidencia experimental;
  `tss_evidence` queda vacío en esos casos.
- **Solo 3 PWMs + 2 exactas**, y solo promotores de operones: no es un escaneo
  genómico ni de todos los interespacios.
- **Composición ≠ conservación**: GC y entropía describen la secuencia local,
  no selección evolutiva. `composition_class` es descriptiva: 746 hits son
  `at_rich` (esperable en motivos de CytR/GalR/GntR), ninguno es
  `low_complexity` (entropía mínima 1.146) y no penaliza el score.
- **`gene_overlap`** es frecuente (58.9 %) y no distingue solape con el gen
  vecino de un hit dentro de un gen.
- **Anotación de operones/promotores**: `consensus`/`unresolved` son estados
  de la anotación, no verdades experimentales. Los TSS de `union` no están
  curados uno a uno.
- **Sesgo de hebra** por el anclaje descrito; los hits `-` no son comparables a
  los `+` en distancia al TSS.
- **Sin conservación evolutiva** (no hay phastCons/phyloP/alineamiento).

## Uso recomendado

- Revisar `context_confidence=strong`/`medium` como **priorización**, no como
  positivo.
- Cruzar con pockets DNA-binding, evidencia de TF y curaduría; el contexto solo
  ordena candidatos.
- Si se usa en circuitos o en el navegador, entrar como **evidencia
  candidate**, nunca como arista TF→gen confirmada (misma regla que
  `motif_hits_ecoli.tsv`).
- Para recalcular o cambiar umbrales, usar las columnas de componentes
  (`pos_points`, `promoter_points`, `element_points`) y
  no tratar `context_score` como una probabilidad.
- Para conservación de verdad, primero hay que conseguir una pista de
  nucleótidos (phastCons/phyloP/alineamiento) y añadirla como columna aparte;
  hoy no existe en el repo.

## Corrección de anclaje

El escaneo original centraba la hebra negativa en `operons.start`.
Se corrigió a `operons.end` y se regeneró:

```text
motif_hits_ecoli_fixed.tsv
motif_hits_context_fixed.tsv
```

Resultado:

```text
6581 hits
959 strong
hebra +: mediana 80,5 pb al TSS
hebra -: mediana 79 pb al TSS
```

La tabla anterior con mediana 1.114 pb en hebra negativa queda obsoleta.

---

_Última modificación: 2026-11-27._
