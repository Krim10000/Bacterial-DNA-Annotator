# Escaneo de motivos en todos los espacios intergénicos de E. coli K-12

**Fecha:** 2026-11-27
**Genoma:** `ecoli_k12` / `NC_000913.3` (4.641.652 pb)
**Estado:** candidatos de secuencia. **No es regulación confirmada.**
**Script:** `scripts/structure/35_scan_intergenic_motifs.py` (reutiliza
`33_scan_tf_motifs.py`; no lo modifica).

## Resumen

| métrica | valor |
|---|---:|
| Genes de entrada | 4.534 |
| Huecos literales `gap > 0` | 3.682 |
| Regiones intergénicas finales | **3.672** |
| Pares de bases intergénicas internas | **585.025** |
| Hits totales | **8.963** |
| Hits PWM / exactos | 8.961 / 2 |
| Hits `hit_rank = 1` (mejor por región y TF) | 4.106 |
| Regiones con al menos un hit | 1.970 (53,6 %) |
| Regiones sin hits | 1.702 (46,4 %) |

Los dos hits exactos caen en regiones coherentes con la biología conocida:
un operador `lac` en `lacZ–lacI` y un sitio Zur en `znuA–znuC`. Se usan como
control de coherencia, **no** como validación funcional.

## Entradas

| archivo | contenido |
|---|---|
| `data/regulation/ecoli_k12/genes.tsv` | 4.534 genes; 1 contig |
| `data/regulation/ecoli_k12/operons.tsv` | 2.544 operones |
| `data/regulation/ecoli_k12/promoters.tsv` | 2.544 filas de promotor |
| `data/benchmark/structural_filters/v4/run/tf_motif_evidence.tsv` | 3 PWMs + 5 secuencias exactas |
| `data/regulondb/gt/tf_pwms.tsv` | 82 PWMs |
| `data/allostery/work/ecoli_k12.fna` | genoma |

Tipos de gen usados para definir las fronteras: 4.318 CDS, 108 ncRNA,
86 tRNA y 22 rRNA. Todos cuentan como espacio codificante/no intergénico.

## Construcción de regiones

### Definición

1. Los genes se ordenan por `contig/start/end`.
2. Para cada par consecutivo se calcula `gap = next.start - prev.end - 1`
   (coordenadas 1-based inclusivas). Solo se conservan `gap > 0`.
3. Un gen que empieza exactamente donde termina el anterior no genera región.

Este cálculo literal produce **3.682 huecos**. Después se depuran los
solapamientos de anotación:

- **10 huecos literales** caen por completo dentro de otro gen anotado
  (genes anidados o duplicados). Son artefactos de la anotación, no espacio
  intergénico. Se descartan. Ejemplos: `ftsO→murE` (507 pb),
  `mazE→relA` (77 pb), `aceK-int→arpA` (1.337 pb).
- **33 huecos literales** empiezan dentro de un gen que se extiende más allá
  del gen anterior. Se recorta la parte codificante; la región final es el
  tramo no codificante. Ejemplo: el hueco literal `mbiA→yaaI` (11.316–11.381,
  66 pb) solapa `yaaW`; la región final es 11.357–11.381 (25 pb), entre
  `yaaW` y `yaaI`.
- **2 segmentos terminales** (1–189 y 4.641.629–4.641.652; 213 pb) no están
  entre dos genes y no se incluyen como regiones intergénicas.

Resultado: **3.672 regiones estrictamente no codificantes**, disjuntas y
ordenadas. La comprobación contra la unión de todos los genes da 0 pb de
solapamiento.

### Cobertura real

| concepto | pb | % del genoma |
|---|---:|---:|
| Genoma | 4.641.652 | 100,0 |
| Unión de genes anotados | 4.056.414 | 87,4 |
| No codificante total | 585.238 | 12,6 |
| No codificante interno cubierto por las 3.672 regiones | **585.025** | **12,6** |
| Terminales no incluidas | 213 | 0,005 |

Por tanto, **sí cubre todos los espacios intergénicos internos definidos por
la anotación actual** (100 % de los 585.025 pb), pero **no cubre el 100 % del
genoma no codificante**: quedan fuera los 213 pb de los extremos. Tampoco
puede cubrir genes/pseudogenes no anotados que estén dentro de un hueco.

### Anotación

- `left_gene` / `right_gene`: genes que realmente alcanzan la frontera
  izquierda/derecha de la región (no necesariamente el gen anterior por
  `start` cuando hay anidamientos).
- `left_strand` / `right_strand`: `+` / `-`.
- `left_operon_id` / `right_operon_id`: mapeo por `locus_tag` con
  `operons.tsv` (4.334 tags mapeados; 190 filas de genes sin operón;
  0 tags ambiguos tras deduplicar).
- `operon_id`: solo se rellena si ambos genes pertenecen al mismo operón.
- `operon_context`:
  - `intra_operon`: 1.089 regiones (mismo operón; incluye, por ejemplo,
    `thrL–thrA`).
  - `inter_operon`: 2.302.
  - `one_operon_unmapped`: 212.
  - `unmapped`: 69.

### Longitud

| longitud | regiones | pb | % del pb intergénico |
|---|---:|---:|---:|
| 1–10 | 409 | 2.205 | 0,4 |
| 11–50 | 785 | 21.776 | 3,7 |
| 51–100 | 675 | 49.864 | 8,5 |
| 101–250 | 1.167 | 191.855 | 32,8 |
| 251–500 | 492 | 164.633 | 28,1 |
| 501–1.000 | 100 | 66.591 | 11,4 |
| >1.000 | 44 | 88.101 | 15,1 |

- Media: 159,3 pb; mediana: 98 pb; máxima: **6.174 pb** (`hipB–lsrK`,
  1.592.443–1.598.616).
- **3.628 regiones** tienen ≤1.000 pb (496.924 pb, 84,9 %).
- **44 regiones** superan 1.000 pb (88.101 pb, 15,1 %) y se marcan con
  `within_max_len = no`.
- **Decisión:** 1.000 pb se usa como umbral de referencia para marcar
  regiones largas, **no como filtro duro**. Aplicarlo eliminaría 44 regiones
  y el 15,1 % del pb intergénico, en contra del objetivo de cubrir todos los
  espacios. El script ofrece `--enforce-max-len` para quien prefiera el corte
  estricto. En esta ejecución no se aplicó.
- Las 409 regiones de 1–10 pb no pueden contener ningún motivo (el más corto
  mide 17 pb); las menores de 36 pb no pueden contener hits PWM.

## Escaneo

### Motivos

| TF | tipo | fuente | ancho | secuencia/consenso |
|---|---|---|---:|---|
| GntR | PWM | RegulonDB | 40 | `TTCAAAAAATTAATGTTACCCGTAACATTTACAAGGCAAG` |
| CytR | PWM | RegulonDB | 36 | `TGTTATGTATGTTGCAATTTTTTCATTAATTTGCTT` |
| GalR | PWM | RegulonDB | 36 | `CTAAATTCTGGTGTAAACGATTACACTAATTTATTG` |
| LacI | exacta | PDB 1JWL / 1LBG / 1EFA | 21 / 20 / 17 | operadores `lac` |
| Zur | exacta | PDB 4MTD / 4MTE | 33 / 33 | sitios Zur |

Son **3 PWMs + 5 secuencias exactas**. No se escanearon los otros 79 PWMs de
RegulonDB ni otros TFs.

### Hebras y coordenadas

- Se escanean ambas hebras de cada región.
- `start` / `end` son 1-based sobre la hebra forward del genoma.
- `hit_sequence` se escribe 5'→3' en la orientación del motivo. Para un hit
  en hebra `-`, es la reverse complement de la secuencia forward; para
  exactos, es la secuencia del motivo (no la del genoma forward).
- Para PWMs se conservan hits **no solapados** por TF dentro de cada región:
  se ordenan por score y se descartan solapamientos. Así una región puede
  aportar más de un sitio del mismo TF.
- `hit_rank` = 1 es el mejor hit de ese TF en esa región. Para priorizar,
  filtrar `hit_rank == 1`; el archivo completo contiene todos los sitios no
  solapados.

### Umbral

- **`--min-pwm-score 5.0`**, fijo.
- Es el mismo valor por defecto de `33_scan_tf_motifs.py` y
  `34_motif_background.py`.
- **No es un umbral calibrado**: no se deriva de percentiles, FDR, fondo
  genómico ni de datos de validación. No se calibró por TF.
- `score` es la suma de valores tipo log-odds de la PWM de RegulonDB; **no es
  una probabilidad ni un p-value**. Tampoco es comparable entre TFs de distinto
  ancho/contenido de información.
- Para las secuencias exactas no hay umbral: la coincidencia es exacta y el
  `score` es la longitud del motivo.

El control de fondo existente (`34_motif_background.py`: 300 ventanas de
500 pb, mismo umbral 5.0) produjo 592 hits best-per-window (GntR 149, CytR 228,
GalR 215). Se cita solo como contexto descriptivo; **no se usó para elegir el
umbral**.

## Resultados

### Hits por TF

| TF | tipo | hits | `hit_rank=1` | regiones con hit | score máximo | score mediano |
|---|---|---:|---:|---:|---:|---:|
| GntR | PWM | 1.877 | 1.065 | 1.065 | 34,519 | 7,03 |
| CytR | PWM | 4.606 | 1.767 | 1.767 | 18,164 | 7,82 |
| GalR | PWM | 2.478 | 1.272 | 1.272 | 33,792 | 7,02 |
| LacI | exacta | 1 | 1 | 1 | 21 | 21 |
| Zur | exacta | 1 | 1 | 1 | 33 | 33 |
| **Total** | | **8.963** | **4.106** | **1.970 únicas** | | |

- Hebra: 4.539 hits en `+`, 4.424 en `-`.
- Hits en regiones >1.000 pb: 1.214 (13,5 %).
- Distribución de densidad por longitud (hits/kb): 1–10 pb 0,00; 11–50 pb
  1,79; 51–100 pb 9,14; 101–250 pb 14,96; 251–500 pb 19,27; 501–1.000 pb
  18,19; >1.000 pb 13,78. Las regiones cortas no pueden alojar motivos de
  36–40 pb; la mayor densidad en regiones medias/largas refleja también
  composición y baja complejidad, no especificidad.

### Hits exactos

| TF | región | genes | coordenadas | hebra | fuente | secuencia | score |
|---|---|---|---|---|---|---:|---|
| LacI | `ecoli_k12:NC_000913.3:366306-366427` | `lacZ–lacI` | 366.323–366.343 | − | PDB 1JWL | `AATTGTGAGCGGATAACAATT` | 21 |
| Zur | `ecoli_k12:NC_000913.3:1942584-1942661` | `znuA–znuC` | 1.942.609–1.942.641 | − | PDB 4MTE | `AGTCATGAAATGTTATAATATCACACTTCTCAT` | 33 |

- El hit LacI cae en la región del operador `lac` (`lacO1`; la secuencia 1JWL
  se aproxima a O1). La coordenada 366.428 que usa `promoters.tsv` para el
  operón `lacI` es el **inicio del gen** `lacI`, no el operador; por eso el
  hit del escaneo de promotores y el de este escaneo no son directamente
  comparables.
- El hit Zur cae en la región `znuA–znuC`, consistente con la región
  reguladora de `znuABC`.
- Ambos son coincidencias exactas de secuencia. No se comprobó unión ni
  efecto regulatorio.

### Mejores hits PWM

| TF | región | genes | coordenadas | hebra | score |
|---|---|---|---|---:|---:|
| GntR | `ecoli_k12:NC_000913.3:3546200-3546558` | `nfuA–gntT` | 3.546.371–3.546.410 | + | 34,519 |
| GntR | `ecoli_k12:NC_000913.3:3546200-3546558` | `nfuA–gntT` | 3.546.512–3.546.551 | + | 34,007 |
| GalR | `ecoli_k12:NC_000913.3:792056-792315` | `galE–modF` | 792.124–792.159 | − | 33,792 |
| GntR | `ecoli_k12:NC_000913.3:3577593-3577730` | `gntK–gntR` | 3.577.611–3.577.650 | − | 26,007 |
| GalR | `ecoli_k12:NC_000913.3:3087861-3088283` | `metK–galP` | 3.088.176–3.088.211 | + | 24,431 |
| GntR | `ecoli_k12:NC_000913.3:1934605-1934838` | `edd–zwf` | 1.934.787–1.934.826 | − | 21,162 |

Varios de estos hits caen en regiones del sistema `gnt` y del operón `gal`,
lo que es coherente con la biología conocida de GntR/GalR. Es un control de
coherencia, no una validación: el umbral no está calibrado y puede haber miles
de coincidencias espurias en regiones largas o de baja complejidad.

### Comparación con el escaneo de promotores

`promoters.tsv` no cubre todos los interespacios y su coordenada es el inicio
del operón/primer gen, no el TSS. Si se usan las mismas ventanas ±250 pb del
escaneo de promotores:

| cobertura de las ventanas ±250 pb | valor |
|---|---:|
| Promotores | 2.544 |
| pb de ventana | 1.225.839 |
| pb intergénicos cubiertos (intersección) | 375.188 |
| % del pb intergénico interno | **64,1 %** |
| Regiones completamente cubiertas | 1.907 |
| Regiones parcialmente cubiertas | 636 |
| Regiones sin cobertura | 1.129 |

El escaneo actual cubre el 100 % de los 585.025 pb internos. No se comparan
conteos de hits entre ambos escaneos porque la selección de hits no es
equivalente (el de promotores usa el mejor hit por TF y ventana; este conserva
todos los sitios no solapados).

## Límites

- **No es regulación confirmada.** Un hit de PWM o una coincidencia exacta no
  prueban unión del TF ni regulación. Falta footprinting, ChIP, conservación,
  expresión, contexto de TSS y validación funcional.
- Solo 3 PWMs + 5 exactas. No cubre los 82 PWMs de RegulonDB ni otros TFs.
- Umbral PWM fijo 5.0, no calibrado; `score` no es probabilidad.
- Sin restricción posicional respecto a TSS, sin conservación, sin modelo de
  especificidad y sin comparación con sitios curados.
- Fronteras dependientes de la anotación actual: genes no anotados,
  pseudogenes o IS dentro de un hueco no se consideran.
- 10 huecos literales se descartaron por anidamiento; 33 se recortaron;
  213 pb terminales quedaron fuera. Las 44 regiones >1.000 pb se escanearon
  completas pero se marcan (`within_max_len = no`), y pueden inflar hits.
- Las 409 regiones de 1–10 pb no pueden contener motivos; 1.702 regiones no
  tienen ningún hit.
- Regiones `intra_operon` (1.089): son intergénicas, pero no son el promotor
  de un nuevo operón; interpretarlas por separado.

## Reproducibilidad

```bash
cd /home/camilo/Documentos/GitHub/DNA_TOKEN_BAC/dna_poc
nice -n 15 python3 scripts/structure/35_scan_intergenic_motifs.py \
  --genes data/regulation/ecoli_k12/genes.tsv \
  --operons data/regulation/ecoli_k12/operons.tsv \
  --motifs data/benchmark/structural_filters/v4/run/tf_motif_evidence.tsv \
  --pwms data/regulondb/gt/tf_pwms.tsv \
  --genome data/allostery/work/ecoli_k12.fna \
  --regions-out data/benchmark/structural_filters/v4/run/intergenic_regions.tsv \
  --hits-out data/benchmark/structural_filters/v4/run/motif_hits_intergenic.tsv
```

CPU de un núcleo, sin GPU; ~6 s en esta máquina. Para aplicar el corte de
1.000 pb: añadir `--enforce-max-len` (no se usó en la ejecución publicada).

## Archivos y columnas

### `intergenic_regions.tsv` (3.672 filas)

`genome, region_id, contig, start, end, length_bp, left_gene, left_locus_tag,
left_strand, left_end, right_gene, right_locus_tag, right_strand, right_start,
operon_id, left_operon_id, right_operon_id, operon_context, within_max_len,
notes`

Coordenadas 1-based inclusivas. `region_id` =
`<genome>:<contig>:<start>-<end>`. `within_max_len` es una marca, no un filtro
en esta ejecución. `notes` indica recortes y regiones >1.000 pb.

### `motif_hits_intergenic.tsv` (8.963 filas)

`genome, region_id, contig, start, end, tf, motif_type, hit_sequence, score,
strand, source, evidence, confidence, notes, hit_rank, region_start,
region_end, left_gene, right_gene, operon_id`

- `motif_type`: `PWM` o `exact`.
- `evidence`: `PWM` o `contact`.
- `confidence`: `low` para PWM, `medium` para exactas. Es confianza de
  coincidencia de secuencia, **no** de regulación.
- `hit_rank`: 1 = mejor hit de ese TF en esa región; valores mayores son
  sitios adicionales no solapados.
- `source`: `RegulonDB PWM` o `PDB <id>`.

---

_Última modificación: 2026-11-27._
