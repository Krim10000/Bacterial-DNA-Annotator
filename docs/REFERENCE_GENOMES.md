# Genomas de referencia

Panel **separado** de los 400 libres. Se usa para benchmark y comparación
sistema vs anotación curada; no entrena el modelo ni cambia las métricas de los
400.

## Manifiesto

`data/reference_genomes.json`

Campos:

```text
id, species, strain, level, resources, status, genome_path,
annotation_path, accession, note, system_summary, system_result
```

Estado:

- `downloaded`: FASTA/anotación descargados, pipeline pendiente;
- `annotated`: FASTA/anotación descargados y `results/<id>/` generado;
- `available`: hay FASTA/anotación y resultados del sistema;
- `planned`: pendiente de descarga.

## Panel

Nivel 1: 12 organismos modelo.
Nivel 2: 30 organismos descritos.

Estado de la descarga (2026-11-25):

```text
42 genomas en el manifiesto
40 descargados (FASTA + GFF) y anotados por el sistema
2 disponibles con recursos curados en la GUI: subtilis, ecoli_k12
0 pendientes de descarga o anotación
```

Los 40 genomas con FASTA/GFF de RefSeq tienen `results/<id>/` y figuran como
`annotated`. Los dos restantes (`subtilis`, `ecoli_k12`) usan recursos curados y
figuran como `available`. No se declaran como `available` hasta que exista
`results/<id>/`.

## Comparación

`webapp/reference_genomes.py` compara:

```text
sistema (summary.json) vs referencia GFF (CDS/tRNA/rRNA)
```

No evalúa función ni exactitud de coordenadas. El gold hereda los criterios de
la fuente.

## `rsphaeroides` (Rhodobacter sphaeroides 2.4.1)

Fuente y versión:

- NCBI RefSeq, ensamblado **`GCF_000012905.2`** (`ASM1290v2`):
  <https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/012/905/GCF_000012905.2_ASM1290v2/>
- Organismo NCBI: *Cereibacter sphaeroides* 2.4.1 (taxid 272943; nombre
  histórico *Rhodobacter sphaeroides* 2.4.1). Cepa 2.4.1 / ATCC BAA-808;
  BioProject PRJNA56; BioSample SAMN02598537; tipo material.
- Ensamblado del 2013-10-23: 7 secuencias (2 cromosomas y 5 plásmidos),
  4.602.977 pb, GC 68,8 % (cálculo del sistema).
- Anotación de referencia: RefSeq **`GCF_000012905.2-RS_2025_12_02`**
  (2025-12-02), GFF de NCBI.
- `GCF_000012905.1` figura como `replaced` en NCBI y su FTP ya no publica
  FASTA/GFF (solo `assembly_report`/`assembly_stats`). Se usa la versión
  vigente `.2` del mismo ensamblado, no una reconstrucción ni otro aislado.

Archivos locales (md5 verificado contra el `md5checksums.txt` de NCBI):

| archivo | md5 |
|---|---|
| `data/reference_genomes/rsphaeroides/rsphaeroides_genomic.fna.gz` | `56c224ca6c1d094444ef5582233523bc` |
| `data/reference_genomes/rsphaeroides/rsphaeroides_genomic.gff.gz` | `29dadbd3c617d5345eabe1713a310194` |

Anotación del sistema (`results/rsphaeroides/`): 4.417 CDS, 56 tRNA, 6 rRNA.
Paridad de conteos frente al GFF: CDS +11 (100,25 %), tRNA +3 (105,66 %),
rRNA −3 (66,67 %); estado `partial`. La paridad por coordenadas se reporta en
`reports/reference_coordinate_parity.md`.

Límites:

- El gold es la anotación de RefSeq, no una verdad absoluta; hereda sus
  criterios y posibles errores.
- La paridad de conteos solo compara CDS/tRNA/rRNA; no evalúa función,
  producto ni identidad de secuencia. `partial` no demuestra por sí solo un
  error del sistema ni de la referencia.
- La brecha de rRNA (6 vs 9) es compatible con el patrón del panel: el sistema
  llama un subconjunto de copias/tipos. No se atribuye a una causa concreta.
- La versión `.2` sustituye a `.1`; los cromosomas 1 y 2 y varios plásmidos
  cambiaron de longitud respecto de la versión de 2005. No se mezclan
  versiones ni se completan huecos con `.1`.
- La capa de taxonomía del pipeline quedó `not_available` para este genoma
  (falta `data/taxonomy/full/rsphaeroides.json`); no afecta a la paridad de
  CDS/tRNA/rRNA, que no usa esa capa.
- El panel es de evaluación: este genoma no se usa para calibrar ni entrenar.

## Añadir un genoma

1. Descargar FASTA y anotación.
2. Crear/ajustar `data/regulation/<id>/`.
3. Ejecutar el pipeline.
4. Cambiar `status` a `available` en el manifiesto.
5. Añadir `genome_path` y `annotation_path`.
6. No usar el mismo gold para calibrar y evaluar.

---

_Última modificación: 2026-11-26._
