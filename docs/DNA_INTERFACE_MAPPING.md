# Mapeo de interfaces proteína–ADN a genes/TF

> **Última modificación:** 2026-11-30
> **Módulo:** [`dna_interface_mapping`](../modules/dna_interface_mapping/README.md)
> **Estado:** experimental (v0.1.0) · CPU, sin red, sin descargas
> **Salida:** `out/dna_interface_mapping/<genoma>/tf_interface_map.tsv`

Este documento describe cómo las cadenas proteicas de PDB con contactos de ADN
se mapean a genes y factores de transcripción de un genoma bacteriano. El
objetivo es que el diccionario estructural sea **usable**: pasar de una firma
de interfaz sin nombre a una fila con gen, TF, identidad, cobertura y PDB de
origen.

La frase que resume el alcance:

```text
estructura + contacto + homología de secuencia + anotación TF
≠ unión demostrada in vivo
≠ especificidad
≠ lazo regulador cerrado
```

## 1. Cifra que no debe confundirse

Corrida real del 2026-11-30 sobre los dos genomas iniciales:

```text
filas publicadas:                 617
  Escherichia coli K-12:          499
  Bacillus subtilis:              118
TFs distintos:                     65  (43 K-12 + 22 Bsub)
PDB distintos con al menos 1 fila: 301 (253 K-12 + 48 Bsub)
```

Esas 617 filas son **coincidencias estructurales + homología de secuencia +
anotación TF**. No son 617 interacciones TF–ADN demostradas, no son 617 genes
diana y no son 617 lazos. Una misma estructura aporta varias cadenas y un
mismo TF aparece en varios PDB.

La mayoría de los PDB son de *E. coli* o *B. subtilis*, pero también hay
organismos heterólogos y construcciones sintéticas. `pdb_organism` conserva
ese metadato; el mapeo es por secuencia, no por especie.

## 2. Qué hace

1. Descubre `data/structures/pdb_contacts_expanded/*.pdb`.
2. Extrae cadenas proteicas del primer modelo (`ATOM`, una letra por residuo).
3. Lee `SOURCE ORGANISM_SCIENTIFIC` para `pdb_organism`.
4. Alinea cada cadena contra `data/regulation/<genoma>/proteins.faa`:
   - **DIAMOND** si está disponible y funciona;
   - **índice k-mer exacto** con extensión sin gaps como fallback.
5. Filtra por identidad **≥ 80 %** y cobertura **≥ 0.6** de la cadena PDB.
6. Cruza el `protein_id` con `genes.tsv` y `tf_candidates.tsv`.
7. Publica como TF solo si `tf_candidate=yes` o `tf_family` no es genérica.
8. Une con `contacts.tsv` por `(pdb_id, protein_chain)` para obtener
   `interface_signature`, k-mers válidos y `n_contacts`.
9. Escribe `tf_interface_map.tsv` y `summary.json` por genoma.

## 3. Qué NO hace

- No afirma que el TF una ese ADN *in vivo*.
- No mide afinidad, especificidad, energía ni constante de disociación.
- No cierra lazos reguladores ni asigna genes diana.
- No recalcula contactos: usa el diccionario de entrada.
- No pliega, no modela y no usa AlphaFold.
- No hace alineamiento múltiple, filogenia ni ortología.
- No descarga datos ni usa red.
- No modifica otros módulos, `webapp`, docs existentes, créditos ni datos.

## 4. Entradas

| Entrada | Ruta | Obligatoria |
|---|---|---|
| PDB con contactos | `data/structures/pdb_contacts_expanded/*.pdb` | sí |
| Contactos atómicos | `out/dna_interface_dictionary_expanded/contacts.tsv` | sí |
| Diccionario agregado | `out/dna_interface_dictionary_expanded/interface_kmer_dictionary.tsv` | no |
| Proteoma | `data/regulation/<genoma>/proteins.faa` | sí |
| Genes | `data/regulation/<genoma>/genes.tsv` | sí |
| Candidatos TF | `data/tf_candidates/<genoma>/tf_candidates.tsv` | no |

Genomas iniciales: `ecoli_k12` y `subtilis`. La opción `genomes` (o
`--genomes`) acepta cualquier otro nombre con
`regulation/<genoma>/proteins.faa`.

En la corrida real:

```text
archivos .pdb en el directorio:   3404
IDs distintos en contacts.tsv:    3394
archivos sin filas de contacto:     10
contactos leídos:              1313403
filas de contacto usadas:        79631  (solo cadenas con hit válido)
```

Los 10 PDB sin contactos no producen filas; se cuentan en
`without_contacts`/`chains_without_hit`, no se inventan firmas.

## 5. Método

### 5.1 Extracción de cadenas proteicas

- Solo registros `ATOM` del primer `MODEL`.
- Se corta en `ENDMDL` o en el segundo `MODEL`.
- Una letra por residuo `(chain, resseq, icode)`; las *alternate locations* no
  duplican residuos.
- Se excluyen residuos de ADN (`DA/DC/DG/DT`) y cualquier otro que no esté en
  la tabla de aminoácidos.
- `MSE`, `SEC`, `PYL` solo se aceptan si aparecen como `ATOM`; no se convierten
  desde `HETATM`.
- Cadenas de menos de 10 aa se omiten (`min_chain_length`).
- El `pdb_id` de salida es el que usa `contacts.tsv`; se prueba el `HEADER` y
  el nombre del archivo como alias.
- La cadena conserva mayúsculas/minúsculas: hay PDB con cadenas `a`, `b`, …

### 5.2 DIAMOND

```text
diamond makedb --in data/regulation/<genoma>/proteins.faa --db <tmp>/proteome
diamond blastp --query <tmp>/chains.faa --db <tmp>/proteome \
  --outfmt 6 qseqid sseqid pident length mismatch gapopen qstart qend \
            sstart send evalue bitscore qlen slen \
  --max-target-seqs 5 --evalue 100 --masking 0 --threads N
```

- `--masking 0` evita perder péptidos de baja complejidad.
- El mejor hit se elige por identidad y cobertura; el bitscore desempata.
- La cobertura es `(qend - qstart + 1) / qlen`, es decir, fracción de la
  **cadena PDB** consultada.
- DIAMOND 2.1.11 se usó en la corrida real y no falló.

### 5.3 Fallback k-mer exacto

Si DIAMOND no existe, falla o no produce salida:

1. se indexan todos los k-mers del proteoma (k=5 por defecto; k-mers de
   homopolímero se omiten);
2. para cada proteína se elige la diagonal con más semillas exactas;
3. sobre esa diagonal se calculan identidad y cobertura del tramo solapado;
4. no se modelan indels: es una aproximación, no un alineador global.

El método realmente usado se registra en `summary.json`
(`method.used=diamond|kmer_exact`) y en la evidencia interna del módulo.

### 5.4 Umbrales

| Parámetro | Defecto | Significado |
|---|---:|---|
| `min_identity` | 80.0 | identidad porcentual, inclusiva |
| `min_coverage` | 0.6 | fracción de la cadena PDB, inclusiva |
| `kmer` | 5 | k del fallback |
| `min_chain_length` | 10 | longitud mínima de cadena |

No se prueban todos los homólogos: se conserva el mejor hit que cumple los
umbrales. Si el mejor no cumple, la cadena no se publica.

### 5.5 Compuerta TF

| `tf_candidates.tsv` | `tf` | `status` | ¿Fila? |
|---|---|---|---|
| `tf_candidate=yes` | gen | `candidate` | sí |
| `tf_family` no genérica | gen | `candidate` | sí |
| `tf_candidate=no` + familia genérica | — | — | no |
| sin fila para el gen | vacío | `not_checked` | sí, sin llamarlo TF |

Familias genéricas: vacía, `-`, `NA`, `none`, `other`, `unknown`, `generic`,
`no`, `unclassified`, `tf_like`. Cualquier otra (`sigma`,
`response_regulator`, `architectural`, `antitoxin`, `sigma_regulator`, …)
cuenta como familia TF no genérica.

`not_checked` no significa “no es TF”: significa que la tabla no permite
decidir. En la corrida real ambos genomas tenían `tf_candidates.tsv`, así que
todas las filas publicadas quedaron `candidate`; los genes declarados no-TF se
excluyeron (2.605 en K-12 y 168 en Bsub).

### 5.6 Unión con contactos

Se lee `contacts.tsv` una sola vez para todos los genomas. Solo se agregan las
claves `(pdb_id, protein_chain)` con un hit que pasó umbrales y compuerta TF:

- `interface_signature`: firma más frecuente de la cadena;
- `kmers`: unión de k-mers con `kmer_valid=true`, ordenados y separados por
  `;`; puede quedar vacío si todos los contactos son de borde;
- `n_contacts`: filas de contacto de esa cadena.

## 6. Schema de salida

`out/dna_interface_mapping/<genoma>/tf_interface_map.tsv`:

```text
genome  tf  protein_id  gene  pdb_id  chain  identity  coverage
pdb_organism  interface_signature  kmers  n_contacts  claim_level  status
```

| Columna | Tipo | Descripción |
|---|---|---|
| `genome` | str | genoma consultado |
| `tf` | str | símbolo del gen si `candidate`; vacío si `not_checked` |
| `protein_id` | str | ID de la proteína del mejor hit |
| `gene` | str | `gene_name`; respaldo `locus_tag` y luego `protein_id` |
| `pdb_id` | str | ID usado por `contacts.tsv` |
| `chain` | str | cadena proteica (sensible a mayúsculas) |
| `identity` | float | 0–100, del alineamiento |
| `coverage` | float | 0–1, fracción de la cadena PDB |
| `pdb_organism` | str | `SOURCE ORGANISM_SCIENTIFIC` |
| `interface_signature` | str | composición de residuos en contacto |
| `kmers` | str | k-mers válidos separados por `;` |
| `n_contacts` | int | contactos atómicos de la cadena |
| `claim_level` | str | siempre `structural_match` |
| `status` | str | `candidate` o `not_checked` |

Ejemplo real (columnas principales, K-12):

```text
genome      tf    protein_id    gene  pdb_id  chain  identity  coverage
ecoli_k12   purR  NP_416175.1   purR  1BDH    A      99.7      1.0

pdb_organism        interface_signature
ESCHERICHIA COLI    ALA:2|ARG:1|LEU:1|PHE:1|SER:1|THR:3|VAL:2

kmers                              n_contacts  claim_level        status
ACG;CAA;CGC;CGT;GCA;TAC            85          structural_match   candidate
```

Ejemplo real (B. subtilis):

```text
genome    tf    protein_id          gene  pdb_id  chain  identity  coverage
subtilis  bmrR  BSGatlas-gene-2822  bmrR  1EXI    A      100.0     1.0

pdb_organism      interface_signature
BACILLUS SUBTILIS ARG:2|GLY:1|ILE:1|SER:2|THR:1|TYR:1

kmers                  n_contacts  claim_level        status
ACC;CCC;CCT;CTC        84          structural_match   candidate
```

`summary.json` por genoma incluye parámetros, método, entradas, conteos por
etapa, benchmark, límites, warnings y errores. El `summary.json` raíz agrega
los dos genomas y el estado de contactos/diccionario.

## 7. Resultados de la corrida real

Fecha: 2026-11-30. Comando:

```bash
python -m modules.dna_interface_mapping.module \
  --genomes ecoli_k12,subtilis --json
```

| Métrica | `ecoli_k12` | `subtilis` |
|---|---:|---:|
| PDB escaneados | 3.404 | 3.404 |
| Cadenas ≥10 aa | 12.456 | 12.456 |
| Cadenas con hit | 5.961 | 5.197 |
| Hit bajo umbral | 2.821 | 4.906 |
| Cadenas que pasan | 3.140 | 291 |
| TF candidatos (compuerta) | 535 | 123 |
| Excluidos por no-TF | 2.605 | 168 |
| Sin contactos | 36 | 5 |
| **Filas publicadas** | **499** | **118** |
| TFs distintos | 43 | 22 |
| PDB distintos | 253 | 48 |
| Identidad mín.–máx. | 80,0–100,0 | 87,6–100,0 |
| Cobertura mín.–máx. | 0,8548–1,0 | 0,8193–1,0 |

TFs más frecuentes en K-12: `rpoD` (71 filas), `fis` (48), `crp` (35), `phoB`
(27), `slmA` (24), `hipB` (23), `metJ` (22), `purR` (21). En B. subtilis:
`bmrR` (15), `mntR` (12), `araR` (10), `racA` (10), `padR` (8), `deoR` (7).

`rpoD` es sigma 70 y aparece en muchos complejos de RNA polimerasa; `fis`,
`hupA`, `ihfA`/`ihfB` son proteínas arquitecturales del nucleoide. Que estén
en la tabla significa que el PDB contiene una cadena que coincide con ese gen
y esa cadena tiene contactos de ADN; **no** significa que el PDB demuestre su
función reguladora.

Mezcla de organismos depositados en las filas K-12: mayoría *E. coli*
(308 + 62 + 57 variantes), 14 construcciones sintéticas, 9 *E. coli* O157:H7,
7 *Klebsiella pneumoniae*, etc. El mapeo es de homología de secuencia, no de
especie; por eso `pdb_organism` es una columna obligatoria.

## 8. API

```python
from pathlib import Path
from modules.base import RunContext
from modules.dna_interface_mapping import (
    FIELDS, CLAIM_LEVEL, classify_tf, parse_pdb_protein_chains,
    align_sequence_kmer, passes_thresholds, run_fn,
)

chains, error = parse_pdb_protein_chains("TST1.pdb")
hit = align_sequence_kmer("MKRISTTITTTI", proteome, k=5)
assert passes_thresholds(hit, 80.0, 0.6)
assert classify_tf({"tf_candidate": "no", "tf_family": "other"})[0] is False

ctx = RunContext(
    data_root=Path("data"),
    out_root=Path("out"),
    config={"genomes": "ecoli_k12,subtilis", "alignment": "auto"},
)
result = run_fn(ctx, None)
print(result.outputs["ecoli_k12/tf_interface_map"])
```

Funciones públicas principales:

```text
parse_pdb_protein_chains   parse_pdb_files
load_proteome              load_genes              load_tf_candidates
classify_tf                is_tf_row
build_kmer_index           align_sequence_kmer
align_diamond              align_chains            passes_thresholds
aggregate_contacts         resolve_gene
run_fn                     status_fn               selftest_fn
```

## 9. CLI

```bash
python -m modules --selftest dna_interface_mapping
python -m modules.dna_interface_mapping.module --genomes ecoli_k12,subtilis
python -m modules.dna_interface_mapping.module --max-pdbs 300 --json
```

Para un genoma nuevo:

```bash
python -m modules.dna_interface_mapping.module \
  --genomes mtb_h37rv --alignment auto --out-root out
```

Opciones: `--data-root`, `--out-root`, `--genomes`, `--min-identity`,
`--min-coverage`, `--alignment {auto,diamond,kmer}`, `--kmer`, `--workers`,
`--max-pdbs`, `--pdb-dir`, `--contacts-tsv`, `--selftest`, `--json`.

## 10. Pruebas

```bash
python -m pytest tests/test_dna_interface_mapping.py -q
```

Once pruebas sintéticas, sin red ni DIAMOND:

1. contrato de columnas y `claim_level`;
2. compuerta TF (yes, familia no genérica, no-TF, sin fila);
3. parseo PDB (solo cadena proteica, organismo, secuencia);
4. k-mer exacto y hit bajo;
5. agregado de firma/k-mers;
6. péptido PDB exacto → TF;
7. hit bajo no publicado;
8. gen no-TF no publicado;
9. sin tabla TF → `not_checked` y `tf` vacío;
10. sin PDB → TSV con cabecera y `no_data`;
11. `status_fn` y `selftest_fn`.

## 11. Benchmark: `partial` / `no_gold`

**Nivel:** `partial`. **Gold:** no.

- No hay gold de interfaces proteína–ADN ni de asignación PDB→TF.
- No se calcula F1, accuracy, AUROC ni precisión supervisada.
- La corrida documenta cobertura y conteos, no acierto funcional.
- Los PDB son heterogéneos: distintos organismos, métodos, resoluciones y
  construcciones.
- Una evaluación futura necesitaría:
  1. pares PDB–gen/TF curados;
  2. separación por estructura/homología para evitar fuga;
  3. una tarea concreta (p. ej. recuperar el TF correcto de una cadena);
  4. una métrica y un conjunto negativo.

Hoy nada de eso está: por eso `partial` y `no_gold`.

## 12. Herramientas

- Python 3.10+; biblioteca estándar.
- DIAMOND 2.1.11 (`/usr/local/bin/diamond`) para `blastp`; opcional.
- Fallback k-mer exacto en Python puro.
- Parser PDB propio de columnas fijas; sin Biopython.
- `concurrent.futures.ProcessPoolExecutor` para parsear 3.404 PDB.
- `pytest` para las pruebas sintéticas.
- Sin red, sin GPU, sin servicios externos.

Tiempo observado: **46,1 s** en la máquina de la corrida (8 procesos de
parseo, dos alineamientos DIAMOND y una pasada de 1.313.403 contactos).
Variará con CPU y disco; no se recortó el conjunto.

## 13. Límites

- `pdb_organism` es metadato depositado; no verifica que el PDB sea de esa
  cepa ni que el gen mapeado sea el original.
- Un hit del 80–100 % puede ser un homólogo, no la proteína del PDB.
- La cobertura se mide sobre la cadena PDB, no sobre la proteína completa.
- El fallback k-mer no modela indels.
- La firma de interfaz es una composición de residuos en contacto; no es
  especificidad ni motivo.
- Un mismo TF puede aparecer muchas veces por múltiples PDB/cadenas.
- Un PDB puede aportar cadenas de un complejo; no se resuelve el ensamblado
  biológico ni la estequiometría.
- `kmers` puede quedar vacío si todos los contactos son de borde.
- `status=not_checked` no es un negativo.
- 10 PDB del directorio no tienen contactos y no generan filas.
- No hay corrección de mutaciones, numeración ni residuos ausentes.

## 14. Créditos

Los créditos del proyecto, las fuentes y las licencias están en
[`CREDITOS.md`](../CREDITOS.md). Este documento y el módulo **no** modifican
`CREDITOS.md` ni añaden datos.

- RCSB PDB: estructuras y metadatos.
- `dna_interface_dictionary` del proyecto: parser PDB, contactos, firmas y
  k-mers.
- DIAMOND: alineamiento proteína–proteína.
- Recuperación de complejos:
  [`DNA_INTERFACE_DATA_RECOVERY.md`](DNA_INTERFACE_DATA_RECOVERY.md).
- Diccionario estructural:
  [`DNA_INTERFACE_DICTIONARY.md`](DNA_INTERFACE_DICTIONARY.md).

## 15. Restricciones respetadas

- No se modificaron otros módulos, `webapp`, docs existentes, créditos ni
  datos.
- Solo se crearon:
  - `modules/dna_interface_mapping/{module.py,__init__.py,README.md}`;
  - `tests/test_dna_interface_mapping.py`;
  - `docs/DNA_INTERFACE_MAPPING.md`.
- Las salidas se escriben en `out/dna_interface_mapping/`.
- No hay commit.
