# `dna_interface_mapping`: mapeo interfaz PDB → gen/TF

> **Última modificación:** 2026-11-30
> **Tipo:** módulo GUI/CLI · **Orden:** 60 · **Categoría:** regulación
> **Estado:** experimental (v0.1.0) · CPU, sin red, sin descargas
> **Fuente de verdad:** [`module.py`](module.py) y
> [`docs/DNA_INTERFACE_MAPPING.md`](../../docs/DNA_INTERFACE_MAPPING.md).

Este módulo une el **diccionario estructural proteína–ADN** con el **genoma**.
Toma cadenas proteicas de PDB que tienen contactos de ADN, las alinea contra
`proteins.faa` y publica únicamente las que caen en un gen respaldado como
factor de transcripción por `tf_candidates.tsv`.

La salida no es una predicción de unión: es un **mapeo estructural auditable**
entre una cadena observada en un PDB y un gen/TF del genoma. Cada fila lleva
`claim_level=structural_match` y no cierra ningún lazo regulador.

## Qué hace

1. Descubre PDB locales en
   `data/structures/pdb_contacts_expanded/*.pdb` (3.404 archivos en la corrida
   real; 3.394 IDs con contactos y 10 archivos sin filas de contacto).
2. Extrae de cada PDB las cadenas proteicas del **primer modelo**: residuos
   `ATOM`, código de tres letras → una letra, sin `HETATM` ni cadena de ADN.
3. Lee el organismo depositado (`SOURCE ORGANISM_SCIENTIFIC`) para
   `pdb_organism`.
4. Alinea cada cadena contra `data/regulation/<genoma>/proteins.faa` con
   **DIAMOND** (`/usr/local/bin/diamond`). Si DIAMOND no está disponible o
   falla, usa un **índice k-mer exacto** con extensión sin gaps.
5. Conserva el mejor hit que cumpla **identidad ≥ 80 %** y **cobertura ≥ 0.6**
   (ambos configurables). La cobertura es la fracción de la cadena PDB
   consultada que entra en el alineamiento.
6. Cruza el `protein_id` del hit con `genes.tsv` y `tf_candidates.tsv`.
7. **Solo publica como TF** si la fila del gen tiene `tf_candidate=yes` o una
   `tf_family` no genérica (`sigma`, `response_regulator`, etc.). Si el gen es
   un no-TF declarado, la cadena se descarta. Si no hay fila TF, la cadena
   queda `status=not_checked` y `tf` vacío: no se fuerza una etiqueta.
8. Une con `out/dna_interface_dictionary_expanded/contacts.tsv` por
   `(pdb_id, protein_chain)` para recuperar `interface_signature`, k-mers
   válidos y `n_contacts`.
9. Escribe `tf_interface_map.tsv` y `summary.json` por genoma.

## Qué NO hace

- **No** demuestra que el TF una ese ADN *in vivo*.
- **No** mide afinidad, especificidad, energía ni función.
- **No** cierra lazos reguladores ni asigna genes diana.
- **No** recalcula contactos ni distancias: confía en el diccionario de
  entrada.
- **No** infiere estructura, no pliega proteínas y no usa AlphaFold.
- **No** hace alineamiento múltiple, filogenia ni ortología.
- **No** descarga datos ni usa red.
- **No** modifica otros módulos, `webapp`, docs existentes, créditos ni datos.
- **No** crea ni actualiza `CREDITOS.md`; solo enlaza los créditos existentes.

## Entradas

| Entrada | Ruta | Obligatoria | Uso |
|---|---|---|---|
| PDB con contactos | `data/structures/pdb_contacts_expanded/*.pdb` | sí | cadenas proteicas, organismo |
| Contactos | `out/dna_interface_dictionary_expanded/contacts.tsv` | sí | firma, k-mers, `n_contacts` |
| Diccionario agregado | `out/dna_interface_dictionary_expanded/interface_kmer_dictionary.tsv` | no | auditoría de k-mers |
| Proteoma | `data/regulation/<genoma>/proteins.faa` | sí | alineamiento |
| Genes | `data/regulation/<genoma>/genes.tsv` | sí | símbolo de gen |
| Candidatos TF | `data/tf_candidates/<genoma>/tf_candidates.tsv` | no | compuerta TF |

Genomas iniciales: `ecoli_k12` y `subtilis`. Cualquier otro genoma con
`regulation/<genoma>/proteins.faa` se acepta por la opción `genomes` / CLI
`--genomes`.

## Método

### 1. Extracción de cadenas

- Solo `ATOM` del primer `MODEL`; se corta en `ENDMDL` o en el segundo `MODEL`.
- Una letra por residuo `(chain, resseq, icode)`; las *alternate locations* no
  duplican residuos.
- Se excluyen `DA/DC/DG/DT` y demás residuos no proteicos. `MSE`, `SEC`, `PYL`
  solo entran si están como `ATOM`, no desde `HETATM`.
- Cadenas de menos de `min_chain_length` (10 aa por defecto) se omiten para
  evitar hits triviales.
- El ID del PDB sale de `HEADER` (columnas 63–66); si falta, del nombre del
  archivo. Ambos alias se prueban al unir contactos.

### 2. DIAMOND y fallback k-mer

`alignment=auto` (por defecto):

```text
diamond makedb --in proteins.faa --db <tmp>/proteome
diamond blastp --query <tmp>/chains.faa --db <tmp>/proteome \
  --outfmt 6 qseqid sseqid pident length ... qlen slen \
  --max-target-seqs 5 --evalue 100 --masking 0 --threads N
```

- Se conserva el mejor hit por identidad y cobertura; el empate se resuelve
  por bitscore.
- `--masking 0` evita que péptidos de baja complejidad desaparezcan.
- Si DIAMOND no existe, devuelve error o no produce salida, se usa el fallback.

Fallback `kmer_exact`:

- índice de k-mers (k=5 por defecto) sobre el proteoma;
- para cada proteína se elige la diagonal con más semillas exactas;
- sobre esa diagonal se calcula identidad y cobertura del tramo solapado;
- no modela indels ni hace alineamiento global: es una aproximación explícita,
  no un sustituto de DIAMOND.

### 3. Umbrales y mejor hit

- `min_identity=80.0` (%).
- `min_coverage=0.6` (fracción de la cadena PDB).
- Umbrales inclusivos (`>=`).
- Solo se evalúa el mejor hit; si no pasa, la cadena no se publica.
- `identity` y `coverage` de la salida son las del alineamiento, no un score
  funcional.

### 4. Compuerta TF

| Situación en `tf_candidates.tsv` | `tf` | `status` | ¿Se publica? |
|---|---|---|---|
| `tf_candidate=yes` | gen | `candidate` | sí |
| `tf_family` no genérica | gen | `candidate` | sí |
| `tf_candidate=no` + familia genérica/`other` | — | — | **no** |
| sin fila para el gen | vacío | `not_checked` | sí, sin llamarlo TF |

Familias genéricas: vacía, `other`, `unknown`, `none`, `generic`, `NA`,
`unclassified`, `tf_like`, entre otras. Cualquier otra familia se considera
evidencia de TF; no se exige `hmm_dbd` en este módulo porque la tabla ya
resume la evidencia.

### 5. Unión con contactos

`contacts.tsv` se lee una sola vez para todos los genomas y solo se agregan las
claves `(pdb_id, protein_chain)` que tienen un hit válido:

- `interface_signature`: la firma más frecuente de la cadena;
- `kmers`: unión de k-mers con `kmer_valid=true`, ordenados y separados por
  `;`;
- `n_contacts`: número de filas de contacto de esa cadena.

Si la cadena no aparece en `contacts.tsv`, no se publica.

## Salidas

```text
out/dna_interface_mapping/
├── summary.json                         resumen raíz de la corrida
├── ecoli_k12/
│   ├── tf_interface_map.tsv
│   └── summary.json
└── subtilis/
    ├── tf_interface_map.tsv
    └── summary.json
```

Columnas exactas de `tf_interface_map.tsv`:

| Columna | Tipo | Descripción |
|---|---|---|
| `genome` | str | genoma consultado |
| `tf` | str | símbolo del gen si `status=candidate`; vacío si `not_checked` |
| `protein_id` | str | ID de la proteína del mejor hit |
| `gene` | str | `gene_name` (o `locus_tag`/`protein_id` como respaldo) |
| `pdb_id` | str | ID que usa `contacts.tsv` |
| `chain` | str | cadena proteica del PDB (sensible a mayúsculas) |
| `identity` | float | identidad del alineamiento, 0–100 |
| `coverage` | float | fracción de la cadena PDB alineada, 0–1 |
| `pdb_organism` | str | `SOURCE ORGANISM_SCIENTIFIC` del PDB |
| `interface_signature` | str | composición de residuos en contacto |
| `kmers` | str | k-mers válidos separados por `;` |
| `n_contacts` | int | contactos atómicos de esa cadena |
| `claim_level` | str | siempre `structural_match` |
| `status` | str | `candidate` o `not_checked` |

`summary.json` incluye parámetros, método usado, conteos por etapa,
disponibilidad de entradas, benchmark `partial/no_gold`, límites, warnings y
errores.

### Corrida real 2026-11-30

| Métrica | `ecoli_k12` | `subtilis` |
|---|---:|---:|
| PDB escaneados | 3.404 | 3.404 |
| Cadenas ≥10 aa | 12.456 | 12.456 |
| Cadenas que pasan umbral | 3.140 | 291 |
| TF candidatos (compuerta) | 535 | 123 |
| Excluidos por no-TF | 2.605 | 168 |
| Sin contactos | 36 | 5 |
| **Filas publicadas** | **499** | **118** |
| TFs distintos | 43 | 22 |
| PDB distintos | 253 | 48 |

Las 617 filas son coincidencias estructurales y de secuencia, **no** 617
interacciones TF–ADN demostradas. DIAMOND 2.1.11 se usó en toda la corrida y
no fue necesario el fallback k-mer; el conjunto completo tardó **46,1 s** en la
máquina de la corrida. Detalle en
[`docs/DNA_INTERFACE_MAPPING.md`](../../docs/DNA_INTERFACE_MAPPING.md).

## API

```python
from modules.base import RunContext
from modules.dna_interface_mapping import (
    FIELDS, CLAIM_LEVEL, classify_tf, parse_pdb_protein_chains,
    align_sequence_kmer, run_fn, status_fn, selftest_fn,
)

chains, error = parse_pdb_protein_chains("TST1.pdb")
hit = align_sequence_kmer("MKRISTTITTTI", proteome, k=5)
assert classify_tf({"tf_candidate": "no", "tf_family": "other"})[0] is False

ctx = RunContext(
    data_root=Path("data"),
    out_root=Path("out"),
    config={"genomes": "ecoli_k12,subtilis", "alignment": "auto"},
)
result = run_fn(ctx, None)
```

Funciones principales: `parse_pdb_protein_chains`, `parse_pdb_files`,
`load_proteome`, `load_genes`, `load_tf_candidates`, `classify_tf`,
`build_kmer_index`, `align_sequence_kmer`, `align_diamond`, `align_chains`,
`passes_thresholds`, `aggregate_contacts`, `resolve_gene`, `run_fn`,
`status_fn`, `selftest_fn`.

## CLI

```bash
python -m modules --selftest dna_interface_mapping
python -m modules.dna_interface_mapping.module --genomes ecoli_k12,subtilis
python -m modules.dna_interface_mapping.module --max-pdbs 300 --json
```

Opciones: `--data-root`, `--out-root`, `--genomes`, `--min-identity`,
`--min-coverage`, `--alignment {auto,diamond,kmer}`, `--kmer`, `--workers`,
`--max-pdbs`, `--pdb-dir`, `--contacts-tsv`, `--selftest`, `--json`.

## Pruebas

```bash
python -m pytest tests/test_dna_interface_mapping.py -q
```

Once pruebas sintéticas: contrato de columnas, compuerta TF, parseo PDB,
k-mer exacto, agregado de contactos, mapeo exacto a TF, hit bajo no publicado,
gen no-TF no publicado, sin tabla TF (`not_checked`) y sin PDB (`no_data`).

## Benchmark

**`partial` / `no_gold`.**

- No hay gold de interfaces proteína–ADN ni de asignación PDB→TF.
- No se calcula F1, accuracy, AUROC ni ninguna métrica supervisada.
- El benchmark documenta cobertura y conteos, no acierto funcional.
- Una evaluación futura necesitaría un conjunto curado de pares
  PDB–gen/TF, separación por estructura/homología y una tarea concreta.

## Herramientas y bases de datos

- Python 3.10+; biblioteca estándar (`csv`, `json`, `re`, `subprocess`,
  `tempfile`, `concurrent.futures`, `dataclasses`, `pathlib`).
- DIAMOND 2.1+ (`/usr/local/bin/diamond`) para alineamiento; opcional.
- Fallback k-mer exacto en Python puro.
- Parser PDB propio de columnas fijas; no requiere Biopython.
- `pytest` para las pruebas sintéticas.
- Sin red, sin GPU, sin servicios externos.

## Límites

- `pdb_organism` es metadato depositado, no una verificación del genoma.
- Un hit de secuencia no prueba que el PDB sea de esa cepa ni que el TF una
  ese ADN.
- El fallback k-mer es una aproximación sin gaps.
- El mejor hit puede ser un homólogo, no la proteína original del PDB.
- `interface_signature` y `kmers` describen contactos geométricos del
  diccionario, no especificidad.
- Cadenas sin contactos o sin hit sobre umbral no se publican.
- `kmers` puede quedar vacío si todos los contactos son de borde y ningún
  k-mer es válido; `n_contacts` sigue siendo > 0.
- No se corrigen numeraciones, mutaciones, ni residuos ausentes del PDB.
- `status=not_checked` no significa que el gen no sea TF: significa que la
  tabla no permite decidirlo.

## Créditos

Los créditos del proyecto, las fuentes de datos y las licencias están en
[`CREDITOS.md`](../../CREDITOS.md). Este módulo **no** modifica
`CREDITOS.md` ni añade datos: solo lee PDB, proteomas y tablas ya presentes.
RCSB PDB conserva los créditos de las estructuras; DIAMOND conserva su
licencia. Ver también
[`docs/DNA_INTERFACE_DATA_RECOVERY.md`](../../docs/DNA_INTERFACE_DATA_RECOVERY.md)
y [`docs/DNA_INTERFACE_DICTIONARY.md`](../../docs/DNA_INTERFACE_DICTIONARY.md).

## Restricciones respetadas

- No se modificaron otros módulos, `webapp`, docs existentes, créditos ni
  datos.
- Solo se crearon:
  - `modules/dna_interface_mapping/{module.py,__init__.py,README.md}`;
  - `tests/test_dna_interface_mapping.py`;
  - `docs/DNA_INTERFACE_MAPPING.md`.
- Las salidas se escriben en `out/dna_interface_mapping/`.
- No hay commit.

<!-- auto:contract:start -->

## Contrato del módulo (generado)

> Generado por `tools/modules/docgen.py` a partir de `module.py`, `modules/artifacts.py`, `provenance/sources.tsv` y `benchmarks/registry.tsv`.
> No editar a mano: edita el contrato y ejecuta `python3 tools/modules/docgen.py --write`.

| Campo | Valor |
|---|---|
| `id` | `dna_interface_mapping` |
| `name` | Mapeo interfaz PDB → gen/TF |
| `version` | `0.1.0` |
| `scope` | `catalog_species` — especie activa + catálogo del proyecto. |
| `modes` | `species` (Especie) |
| `input_kind` | `genome` — id del genoma activo (lo elige la GUI). |
| `deliverable` | `dna_interface_tf_map` |
| `experimental` | sí |
| `gpu` | no |

### Entradas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `structures` | `data/metabolism/targets/structures` | Directorio de estructuras seleccionadas/descargadas. |
| `dna_interface_contacts` | `out/<módulo>/<genoma>/ (id lógico)` | entrada lógica sin `ArtifactSpec` (deuda declarada). |
| `proteins` | `data/annotations_ab_initio/{genome}/proteins.faa` | Proteoma derivado de la anotación. |
| `genes` | `data/regulation/{genome}/genes.tsv` | Genes normalizados con coordenadas, hebra y producto. |
| `tf_candidates` | `data/tf_candidates/{genome}/tf_candidates.tsv` | Candidatos de factor de transcripción. |

### Salidas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `dna_interface_tf_map` | `out/<módulo>/<genoma>/ (id lógico)` | artefacto lógico sin `ArtifactSpec`; deuda declarada en `modules/artifacts.py`. |

- **Principal** (`deliverable`): `dna_interface_tf_map`.
- **Carpeta de ejecución**: `out/dna_interface_mapping/<genoma>/` (o `out/dna_interface_mapping/` si la salida no es por genoma).
- **Manifiesto**: cada ejecución deja `run_manifest.json` con el contrato, las opciones, las entradas, las salidas, las métricas y los créditos (ver `modules/store.py`).
- **Deuda de registro**: `dna_interface_tf_map` son ids lógicos fuera de `data_root`; ver `docs/MODULE_CONTRACT.md`.

### Créditos

- **PDB / wwPDB** (`SRC:pdb`) — estructuras PDB locales (decorador `@credit`) · [https://www.wwpdb.org/](https://www.wwpdb.org/)

### Benchmark

| Estado | Dataset | Métrica | Valor | Fuente |
|---|---|---|---|---|
| partial | PDB ampliado + proteoma | mapeo PDB→TF | K-12 499, Bsub 118 filas; no gold | `docs/DNA_INTERFACE_MAPPING.md` |

### GUI

- Autodescubierto en la página **Módulos** (`modules/registry.py`); no hay registro central que editar.
- **11 opciones**: `genomes`, `min_identity`, `min_coverage`, `alignment`, `kmer`, `min_chain_length`, `workers`, `max_pdbs`, `pdb_dir`, `contacts_tsv`, `diamond_bin`.
- Botón de ejecución: «Mapear interfaces PDB a TF del genoma»; `input_kind=genome`.

### Enlaces

- [`module.py`](module.py) — contrato y ejecución.
- [`docs/MODULE_CONTRACT.md`](../../docs/MODULE_CONTRACT.md) — plantilla y ciclo de vida de un módulo.
- [`docs/MODULE_REGISTRY.md`](../../docs/MODULE_REGISTRY.md) — registro generado (contrato + DAG).
- [`docs/CREDITS_MODULES.md`](../../docs/CREDITS_MODULES.md) — créditos por módulo y cobertura.
- [`provenance/sources.tsv`](../../provenance/sources.tsv) — registro de fuentes.

<!-- auto:contract:end -->
