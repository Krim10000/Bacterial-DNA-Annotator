# Procedencia, fuentes y validación

> **Última modificación:** 2026-11-27
> **Qué es:** la propuesta operativa para que cada anotación diga **de dónde
> sale** (herramienta, base curada o publicación), se pueda recuperar y se
> pueda validar sin mezclar evidencia curada con predicción automática.
> **Registro:** [`provenance/sources.tsv`](sources.tsv).

## 1. ¿Mega-módulos o módulos pequeños?

**Módulos pequeños.** Un módulo debe responder una pregunta y tener una
entrada/salida verificable. Un mega-módulo mezcla licencias, tiempos, datos y
responsabilidades; además impide saber qué parte falló.

La composición no se hace con un mega-módulo, sino con cuatro piezas compartidas:

1. **Contrato de evidencia** (mismas columnas en todas las capas).
2. **Registro de fuentes** (`sources.tsv`) con IDs estables.
3. **Orquestador** que encadena módulos y pasa rutas/resultados.
4. **Capa de validación** que compara fuentes sin fusionarlas en un score opaco.

La GUI puede agrupar módulos por tema (estructura, regulación, metabolismo),
pero el módulo sigue siendo pequeño. `structure` es un resumen; `pockets`,
`pocket_metals` y `pocket_allostery` son operaciones separadas.

## 2. Curado vs automático

No se mezclan en la misma columna. Cada fila declara:

| `source_type` | Qué es | Ejemplos |
|---|---|---|
| `curated_db` | curado por expertos, con literatura | RegulonDB, DBTBS, M-CSA, MetalPDB, ComplexPortal, DoriC |
| `curated_derived` | derivado de curado, no independiente | BSGatlas |
| `public_db` | dato público sin curación experta | UniProt, PDB, AFDB, Rfam, Pfam, GO |
| `automatic_tool` | predicción de software | P2Rank, fpocket, BioMetAll, LMetalSite, Foldseek, EnzyMM, PASSer |
| `publication` | tabla o regla de un paper | Akashi & Gojobori 2002 (coste ~P) |
| `inference` | transferencia/propagación | GO MF→BP, homología, regla de operón |
| `user` | curaduría del usuario | operón propuesto, corrección manual |

La validación es una **capa aparte**: compara `curated_db` contra
`automatic_tool` y reporta acuerdo, cobertura y desacuerdo. No se promedia
“curado + predicho” como si fueran independientes. Si se usa un score, debe
llevar `validation_status` y `sources`.

## 3. Contrato mínimo por fila

Toda tabla de evidencia (anotación, bolsillo, brecha, sigma, etc.) debería
tener:

```text
evidence_id       identificador estable de la fila
genome            GCF o alias
gene_id           si aplica
protein_id        si aplica
source_id         SRC:... del registro
source_type       curated_db | automatic_tool | publication | ...
source_version    versión/fecha de la fuente
method            herramienta o regla concreta
evidence_code     experimental | curated | inferred | predicted | text
term_id           GO / EC / RHEA / pocket / ...
term_name
confidence
validation_status  validated | consensus | anomalous | unresolved | not_validated
with_from         fuente con la que se comparó, si aplica
run_id            manifiesto de ejecución
notes
```

Reglas:

- `source_id` es obligatorio y resoluble en `sources.tsv`.
- `source` en texto libre se conserva por compatibilidad, pero no sustituye al
  ID.
- Un `confidence` alto no convierte una predicción en curada.
- `not_validated` es un estado válido; no se rellena con “alta”.

## 4. Recuperabilidad

Cada `source_id` resuelve a:

```text
nombre, tipo, URL, DOI/PMID, licencia, versión, fecha de descarga, módulo, notas
```

Así una fila de `pocket_metals` con `source_id=SRC:metalpdb` se puede rastrear
a MetalPDB, su paper y su licencia, aunque la tabla viva en otro directorio.
El `run_id` apunta a un manifiesto con:

```text
herramienta, versión, parámetros, hash de entrada, hash de salida, fecha
```

No hace falta repetir la URL en cada fila; basta el ID y el manifiesto.

## 5. ¿Archivos sueltos o base de datos?

**Archivos canónicos + base de datos derivada.** No son excluyentes.

### Lo que ya duele

```text
~109.000 archivos en data/ + results/
~47 GB
~20.000 TSV, ~24.000 JSON, ~11.600 PDB
```

Buscar un gen o un bolsillo recorre directorios y globs; cada análisis repite
escaneos. Eso es el cuello de botella, no el cálculo.

### Recomendación

| Pieza | Rol |
|---|---|
| **TSV/JSON/Parquet** | fuente de verdad, versionable, exportable |
| **DuckDB** | catálogo analítico local; lee Parquet/TSV, joins rápidos, cero servidor |
| **SQLite** | una sola base portátil para la GUI si se necesita escritura concurrente simple |
| **Postgres/MySQL** | no para una app local; solo si se despliega un servicio multiusuario |

No se reemplazan los archivos: la base se **reconstruye** desde ellos y se
puede borrar. `data/` sigue siendo la evidencia; la base es caché indexada.
Prototipo operativo: [`tools/catalog/build_catalog.py`](../tools/catalog/build_catalog.py)
(5,6 MB, 1,7 s de construcción).

### Esquema mínimo

```sql
source(source_id, name, source_type, url, doi, license, version)
genome(genome_id, species, assembly, path)
gene(gene_id, genome_id, contig, start, end, strand, product)
protein(protein_id, gene_id, length, sequence_path)
structure(structure_id, protein_id, source, plddt, path)
pocket(pocket_id, structure_id, detector, rank, score, residues)
evidence(evidence_id, genome_id, gene_id, protein_id, pocket_id,
         source_id, method, term_id, evidence_code, confidence,
         validation_status, run_id)
validation(validation_id, evidence_id, reference_source_id, status, metric)
run(run_id, module, tool, version, params_json, input_hash, output_hash, date)
```

Índices: `evidence(genome_id)`, `evidence(protein_id)`,
`pocket(structure_id)`, `pocket(pocket_id)`, `evidence(source_id)`,
`validation(evidence_id)`.

### Migración

1. Congelar el contrato de columnas actual.
2. Escribir un `build_catalog.py` que lea TSV/JSON y genere
   `catalog.duckdb`/Parquet.
3. Medir consultas típicas (`gen`, `pocket`, `GO`, `brecha`) antes/después.
4. Hacer que la GUI consulte el catálogo, con fallback a archivos.
5. Versionar el manifiesto, no la base.

## 6. Ejemplo: coste de aminoácidos

El módulo [`protein_cost`](../modules/protein_cost/README.md) es un caso claro
de fuentes separadas:

- **publicación**: tabla 4 de Akashi & Gojobori 2002 (`SRC:akashi-gojobori-2002`);
- **public_db**: proteomas de NCBI (`SRC:ncbi`);
- **automatic_tool**: pyrodigal para los CDS (`SRC:pyrodigal`);
- **heurística**: etiqueta conocida/desconocida, declarada como tal.

No hay una “anotación de coste”: hay un descriptor calculado con una tabla
publicada. Por eso el módulo lo dice y no lo presenta como función.

## 7. Validación

La validación no es un mega-módulo; es una capa que responde:

```text
¿cuántas predicciones coinciden con el gold?
¿en qué subconjunto?
¿con qué cobertura?
¿qué fuentes son independientes?
```

Salidas mínimas:

```text
validation_status, reference_source_id, metric, n, coverage, notes
```

Reglas:

- RegulonDB y EcoCyc no son independientes.
- BSGatlas es derivado de DBTBS/RegulonDB; no es gold independiente.
- Un `no_data` no es un negativo.
- Un `metal_weak` no es un metal curado.
- Un `pocket` no es un sitio activo.

## 8. Ruta de adopción

1. Congelar `sources.tsv` y validar que todo `source_id` existe.
2. Añadir `source_id`/`validation_status` a las tablas nuevas.
3. Migrar las tablas viejas por prioridad: `pocket_metals`,
   `pocket_allostery`, `sigma`, `evidence`.
4. Construir el catálogo DuckDB y medir.
5. Conectar la GUI al catálogo con fallback a archivos.
6. Ampliar `tools/provenance/check_sources.py` para que falle si una fila de
   evidencia no resuelve su `source_id` (hoy valida el registro).

## 9. Respuesta corta

- **¿Mega-módulos?** No. Módulos pequeños + contrato + registro + orquestador.
- **¿Curado vs automático?** Separados por `source_type` y por tabla; la
  validación los compara, no los funde.
- **¿Fuente explícita?** Sí: `source_id` obligatorio y registro recuperable.
- **¿Base de datos?** Sí para consultas: DuckDB/SQLite derivada; archivos
  canónicos.
- **¿Coste de proteínas?** Sí: [`protein_cost`](../modules/protein_cost/README.md),
  orden 25.
