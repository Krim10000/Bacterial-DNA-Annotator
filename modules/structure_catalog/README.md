# Catálogo de estructuras (`structure_catalog`)

> **Última modificación:** 2026-11-29
> **Tipo:** módulo GUI · **Orden:** 38 · **Categoría:** estructura
> **Alcance:** `scope=catalog`, `modes=(catalog,)`
> **Fuente de verdad del comportamiento:** [`module.py`](module.py).

## Qué hace

Es la primera mitad del flujo **cache-first**: antes de descargar nada,
responde qué estructuras ya existen en el proyecto. Recorre las cachés locales,
lee los PDB y las tablas de mapeo, y escribe un catálogo normalizado.

**No descarga, no pliega, no ejecuta bolsillos y no modifica los PDB.** Solo
lee archivos existentes y escribe sus propios artefactos bajo `out/`.

```text
data/structures/afdb/<genoma>/*.pdb  ─┐
data/sigma/structures/*/*.pdb        ─┼─> out/structure_catalog/structures.tsv
data/structures/*.pdb                ─┤    out/structure_catalog/summary.json
data/structures/*_tf_candidate_*.tsv ─┘
```

## Rutas que escanea

| Fuente (`source`) | Ruta | Genoma |
|---|---|---|
| `afdb` | `data/structures/afdb/<genoma>/<acc>.pdb` | carpeta del genoma |
| `structures` | `data/structures/<acc>.pdb` | tabla o `unassigned` |
| `pdb_contacts` | `data/structures/pdb_contacts/<pdb>.pdb` | `unassigned` |
| `sigma_afdb` | `data/sigma/structures/sigma_afdb/<acc>.pdb` | tabla o `unassigned` |
| `sigma_pdb` | `data/sigma/structures/pdb/<acc>.pdb` | tabla o `unassigned` |
| `afdb25k` | `data/metabolism/targets/afdb25k/<acc>.pdb` | tabla o `unassigned` |
| `afdb_legacy` | `data/metabolism/targets/structures/afdb/<acc>.pdb` | tabla o `unassigned` |
| `tmp_p2r` | `data/tmp_p2r/visualizations/data/<acc>.pdb` | tabla o `unassigned` |
| `catalog_tsv` | `data/structures/*_tf_candidate_structures.tsv` | columna `genome` |

Las cachés planas no traen genoma. El módulo lo infiere desde
`data/regulation/<genoma>/genes.tsv`, `tf_candidates.tsv` y las tablas de
mapeo; si no hay evidencia, escribe `unassigned` en vez de inventarlo. El
mismo criterio se aplica a `protein_id`: si la tabla no lo aporta, se usa la
accesión.

### Detección de K-12

`data/structures/afdb/ecoli_k12` se reconoce como genoma `ecoli_k12`. El
resumen incluye un bloque `k12` con `detected`, `dir`, `dir_exists`, `rows` y
`accessions`. También se detecta cualquier otro genoma cuyo nombre contenga
`k12`.

## Campos del TSV

| Campo | Significado |
|---|---|
| `genome` | genoma resuelto o `unassigned` |
| `protein_id` | identificador de proteína de la tabla; si falta, la accesión |
| `accession` | accesión UniProt/PDB tomada del nombre del archivo |
| `source` | caché de origen (ver tabla anterior) |
| `path` | ruta relativa a la raíz del proyecto cuando es posible |
| `format` | `pdb`, `pdb.gz`, `mmcif`, `mmcif.gz` |
| `has_pdb` | `true` si hay PDB con al menos un átomo |
| `plddt` | media de B-factor de CA del primer modelo, normalizada 0–1 |
| `residues` | residuos únicos del primer modelo |
| `status` | `ok`, `partial`, `empty`, `missing`, `error` o `not_found` |
| `fingerprint` | SHA-256 del archivo tal como está en disco |

`has_pdb` no significa “estructura experimental”: significa que el archivo
tiene formato PDB y coordenadas. Un PDB de AlphaFold es un modelo
computacional, no una estructura resuelta.

## Reglas

1. **Una fila por archivo encontrado.** La misma accesión puede aparecer en
   AFDB y en una caché secundaria; son filas distintas y así se ve el
   solapamiento.
2. **Las rutas declaradas que ya no existen se conservan** como filas
   `catalog_tsv` con `has_pdb=false` y `status=missing/error/not_found`. No se
   borra la evidencia de que el proyecto esperaba ese archivo.
3. **No se mueve ni se copia nada.** El catálogo apunta a la ruta original.
4. **La escritura es determinista:** las filas se ordenan por
   `(genome, accession, source, path, protein_id)`. Dos corridas con los mismos
   archivos producen el mismo TSV.
5. **`dry_run` calcula todo pero no escribe** TSV ni JSON.

## Salidas

```text
out/structure_catalog/structures.tsv
out/structure_catalog/summary.json
```

`summary.json` incluye `rows`, `with_pdb`, `without_pdb`, `mean_plddt`,
`by_genome`, `by_source`, `by_status`, `by_format`, `unassigned_rows`,
`k12`, `limits` y las rutas de salida. Se escribe con
`ensure_ascii=False` e indentación de dos espacios.

## API

| Función | Uso |
|---|---|
| `scan_catalog(data_root, ...)` | devuelve las filas sin escribir |
| `build_catalog(data_root, out_root, ...)` | escanea, resume y escribe (salvo `dry_run`) |
| `write_catalog(rows, out_dir)` | escribe TSV y devuelve `(tsv, summary_json)` |
| `read_catalog(path)` | lee un `structures.tsv`; `[]` si no existe |
| `find_cached_accession(acc, data_root, catalog_path=...)` | reutiliza una estructura local |
| `pdb_stats(path)` / `pdb_stats_text(text)` | pLDDT, residuos y átomos |
| `safe_genome(value)` | evita rutas fuera de `data_root` |

## Opciones

| Opción | Default | Qué controla |
|---|---|---|
| `include_extra` | `true` | escanea sigma, afdb25k, PDBs sueltos y `tmp_p2r` |
| `include_missing` | `true` | añade rutas declaradas en tablas que ya no existen |
| `hash_files` | `true` | calcula el SHA-256; desactívalo en cachés enormes |
| `dry_run` | `false` | calcula pero no escribe |

## Cómo se ejecuta

```bash
python -m modules --selftest structure_catalog
python -m modules.structure_catalog.module \
  --data-root data --out-root out --json
```

Desde la GUI: pestaña de estructura, botón **Escanear catálogo**.

## Herramientas y bases de datos

| Recurso | Uso | Crédito |
|---|---|---|
| **Python estándar** (`csv`, `hashlib`, `json`, `pathlib`) | escaneo y TSV | PSF |
| **AlphaFold DB / AFDB** | origen de los PDB cacheados | DeepMind/EMBL-EBI; ver [`CREDITOS.md`](../../CREDITOS.md) |
| **PDB** | PDBs experimentales (`pdb_contacts`) | RCSB/wwPDB |
| **UniProt** | accesiones y mapeo proteína→estructura | UniProt Consortium |
| **Tablas del proyecto** | `genes.tsv`, `tf_candidates.tsv`, `*_tf_candidate_structures.tsv` | generadas por el pipeline |

No se redistribuyen estructuras crudas ni bases con licencia restrictiva. Ver
[`THIRD_PARTY_LICENSES.md`](../../THIRD_PARTY_LICENSES.md) y
[`DATA_NOTICE.md`](../../DATA_NOTICE.md).

## Benchmark

**Estado:** `partial` para cobertura de caché; **`no_gold`** para validación
estructural. No existe un gold bacteriano de “estructura correcta” por
accesión. Se reportan conteos, cobertura y solapamiento de fuentes; **no se
reporta F1 universal**.

## Límites

- No descarga ni completa huecos: para eso está
  [`structure_fetch`](../structure_fetch/README.md).
- `plddt` es una media de B-factor de CA del primer modelo, no el pLDDT
  oficial por residuo.
- `residues` cuenta residuos del PDB, no la longitud UniProt.
- El `fingerprint` es el hash del archivo comprimido si el PDB está en `.gz`;
  no se descomprime.
- No valida geometría, ensamblados biológicos, ni la identidad de la secuencia.
- Las cachés planas sin genoma resoluble quedan como `unassigned`.
- El catálogo no reemplaza al catálogo histórico
  `data/metabolism/targets/structure_catalog.tsv`; es una vista cache-first
  separada.

## Cómo se prueba

```bash
python -m pytest tests/test_structure_catalog.py -q
python -m modules --selftest structure_catalog
```

Las pruebas usan `tmp_path`, PDB sintéticos y un `urlopen` que falla si algo
intenta conectarse. No leen `data/` real.

## Créditos

Ver [`CREDITOS.md`](../../CREDITOS.md). Este módulo no crea créditos nuevos:
hereda la procedencia de AlphaFold DB, PDB y UniProt ya documentada en
[`CREDITOS.md`](../../CREDITOS.md).

---

_Última modificación: 2026-11-29._

<!-- auto:contract:start -->

## Contrato del módulo (generado)

> Generado por `tools/modules/docgen.py` a partir de `module.py`, `modules/artifacts.py`, `provenance/sources.tsv` y `benchmarks/registry.tsv`.
> No editar a mano: edita el contrato y ejecuta `python3 tools/modules/docgen.py --write`.

| Campo | Valor |
|---|---|
| `id` | `structure_catalog` |
| `name` | Catálogo de estructuras |
| `version` | `1.0.0` |
| `scope` | `catalog` — solo catálogo precalculado; no usa especie activa. |
| `modes` | `catalog` (Catálogo) |
| `input_kind` | `None` — sin entrada de archivo: lee catálogo/proyecto o recibe `None`. |
| `deliverable` | `structure_catalog` |
| `experimental` | no |
| `gpu` | no |

### Entradas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `pdb_panel` | `data/metabolism/targets/afdb_catalog.tsv` | Catálogo de estructuras AFDB/PDB para selección. |

### Salidas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `structure_catalog` | `out/structure_catalog/structures.tsv` | salida lógica bajo `out_root` (sin `ArtifactSpec`). |

- **Principal** (`deliverable`): `structure_catalog`.
- **Carpeta de ejecución**: `out/structure_catalog/<genoma>/` (o `out/structure_catalog/` si la salida no es por genoma).
- **Manifiesto**: cada ejecución deja `run_manifest.json` con el contrato, las opciones, las entradas, las salidas, las métricas y los créditos (ver `modules/store.py`).

### Créditos

- **AlphaFold DB** (`SRC:afdb`) — catálogo de estructuras (decorador `@credit`) · [https://alphafold.ebi.ac.uk/](https://alphafold.ebi.ac.uk/)
- **PDB / wwPDB** (`SRC:pdb`) — catálogo de estructuras (decorador `@credit`) · [https://www.wwpdb.org/](https://www.wwpdb.org/)
- **UniProt / Swiss-Prot** (`SRC:uniprot`) — catálogo de estructuras (decorador `@credit`) · [https://www.uniprot.org/](https://www.uniprot.org/)

### Benchmark

| Estado | Dataset | Métrica | Valor | Fuente |
|---|---|---|---|---|
| partial | estructuras locales | catálogo/cache | 7 K-12 + 562 AFDB + PDBs; no gold | `docs/STRUCTURE_CATALOG_FETCH.md` |

### GUI

- Autodescubierto en la página **Módulos** (`modules/registry.py`); no hay registro central que editar.
- **4 opciones**: `include_extra`, `include_missing`, `hash_files`, `dry_run`.
- Botón de ejecución: «Escanear catálogo»; `input_kind=None`.

### Enlaces

- [`module.py`](module.py) — contrato y ejecución.
- [`docs/MODULE_CONTRACT.md`](../../docs/MODULE_CONTRACT.md) — plantilla y ciclo de vida de un módulo.
- [`docs/MODULE_REGISTRY.md`](../../docs/MODULE_REGISTRY.md) — registro generado (contrato + DAG).
- [`docs/CREDITS_MODULES.md`](../../docs/CREDITS_MODULES.md) — créditos por módulo y cobertura.
- [`provenance/sources.tsv`](../../provenance/sources.tsv) — registro de fuentes.

<!-- auto:contract:end -->
