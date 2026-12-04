# Catálogo y descarga cache-first de estructuras

> **Fecha:** 2026-11-29
> **Módulos:** [`modules/structure_catalog`](../modules/structure_catalog/README.md)
> y [`modules/structure_fetch`](../modules/structure_fetch/README.md)
> **Alcance:** `structure_catalog` es `scope=catalog`, `modes=(catalog,)`;
> `structure_fetch` es `scope=species`, `modes=(species,)`.
> **Salidas:** `out/structure_catalog/{structures.tsv,summary.json}` y
> `out/structure_fetch/<genoma>/fetch_summary.json`.

## 1. Qué agrega

Antes de este cambio, el proyecto tenía PDBs repartidos en varias cachés y
varias rutas de descarga con criterios distintos. La consecuencia práctica era
rehacer descargas que ya existían o, al contrario, creer que un PDB estaba
disponible cuando la tabla apuntaba a una ruta muerta.

Estos dos módulos separan el problema en dos pasos:

```text
structure_catalog  ->  ¿qué estructuras ya tengo y dónde están?
structure_fetch    ->  ¿qué falta y cómo lo bajo sin sobrescribir?
```

El catálogo **no descarga**. La descarga **no reindexa ni reescribe** el
catálogo. Ambos son idempotentes y no ejecutan bolsillos.

## 2. Flujo completo

```text
data/structures/afdb/<genoma>/*.pdb ─┐
data/sigma/structures/*/*.pdb       ─┤
data/structures/*.pdb               ─┼─> structure_catalog
data/structures/*_tf_candidate_*.tsv ─┘        │
                                               ▼
                                  out/structure_catalog/structures.tsv
                                               │
genes.tsv / tf_candidates.tsv ─────────────────┤
                                               ▼
                                       structure_fetch
                                               │
                       ┌───────────────────────┴──────────────────────┐
                       ▼                                              ▼
              ya está en catálogo/caché                    falta: AFDB v6
              (no descarga, no copia)                 data/structures/afdb/
                                                       <genoma>/<acc>.pdb
```

La decisión cache-first es deliberadamente amplia: una accesión puede estar en
`data/sigma/structures/sigma_afdb` o en `afdb25k` y seguir siendo válida. El
módulo la reutiliza en su sitio; no la duplica en el árbol AFDB.

## 3. `structure_catalog`

### 3.1 Entradas

| Fuente | Ruta | Genoma |
|---|---|---|
| AFDB | `data/structures/afdb/<genoma>/` | carpeta |
| PDB suelto | `data/structures/*.pdb` | tabla o `unassigned` |
| Contactos PDB | `data/structures/pdb_contacts/` | `unassigned` |
| Sigma AFDB | `data/sigma/structures/sigma_afdb/` | tabla o `unassigned` |
| Sigma PDB | `data/sigma/structures/pdb/` | tabla o `unassigned` |
| AFDB 25k | `data/metabolism/targets/afdb25k/` | tabla o `unassigned` |
| AFDB legado | `data/metabolism/targets/structures/afdb/` | tabla o `unassigned` |
| P2Rank temporal | `data/tmp_p2r/visualizations/data/` | tabla o `unassigned` |
| Tablas de mapeo | `data/structures/*_tf_candidate_structures.tsv` | columna |

El genoma de una caché plana se infiere, en este orden, de
`data/regulation/<genoma>/genes.tsv`, de `tf_candidates.tsv` y de las tablas
`*_tf_candidate_structures.tsv`. Si no hay evidencia, se usa `unassigned`.
**No se inventa un genoma.**

### 3.2 Esquema

```text
genome  protein_id  accession  source  path  format  has_pdb
plddt   residues    status     fingerprint
```

| Campo | Regla |
|---|---|
| `plddt` | media de B-factor de CA del primer modelo; AFDB 0–100 → 0–1 |
| `residues` | residuos únicos del primer modelo |
| `has_pdb` | `true` solo si el formato es PDB y hay al menos un átomo |
| `status` | `ok`, `partial`, `empty`, `missing`, `error`, `not_found` |
| `fingerprint` | SHA-256 del archivo almacenado (no se descomprime `.gz`) |

`plddt` es una aproximación de cobertura, no el valor oficial por residuo. Un
`has_pdb=true` no convierte un modelo AlphaFold en estructura experimental.

### 3.3 K-12 y otras especies

`data/structures/afdb/ecoli_k12` se detecta como `ecoli_k12`; el resumen
expone:

```json
"k12": {
  "detected": true,
  "dir": "data/structures/afdb/ecoli_k12",
  "dir_exists": true,
  "rows": 7,
  "accessions": ["A7ZVT5", "P00579", "..."]
}
```

Otras especies se detectan por el nombre de su carpeta en
`data/structures/afdb/` y aparecen en `by_genome`. Las cachés planas sin
genoma resoluble se cuentan en `unassigned_rows`.

### 3.4 Rutas declaradas que ya no existen

Las tablas `*_tf_candidate_structures.tsv` pueden apuntar a PDB borrados. El
catálogo conserva una fila `catalog_tsv` con `has_pdb=false` y estado
`missing`, `error` o `not_found`. Eso permite distinguir “nunca se descargó” de
“se descargó y el archivo desapareció”. No se borra ni se corrige la tabla
original.

### 3.5 Idempotencia

Las filas se ordenan por `(genome, accession, source, path, protein_id)`. Dos
corridas sobre los mismos archivos producen el mismo TSV byte a byte. El
`summary.json` incluye `generated_at`, por lo que su contenido no es idéntico
entre corridas; el TSV sí.

## 4. `structure_fetch`

### 4.1 Accesiones

`load_accessions()` combina:

- `genes.tsv`: columnas `acc`/`accession` y `protein_id`/`gene_id`.
- `tf_candidates.tsv`: columna de accesión si existe; si no, unión por
  `protein_id` contra `genes.tsv`.
- `data/structures/<genoma>_tf_candidate_structures.tsv`: mapeo histórico.

Devuelve una lista ordenada y sin duplicados. Si una accesión no aparece en
ninguna tabla, no se inventa.

### 4.2 Decisión antes de descargar

```text
destino data/structures/afdb/<genoma>/<acc>.pdb       ¿existe? -> cached
catálogo out/structure_catalog/structures.tsv          ¿has_pdb? -> catalog_cached
otras carpetas data/structures/afdb/*/                 ¿existe? -> cache_hit
data/sigma/structures/... y afdb25k                    ¿existe? -> cache_hit
si no: dry_run? planned : descargar
```

Una caché reutilizada no se copia al árbol AFDB. La ruta original queda en
`items[].path` y en `cache_source`.

### 4.3 Descarga y escritura

- URL exacta:
  `https://alphafold.ebi.ac.uk/files/AF-{acc}-F1-model_v6.pdb`.
- Backend `urllib` (stdlib) o `curl`; timeout y reintentos configurables.
- 404/410 permanentes; 429/5xx/timeout reintentables con espera exponencial.
- Respuesta validada con `ATOM`/`HEADER` antes de publicar.
- Temporal + `os.link` (o `open('xb')`) para no sobrescribir nunca.
- Un fallo no aborta el resto de accesiones: se registra y se continúa.

### 4.4 Resumen

```text
out/structure_fetch/<genoma>/fetch_summary.json
```

Incluye `requested`, `downloaded`, `cached`, `planned`, `failed`, `deferred`,
`network_attempts`, `bytes_downloaded`, `by_status`, `items[]`, `warnings`,
`limits`, `catalog` y `target_dir`. Cada ítem lleva accesión, estado, ruta,
URL, intentos, bytes, SHA-256 y error.

## 5. API pública

### `modules.structure_catalog.module`

| Función | Firma resumida |
|---|---|
| `scan_catalog` | `(data_root, *, include_extra=True, include_missing=True, hash_files=True)` |
| `build_catalog` | `(data_root, out_root=None, *, genome=None, ..., dry_run=False)` |
| `read_catalog` | `(path)` |
| `find_cached_accession` | `(accession, data_root, catalog_path=None)` |
| `pdb_stats` / `pdb_stats_text` | estadísticas del primer modelo |
| `safe_genome` | validación de id |

### `modules.structure_fetch.module`

| Función | Firma resumida |
|---|---|
| `load_accessions` | `(data_root, genome, *, include_genes=True, include_tf_candidates=True)` |
| `missing_accessions` | `(data_root, genome, *, accessions=None, catalog_path=None)` |
| `find_cached` | `(accession, genome, data_root, *, index=None)` |
| `catalog_index` | `(catalog_path, data_root)` |
| `download_accession` | `(accession, dest, *, timeout, retries, retry_delay, backend, fetcher=None)` |
| `fetch_accessions` | `(genome, accessions, data_root, out_root, *, dry_run=False, ...)` |
| `looks_like_pdb` | `(data: bytes)` |

Ambos módulos exponen `MODULE` con `id`, `name`, `summary`, `scope`, `modes`,
`options`, `run_fn`, `status_fn`, `selftest_fn` y `estimate_fn`. Se descubren
solos por `modules.registry.discover()`; no hay que editar `modules/__init__.py`
ni `registry.py`.

## 6. Uso

```bash
# 1) catálogo offline
python -m modules.structure_catalog.module --data-root data --out-root out --json

# 2) plan de descarga sin red
python -m modules.structure_fetch.module --genome ecoli_k12 --dry-run --json

# 3) descarga limitada
python -m modules.structure_fetch.module --genome ecoli_k12 --limit 20

# 4) GUI
python -m modules --selftest structure_catalog
python -m modules --selftest structure_fetch
```

## 7. Pruebas

```bash
python -m pytest tests/test_structure_catalog.py tests/test_structure_fetch.py -q
```

- `tests/test_structure_catalog.py` conserva las pruebas del script histórico
  `scripts/structure/unify_structure_catalog.py` y añade las del módulo nuevo.
- `tests/test_structure_fetch.py` usa `tmp_path`, un `fetcher` inyectado y un
  fixture autouse que prohíbe `urlopen`.
- No se usa red ni se lee `data/` real.

## 8. Benchmark

**Estado:** `partial` para cobertura de caché/descarga; **`no_gold`** para
validar que un modelo sea “correcto”. No existe gold bacteriano de estructura
por accesión. Se reportan cobertura, solapamiento de fuentes, fallos y
reutilización; **no se reporta F1 universal**.

## 9. Límites

- Solo AlphaFold DB v6; no PDB experimental, PAE, mmCIF ni ensamblados.
- No pliega con ESMFold ni ejecuta P2Rank/fpocket; no es un pipeline de
  bolsillos.
- `plddt` es una media de B-factor de CA del primer modelo, no el valor
  oficial por residuo.
- El fingerprint es del archivo almacenado; un `.pdb.gz` no se descomprime.
- La reutilización entre genomas asume que la accesión UniProt identifica la
  misma proteína; no se valida la secuencia.
- Las cachés planas sin genoma resoluble quedan como `unassigned`.
- El catálogo no reemplaza al catálogo histórico
  `data/metabolism/targets/structure_catalog.tsv`; es una vista separada.
- No modifica `CREDITOS.md`, `modules/artifacts.py` ni documentación existente.

## 10. Créditos y procedencia

| Recurso | Uso | Crédito |
|---|---|---|
| AlphaFold DB v6 | modelos PDB descargados | DeepMind/EMBL-EBI |
| PDB | estructuras experimentales cacheadas | RCSB/wwPDB |
| UniProt | accesiones | UniProt Consortium |
| urllib | cliente HTTP | Python Software Foundation |
| curl | cliente HTTP opcional | curl Project |

Ver [`CREDITOS.md`](../CREDITOS.md),
[`THIRD_PARTY_LICENSES.md`](../THIRD_PARTY_LICENSES.md) y
[`DATA_NOTICE.md`](../DATA_NOTICE.md). No se versionan estructuras crudas ni
datos con licencia restrictiva.

## 11. Documentación relacionada

- [Ficha de `structure_catalog`](../modules/structure_catalog/README.md)
- [Ficha de `structure_fetch`](../modules/structure_fetch/README.md)
- [`modules/structure`](../modules/structure/README.md) — lectura de
  estructuras y filtros existentes.
- [`modules/pockets`](../modules/pockets/README.md) — consumidor de estructuras,
  no parte de este flujo.

---

_Última modificación: 2026-11-29._
