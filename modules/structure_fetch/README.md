# Descargar estructuras AFDB (`structure_fetch`)

> **Última modificación:** 2026-11-29
> **Tipo:** módulo GUI · **Orden:** 39 · **Categoría:** estructura
> **Alcance:** `scope=species`, `modes=(species,)`
> **Fuente de verdad del comportamiento:** [`module.py`](module.py).

## Qué hace

Es la segunda mitad del flujo **cache-first**. Dado un genoma, reúne las
accesiones que el proyecto ya conoce (`genes.tsv`, `tf_candidates.tsv` y la
tabla de mapeo de estructuras), descarta las que ya tienen estructura local y
descarga solo las que faltan desde **AlphaFold DB v6**.

**No pliega, no ejecuta P2Rank/fpocket, no genera PAE y no modifica el
catálogo.** Solo escribe PDB nuevos y su propio resumen.

```text
genes.tsv / tf_candidates.tsv
        │
        ▼
  accesiones conocidas
        │
        ├── catálogo + carpetas AFDB + sigma/afdb25k ──> ya está: no descarga
        │
        └── faltante ──> AF-v6 ──> data/structures/afdb/<genoma>/<acc>.pdb
                                   out/structure_fetch/<genoma>/fetch_summary.json
```

## URL y destino

```text
https://alphafold.ebi.ac.uk/files/AF-{acc}-F1-model_v6.pdb
data/structures/afdb/<genoma>/<acc>.pdb
```

La URL se construye con `AFDB_URL_TEMPLATE` y es exactamente la versión 6 del
modelo. No se consulta la API de metadatos ni se usan URLs alternativas.

## Cache-first

Antes de descargar, para cada accesión se comprueba, en orden:

1. `data/structures/afdb/<genoma>/<acc>.pdb` (o `.pdb.gz`, `.cif`, `.cif.gz`).
2. El catálogo `out/structure_catalog/structures.tsv` con `has_pdb=true` y
   `status=ok|partial`.
3. Otras carpetas `data/structures/afdb/*/<acc>.pdb` (misma proteína en otro
   genoma).
4. Cachés planas: `data/sigma/structures/sigma_afdb`,
   `data/sigma/structures/pdb`, `data/metabolism/targets/afdb25k`,
   `data/metabolism/targets/structures/afdb` y `data/structures`.

Si cualquiera responde, **no se descarga y no se copia**. El resumen registra
la ruta reutilizada y su `cache_source`.

## Entradas

| Entrada | Uso |
|---|---|
| `data/regulation/<genoma>/genes.tsv` | `acc`/`accession` y `protein_id` |
| `data/tf_candidates/<genoma>/tf_candidates.tsv` | candidatos TF; si no trae `acc`, se une por `protein_id` |
| `data/structures/<genoma>_tf_candidate_structures.tsv` | mapeo de la recuperación anterior |
| `out/structure_catalog/structures.tsv` | catálogo cache-first (opcional) |

`load_accessions()` devuelve accesiones ordenadas y sin duplicados. Si
`tf_candidates.tsv` no tiene columna de accesión, la unión con `genes.tsv` es
la que aporta `acc`; no se inventan accesiones.

## Opciones

| Opción | Default | Qué controla |
|---|---|---|
| `dry_run` | `false` | no usa red; escribe el resumen de lo que faltaría |
| `timeout` | `60` s | timeout por intento HTTP |
| `retries` | `3` | intentos por accesión (mínimo 1) |
| `retry_delay` | `2.0` s | espera exponencial entre reintentos |
| `backend` | `urllib` | `urllib` (stdlib) o `curl` |
| `limit` | `0` | máximo de descargas nuevas; `0` = todas |
| `include_genes` | `true` | leer accesiones de `genes.tsv` |
| `include_tf_candidates` | `true` | leer `tf_candidates.tsv` |

`limit` no cuenta las cachés ni los `dry_run`: solo las descargas nuevas.

## Garantías de escritura

- **Nunca se sobrescribe**: si el destino existe, se devuelve `cached`.
- La respuesta se descarga en un temporal del mismo directorio y se publica
  con `os.link`; si el destino apareció en la carrera, gana el existente y el
  temporal se borra.
- Si el sistema no permite enlaces, se usa `open('xb')` (creación exclusiva).
- Una respuesta que no contiene `ATOM`/`HEADER` se descarta y no se publica.
- Los errores 404/410 son permanentes y no se reintentan; 429/5xx/timeout sí.
- `urllib` envía un `User-Agent` de navegador para evitar el 403 del endpoint.
- El resumen se escribe incluso en `dry_run`; no se escribe ningún PDB.

## Salida

```text
out/structure_fetch/<genoma>/fetch_summary.json
```

Campos principales:

| Campo | Significado |
|---|---|
| `requested` | accesiones únicas consideradas |
| `downloaded` | PDB nuevos publicados |
| `cached` | suma de `cached` + `catalog_cached` + `cache_hit` |
| `planned` | faltantes en `dry_run` |
| `failed` | fallos de red, HTTP o validación |
| `deferred` | faltantes no intentados por `limit` |
| `network_attempts` | descargas nuevas intentadas |
| `bytes_downloaded` | bytes publicados |
| `by_status` | conteo por estado |
| `items[]` | accesión, estado, ruta, URL, intentos, bytes, SHA-256 y error |
| `warnings` | avisos visibles (sin catálogo, dry-run, caché, fallos) |

Estados por ítem: `downloaded`, `cached`, `catalog_cached`, `cache_hit`,
`planned`, `deferred`, `failed`, `invalid`.

## API

| Función | Uso |
|---|---|
| `load_accessions(data_root, genome, ...)` | accesiones conocidas del genoma |
| `missing_accessions(data_root, genome, ...)` | las que no tienen estructura local |
| `find_cached(acc, genome, data_root, index=...)` | ruta local reutilizable o `None` |
| `catalog_index(catalog_path, data_root)` | índice del catálogo por accesión |
| `download_accession(acc, dest, ...)` | descarga una accesión sin sobrescribir |
| `fetch_accessions(genome, accessions, ...)` | orquesta y escribe el resumen |
| `safe_genome(value)` / `safe_accession(value)` | validación de rutas |
| `looks_like_pdb(bytes)` | validación mínima de la respuesta |

## Cómo se ejecuta

```bash
python -m modules --selftest structure_fetch
python -m modules.structure_fetch.module --genome ecoli_k12 --dry-run --json
python -m modules.structure_fetch.module --genome ecoli_k12 --limit 20
```

Desde la GUI: selecciona un genoma y pulsa **Descargar faltantes**. Para una
prueba sin red, activa `dry_run` o usa `--dry-run`.

## Herramientas y bases de datos

| Recurso | Uso | Crédito |
|---|---|---|
| **AlphaFold DB v6** | PDB del modelo `AF-{acc}-F1-model_v6.pdb` | DeepMind/EMBL-EBI; ver [`CREDITOS.md`](../../CREDITOS.md) |
| **urllib** (stdlib) | cliente HTTP por defecto | PSF |
| **curl** | cliente HTTP opcional | curl Project (MIT) |
| **UniProt** | accesiones `acc` | UniProt Consortium |
| **PDB** | reutilización de PDBs locales | RCSB/wwPDB |

No se redistribuyen estructuras crudas ni se versionan PDB de terceros. Ver
[`THIRD_PARTY_LICENSES.md`](../../THIRD_PARTY_LICENSES.md) y
[`DATA_NOTICE.md`](../../DATA_NOTICE.md).

## Benchmark

**Estado:** `partial` para cobertura de descarga; **`no_gold`** para validar
que el modelo descargado sea “correcto”. No hay gold bacteriano de estructura
por accesión. Se reportan cobertura, fallos y reutilización de caché; **no se
reporta F1 universal**.

## Límites

- Solo AlphaFold DB v6; no descarga PDB experimentales, PAE, mmCIF ni
  ensamblados biológicos.
- No pliega con ESMFold ni ejecuta bolsillos; esas tareas son de otros módulos.
- Una accesión sin estructura local y con 404 no se reintenta: se registra como
  `failed` y se conserva el error.
- El `User-Agent` ayuda con el endpoint, pero no garantiza disponibilidad ni
  evita límites de tasa.
- No modifica `genes.tsv`, `tf_candidates.tsv` ni el catálogo; solo escribe PDB
  nuevos y el resumen.
- La reutilización de una estructura de otro genoma asume que la accesión
  UniProt identifica la misma proteína; no se valida la secuencia.
- `curl` debe existir si se elige como backend; `urllib` no requiere binarios.

## Cómo se prueba

```bash
python -m pytest tests/test_structure_fetch.py -q
python -m modules --selftest structure_fetch
```

Las pruebas usan `tmp_path`, un `fetcher` inyectado y un fixture autouse que
prohíbe `urlopen`. Cubren dry-run, caché, no-sobrescritura, reintentos, 404
permanente, respuesta inválida y el resumen.

## Créditos

Ver [`CREDITOS.md`](../../CREDITOS.md). El módulo hereda la procedencia de
AlphaFold DB/UniProt ya documentada; no crea créditos nuevos.

---

_Última modificación: 2026-11-29._

<!-- auto:contract:start -->

## Contrato del módulo (generado)

> Generado por `tools/modules/docgen.py` a partir de `module.py`, `modules/artifacts.py`, `provenance/sources.tsv` y `benchmarks/registry.tsv`.
> No editar a mano: edita el contrato y ejecuta `python3 tools/modules/docgen.py --write`.

| Campo | Valor |
|---|---|
| `id` | `structure_fetch` |
| `name` | Descargar estructuras AFDB |
| `version` | `1.1.0` |
| `scope` | `species` — solo especie activa (genoma/FASTA/proteínas). |
| `modes` | `species` (Especie) |
| `input_kind` | `genome` — id del genoma activo (lo elige la GUI). |
| `deliverable` | `structures` |
| `experimental` | no |
| `gpu` | no |

### Entradas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `genes` | `data/regulation/{genome}/genes.tsv` | Genes normalizados con coordenadas, hebra y producto. |
| `tf_candidates` | `data/tf_candidates/{genome}/tf_candidates.tsv` | Candidatos de factor de transcripción. |

### Salidas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `structures` | `data/metabolism/targets/structures` | Directorio de estructuras seleccionadas/descargadas. |

- **Principal** (`deliverable`): `structures`.
- **Carpeta de ejecución**: `out/structure_fetch/<genoma>/` (o `out/structure_fetch/` si la salida no es por genoma).
- **Manifiesto**: cada ejecución deja `run_manifest.json` con el contrato, las opciones, las entradas, las salidas, las métricas y los créditos (ver `modules/store.py`).

### Créditos

- **AlphaFold DB** (`SRC:afdb`) — descarga cache-first (decorador `@credit`) · [https://alphafold.ebi.ac.uk/](https://alphafold.ebi.ac.uk/)
- **PDB / wwPDB** (`SRC:pdb`) — descarga cache-first (decorador `@credit`) · [https://www.wwpdb.org/](https://www.wwpdb.org/)
- **UniProt / Swiss-Prot** (`SRC:uniprot`) — descarga cache-first (decorador `@credit`) · [https://www.uniprot.org/](https://www.uniprot.org/)

### Benchmark

| Estado | Dataset | Métrica | Valor | Fuente |
|---|---|---|---|---|
| no_gold | 2.187 estructuras/12.371 pockets | cobertura de estructura/bolsillo | geometría; sin F1 de función | `docs/POCKET_PIPELINE_V2.md` |

### GUI

- Autodescubierto en la página **Módulos** (`modules/registry.py`); no hay registro central que editar.
- **8 opciones**: `dry_run`, `timeout`, `retries`, `retry_delay`, `backend`, `limit`, `include_genes`, `include_tf_candidates`.
- Botón de ejecución: «Descargar faltantes»; `input_kind=genome`.

### Enlaces

- [`module.py`](module.py) — contrato y ejecución.
- [`docs/MODULE_CONTRACT.md`](../../docs/MODULE_CONTRACT.md) — plantilla y ciclo de vida de un módulo.
- [`docs/MODULE_REGISTRY.md`](../../docs/MODULE_REGISTRY.md) — registro generado (contrato + DAG).
- [`docs/CREDITS_MODULES.md`](../../docs/CREDITS_MODULES.md) — créditos por módulo y cobertura.
- [`provenance/sources.tsv`](../../provenance/sources.tsv) — registro de fuentes.

<!-- auto:contract:end -->
