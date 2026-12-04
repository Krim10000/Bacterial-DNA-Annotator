# Asignación taxonómica (`taxonomy_assign`)

> **Última modificación:** 2026-11-29
> **Tipo:** módulo GUI · **Orden:** 71 · **Categoría:** genómica
> **Fuente de verdad:** `scripts/taxonomy/run_all.sh`.

## Qué hace

Ejecuta fastANI/GTDB existente y publica la asignación del genoma.

Es un **productor** del DAG; el algoritmo vive en el script existente.

## Salida

```text
data/taxonomy/{genome}.json
```

## Límite

El panel de referencia y la caché GTDB son insumos externos; no se inventa linaje.

## Herramientas y bases de datos

fastANI, GTDB, NCBI; ver CREDITOS.

## Cómo se ejecuta

```bash
python -m modules --selftest taxonomy_assign
bash scripts/taxonomy/run_all.sh
```

## Benchmark

Estado `partial`/`no_gold`: depende del recurso externo. No se reporta F1
universal.

## Créditos

Ver [`CREDITOS.md`](../../CREDITOS.md).

<!-- auto:contract:start -->

## Contrato del módulo (generado)

> Generado por `tools/modules/docgen.py` a partir de `module.py`, `modules/artifacts.py`, `provenance/sources.tsv` y `benchmarks/registry.tsv`.
> No editar a mano: edita el contrato y ejecuta `python3 tools/modules/docgen.py --write`.

| Campo | Valor |
|---|---|
| `id` | `taxonomy_assign` |
| `name` | Asignación taxonómica |
| `version` | `1.0.0` |
| `scope` | `reference_species` — especie activa + referencia/modelo externo. |
| `modes` | `species` (Especie) |
| `input_kind` | `genome` — id del genoma activo (lo elige la GUI). |
| `deliverable` | `taxonomy` |
| `experimental` | no |
| `gpu` | no |

### Entradas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `genome` | `data/genomes/{genome}.fna` | FASTA de entrada; lo aporta el usuario y puede no estar en data_root. |
| `refpanel` | `data/reference_genomes` | Panel de genomas de referencia para ANI/GTDB. |

### Salidas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `taxonomy` | `data/taxonomy/{genome}.json` | Asignación taxonómica del genoma (fastANI/GTDB). |

- **Principal** (`deliverable`): `taxonomy`.
- **Carpeta de ejecución**: `out/taxonomy_assign/<genoma>/` (o `out/taxonomy_assign/` si la salida no es por genoma).
- **Manifiesto**: cada ejecución deja `run_manifest.json` con el contrato, las opciones, las entradas, las salidas, las métricas y los créditos (ver `modules/store.py`).

### Créditos

- **fastANI** (`SRC:fastani`) — ANI y linaje (decorador `@credit`) · [https://github.com/ParBLiSS/FastANI](https://github.com/ParBLiSS/FastANI)
- **GTDB** (`SRC:gtdb`) — ANI y linaje (decorador `@credit`) · [https://gtdb.ecogenomic.org/](https://gtdb.ecogenomic.org/)
- **NCBI RefSeq / GenBank** (`SRC:ncbi`) — ANI y linaje (decorador `@credit`) · [https://www.ncbi.nlm.nih.gov/](https://www.ncbi.nlm.nih.gov/)

### Benchmark

| Estado | Dataset | Métrica | Valor | Fuente |
|---|---|---|---|---|
| partial | 18 genomas piloto | ANI/especie más cercana | 18 piloto; no 400 | `docs/AGENT_TAXONOMY_BUILDER.md` |

### GUI

- Autodescubierto en la página **Módulos** (`modules/registry.py`); no hay registro central que editar.
- **1 opciones**: `timeout`.
- Botón de ejecución: «Ejecutar productor»; `input_kind=genome`.

### Enlaces

- [`module.py`](module.py) — contrato y ejecución.
- [`docs/MODULE_CONTRACT.md`](../../docs/MODULE_CONTRACT.md) — plantilla y ciclo de vida de un módulo.
- [`docs/MODULE_REGISTRY.md`](../../docs/MODULE_REGISTRY.md) — registro generado (contrato + DAG).
- [`docs/CREDITS_MODULES.md`](../../docs/CREDITS_MODULES.md) — créditos por módulo y cobertura.
- [`provenance/sources.tsv`](../../provenance/sources.tsv) — registro de fuentes.

<!-- auto:contract:end -->
