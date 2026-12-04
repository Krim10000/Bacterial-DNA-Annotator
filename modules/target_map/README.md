# Mapa de targets (`target_map`)

> **Última modificación:** 2026-11-29
> **Tipo:** módulo GUI · **Orden:** 91 · **Categoría:** metabolismo
> **Fuente de verdad:** `scripts/targets/run_all.sh`.

## Qué hace

Ejecuta la búsqueda de candidatos de targets existente.

Es un **productor** del DAG; el algoritmo vive en el script existente.

## Salida

```text
data/metabolism/targets/target_candidates.tsv
```

## Límite

La lista P1/P2/P3 es curaduría del proyecto, no esencialidad universal.

## Herramientas y bases de datos

HMMER, DIAMOND, KEGG/Rhea; ver CREDITOS.

## Cómo se ejecuta

```bash
python -m modules --selftest target_map
bash scripts/targets/run_all.sh
```

## Benchmark

Estado `partial`/`no_gold`: depende del recurso externo. No se reporta F1
universal.

## Créditos

Ver [`CREDITOS.md`](../../CREDITOS.md).

## Modos

- `species`: filtra `target_candidates.tsv` por genoma. Cache-first.
  - Si no hay cache y `allow_denovo=True` (opt-in, por defecto `False`): ejecuta `run_all.sh` en un
    `TARGET_DIR` aislado, con `TARGET_GENOMES=<genoma>`.
  - Si no hay cache y `allow_denovo=False`: bloquea.
- `catalog`: ejecuta el productor completo (`run_all.sh`).

<!-- auto:contract:start -->

## Contrato del módulo (generado)

> Generado por `tools/modules/docgen.py` a partir de `module.py`, `modules/artifacts.py`, `provenance/sources.tsv` y `benchmarks/registry.tsv`.
> No editar a mano: edita el contrato y ejecuta `python3 tools/modules/docgen.py --write`.

| Campo | Valor |
|---|---|
| `id` | `target_map` |
| `name` | Mapa de targets |
| `version` | `1.0.0` |
| `scope` | `catalog_species` — especie activa + catálogo del proyecto. |
| `modes` | `catalog` (Catálogo) · `species` (Especie) |
| `input_kind` | `genome` — id del genoma activo (lo elige la GUI). |
| `deliverable` | `target_map` |
| `experimental` | no |
| `gpu` | no |

### Entradas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `gaps` | `data/metabolism/gap_interpretation.tsv` | Brechas metabólicas interpretadas del proyecto (tabla agregada). |
| `target_catalog` | `data/metabolism/targets/targets.tsv` | Catálogo curado P1/P2/P3 de targets esenciales. |

### Salidas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `target_map` | `data/metabolism/targets/target_candidates.tsv` | Candidatos de target por genoma/proyecto. |

- **Principal** (`deliverable`): `target_map`.
- **Carpeta de ejecución**: `out/target_map/<genoma>/` (o `out/target_map/` si la salida no es por genoma).
- **Manifiesto**: cada ejecución deja `run_manifest.json` con el contrato, las opciones, las entradas, las salidas, las métricas y los créditos (ver `modules/store.py`).

### Créditos

Sin fuentes externas verificables para este módulo. No se inventan créditos: la deuda está documentada en `docs/CREDITS_MODULES.md`.

### Benchmark

| Estado | Dataset | Métrica | Valor | Fuente |
|---|---|---|---|---|
| no_gold | catálogo P1/P2/P3 | prioridad de targets | sin gold experimental por especie | `docs/PATHWAY_STATE_MODEL.md` |

### GUI

- Autodescubierto en la página **Módulos** (`modules/registry.py`); no hay registro central que editar.
- **3 opciones**: `mode`, `allow_denovo`, `timeout`.
- Botón de ejecución: «Ejecutar productor»; `input_kind=genome`.

### Enlaces

- [`module.py`](module.py) — contrato y ejecución.
- [`docs/MODULE_CONTRACT.md`](../../docs/MODULE_CONTRACT.md) — plantilla y ciclo de vida de un módulo.
- [`docs/MODULE_REGISTRY.md`](../../docs/MODULE_REGISTRY.md) — registro generado (contrato + DAG).
- [`docs/CREDITS_MODULES.md`](../../docs/CREDITS_MODULES.md) — créditos por módulo y cobertura.
- [`provenance/sources.tsv`](../../provenance/sources.tsv) — registro de fuentes.

<!-- auto:contract:end -->
