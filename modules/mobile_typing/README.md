# Tipado móvil (`mobile_typing`)

> **Última modificación:** 2026-11-29
> **Tipo:** módulo GUI · **Orden:** 51 · **Categoría:** genómica
> **Fuente de verdad:** `scripts/mobile/run_all.sh`.

## Qué hace

Ejecuta el pipeline móvil existente y publica la tabla del genoma.

Es un **productor** del DAG; el algoritmo vive en el script existente.

## Salida

```text
data/mobile_typing/{genome}.tsv
```

## Límite

El pipeline actual recorre genomas piloto; no todos parten de un FASTA nuevo.

## Herramientas y bases de datos

HMMER/Pfam, RefSeq; ver CREDITOS.

## Cómo se ejecuta

```bash
python -m modules --selftest mobile_typing
bash scripts/mobile/run_all.sh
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
| `id` | `mobile_typing` |
| `name` | Tipado móvil |
| `version` | `1.0.0` |
| `scope` | `reference_species` — especie activa + referencia/modelo externo. |
| `modes` | `species` (Especie) |
| `input_kind` | `genome` — id del genoma activo (lo elige la GUI). |
| `deliverable` | `mobile_typing` |
| `experimental` | no |
| `gpu` | no |

### Entradas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `proteins` | `data/annotations_ab_initio/{genome}/proteins.faa` | Proteoma derivado de la anotación. |
| `pfam_panel` | `data/db/pfam/panel_focus.hmm` | Panel HMMER/Pfam de dominios de interés. |

### Salidas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `mobile_typing` | `data/mobile_typing/{genome}.tsv` | Tipado móvil (IS, CRISPR, AMR, profagos). |

- **Principal** (`deliverable`): `mobile_typing`.
- **Carpeta de ejecución**: `out/mobile_typing/<genoma>/` (o `out/mobile_typing/` si la salida no es por genoma).
- **Manifiesto**: cada ejecución deja `run_manifest.json` con el contrato, las opciones, las entradas, las salidas, las métricas y los créditos (ver `modules/store.py`).

### Créditos

- **HMMER** (`SRC:hmmer`) — dominios y genomas (decorador `@credit`) · [http://hmmer.org/](http://hmmer.org/)
- **NCBI RefSeq / GenBank** (`SRC:ncbi`) — dominios y genomas (decorador `@credit`) · [https://www.ncbi.nlm.nih.gov/](https://www.ncbi.nlm.nih.gov/)
- **Pfam / InterPro** (`SRC:pfam`) — dominios y genomas (decorador `@credit`) · [https://www.ebi.ac.uk/interpro/](https://www.ebi.ac.uk/interpro/)

### Benchmark

| Estado | Dataset | Métrica | Valor | Fuente |
|---|---|---|---|---|
| partial | 23 genomas piloto | validación de contrato | pass; no 400 | `scripts/mobile/README.md` |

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
