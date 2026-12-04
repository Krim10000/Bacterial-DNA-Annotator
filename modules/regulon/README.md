# Regulón TF–operón (`regulon`)

> **Última modificación:** 2026-11-29
> **Tipo:** módulo GUI · **Orden:** 34 · **Categoría:** regulación
> **Fuente de verdad:** `scripts/regulation/13_build_regulon.py`.

## Qué hace

Ejecuta el script existente para producir:

```text
data/regulation/<genoma>/regulon.json
data/regulation/<genoma>/expression_rules.tsv
```

Es un **productor** del DAG: `control_loops` y otros consumidores pueden leer
`regulon.json`.

## Entradas

| Entrada | Ruta |
|---|---|
| Operones | `data/regulation/<genoma>/operons.tsv` |
| Genes | `data/regulation/<genoma>/genes.tsv` |
| Motivos/curaduría | `scripts/regulation/13_build_regulon.py` |

## Salidas

```text
data/regulation/<genoma>/regulon.json
data/regulation/<genoma>/expression_rules.tsv
```

## Límites

- Las aristas `motif` son heurísticas, no validación experimental.
- La regla lógica por operón es asumida salvo regla documentada.
- No infiere efectores metabólicos.
- Es un envoltorio del script; no duplica su lógica.

## Herramientas y bases de datos

RegulonDB (K-12), motivos publicados y operones del proyecto. Ver
[`CREDITOS.md`](../../CREDITOS.md).

## Benchmark

**Estado:** `no_gold` para la mayoría de genomas; K-12 usa RegulonDB GT.
No se reporta F1 universal.

## Cómo se ejecuta

```bash
python -m modules --run regulon --genome ecoli_k12
```

<!-- auto:contract:start -->

## Contrato del módulo (generado)

> Generado por `tools/modules/docgen.py` a partir de `module.py`, `modules/artifacts.py`, `provenance/sources.tsv` y `benchmarks/registry.tsv`.
> No editar a mano: edita el contrato y ejecuta `python3 tools/modules/docgen.py --write`.

| Campo | Valor |
|---|---|
| `id` | `regulon` |
| `name` | Aristas TF→operón |
| `version` | `1.0.0` |
| `scope` | `species` — solo especie activa (genoma/FASTA/proteínas). |
| `modes` | `species` (Especie) |
| `input_kind` | `genome` — id del genoma activo (lo elige la GUI). |
| `deliverable` | `regulon` |
| `experimental` | no |
| `gpu` | no |

### Entradas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `operons` | `data/regulation/{genome}/operons.tsv` | Operones por reglas deterministas. |
| `genes` | `data/regulation/{genome}/genes.tsv` | Genes normalizados con coordenadas, hebra y producto. |

### Salidas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `regulon` | `data/regulation/{genome}/regulon.json` | Regulón TF–operón con aristas y evidencia; lo produce ``regulon``. |

- **Principal** (`deliverable`): `regulon`.
- **Carpeta de ejecución**: `out/regulon/<genoma>/` (o `out/regulon/` si la salida no es por genoma).
- **Manifiesto**: cada ejecución deja `run_manifest.json` con el contrato, las opciones, las entradas, las salidas, las métricas y los créditos (ver `modules/store.py`).

### Créditos

- **RegulonDB** (`SRC:regulondb`) — operones y motivos curados (decorador `@credit`) · [https://regulondb.ccg.unam.mx/](https://regulondb.ccg.unam.mx/)

### Benchmark

| Estado | Dataset | Métrica | Valor | Fuente |
|---|---|---|---|---|
| partial | K-12 RegulonDB GT | aristas TF→operón | validación del script; no F1 universal | `scripts/regulation/13_build_regulon.py` |

### GUI

- Autodescubierto en la página **Módulos** (`modules/registry.py`); no hay registro central que editar.
- **1 opciones**: `timeout`.
- Botón de ejecución: «Construir regulón»; `input_kind=genome`.

### Enlaces

- [`module.py`](module.py) — contrato y ejecución.
- [`docs/MODULE_CONTRACT.md`](../../docs/MODULE_CONTRACT.md) — plantilla y ciclo de vida de un módulo.
- [`docs/MODULE_REGISTRY.md`](../../docs/MODULE_REGISTRY.md) — registro generado (contrato + DAG).
- [`docs/CREDITS_MODULES.md`](../../docs/CREDITS_MODULES.md) — créditos por módulo y cobertura.
- [`provenance/sources.tsv`](../../provenance/sources.tsv) — registro de fuentes.

<!-- auto:contract:end -->
