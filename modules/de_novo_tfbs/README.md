# `de_novo_tfbs`: motivos de novo por promotor

> **Última modificación:** 2026-11-30
> **Estado:** experimental.

Publica la clase TREEMM asignada por `sigma_general` a cada promotor:

```text
genome, operon_id, contig, strand, tss,
window_start, window_end, motif_class,
source, evidence, claim_level, status
```

No usa `regulon.json` ni `documented`.

## Límite

```text
motivo de novo ≠ TF nombrado
clase TREEMM ≠ operador demostrado
```

No asigna nombre de sigma/TF. Es la capa que debe cruzarse después con
inventario, PWM o estructura.

## Benchmark

**Estado:** `partial` · **Dataset:** TREEMM por genoma · **Métrica:** cobertura
de motivos · **Valor:** sin gold de sitios; no F1.

## Herramientas y bases de datos

TREEMM y `sigma_general`. Ver [`CREDITOS.md`](../../CREDITOS.md).

<!-- auto:contract:start -->

## Contrato del módulo (generado)

> Generado por `tools/modules/docgen.py` a partir de `module.py`, `modules/artifacts.py`, `provenance/sources.tsv` y `benchmarks/registry.tsv`.
> No editar a mano: edita el contrato y ejecuta `python3 tools/modules/docgen.py --write`.

| Campo | Valor |
|---|---|
| `id` | `de_novo_tfbs` |
| `name` | Motivos de novo por promotor |
| `version` | `0.1.0` |
| `scope` | `catalog_species` — especie activa + catálogo del proyecto. |
| `modes` | `species` (Especie) |
| `input_kind` | `genome` — id del genoma activo (lo elige la GUI). |
| `deliverable` | `de_novo_tfbs` |
| `experimental` | sí |
| `gpu` | no |

### Entradas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `promoter_candidates` | `data/sigma/general/{genome}/promoter_candidates.tsv` | Candidatos promotor-primero (PWM o k-mer enriquecido). |

### Salidas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `de_novo_tfbs` | `out/<módulo>/<genoma>/ (id lógico)` | artefacto lógico sin `ArtifactSpec`; deuda declarada en `modules/artifacts.py`. |

- **Principal** (`deliverable`): `de_novo_tfbs`.
- **Carpeta de ejecución**: `out/de_novo_tfbs/<genoma>/` (o `out/de_novo_tfbs/` si la salida no es por genoma).
- **Manifiesto**: cada ejecución deja `run_manifest.json` con el contrato, las opciones, las entradas, las salidas, las métricas y los créditos (ver `modules/store.py`).
- **Deuda de registro**: `de_novo_tfbs` son ids lógicos fuera de `data_root`; ver `docs/MODULE_CONTRACT.md`.

### Créditos

- **TREEMM** (`SRC:treemm`) — motivos de promotor (decorador `@credit`) · [http://genome.jouy.inra.fr/~pnicolas/treemm/](http://genome.jouy.inra.fr/~pnicolas/treemm/)

### Benchmark

| Estado | Dataset | Métrica | Valor | Fuente |
|---|---|---|---|---|
| partial | TREEMM/sigma_general | clases por promotor | no gold de sitios | `docs/DE_NOVO_TFBS.md` |

### GUI

- Autodescubierto en la página **Módulos** (`modules/registry.py`); no hay registro central que editar.
- **1 opciones**: `include_no_motif`.
- Botón de ejecución: «Extraer motivos de novo»; `input_kind=genome`.

### Enlaces

- [`module.py`](module.py) — contrato y ejecución.
- [`docs/MODULE_CONTRACT.md`](../../docs/MODULE_CONTRACT.md) — plantilla y ciclo de vida de un módulo.
- [`docs/MODULE_REGISTRY.md`](../../docs/MODULE_REGISTRY.md) — registro generado (contrato + DAG).
- [`docs/CREDITS_MODULES.md`](../../docs/CREDITS_MODULES.md) — créditos por módulo y cobertura.
- [`provenance/sources.tsv`](../../provenance/sources.tsv) — registro de fuentes.

<!-- auto:contract:end -->
