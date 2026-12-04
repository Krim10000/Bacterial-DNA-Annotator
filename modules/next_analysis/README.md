# next_analysis — qué hacer con cada proteína

## Reglas

| situación | recomendación | prioridad |
|---|---|---|
| metal `strong`/`confirmed` en tier A/B | `revisar_sitio_metal` | 1 |
| sin homólogo, >150 aa, pLDDT <0,70 | `plegar_gpu` | 2 |
| sin homólogo, ≤150 aa, pLDDT <0,70 | `predecir_desorden` | 3 |
| homólogo ≥30 % id y ≥70 % cob | `modelo_plantilla` | 4 |
| pLDDT ≥0,80 y sin señales | `sin_accion` | 5 |

## Salida

```text
data/sigma/structures/analysis_recommendations.tsv
data/sigma/structures/analysis_recommendations_summary.json
```

Cada fila lleva `reason` en texto: la recomendación se puede auditar sin
reconstruir el razonamiento. Es una propuesta de siguiente paso, no una
afirmación sobre la proteína.

---

_Última modificación: 2026-11-30._

## Herramientas y bases de datos

ESMFold/AFDB/PDB y tablas locales; ver [`CREDITOS.md`](../../CREDITOS.md).

## Benchmark

**Estado:** `partial` / sin gold; ver README y `CREDITOS.md`.

<!-- auto:contract:start -->

## Contrato del módulo (generado)

> Generado por `tools/modules/docgen.py` a partir de `module.py`, `modules/artifacts.py`, `provenance/sources.tsv` y `benchmarks/registry.tsv`.
> No editar a mano: edita el contrato y ejecuta `python3 tools/modules/docgen.py --write`.

| Campo | Valor |
|---|---|
| `id` | `next_analysis` |
| `name` | Análisis posterior recomendado |
| `version` | `1.0.0` |
| `scope` | `catalog` — solo catálogo precalculado; no usa especie activa. |
| `modes` | `catalog` (Catálogo) |
| `input_kind` | `None` — sin entrada de archivo: lee catálogo/proyecto o recibe `None`. |
| `deliverable` | `analysis_recommendations` |
| `experimental` | no |
| `gpu` | no |

### Entradas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `esmfold_catalog` | `data/sigma/structures/esmfold_catalog.tsv` | Estructuras calculadas con ESMFold (source=esmfold, compute_venue anotado). |
| `metal_candidates_v3` | `data/sigma/structures/metal_candidates_v3.tsv` | Candidatos metálicos v3 por bolsillo (reglas ordinales). |

### Salidas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `analysis_recommendations` | `data/sigma/structures/analysis_recommendations.tsv` | Siguiente paso recomendado por proteína, con la razón escrita. |

- **Principal** (`deliverable`): `analysis_recommendations`.
- **Carpeta de ejecución**: `out/next_analysis/<genoma>/` (o `out/next_analysis/` si la salida no es por genoma).
- **Manifiesto**: cada ejecución deja `run_manifest.json` con el contrato, las opciones, las entradas, las salidas, las métricas y los créditos (ver `modules/store.py`).

### Créditos

- **ESMFold** (`SRC:esmfold`) — confianza del modelo ESMFold (decorador `@credit`) · [https://github.com/facebookresearch/esm](https://github.com/facebookresearch/esm)

### Benchmark

| Estado | Dataset | Métrica | Valor | Fuente |
|---|---|---|---|---|
| partial | catálogo+pockets | recomendación por proteína | regla; sin gold | `docs/NEXT_ANALYSIS.md` |

### GUI

- Autodescubierto en la página **Módulos** (`modules/registry.py`); no hay registro central que editar.
- **2 opciones**: `short_protein`, `low_plddt`.
- Botón de ejecución: «Calcular recomendaciones»; `input_kind=None`.

### Enlaces

- [`module.py`](module.py) — contrato y ejecución.
- [`docs/MODULE_CONTRACT.md`](../../docs/MODULE_CONTRACT.md) — plantilla y ciclo de vida de un módulo.
- [`docs/MODULE_REGISTRY.md`](../../docs/MODULE_REGISTRY.md) — registro generado (contrato + DAG).
- [`docs/CREDITS_MODULES.md`](../../docs/CREDITS_MODULES.md) — créditos por módulo y cobertura.
- [`provenance/sources.tsv`](../../provenance/sources.tsv) — registro de fuentes.

<!-- auto:contract:end -->
