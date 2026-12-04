# esmfold_queue — qué proteínas se pliegan y por qué

## Idea

Las proteínas plegadas con ESMFold **no son una categoría aparte**: son
proteínas del catálogo cuya estructura no existe en AFDB ni en el PDB. La
fuente es `esmfold`; Kaggle, Modal o una GPU local son sólo el
`compute_venue`. Por eso los artefactos se llaman `esmfold_*` y no
«kaggler».

## Decisión que toma

| condición | needs_fold | priority | razón |
|---|---|---|---|
| homólogo ≥30 % identidad y ≥70 % cobertura | `false` | 3 | `template_homolog` — modelar por plantilla, no gastar GPU |
| sin homólogo y ≤150 aa | `true` | 2 | `short_no_homolog_disorder_risk` — puede ser desorden |
| sin homólogo y >150 aa | `true` | 1 | `denovo_no_homolog` — el caso que sí pide plegado |

## Salidas

```text
out/esmfold_queue/queue.tsv
out/esmfold_queue/summary.json
```

`queue.tsv` lleva `sequence_sha256` para que el lote que se manda a plegar sea
verificable al volver.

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
| `id` | `esmfold_queue` |
| `name` | Cola de plegado ESMFold |
| `version` | `1.0.0` |
| `scope` | `catalog` — solo catálogo precalculado; no usa especie activa. |
| `modes` | `catalog` (Catálogo) |
| `input_kind` | `None` — sin entrada de archivo: lee catálogo/proyecto o recibe `None`. |
| `deliverable` | `esmfold_queue` |
| `experimental` | no |
| `gpu` | no |

### Entradas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `targets_unchar` | `data/metabolism/targets/UNCHAR_UNIQUE_3931.tsv` | Dianas desconocidas del proyecto (universo a plegar). |

### Salidas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `esmfold_queue` | `data/out/esmfold_queue/queue.tsv` | Cola de proteínas a plegar con ESMFold, con homólogo y prioridad. |

- **Principal** (`deliverable`): `esmfold_queue`.
- **Carpeta de ejecución**: `out/esmfold_queue/<genoma>/` (o `out/esmfold_queue/` si la salida no es por genoma).
- **Manifiesto**: cada ejecución deja `run_manifest.json` con el contrato, las opciones, las entradas, las salidas, las métricas y los créditos (ver `modules/store.py`).

### Créditos

- **AlphaFold DB** (`SRC:afdb`) — estructuras de referencia (decorador `@credit`) · [https://alphafold.ebi.ac.uk/](https://alphafold.ebi.ac.uk/)
- **ESMFold** (`SRC:esmfold`) — plegado de proteínas (decorador `@credit`) · [https://github.com/facebookresearch/esm](https://github.com/facebookresearch/esm)
- **PDB / wwPDB** (`SRC:pdb`) — estructuras de referencia (decorador `@credit`) · [https://www.wwpdb.org/](https://www.wwpdb.org/)

### Benchmark

| Estado | Dataset | Métrica | Valor | Fuente |
|---|---|---|---|---|
| partial | catálogo estructural | selección de plegado | cola sin gold | `docs/ESMFOLD_QUEUE.md` |

### GUI

- Autodescubierto en la página **Módulos** (`modules/registry.py`); no hay registro central que editar.
- **3 opciones**: `universe`, `min_pident`, `min_coverage`.
- Botón de ejecución: «Calcular cola de plegado»; `input_kind=None`.

### Enlaces

- [`module.py`](module.py) — contrato y ejecución.
- [`docs/MODULE_CONTRACT.md`](../../docs/MODULE_CONTRACT.md) — plantilla y ciclo de vida de un módulo.
- [`docs/MODULE_REGISTRY.md`](../../docs/MODULE_REGISTRY.md) — registro generado (contrato + DAG).
- [`docs/CREDITS_MODULES.md`](../../docs/CREDITS_MODULES.md) — créditos por módulo y cobertura.
- [`provenance/sources.tsv`](../../provenance/sources.tsv) — registro de fuentes.

<!-- auto:contract:end -->
