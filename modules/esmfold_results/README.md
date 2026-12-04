# esmfold_results — actualizar el catálogo con lo plegado

## Qué hace

Indexa los lotes plegados (zips con `metrics.tsv`) reutilizando la lógica de
`scripts/sigma/99_ingest_kaggler.py`, calcula el tier por pLDDT/pTM y escribe
el catálogo **canónico** `esmfold_catalog.tsv` con dos columnas nuevas:

- `source`: siempre `esmfold` (junto a `afdb` y `pdb` como fuentes posibles);
- `compute_venue`: `kaggle | modal | local` — dónde se calculó, no de dónde viene.

Esas proteínas quedan como proteínas normales: pockets, metales y alostería
las tratan igual que a las de AFDB.

## Salidas

```text
data/sigma/structures/esmfold_catalog.tsv
data/sigma/structures/esmfold_pending_targets.tsv
data/sigma/structures/esmfold_summary.json
data/sigma/structures/kaggler_catalog.tsv     # espejo heredado, se puede apagar
```

El espejo `kaggler_catalog.tsv` existe sólo porque 102/105/126/134 aún leen ese
nombre. `mirror_legacy=false` lo desactiva cuando se migren.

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
| `id` | `esmfold_results` |
| `name` | Resultados ESMFold |
| `version` | `1.0.0` |
| `scope` | `catalog` — solo catálogo precalculado; no usa especie activa. |
| `modes` | `catalog` (Catálogo) |
| `input_kind` | `None` — sin entrada de archivo: lee catálogo/proyecto o recibe `None`. |
| `deliverable` | `esmfold_catalog` |
| `experimental` | no |
| `gpu` | no |

### Entradas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `esmfold_queue` | `data/out/esmfold_queue/queue.tsv` | Cola de proteínas a plegar con ESMFold, con homólogo y prioridad. |

### Salidas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `esmfold_catalog` | `data/sigma/structures/esmfold_catalog.tsv` | Estructuras calculadas con ESMFold (source=esmfold, compute_venue anotado). |
| `esmfold_pending` | `data/sigma/structures/esmfold_pending_targets.tsv` | Dianas que siguen sin estructura tras el último lote plegado. |

- **Principal** (`deliverable`): `esmfold_catalog`.
- **Carpeta de ejecución**: `out/esmfold_results/<genoma>/` (o `out/esmfold_results/` si la salida no es por genoma).
- **Manifiesto**: cada ejecución deja `run_manifest.json` con el contrato, las opciones, las entradas, las salidas, las métricas y los créditos (ver `modules/store.py`).

### Créditos

- **AlphaFold DB** (`SRC:afdb`) — estructuras de referencia (decorador `@credit`) · [https://alphafold.ebi.ac.uk/](https://alphafold.ebi.ac.uk/)
- **ESMFold** (`SRC:esmfold`) — plegado de proteínas (decorador `@credit`) · [https://github.com/facebookresearch/esm](https://github.com/facebookresearch/esm)
- **PDB / wwPDB** (`SRC:pdb`) — estructuras de referencia (decorador `@credit`) · [https://www.wwpdb.org/](https://www.wwpdb.org/)

### Benchmark

| Estado | Dataset | Métrica | Valor | Fuente |
|---|---|---|---|---|
| partial | lotes ESMFold | actualización de catálogo | pLDDT/pTM; sin gold | `docs/ESMFOLD_RESULTS.md` |

### GUI

- Autodescubierto en la página **Módulos** (`modules/registry.py`); no hay registro central que editar.
- **3 opciones**: `blocks_dir`, `compute_venue`, `mirror_legacy`.
- Botón de ejecución: «Actualizar catálogo ESMFold»; `input_kind=None`.

### Enlaces

- [`module.py`](module.py) — contrato y ejecución.
- [`docs/MODULE_CONTRACT.md`](../../docs/MODULE_CONTRACT.md) — plantilla y ciclo de vida de un módulo.
- [`docs/MODULE_REGISTRY.md`](../../docs/MODULE_REGISTRY.md) — registro generado (contrato + DAG).
- [`docs/CREDITS_MODULES.md`](../../docs/CREDITS_MODULES.md) — créditos por módulo y cobertura.
- [`provenance/sources.tsv`](../../provenance/sources.tsv) — registro de fuentes.

<!-- auto:contract:end -->
