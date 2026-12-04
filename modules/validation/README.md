# Validación y benchmarks (`validation`)

> **Última modificación:** 2026-11-27
> **Tipo:** módulo GUI · **Orden:** 100 · **Categoría:** validación
> **Fuente de verdad del comportamiento:** [`module.py`](module.py) y
> `scripts/validation/`.

## Qué hace

Contrasta las predicciones del proyecto con verdad curada y benchmarks
internos: operones, promotores, componentes de operón y PWMs de factores de
transcripción de **RegulonDB** (K-12), **DBTBS** (*B. subtilis*) y conjuntos
internos. Devuelve conteos verificables y la ruta de la verdad de referencia.

No es una validación experimental ni una medida de precisión universal: mide
acuerdo con la curación disponible, que también tiene sesgos y cobertura
desigual.

## Entradas

| Entrada | Ruta | Uso |
|---|---|---|
| Operones curados | `data/regulondb/gt/gt_operons.tsv` | verdad de referencia |
| Promotores | `data/regulondb/gt/gt_promoters.tsv` | TSS/sigma |
| Componentes | `data/regulondb/gt/gt_operon_components.tsv` | promotor/TSS/TF/terminador |
| PWMs de TF | `data/regulondb/gt/tf_pwms.tsv` | motivos |
| DBTBS | `data/dbtbs/` | segunda especie curada |
| Benchmarks | `data/benchmark/` | comparaciones internas |

## Salidas

`out/validation/regulondb_summary.json`:

```text
source, rows{operons, promoters, components, tf_pwms}
```

Los benchmarks y métricas se generan con `scripts/validation/` y
`scripts/benchmark/`.

## Herramientas y bases de datos

| Recurso | Uso | Licencia | Crédito |
|---|---|---|---|
| **RegulonDB** | operones, TSS, promotores, TFs de K-12 | uso académico, no comercial | [Tierrafría et al. 2022](https://doi.org/10.1093/nar/gkab1050) |
| **DBTBS** | TSS/promotores de *B. subtilis* | uso académico; registro | [DBTBS](http://dbtbs.hgc.jp/) |
| **BSGatlas** | TSS de alto rendimiento (derivado) | ver licencia del recurso | [BSGatlas](https://bsgatlas.raikowski.com/) |
| **NCBI RefSeq** | genomas de referencia | datos públicos; políticas NCBI | [NCBI](https://www.ncbi.nlm.nih.gov/) |

## Cómo se ejecuta

```bash
python scripts/validation/regulondb_gt.py            # usa caché si existe
python scripts/validation/regulondb_gt.py --fetch    # fuerza descarga
python scripts/validation/benchmark_operons.py --help
python -m modules --selftest validation
```

## Opciones

| Opción | Default | Qué documenta |
|---|---|---|
| `regulondb` | `true` | RegulonDB (K-12) |
| `dbtbs` | `false` | DBTBS (*B. subtilis*); requiere descarga |
| `benchmarks` | `true` | benchmarks internos |
| `strict` | `false` | solo coincidencias estrictas |

## Límites

- RegulonDB y DBTBS cubren una o dos especies; no hay gold equivalente para
  los 400 genomas.
- RegulonDB y EcoCyc comparten curación; no son fuentes independientes.
- BSGatlas es derivado de DBTBS/RegulonDB; usarlo como gold puede inflar el
  acuerdo.
- Solo 827 operones de RegulonDB son puntuables con exactitud (≥2 genes y
  mapeo completo).
- Una métrica alta contra gold no demuestra generalización a una especie nueva.

## Benchmark

**Estado:** `validated` · **Dataset:** RegulonDB / DBTBS · **Métrica:** acuerdo con gold curado · **Valor:** el módulo es la capa de validación.

Fuente: [`scripts/validation/README.md`](../../scripts/validation/README.md). Registro: [`benchmarks/registry.tsv`](../../benchmarks/registry.tsv).

## Documentación relacionada

- [Validación regulatoria](../../scripts/validation/README.md)
- [Benchmarks](../../docs/BENCHMARK.md)
- [Paridad de anotación](../../docs/ANNOTATION_PARITY.md)
- [Módulos](../README.md)
- [Créditos](../../CREDITOS.md)

<!-- auto:contract:start -->

## Contrato del módulo (generado)

> Generado por `tools/modules/docgen.py` a partir de `module.py`, `modules/artifacts.py`, `provenance/sources.tsv` y `benchmarks/registry.tsv`.
> No editar a mano: edita el contrato y ejecuta `python3 tools/modules/docgen.py --write`.

| Campo | Valor |
|---|---|
| `id` | `validation` |
| `name` | Validación y benchmarks |
| `version` | `1.0` |
| `scope` | `benchmark` — evaluación sobre referencia; no usa especie activa. |
| `modes` | `benchmark` (Benchmark) |
| `input_kind` | `None` — sin entrada de archivo: lee catálogo/proyecto o recibe `None`. |
| `deliverable` | `validation_summary` |
| `experimental` | no |
| `gpu` | no |

### Entradas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `regulondb_gt` | `data/regulondb/gt/gt_operons.tsv` | Verdad curada de operones de RegulonDB (K-12). |
| `dbtbs_gt` | `data/dbtbs/gt_operons.tsv` | Verdad curada de operones de DBTBS (B. subtilis); opcional. |

### Salidas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `validation_summary` | `out/<módulo>/<genoma>/ (id lógico)` | artefacto lógico sin `ArtifactSpec`; deuda declarada en `modules/artifacts.py`. |

- **Principal** (`deliverable`): `validation_summary`.
- **Carpeta de ejecución**: `out/validation/<genoma>/` (o `out/validation/` si la salida no es por genoma).
- **Manifiesto**: cada ejecución deja `run_manifest.json` con el contrato, las opciones, las entradas, las salidas, las métricas y los créditos (ver `modules/store.py`).
- **Deuda de registro**: `validation_summary` son ids lógicos fuera de `data_root`; ver `docs/MODULE_CONTRACT.md`.

### Créditos

- **BSGatlas** (`SRC:bsgatlas`) — gold curado y genomas (decorador `@credit`) · [https://bsgatlas.raikowski.com/](https://bsgatlas.raikowski.com/)
- **DBTBS** (`SRC:dbtbs`) — gold curado y genomas (decorador `@credit`) · [http://dbtbs.hgc.jp/](http://dbtbs.hgc.jp/)
- **NCBI RefSeq / GenBank** (`SRC:ncbi`) — gold curado y genomas (decorador `@credit`) · [https://www.ncbi.nlm.nih.gov/](https://www.ncbi.nlm.nih.gov/)
- **RegulonDB** (`SRC:regulondb`) — gold curado y genomas (decorador `@credit`) · [https://regulondb.ccg.unam.mx/](https://regulondb.ccg.unam.mx/)

### Benchmark

| Estado | Dataset | Métrica | Valor | Fuente |
|---|---|---|---|---|
| validated | RegulonDB / DBTBS | acuerdo con gold curado | el módulo es la capa de validación | `scripts/validation/README.md` |

### GUI

- Autodescubierto en la página **Módulos** (`modules/registry.py`); no hay registro central que editar.
- **4 opciones**: `regulondb`, `dbtbs`, `benchmarks`, `strict`.
- Botón de ejecución: «Resumir validación»; `input_kind=None`.

### Enlaces

- [`module.py`](module.py) — contrato y ejecución.
- [`docs/MODULE_CONTRACT.md`](../../docs/MODULE_CONTRACT.md) — plantilla y ciclo de vida de un módulo.
- [`docs/MODULE_REGISTRY.md`](../../docs/MODULE_REGISTRY.md) — registro generado (contrato + DAG).
- [`docs/CREDITS_MODULES.md`](../../docs/CREDITS_MODULES.md) — créditos por módulo y cobertura.
- [`provenance/sources.tsv`](../../provenance/sources.tsv) — registro de fuentes.

<!-- auto:contract:end -->
