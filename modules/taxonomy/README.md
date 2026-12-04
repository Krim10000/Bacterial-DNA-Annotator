# Taxonomía y ANI (`taxonomy`)

> **Última modificación:** 2026-11-27
> **Tipo:** módulo GUI · **Orden:** 70 · **Categoría:** genómica
> **Fuente de verdad del comportamiento:** [`module.py`](module.py) y
> `scripts/taxonomy/`.

## Qué hace

Asigna una identidad taxonómica al genoma: ANI contra un panel de referencia,
referencia más cercana, línea GTDB y especie probable, con un nivel de
confianza. No inventa linaje: si no hay referencia o no hay ANI, declara
`unknown`.

## Entradas

| Entrada | Ruta | Uso |
|---|---|---|
| JSON por genoma | `data/taxonomy/<genoma>.json` | resultado ya calculado |
| Panel de referencia | `data/taxonomy/refpanel.tsv` | genomas de comparación |
| GTDB | `data/taxonomy/gtdb/` | linaje cacheado |
| Genoma | FASTA | consulta para fastANI |

## Salidas

`out/taxonomy/<genome>_summary.json`:

```text
genome, source, status, species, closest_ref, ani, confidence, gtdb_lineage
```

## Herramientas y bases de datos

| Recurso | Uso | Licencia | Crédito |
|---|---|---|---|
| **fastANI** | ANI por alineamiento | Apache-2.0 | [Jain et al. 2018](https://doi.org/10.1038/s41467-018-07641-9) |
| **GTDB** | linaje y genomas de referencia | datos GTDB; verificar release | [Parks et al. 2022](https://doi.org/10.1093/nar/gkab1049) |
| **NCBI RefSeq / datasets** | genomas y metadatos | datos públicos; políticas NCBI | [NCBI](https://www.ncbi.nlm.nih.gov/) |

GTDB-Tk y skani están soportados por los scripts de comprobación, pero el
flujo actual usa principalmente fastANI + panel cacheado.

## Cómo se ejecuta

```bash
python scripts/taxonomy/00_setup_fastani.sh
python scripts/taxonomy/06_run_fastani_full.py
python scripts/taxonomy/07_assign_taxonomy_full.py
python -m modules --selftest taxonomy
```

La GUI solo resume `data/taxonomy/<genoma>.json`; no ejecuta fastANI.

## Opciones

| Opción | Default | Qué documenta |
|---|---|---|
| `ani` | `true` | ANI con fastANI |
| `gtdb` | `true` | línea GTDB si hay referencia |
| `ani_threshold` | `95.0` | umbral de especie (convención, no ley) |
| `top` | `5` | referencias a comparar |

## Límites

- Cobertura actual: **18 genomas piloto**, no los 400.
- ANI es un parecido global; no es una probabilidad ni resuelve especies
  cripticas por sí solo.
- El umbral 95 % es una convención; hay excepciones documentadas.
- Si el genoma no está en el panel de referencia, el resultado es
  `unknown`/`no_data`, no una especie inventada.
- La línea GTDB puede no coincidir con la nomenclatura NCBI.

## Benchmark

**Estado:** `partial` · **Dataset:** panel de referencia ANI · **Métrica:** ANI/especie más cercana · **Valor:** 18 genomas piloto.

Fuente: [`docs/AGENT_TAXONOMY_BUILDER.md`](../../docs/AGENT_TAXONOMY_BUILDER.md). Registro: [`benchmarks/registry.tsv`](../../benchmarks/registry.tsv).

## Documentación relacionada

- [Constructor de taxonomía](../../docs/AGENT_TAXONOMY_BUILDER.md)
- [Genomas de referencia](../../docs/REFERENCE_GENOMES.md)
- [Módulos](../README.md)
- [Créditos](../../CREDITOS.md)

<!-- auto:contract:start -->

## Contrato del módulo (generado)

> Generado por `tools/modules/docgen.py` a partir de `module.py`, `modules/artifacts.py`, `provenance/sources.tsv` y `benchmarks/registry.tsv`.
> No editar a mano: edita el contrato y ejecuta `python3 tools/modules/docgen.py --write`.

| Campo | Valor |
|---|---|
| `id` | `taxonomy` |
| `name` | Taxonomía y ANI |
| `version` | `1.0` |
| `scope` | `reference_species` — especie activa + referencia/modelo externo. |
| `modes` | `species` (Especie) |
| `input_kind` | `genome` — id del genoma activo (lo elige la GUI). |
| `deliverable` | `taxonomy_summary` |
| `experimental` | no |
| `gpu` | no |

### Entradas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `taxonomy` | `data/taxonomy/{genome}.json` | Asignación taxonómica del genoma (fastANI/GTDB). |

### Salidas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `taxonomy_summary` | `out/<módulo>/<genoma>/ (id lógico)` | artefacto lógico sin `ArtifactSpec`; deuda declarada en `modules/artifacts.py`. |

- **Principal** (`deliverable`): `taxonomy_summary`.
- **Carpeta de ejecución**: `out/taxonomy/<genoma>/` (o `out/taxonomy/` si la salida no es por genoma).
- **Manifiesto**: cada ejecución deja `run_manifest.json` con el contrato, las opciones, las entradas, las salidas, las métricas y los créditos (ver `modules/store.py`).
- **Deuda de registro**: `taxonomy_summary` son ids lógicos fuera de `data_root`; ver `docs/MODULE_CONTRACT.md`.

### Créditos

- **fastANI** (`SRC:fastani`) — ANI y linaje (decorador `@credit`) · [https://github.com/ParBLiSS/FastANI](https://github.com/ParBLiSS/FastANI)
- **GTDB** (`SRC:gtdb`) — ANI y linaje (decorador `@credit`) · [https://gtdb.ecogenomic.org/](https://gtdb.ecogenomic.org/)
- **NCBI RefSeq / GenBank** (`SRC:ncbi`) — ANI y linaje (decorador `@credit`) · [https://www.ncbi.nlm.nih.gov/](https://www.ncbi.nlm.nih.gov/)

### Benchmark

| Estado | Dataset | Métrica | Valor | Fuente |
|---|---|---|---|---|
| partial | panel de referencia ANI | ANI/especie más cercana | 18 genomas piloto | `docs/AGENT_TAXONOMY_BUILDER.md` |

### GUI

- Autodescubierto en la página **Módulos** (`modules/registry.py`); no hay registro central que editar.
- **4 opciones**: `ani`, `gtdb`, `ani_threshold`, `top`.
- Botón de ejecución: «Resumir taxonomía»; `input_kind=genome`.

### Enlaces

- [`module.py`](module.py) — contrato y ejecución.
- [`docs/MODULE_CONTRACT.md`](../../docs/MODULE_CONTRACT.md) — plantilla y ciclo de vida de un módulo.
- [`docs/MODULE_REGISTRY.md`](../../docs/MODULE_REGISTRY.md) — registro generado (contrato + DAG).
- [`docs/CREDITS_MODULES.md`](../../docs/CREDITS_MODULES.md) — créditos por módulo y cobertura.
- [`provenance/sources.tsv`](../../provenance/sources.tsv) — registro de fuentes.

<!-- auto:contract:end -->
