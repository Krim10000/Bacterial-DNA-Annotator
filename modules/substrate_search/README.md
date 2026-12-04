# Sustratos candidatos (`substrate_search`)

> **Última modificación:** 2026-11-30
> **Estado:** experimental; adaptadores M16/M13.

Motor general que **enruta** un candidato al adaptador de sustrato correcto.

## Adaptadores

| Adaptador | Tipo | Estado |
|---|---|---|
| `protease/m16` | péptido | implementado; benchmark limited |
| `protease/m13` | péptido | implementado; benchmark limited |
| `protease/m20` | péptido C-terminal | implementado; benchmark limited |
| `protease/s1` | péptido | implementado; benchmark limited |
| `protease/unknown` | péptido | bloqueado |
| `small_molecule` | metabolito | stub |
| `glycan` | glicano | stub |
| `nucleic_acid` | ADN/ARN | stub |
| `lipid` | lípido | stub |

Regla: si el adaptador no está implementado o no tiene benchmark, se bloquea.
No hay un modelo universal.

## Uso

```bash
python -m modules --selftest substrate_search
```

En GUI: **Módulos → Catálogo × especie → Sustratos candidatos**.

## Salida

```text
substrate_search/<acc>_p<rank>/
  card.json
  substrate_search_summary.json
  ... salidas de substrate_scan (141/142)
```

## Límite

M16, M13, S1, M20-C-terminal y small_molecule están implementados; glycan/nucleic/lipid son stubs.

## Benchmark

**Estado:** `limited` · **Dataset:** M16/M13 · **Métrica:** adaptador/cobertura · **Valor:** M16/M13 implementados; otros stubs.

## Herramientas y bases de datos

M16/M13 y tablas locales; ver [`CREDITOS.md`](../../CREDITOS.md).

<!-- auto:contract:start -->

## Contrato del módulo (generado)

> Generado por `tools/modules/docgen.py` a partir de `module.py`, `modules/artifacts.py`, `provenance/sources.tsv` y `benchmarks/registry.tsv`.
> No editar a mano: edita el contrato y ejecuta `python3 tools/modules/docgen.py --write`.

| Campo | Valor |
|---|---|
| `id` | `substrate_search` |
| `name` | Sustratos candidatos |
| `version` | `1.0.0` |
| `scope` | `catalog_species` — especie activa + catálogo del proyecto. |
| `modes` | `species` (Especie) |
| `input_kind` | `genome` — id del genoma activo (lo elige la GUI). |
| `deliverable` | `substrate_hypotheses` |
| `experimental` | no |
| `gpu` | no |

### Entradas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `proteins` | `data/annotations_ab_initio/{genome}/proteins.faa` | Proteoma derivado de la anotación. |
| `candidate_decision_matrix` | `out/<módulo>/<genoma>/ (id lógico)` | entrada lógica sin `ArtifactSpec` (deuda declarada). |

### Salidas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `substrate_hypotheses` | `out/<módulo>/<genoma>/ (id lógico)` | artefacto lógico sin `ArtifactSpec`; deuda declarada en `modules/artifacts.py`. |

- **Principal** (`deliverable`): `substrate_hypotheses`.
- **Carpeta de ejecución**: `out/substrate_search/<genoma>/` (o `out/substrate_search/` si la salida no es por genoma).
- **Manifiesto**: cada ejecución deja `run_manifest.json` con el contrato, las opciones, las entradas, las salidas, las métricas y los créditos (ver `modules/store.py`).
- **Deuda de registro**: `substrate_hypotheses` son ids lógicos fuera de `data_root`; ver `docs/MODULE_CONTRACT.md`.

### Créditos

Sin fuentes externas verificables para este módulo. No se inventan créditos: la deuda está documentada en `docs/CREDITS_MODULES.md`.

### Benchmark

| Estado | Dataset | Métrica | Valor | Fuente |
|---|---|---|---|---|
| partial | M16/M13 | adaptador de sustrato | M16/M13; otros stubs; sin docking | `docs/SUBSTRATE_SEARCH.md` |

### GUI

- Autodescubierto en la página **Módulos** (`modules/registry.py`); no hay registro central que editar.
- **4 opciones**: `accession`, `pocket_rank`, `top`, `allow_remote`.
- Botón de ejecución: «Buscar sustratos candidatos»; `input_kind=genome`.

### Enlaces

- [`module.py`](module.py) — contrato y ejecución.
- [`docs/MODULE_CONTRACT.md`](../../docs/MODULE_CONTRACT.md) — plantilla y ciclo de vida de un módulo.
- [`docs/MODULE_REGISTRY.md`](../../docs/MODULE_REGISTRY.md) — registro generado (contrato + DAG).
- [`docs/CREDITS_MODULES.md`](../../docs/CREDITS_MODULES.md) — créditos por módulo y cobertura.
- [`provenance/sources.tsv`](../../provenance/sources.tsv) — registro de fuentes.

<!-- auto:contract:end -->
