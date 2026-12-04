# Targets esenciales (`targets`)

> **Última modificación:** 2026-11-27
> **Tipo:** módulo GUI · **Orden:** 90 · **Categoría:** metabolismo
> **Fuente de verdad del comportamiento:** [`module.py`](module.py) y
> `data/metabolism/targets/`.

## Qué hace

Resume la tabla de **targets metabólicos esenciales** del proyecto y sus
candidatos in silico: objetivos P1/P2/P3, rutas KEGG, reacciones Rhea, EC,
soporte en genomas y excepciones documentadas. Ordena qué pasos metabólicos
priorizar para caracterizar una especie nueva.

No calcula esencialidad experimental: la tabla es una curaduría del proyecto
basada en rutas y excepciones; la esencialidad real se prueba con mutantes o
knockouts.

## Entradas

| Entrada | Ruta | Uso |
|---|---|---|
| Targets curados | `data/metabolism/targets/targets.tsv` | P1/P2/P3, ruta, Rhea, EC |
| Excepciones P3 | `data/metabolism/targets/P3_TARGETS.tsv` | excepciones documentadas |
| Candidatos | `data/metabolism/targets/target_candidates*.tsv` | candidatos por genoma |
| Estructura | `data/metabolism/targets/STRUCTURAL_CANDIDATES.tsv` | priorización estructural |

## Salidas

`out/targets/targets_summary.json`:

```text
source, files{nombre: filas}, n_files
```

El módulo GUI es un resumen; la tabla completa y la priorización se generan
con `scripts/metabolism/41_essential_pathways.py` y
`scripts/metabolism/42_calibrate_essential.py`.

## Herramientas y bases de datos

| Recurso | Uso | Licencia | Crédito |
|---|---|---|---|
| **KEGG** | mapas de ruta (`mapXXXXX`) | suscripción; **no redistribuir** | [Kanehisa et al. 2023](https://doi.org/10.1093/nar/gkac963) |
| **Rhea** | reacciones de cada paso | CC BY 4.0 | [Bansal et al. 2022](https://doi.org/10.1093/nar/gkab1016) |
| **ExplorEnz / EC** | números EC | uso académico; verificar | [ExplorEnz](https://www.enzyme-database.org/) |
| **UniProt** | enzimas de referencia | CC BY 4.0 | [UniProt 2025](https://doi.org/10.1093/nar/gkae1010) |

La lista P1/P2/P3 y las excepciones son **curaduría propia**; no se presentan
como una base de esencialidad externa.

## Cómo se ejecuta

```bash
python -m modules --selftest targets
python scripts/metabolism/41_essential_pathways.py
python scripts/metabolism/42_calibrate_essential.py
```

## Opciones

| Opción | Default | Qué documenta |
|---|---|---|
| `priority` | `P1` | P1/P2 esenciales curados; P3 con excepción |
| `top` | `10` | candidatos por target |
| `include_exceptions` | `true` | incluye excepciones documentadas |

Las opciones describen la vista; `run()` solo resume los TSV existentes.

## Límites

- Cobertura actual: tabla de targets del proyecto, no los 400 genomas
  completos.
- La ausencia de un paso en la red no prueba que sea esencial en esa especie;
  puede haber salvage, transporte o una enzima no homóloga.
- Las excepciones P3 son hipótesis documentadas, no exenciones automáticas.
- KEGG no se redistribuye; los mapas deben descargarse aparte.
- No se ejecuta FBA ni se usan cinéticas: la prioridad es heurística.

## Benchmark

**Estado:** `no_gold` · **Dataset:** esencialidad curada KEGG/Rhea · **Métrica:** prioridad P1/P2/P3 · **Valor:** sin gold experimental por especie.

Fuente: [`docs/PATHWAY_STATE_MODEL.md`](../../docs/PATHWAY_STATE_MODEL.md). Registro: [`benchmarks/registry.tsv`](../../benchmarks/registry.tsv).

## Documentación relacionada

- [Constructor de cadenas](../../docs/AGENT_CHAIN_BUILDER.md)
- [Estado de rutas](../../docs/PATHWAY_STATE_MODEL.md)
- [Módulos](../README.md)
- [Créditos](../../CREDITOS.md)

<!-- auto:contract:start -->

## Contrato del módulo (generado)

> Generado por `tools/modules/docgen.py` a partir de `module.py`, `modules/artifacts.py`, `provenance/sources.tsv` y `benchmarks/registry.tsv`.
> No editar a mano: edita el contrato y ejecuta `python3 tools/modules/docgen.py --write`.

| Campo | Valor |
|---|---|
| `id` | `targets` |
| `name` | Targets esenciales |
| `version` | `1.0` |
| `scope` | `catalog` — solo catálogo precalculado; no usa especie activa. |
| `modes` | `catalog` (Catálogo) |
| `input_kind` | `None` — sin entrada de archivo: lee catálogo/proyecto o recibe `None`. |
| `deliverable` | `targets_summary` |
| `experimental` | no |
| `gpu` | no |

### Entradas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `target_catalog` | `data/metabolism/targets/targets.tsv` | Catálogo curado P1/P2/P3 de targets esenciales. |

### Salidas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `targets_summary` | `out/<módulo>/<genoma>/ (id lógico)` | artefacto lógico sin `ArtifactSpec`; deuda declarada en `modules/artifacts.py`. |

- **Principal** (`deliverable`): `targets_summary`.
- **Carpeta de ejecución**: `out/targets/<genoma>/` (o `out/targets/` si la salida no es por genoma).
- **Manifiesto**: cada ejecución deja `run_manifest.json` con el contrato, las opciones, las entradas, las salidas, las métricas y los créditos (ver `modules/store.py`).
- **Deuda de registro**: `targets_summary` son ids lógicos fuera de `data_root`; ver `docs/MODULE_CONTRACT.md`.

### Créditos

- **KEGG** (`SRC:kegg`) — targets y rutas (decorador `@credit`) · [https://www.kegg.jp/](https://www.kegg.jp/)
- **Rhea** (`SRC:rhea`) — targets y rutas (decorador `@credit`) · [https://www.rhea-db.org/](https://www.rhea-db.org/)
- **UniProt / Swiss-Prot** (`SRC:uniprot`) — targets y rutas (decorador `@credit`) · [https://www.uniprot.org/](https://www.uniprot.org/)

### Benchmark

| Estado | Dataset | Métrica | Valor | Fuente |
|---|---|---|---|---|
| no_gold | esencialidad curada KEGG/Rhea | prioridad P1/P2/P3 | sin gold experimental por especie | `docs/PATHWAY_STATE_MODEL.md` |

### GUI

- Autodescubierto en la página **Módulos** (`modules/registry.py`); no hay registro central que editar.
- **3 opciones**: `priority`, `top`, `include_exceptions`.
- Botón de ejecución: «Resumir targets»; `input_kind=None`.

### Enlaces

- [`module.py`](module.py) — contrato y ejecución.
- [`docs/MODULE_CONTRACT.md`](../../docs/MODULE_CONTRACT.md) — plantilla y ciclo de vida de un módulo.
- [`docs/MODULE_REGISTRY.md`](../../docs/MODULE_REGISTRY.md) — registro generado (contrato + DAG).
- [`docs/CREDITS_MODULES.md`](../../docs/CREDITS_MODULES.md) — créditos por módulo y cobertura.
- [`provenance/sources.tsv`](../../provenance/sources.tsv) — registro de fuentes.

<!-- auto:contract:end -->
