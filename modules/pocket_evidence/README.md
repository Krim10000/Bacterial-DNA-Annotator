# Evidencia de bolsillos (`pocket_evidence`)

> **Última modificación:** 2026-11-29
> **Tipo:** módulo GUI · **Orden:** 44 · **Categoría:** estructura
> **Fuente de verdad:** `scripts/sigma/126_pocket_multievidence.py` y
> `scripts/sigma/134_pocket_metal_v3.py`.

## Qué hace

Produce dos artefactos por bolsillo:

```text
data/sigma/structures/pocket_multievidence.tsv
data/sigma/structures/pocket_multievidence_v3.tsv
```

Integra catálisis, metal curado, BioMetAll/LMetalSite, PASSer/AlloPred,
AlphaFill e identidad estructura↔UniProt. No calcula una probabilidad única.

**No genera las tablas base**: no corre P2Rank/fpocket, EnzyMM, PASSer,
AlloPred, metal curado ni BioMetAll. Es una capa de integración sobre tablas
producidas por la cadena de pockets.

## Entradas

| Entrada | Ruta |
|---|---|
| Catálisis cruzada | `pocket_catalytic_cross.tsv` |
| Metal curado | `pocket_metal_curated.tsv` |
| Prior alostérico | `pocket_allosteric_prior.tsv` |
| Bolsillos enriquecidos | `pocket_candidates_enriched.tsv` |
| pLDDT local | `pocket_local_plddt.tsv` |
| Identidad estructura↔UniProt | `structure_identity.tsv` |
| LMetalSite | `pocket_lmetalsite.tsv` |
| AlloPred | `pocket_allosteric_allopred.tsv` |
| Consenso alostérico | `allosteric_consensus.tsv` |

## Salidas

```text
pocket_multievidence.tsv
pocket_multievidence_v3.tsv
pocket_multievidence_summary.json
metal_candidates_v3.tsv
```

## Regla

```text
tier / candidate_class ≠ función demostrada
P2Rank/fpocket = geometría
BioMetAll/LMetalSite = predicción
PASSer/AlloPred = prior
```

## Herramientas y bases de datos

P2Rank, fpocket, EnzyMM/M-CSA, MetalPDB, BioLiP3, UniProt, BioMetAll,
LMetalSite, PASSer, AlloPred. Licencias y límites:
[`CREDITOS.md`](../../CREDITOS.md) y
[`POCKET_EVIDENCE_CONTRACT.md`](../../docs/POCKET_EVIDENCE_CONTRACT.md).

## Benchmark

Estado `partial`; no hay gold bacteriano de función por bolsillo. Se reportan
cobertura y tiers, no F1 universal.

## Límite

- La cobertura es de bolsillos del proyecto, no de todos los genomas.
- Varias fuentes externas no son redistribuibles.
- Un bolsillo puede ser interfaz, cavidad o artefacto.

<!-- auto:contract:start -->

## Contrato del módulo (generado)

> Generado por `tools/modules/docgen.py` a partir de `module.py`, `modules/artifacts.py`, `provenance/sources.tsv` y `benchmarks/registry.tsv`.
> No editar a mano: edita el contrato y ejecuta `python3 tools/modules/docgen.py --write`.

| Campo | Valor |
|---|---|
| `id` | `pocket_evidence` |
| `name` | Evidencia de bolsillos |
| `version` | `1.0.0` |
| `scope` | `catalog` — solo catálogo precalculado; no usa especie activa. |
| `modes` | `catalog` (Catálogo) |
| `input_kind` | `None` — sin entrada de archivo: lee catálogo/proyecto o recibe `None`. |
| `deliverable` | `pocket_multievidence` |
| `experimental` | no |
| `gpu` | no |

### Entradas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `pockets` | `data/sigma/structures/pocket_candidates_enriched.tsv` | Tabla agregada de bolsillos P2Rank/fpocket del proyecto. |
| `pocket_catalysis` | `data/sigma/structures/pocket_catalytic_cross.tsv` | Cruce catalítico M-CSA/EnzyMM por bolsillo. |
| `metal_evidence` | `data/sigma/structures/pocket_metal_curated.tsv` | Evidencia curada de metales por bolsillo (MetalPDB/BioLiP/UniProt). |
| `allostery_prior` | `data/sigma/structures/pocket_allosteric_prior.tsv` | Prior alostérico PASSer/AlloPred por bolsillo. |
| `structure_identity` | `data/sigma/structures/structure_identity.tsv` | Identidad estructura↔UniProt por alineamiento global. |
| `pocket_lmetalsite` | `data/sigma/structures/pocket_lmetalsite.tsv` | Predicciones LMetalSite por bolsillo; no redistribuir modelo. |

### Salidas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `pocket_multievidence` | `data/sigma/structures/pocket_multievidence.tsv` | Evidencia multi-pista por bolsillo (catálisis/metal/alostería/ligando). |
| `pocket_metal_v3` | `data/sigma/structures/pocket_multievidence_v3.tsv` | Tiers de metal por bolsillo (v3). |

- **Principal** (`deliverable`): `pocket_multievidence`.
- **Carpeta de ejecución**: `out/pocket_evidence/<genoma>/` (o `out/pocket_evidence/` si la salida no es por genoma).
- **Manifiesto**: cada ejecución deja `run_manifest.json` con el contrato, las opciones, las entradas, las salidas, las métricas y los créditos (ver `modules/store.py`).

### Créditos

- **AlloPred (port)** (`SRC:allopred`) — integra evidencia por bolsillo (decorador `@credit`) · [https://github.com/jgreener64/allopred](https://github.com/jgreener64/allopred)
- **BioLiP3** (`SRC:biolip3`) — integra evidencia por bolsillo (decorador `@credit`) · [https://zhanggroup.org/BioLiP/](https://zhanggroup.org/BioLiP/)
- **LMetalSite** (`SRC:lmetalsite`) — integra evidencia por bolsillo (decorador `@credit`) · [http://bio-web1.nscc-gz.cn/app/lmetalsite](http://bio-web1.nscc-gz.cn/app/lmetalsite)
- **M-CSA** (`SRC:m-csa`) — integra evidencia por bolsillo (decorador `@credit`) · [https://www.ebi.ac.uk/thornton-srv/m-csa/](https://www.ebi.ac.uk/thornton-srv/m-csa/)
- **MetalPDB** (`SRC:metalpdb`) — integra evidencia por bolsillo (decorador `@credit`) · [https://metalpdb.cerm.unifi.it/](https://metalpdb.cerm.unifi.it/)
- **P2Rank** (`SRC:p2rank`) — integra evidencia por bolsillo (decorador `@credit`) · [https://github.com/rdk/p2rank](https://github.com/rdk/p2rank)
- **PASSer** (`SRC:passer`) — integra evidencia por bolsillo (decorador `@credit`) · [https://passer.smu.edu/](https://passer.smu.edu/)

### Benchmark

| Estado | Dataset | Métrica | Valor | Fuente |
|---|---|---|---|---|
| partial | 12.371 pockets | cobertura/tiers de evidencia | 72/423 metal; 275/1.767 alostería; 555/999 TF separado | `docs/POCKET_CANDIDATES_V3.md` |

### GUI

- Autodescubierto en la página **Módulos** (`modules/registry.py`); no hay registro central que editar.
- **1 opciones**: `timeout`.
- Botón de ejecución: «Integrar evidencia de bolsillos»; `input_kind=None`.

### Enlaces

- [`module.py`](module.py) — contrato y ejecución.
- [`docs/MODULE_CONTRACT.md`](../../docs/MODULE_CONTRACT.md) — plantilla y ciclo de vida de un módulo.
- [`docs/MODULE_REGISTRY.md`](../../docs/MODULE_REGISTRY.md) — registro generado (contrato + DAG).
- [`docs/CREDITS_MODULES.md`](../../docs/CREDITS_MODULES.md) — créditos por módulo y cobertura.
- [`provenance/sources.tsv`](../../provenance/sources.tsv) — registro de fuentes.

<!-- auto:contract:end -->
