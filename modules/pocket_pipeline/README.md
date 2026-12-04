# Pipeline de bolsillos (`pocket_pipeline`)

> **Última modificación:** 2026-11-29
> **Tipo:** módulo GUI · **Orden:** 40 · **Categoría:** estructura
> **Fuente de verdad del comportamiento:** [`module.py`](module.py).

## Qué hace

Es el **productor base** de la cadena de bolsillos. Ejecuta con `subprocess`
los scripts que ya existen en `scripts/sigma/` y verifica que cada paso deje su
tabla. No calcula una probabilidad propia, no rellena datos faltantes y no
convierte geometría en función: solo orquesta y controla.

```text
P2Rank/fpocket -> pLDDT local -> pocket_candidates -> candidates_enriched
-> EnzyMM/catalytic_cross -> PASSer/AlloPred/consensus
-> metal curado/BioMetAll -> 126/134
```

**No reemplaza** a los módulos de lectura
([`pockets`](../pockets/README.md),
[`pocket_metals`](../pocket_metals/README.md),
[`pocket_allostery`](../pocket_allostery/README.md),
[`pocket_evidence`](../pocket_evidence/README.md)): los alimenta.

## Cadena real y orden

El orden real de los scripts es `102 -> 105 -> 108 -> 109`, no el de la prosa
del contrato: 105 construye el diccionario desde P2Rank, 108 calcula el pLDDT
local y 109 une ambas tablas.

| # | Script | Comando declarado | Salida principal |
|---:|---|---|---|
| 1 | `scripts/sigma/102_p2rank_batch.py` | `--tier {tier} --jobs {jobs}` | `p2rank_tier_{tier}/pockets.tsv` |
| 2 | `scripts/sigma/105_build_pocket_dictionary.py` | `--pockets data/sigma/structures/p2rank_tier_all/pockets.tsv` | `pocket_candidates.tsv` |
| 3 | `scripts/sigma/108_local_plddt.py` | `--pockets data/sigma/structures/p2rank_tier_all/pockets.tsv` | `pocket_local_plddt.tsv` |
| 4 | `scripts/sigma/109_join_local_plddt.py` | *(sin args)* | `pocket_candidates_enriched.tsv` |
| 5 | `scripts/sigma/117_pocket_catalytic_cross.py` | *(sin args)* | `pocket_catalytic_cross.tsv` |
| 6 | `scripts/sigma/118_pocket_allosteric_passer.py` | *(sin args)* | `pocket_allosteric_prior.tsv` + `passer/` |
| 7 | `scripts/sigma/119_pocket_allosteric_allopred.py` | *(sin args)* | `pocket_allosteric_allopred.tsv` + `allopred/` |
| 8 | `scripts/sigma/120_allosteric_consensus.py` | *(sin args)* | `allosteric_consensus.tsv` |
| 9 | `scripts/sigma/125_structure_identity.py` | *(sin args)* | `structure_identity.tsv` |
| 10 | `scripts/sigma/126_pocket_multievidence.py` | *(sin args)* | `pocket_multievidence.tsv` |
| 11 | `scripts/sigma/134_pocket_metal_v3.py` | `--docs {out_root}/docs` | `pocket_multievidence_v3.tsv`, `metal_candidates_v3.tsv` |

Todos los pasos son de proyecto: el módulo se declara `scope=catalog` y
`modes=(catalog,)`; los scripts no aceptan un genoma y operan
sobre el panel completo del proyecto. El `genome` que entrega la GUI se acepta
por contrato pero se ignora y se registra en el log.

### Dos advertencias de fidelidad

1. **P2Rank y la tabla consolidada.** `102 --tier A` actualiza
   `p2rank_tier_a/pockets.tsv`, mientras que 105 y 108 leen
   `p2rank_tier_all/pockets.tsv`. La consolidada es un activo del proyecto que
   se reutiliza; el módulo no la reconstruye ni la mezcla con `tier_a`. Si está
   desactualizada, el módulo lo advierte, pero no altera los datos.
2. **134 y `docs/`.** Por defecto 134 reescribe
   `docs/POCKET_CANDIDATES_V3.md`. El módulo pasa `--docs {out_root}/docs` para
   dejar el informe en `out_root` y no tocar documentación versionada.

## Insumos que no produce esta cadena

Antes de arrancar, el módulo exige estas tablas. Si faltan, devuelve error y
**no continúa con tablas vacías**:

| Insumo | Ruta | Quién lo produce |
|---|---|---|
| EnzyMM/M-CSA | `data/sigma/structures/pocket_enzymm/enzymm.tsv` | `scripts/structure/11_enzymm_scan.py --pdb ...` (paso aparte) |
| Metal curado | `data/sigma/structures/pocket_metal_curated.tsv` | curaduría MetalPDB/BioLiP/UniProt (sin script estable en el repo) |
| BioMetAll por pocket | `data/sigma/structures/pocket_metal_predictions_by_pocket.tsv` | `.scratch/metal/run_biometall.py` + `build_predictions.py` |
| LMetalSite por pocket | `data/sigma/structures/pocket_lmetalsite.tsv` | flujo LMetalSite del proyecto |

También exige el catálogo Kaggler, `structure_features.tsv`, el panel
`pdb_panel`, `FIVE_FILTERS_1000_REVIEW.tsv`, `ALPHAFILL_HITS.tsv`,
`uniprot_sites.json`, `local_uniprot_map.tsv` y `AUTO_20MIN_SETS/AUTO_20MIN`.

## Salidas del contrato

| Artefacto | Ruta |
|---|---|
| `pockets` | `data/sigma/structures/p2rank_tier_all/pockets.tsv` |
| `pocket_candidates_enriched` | `data/sigma/structures/pocket_candidates_enriched.tsv` |
| `pocket_catalytic_cross` | `data/sigma/structures/pocket_catalytic_cross.tsv` |
| `pocket_allosteric_prior` | `data/sigma/structures/pocket_allosteric_prior.tsv` |
| `pocket_allosteric_allopred` | `data/sigma/structures/pocket_allosteric_allopred.tsv` |
| `allosteric_consensus` | `data/sigma/structures/allosteric_consensus.tsv` |
| `pocket_multievidence` | `data/sigma/structures/pocket_multievidence.tsv` |
| `pocket_metal_v3` | `data/sigma/structures/pocket_multievidence_v3.tsv` |

Además expone `pocket_candidates.tsv`, `pocket_local_plddt.tsv`,
`structure_identity.tsv`, `metal_candidates_v3.tsv` y los informes de cada
script. El resultado incluye conteos de filas y los universos observados.

## Universos separados

| Universo | Estructuras / accesiones | Pockets | En la cadena |
|---|---:|---:|---|
| Base general | 2.187 estructuras | 12.371 | sí |
| Base, `moderate` metal v3 | — | 343 | sí (subconjunto) |
| Metal BioMetAll | 72 accesiones | 423 | sí (subconjunto) |
| Alostería PASSer/AlloPred | 275 estructuras | 1.767 | sí (subconjunto) |
| **TF (555/999)** | 555 estructuras | 999 | **no** |

El universo TF 555/999 es un análisis separado (555 estructuras de candidatos
TF, 433 con pocket, 999 pockets P2Rank). Este módulo **no lo lee, no lo mezcla
y no lo presenta como base general**. Si una tabla se sale de su universo, el
resultado lo reporta como advertencia; no lo “arregla”.

## Opciones

| Opción | Default | Qué controla |
|---|---|---|
| `run_p2rank` | `true` | ejecuta 102; si es `false`, reutiliza `p2rank_tier_all` |
| `tier` | `A` | tier que actualiza 102 (`A`, `B` o `C`) |
| `jobs` | `4` | paralelismo de P2Rank (`--jobs`) |
| `timeout` | `7200` s | timeout por paso (105–134) |
| `p2rank_timeout` | `21600` s | timeout de 102, que puede tardar horas |

## Política de fallos

- **Preflight**: comprueba scripts, P2Rank, fpocket, AlloPred local, ProDy,
  `requests` y tablas base. Si algo falta, explica qué y no ejecuta nada.
- **Timeout**: cada paso tiene timeout; al vencer devuelve el paso, el comando
  y la cola de `stderr`/`stdout`.
- **Return code**: un `returncode != 0` corta la cadena y devuelve la cola del
  error. No se ignora.
- **Postcondición**: después de cada paso verifica que la tabla exista, no esté
  vacía y tenga al menos una fila de datos. Si no, corta.
- **Fallos parciales**: los resúmenes de 118/119/120/125 se leen y sus errores
  se convierten en advertencias visibles; no se ocultan.

## Herramientas y bases de datos

| Recurso | Uso en la cadena | Licencia / crédito |
|---|---|---|
| **P2Rank** | detección de pockets (102) | MIT · [Krivák & Hoksza 2018](https://doi.org/10.1186/s13321-018-0285-8) |
| **fpocket** | pockets de PASSer/AlloPred (118/119) | MIT · [Le Guilloux et al. 2009](https://doi.org/10.1186/1471-2105-10-168) |
| **EnzyMM / PyJess + M-CSA** | residuos catalíticos (117) | MIT · [EnzyMM](https://github.com/rdk/enzymm) |
| **PASSer** | prior alostérico (118) | servicio externo · [passer.smu.edu](https://passer.smu.edu) |
| **AlloPred** | prior alostérico local (119) | MIT · [Greener & Sternberg 2015](https://doi.org/10.1093/bioinformatics/btv307) |
| **MetalPDB / BioLiP / UniProt** | metal curado | uso académico; ver créditos |
| **BioMetAll** | metal geométrico débil | [insilichem/biometall](https://github.com/insilichem/biometall) |
| **LMetalSite** | metal por secuencia | ver créditos |
| **ProDy / NumPy / Requests** | dependencias de 118/119 | BSD / Apache-2.0 |

Licencias, citas y restricciones de redistribución:
[`CREDITOS.md`](../../CREDITOS.md), [`THIRD_PARTY_LICENSES.md`](../../THIRD_PARTY_LICENSES.md)
y [`DATA_NOTICE.md`](../../DATA_NOTICE.md).

## Benchmark

**Estado:** `partial` para cobertura y tiers; **`no_gold`** para función por
bolsillo. No hay gold bacteriano de función por pocket: se reportan cobertura,
tiers y convergencia de métodos, no F1 universal.

## Límite

> No confundir `Module.scope="catalog"` con `PocketStep.scope="project"`:
> el primero es el contrato del módulo; el segundo es el alcance interno de
> cada script del pipeline. Ambos significan que no se procesa un genoma aislado.
s

- Es `catalog` / `modes=(catalog,)`: no procesa un genoma aislado ni promete resultados por
  genoma. La corrida cubre el panel de 2.187 estructuras.
- 102 actualiza un tier; la tabla consolidada `p2rank_tier_all` se reutiliza y
  debe reconstruirse con el flujo de tiers si se quiere refrescar.
- 118 depende de la API externa de PASSer y 119 de ProDy/fpocket; sin red o sin
  esas dependencias, la cadena no corre.
- Un tier, un prior alostérico o un solapamiento catalítico son hipótesis, no
  confirmaciones experimentales.
- No se versionan estructuras crudas, PDB de terceros ni tablas de bases con
  licencia restrictiva. Solo se escriben tablas derivadas del proyecto.
- El catálogo `modules/artifacts.py` todavía atribuye `pockets` y
  `pocket_multievidence` a los módulos de lectura; actualizarlo queda fuera de
  este cambio para no tocar módulos existentes.

## Documentación relacionada

- [Pipeline v2](../../docs/POCKET_PIPELINE_V2.md)
- [Pipeline v3](../../docs/POCKET_PIPELINE_V3.md)
- [Diccionario de bolsillos](../../docs/POCKET_DICTIONARY.md)
- [Catálisis](../../docs/POCKET_CATALYTIC_CROSS.md)
- [Alostería](../../docs/POCKET_ALLOSTERIC.md)
- [Metal curado](../../docs/POCKET_METAL_CURATED.md)
- [Ficha del módulo en docs](../../docs/POCKET_PIPELINE_MODULE.md)

<!-- auto:contract:start -->

## Contrato del módulo (generado)

> Generado por `tools/modules/docgen.py` a partir de `module.py`, `modules/artifacts.py`, `provenance/sources.tsv` y `benchmarks/registry.tsv`.
> No editar a mano: edita el contrato y ejecuta `python3 tools/modules/docgen.py --write`.

| Campo | Valor |
|---|---|
| `id` | `pocket_pipeline` |
| `name` | Pipeline de bolsillos (productor base) |
| `version` | `1.0.0` |
| `scope` | `catalog` — solo catálogo precalculado; no usa especie activa. |
| `modes` | `catalog` (Catálogo) |
| `input_kind` | `None` — sin entrada de archivo: lee catálogo/proyecto o recibe `None`. |
| `deliverable` | `pockets` |
| `experimental` | no |
| `gpu` | no |

### Entradas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `structures` | `data/metabolism/targets/structures` | Directorio de estructuras seleccionadas/descargadas. |
| `pdb_panel` | `data/metabolism/targets/afdb_catalog.tsv` | Catálogo de estructuras AFDB/PDB para selección. |

### Salidas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `pockets` | `data/sigma/structures/pocket_candidates_enriched.tsv` | Tabla agregada de bolsillos P2Rank/fpocket del proyecto. |
| `pocket_catalysis` | `data/sigma/structures/pocket_catalytic_cross.tsv` | Cruce catalítico M-CSA/EnzyMM por bolsillo. |
| `allostery_prior` | `data/sigma/structures/pocket_allosteric_prior.tsv` | Prior alostérico PASSer/AlloPred por bolsillo. |
| `pocket_allosteric_allopred` | `data/sigma/structures/pocket_allosteric_allopred.tsv` | Prior alostérico AlloPred por bolsillo (cadena sigma 119). |
| `allosteric_consensus` | `data/sigma/structures/allosteric_consensus.tsv` | Consenso alostérico PASSer/AlloPred por bolsillo (cadena sigma 120). |
| `pocket_multievidence` | `data/sigma/structures/pocket_multievidence.tsv` | Evidencia multi-pista por bolsillo (catálisis/metal/alostería/ligando). |
| `pocket_metal_v3` | `data/sigma/structures/pocket_multievidence_v3.tsv` | Tiers de metal por bolsillo (v3). |

- **Principal** (`deliverable`): `pockets`.
- **Carpeta de ejecución**: `out/pocket_pipeline/<genoma>/` (o `out/pocket_pipeline/` si la salida no es por genoma).
- **Manifiesto**: cada ejecución deja `run_manifest.json` con el contrato, las opciones, las entradas, las salidas, las métricas y los créditos (ver `modules/store.py`).

### Créditos

- **AlloPred (port)** (`SRC:allopred`) — alostería (decorador `@credit`) · [https://github.com/jgreener64/allopred](https://github.com/jgreener64/allopred)
- **AlphaFill** (`SRC:alphafill`) — trasplante de ligandos (decorador `@credit`) · [https://github.com/PDB-REDO/alphafill](https://github.com/PDB-REDO/alphafill)
- **BioLiP3** (`SRC:biolip3`) — metal y ligandos (decorador `@credit`) · [https://zhanggroup.org/BioLiP/](https://zhanggroup.org/BioLiP/)
- **BioMetAll** (`SRC:biometall`) — metal y ligandos (decorador `@credit`) · [https://github.com/insilichem/biometall](https://github.com/insilichem/biometall)
- **EnzyMM / PyJess** (`SRC:enzymm`) — catálisis (decorador `@credit`) · [https://github.com/rdk/enzymm](https://github.com/rdk/enzymm)
- **fpocket** (`SRC:fpocket`) — bolsillos (decorador `@credit`) · [https://github.com/Discngine/fpocket](https://github.com/Discngine/fpocket)
- **LMetalSite** (`SRC:lmetalsite`) — metal y ligandos (decorador `@credit`) · [http://bio-web1.nscc-gz.cn/app/lmetalsite](http://bio-web1.nscc-gz.cn/app/lmetalsite)
- **M-CSA** (`SRC:m-csa`) — catálisis (decorador `@credit`) · [https://www.ebi.ac.uk/thornton-srv/m-csa/](https://www.ebi.ac.uk/thornton-srv/m-csa/)
- **MetalPDB** (`SRC:metalpdb`) — metal y ligandos (decorador `@credit`) · [https://metalpdb.cerm.unifi.it/](https://metalpdb.cerm.unifi.it/)
- **P2Rank** (`SRC:p2rank`) — bolsillos (decorador `@credit`) · [https://github.com/rdk/p2rank](https://github.com/rdk/p2rank)
- **PASSer** (`SRC:passer`) — alostería (decorador `@credit`) · [https://passer.smu.edu/](https://passer.smu.edu/)
- **UniProt / Swiss-Prot** (`SRC:uniprot`) — metal y ligandos (decorador `@credit`) · [https://www.uniprot.org/](https://www.uniprot.org/)

### Benchmark

| Estado | Dataset | Métrica | Valor | Fuente |
|---|---|---|---|---|
| partial | 2.187 estructuras/12.371 pockets | cadena base de pockets | contrato; 72/423 metal, 275/1.767 alostería; TF555 separado | `docs/POCKET_PIPELINE_V2.md` |

### GUI

- Autodescubierto en la página **Módulos** (`modules/registry.py`); no hay registro central que editar.
- **5 opciones**: `run_p2rank`, `tier`, `jobs`, `timeout`, `p2rank_timeout`.
- Botón de ejecución: «Ejecutar cadena de bolsillos»; `input_kind=None`.

### Enlaces

- [`module.py`](module.py) — contrato y ejecución.
- [`docs/MODULE_CONTRACT.md`](../../docs/MODULE_CONTRACT.md) — plantilla y ciclo de vida de un módulo.
- [`docs/MODULE_REGISTRY.md`](../../docs/MODULE_REGISTRY.md) — registro generado (contrato + DAG).
- [`docs/CREDITS_MODULES.md`](../../docs/CREDITS_MODULES.md) — créditos por módulo y cobertura.
- [`provenance/sources.tsv`](../../provenance/sources.tsv) — registro de fuentes.

<!-- auto:contract:end -->
