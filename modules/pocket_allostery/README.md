# Alostería en bolsillos (`pocket_allostery`)

> **Última modificación:** 2026-11-27
> **Tipo:** módulo GUI · **Orden:** 43 · **Categoría:** estructura
> **Fuente de verdad del comportamiento:** [`module.py`](module.py).

## Qué hace

Cruza el prior de **PASSer**, el de **AlloPred** y el consenso estructural para
etiquetar cada bolsillo como:

| Etiqueta | Criterio |
|---|---|
| `allosteric` | PASSer y AlloPred ≥ medium y consenso `ok` |
| `allosteric_candidate` | al menos uno ≥ medium, o falta consenso fuerte |
| `weak` | solo prior low |
| `no_data` | sin prior |

No demuestra alostería: la prueba es experimental (ITC, NMR, mutagénesis,
cryo-EM). No ejecuta los predictores; lee las tablas ya calculadas.

## Entradas

| Entrada | Ruta | Uso |
|---|---|---|
| PASSer por bolsillo | `data/sigma/structures/pocket_allosteric_prior.tsv` | prior y probabilidad |
| AlloPred por bolsillo | `data/sigma/structures/pocket_allosteric_allopred.tsv` | prior y score |
| Consenso | `data/sigma/structures/allosteric_consensus.tsv` | acuerdo estructura-level |

## Salidas

```text
out/pocket_allostery/pocket_allostery.tsv
out/pocket_allostery/pocket_allostery_summary.json
```

## Herramientas y bases de datos

| Recurso | Uso | Licencia | Crédito |
|---|---|---|---|
| **PASSer** | prior alostérico (API) | servicio académico | [PASSer](https://passer.smu.edu/) |
| **AlloPred** | prior alostérico (port local) | MIT | [Greener & Sternberg 2015](https://doi.org/10.1093/bioinformatics/btv307) |
| **fpocket** | bolsillos de PASSer/AlloPred | MIT | [Le Guilloux et al. 2009](https://doi.org/10.1186/1471-2105-10-168) |
| **P2Rank** | bolsillos del proyecto | MIT | [Krivák & Hoksza 2018](https://doi.org/10.1186/s13321-018-0285-8) |
| **ASD / ASBench** | referencia alostérica | académico | [ASD](https://mdl.shsmu.edu.cn/ASD2019/) |

## Cómo se ejecuta

```bash
# GUI: Módulos → Alostería en bolsillos
python -m modules --selftest pocket_allostery
```

## Opciones

| Opción | Default | Qué controla |
|---|---|---|
| `min_prior` | `low` | filtro de presentación |
| `only_candidates` | `false` | solo `allosteric`/`candidate` |

## Límites

- Cobertura: 1.767 bolsillos con PASSer; 275 estructuras con consenso.
- Un prior alto no es alostería demostrada.
- PASSer y AlloPred usan fpocket; el mapeo a P2Rank es por solapamiento, no
  identidad.
- No hay gold alostérico bacteriano; la mayoría de la evidencia es eucariota o
  farmacológica.
- El agente de alostería/allostery conserva la investigación; este módulo solo
  expone las tablas.

## Benchmark

**Estado:** `partial` · **Dataset:** PASSer/AlloPred 275 estructuras · **Métrica:** consenso alostérico · **Valor:** 33 pockets distintos.

Fuente: [`docs/POCKET_ALLOSTERIC.md`](../../docs/POCKET_ALLOSTERIC.md). Registro: [`benchmarks/registry.tsv`](../../benchmarks/registry.tsv).

## Documentación relacionada

- [Prior alostérico](../../docs/POCKET_ALLOSTERIC.md)
- [Alostería v1](../../docs/ALOSTERIA_V1_CIERRE.md)
- [Bolsillos](../pockets/README.md)
- [Créditos](../../CREDITOS.md)

## Modos

- `catalog`: etiqueta todos los pockets del catálogo.
- `species`: filtra PASSer/AlloPred/consenso del genoma activo.
  - Si hay cache: reutiliza.
  - Si no hay cache y `allow_denovo=True` (opt-in, por defecto `False`):
    ejecuta 118/119/120 solo para ese genoma, con `max_structures`.
  - Si no hay cache y `allow_denovo=False`: bloquea.

<!-- auto:contract:start -->

## Contrato del módulo (generado)

> Generado por `tools/modules/docgen.py` a partir de `module.py`, `modules/artifacts.py`, `provenance/sources.tsv` y `benchmarks/registry.tsv`.
> No editar a mano: edita el contrato y ejecuta `python3 tools/modules/docgen.py --write`.

| Campo | Valor |
|---|---|
| `id` | `pocket_allostery` |
| `name` | Alostería en bolsillos |
| `version` | `1.0` |
| `scope` | `catalog_species` — especie activa + catálogo del proyecto. |
| `modes` | `catalog` (Catálogo) · `species` (Especie) |
| `input_kind` | `genome` — id del genoma activo (lo elige la GUI). |
| `deliverable` | `pocket_allostery_labels` |
| `experimental` | no |
| `gpu` | no |

### Entradas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `pockets` | `data/sigma/structures/pocket_candidates_enriched.tsv` | Tabla agregada de bolsillos P2Rank/fpocket del proyecto. |
| `allostery_prior` | `data/sigma/structures/pocket_allosteric_prior.tsv` | Prior alostérico PASSer/AlloPred por bolsillo. |
| `pocket_allosteric_allopred` | `data/sigma/structures/pocket_allosteric_allopred.tsv` | Prior alostérico AlloPred por bolsillo (cadena sigma 119). |
| `allosteric_consensus` | `data/sigma/structures/allosteric_consensus.tsv` | Consenso alostérico PASSer/AlloPred por bolsillo (cadena sigma 120). |

### Salidas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `pocket_allostery_labels` | `out/<módulo>/<genoma>/ (id lógico)` | artefacto lógico sin `ArtifactSpec`; deuda declarada en `modules/artifacts.py`. |

- **Principal** (`deliverable`): `pocket_allostery_labels`.
- **Carpeta de ejecución**: `out/pocket_allostery/<genoma>/` (o `out/pocket_allostery/` si la salida no es por genoma).
- **Manifiesto**: cada ejecución deja `run_manifest.json` con el contrato, las opciones, las entradas, las salidas, las métricas y los créditos (ver `modules/store.py`).
- **Deuda de registro**: `pocket_allostery_labels` son ids lógicos fuera de `data_root`; ver `docs/MODULE_CONTRACT.md`.

### Créditos

- **AlloPred (port)** (`SRC:allopred`) — alostería (decorador `@credit`) · [https://github.com/jgreener64/allopred](https://github.com/jgreener64/allopred)
- **ASD / ASBench** (`SRC:asd`) — sitios alostéricos curados (decorador `@credit`) · [https://mdl.shsmu.edu.cn/ASD2019/](https://mdl.shsmu.edu.cn/ASD2019/)
- **fpocket** (`SRC:fpocket`) — bolsillos (decorador `@credit`) · [https://github.com/Discngine/fpocket](https://github.com/Discngine/fpocket)
- **P2Rank** (`SRC:p2rank`) — bolsillos (decorador `@credit`) · [https://github.com/rdk/p2rank](https://github.com/rdk/p2rank)
- **PASSer** (`SRC:passer`) — alostería (decorador `@credit`) · [https://passer.smu.edu/](https://passer.smu.edu/)

### Benchmark

| Estado | Dataset | Métrica | Valor | Fuente |
|---|---|---|---|---|
| partial | PASSer/AlloPred 275 estructuras | consenso alostérico | 33 pockets distintos | `docs/POCKET_ALLOSTERIC.md` |

### GUI

- Autodescubierto en la página **Módulos** (`modules/registry.py`); no hay registro central que editar.
- **5 opciones**: `mode`, `min_prior`, `allow_denovo`, `max_structures`, `only_candidates`.
- Botón de ejecución: «Clasificar alostería»; `input_kind=genome`.

### Enlaces

- [`module.py`](module.py) — contrato y ejecución.
- [`docs/MODULE_CONTRACT.md`](../../docs/MODULE_CONTRACT.md) — plantilla y ciclo de vida de un módulo.
- [`docs/MODULE_REGISTRY.md`](../../docs/MODULE_REGISTRY.md) — registro generado (contrato + DAG).
- [`docs/CREDITS_MODULES.md`](../../docs/CREDITS_MODULES.md) — créditos por módulo y cobertura.
- [`provenance/sources.tsv`](../../provenance/sources.tsv) — registro de fuentes.

<!-- auto:contract:end -->
