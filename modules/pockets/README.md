# Bolsillos (P2Rank/fpocket) (`pockets`)

> **Última modificación:** 2026-11-27
> **Tipo:** módulo GUI · **Orden:** 41 · **Categoría:** estructura
> **Fuente de verdad del comportamiento:** [`module.py`](module.py).

## Qué hace

Detecta **cavidades geométricas** en una estructura PDB/mmCIF con P2Rank y,
opcionalmente, las compara con fpocket. Devuelve una fila por bolsillo con
residuos, score, probabilidad y descriptores de fpocket (volumen, SASA,
hidrofobicidad, carga, druggability).

No decide qué tipo de sitio es. Un bolsillo puede ser catálisis, unión de
metal, interfaz, alostería o una cavidad sin función. Esa clasificación es otro
módulo: [`pocket_metals`](../pocket_metals/README.md), y en el pipeline,
`pocket_catalytic`/`pocket_allostery`.

## Entradas

| Entrada | Obligatoria | Formato |
|---|---|---|
| Estructura | sí | `.pdb`, `.ent`, `.cif`, `.mmcif`; una o varias |
| P2Rank | sí | binario `p2rank` en PATH o `~/.local/bin` |
| fpocket | no | binario `fpocket` para descriptores y solapamiento |

## Salidas

`out/pockets/pockets.tsv`:

```text
structure  p2rank_pocket  p2rank_rank  p2rank_score  probability  residues
fpocket_id  jaccard  fpocket_score  druggability  volume  sasa_total
hydrophobicity  charge
```

`out/pockets/pockets_summary.json`: filas y conteo por estructura.

## Herramientas y bases de datos

| Recurso | Uso | Licencia | Crédito |
|---|---|---|---|
| **P2Rank** | detección de bolsillos | MIT | [Krivák & Hoksza 2018](https://doi.org/10.1186/s13321-018-0285-8) |
| **fpocket** | descriptores y comparación | MIT | [Le Guilloux et al. 2009](https://doi.org/10.1186/1471-2105-10-168) |

Detalle legal: [`CREDITOS.md`](../../CREDITOS.md).

## Cómo se ejecuta

```bash
# GUI: Módulos → Bolsillos (P2Rank/fpocket) → subir PDB/mmCIF
python -m modules --selftest pockets
```

Para el lote de estructuras del proyecto (2.187 estructuras, 12.371 bolsillos),
el CLI sigue siendo `scripts/structure/run_v4_p2rank_parallel.py` y
`scripts/sigma/105_build_pocket_dictionary.py`. Este módulo formaliza la
operación sobre una estructura nueva, no reemplaza el lote.

## Opciones

| Opción | Default | Qué controla |
|---|---|---|
| `fpocket` | `true` | compara con fpocket y añade descriptores |
| `min_score` | `0.0` | filtra por score P2Rank |
| `max_pockets` | `0` | limita bolsillos por estructura (0 = todos) |
| `timeout` | `120` | segundos por estructura |

## Límites

- Bolsillo ≠ sitio activo; P2Rank detecta geometría, no función.
- fpocket y P2Rank no coinciden en su definición de bolsillo; el `jaccard`
  mide solapamiento de residuos, no identidad.
- Estructuras AF2 con pLDDT bajo pueden dar cavidades artefactuales.
- No asigna iones metálicos ni ligandos fisiológicos.
- El lote de 400 especies se ejecuta por CLI; este módulo no lo relanza.

## Benchmark

**Estado:** `no_gold` · **Dataset:** P2Rank/fpocket · **Métrica:** geometría; sin verdad biológica · **Valor:** sin gold de sitio.

Fuente: [`docs/POCKET_DICTIONARY.md`](../../docs/POCKET_DICTIONARY.md). Registro: [`benchmarks/registry.tsv`](../../benchmarks/registry.tsv).

## Documentación relacionada

- [Metales en bolsillos](../pocket_metals/README.md)
- [Diccionario de bolsillos](../../docs/POCKET_DICTIONARY.md)
- [Pipeline de bolsillos v2](../../docs/POCKET_PIPELINE_V2.md)
- [Créditos](../../CREDITOS.md)

<!-- auto:contract:start -->

## Contrato del módulo (generado)

> Generado por `tools/modules/docgen.py` a partir de `module.py`, `modules/artifacts.py`, `provenance/sources.tsv` y `benchmarks/registry.tsv`.
> No editar a mano: edita el contrato y ejecuta `python3 tools/modules/docgen.py --write`.

| Campo | Valor |
|---|---|
| `id` | `pockets` |
| `name` | Bolsillos (P2Rank/fpocket) |
| `version` | `1.0` |
| `scope` | `species` — solo especie activa (genoma/FASTA/proteínas). |
| `modes` | `species` (Especie) |
| `input_kind` | `structure` — estructura 3D (`.pdb`, `.ent`, `.cif`, `.mmcif`), una o varias. |
| `deliverable` | `pockets` |
| `experimental` | no |
| `gpu` | no |

### Entradas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `structures` | `data/metabolism/targets/structures` | Directorio de estructuras seleccionadas/descargadas. |

### Salidas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `pockets` | `data/sigma/structures/pocket_candidates_enriched.tsv` | Tabla agregada de bolsillos P2Rank/fpocket del proyecto. |

- **Principal** (`deliverable`): `pockets`.
- **Carpeta de ejecución**: `out/pockets/<genoma>/` (o `out/pockets/` si la salida no es por genoma).
- **Manifiesto**: cada ejecución deja `run_manifest.json` con el contrato, las opciones, las entradas, las salidas, las métricas y los créditos (ver `modules/store.py`).

### Créditos

- **fpocket** (`SRC:fpocket`) — detección de bolsillos (decorador `@credit`) · [https://github.com/Discngine/fpocket](https://github.com/Discngine/fpocket)
- **P2Rank** (`SRC:p2rank`) — detección de bolsillos (decorador `@credit`) · [https://github.com/rdk/p2rank](https://github.com/rdk/p2rank)
- **PDB / wwPDB** (`SRC:pdb`) (registro de procedencia) · [https://www.wwpdb.org/](https://www.wwpdb.org/)

### Benchmark

| Estado | Dataset | Métrica | Valor | Fuente |
|---|---|---|---|---|
| no_gold | P2Rank/fpocket | geometría; sin verdad biológica | sin gold de sitio | `docs/POCKET_DICTIONARY.md` |

### GUI

- Autodescubierto en la página **Módulos** (`modules/registry.py`); no hay registro central que editar.
- **4 opciones**: `fpocket`, `min_score`, `max_pockets`, `timeout`.
- Botón de ejecución: «Detectar bolsillos»; `input_kind=structure`.

### Enlaces

- [`module.py`](module.py) — contrato y ejecución.
- [`docs/MODULE_CONTRACT.md`](../../docs/MODULE_CONTRACT.md) — plantilla y ciclo de vida de un módulo.
- [`docs/MODULE_REGISTRY.md`](../../docs/MODULE_REGISTRY.md) — registro generado (contrato + DAG).
- [`docs/CREDITS_MODULES.md`](../../docs/CREDITS_MODULES.md) — créditos por módulo y cobertura.
- [`provenance/sources.tsv`](../../provenance/sources.tsv) — registro de fuentes.

<!-- auto:contract:end -->
