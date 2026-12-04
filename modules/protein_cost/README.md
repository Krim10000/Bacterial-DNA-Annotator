# Coste de aminoácidos (`protein_cost`)

> **Última modificación:** 2026-11-27
> **Tipo:** módulo GUI · **Orden:** 25 · **Categoría:** genómica
> **Fuente de verdad del comportamiento:** [`module.py`](module.py) y
> `scripts/genome/123_protein_cost_stats.py`.

## Qué hace

Cruza **longitud** y **coste biosintético** (~P por residuo) de cada proteína
de un proteoma, y responde el cuadro que faltaba:

| Patrón | Lectura tentativa |
|---|---|
| grande y coste normal | proteína doméstica, ya optimizada |
| pequeña y carísima | accesoria, estrés, defensa o recién adquirida |
| grande y barata | estructural o de alta abundancia |
| pequeña y barata | péptido/dominio sencillo o anotación laxa |

Es una **pista**, no una anotación. No dice qué hace la proteína. No es un
módulo de sigma: es composición del proteoma de la bacteria.

## Entradas

| Entrada | Uso |
|---|---|
| `data/annotations_ab_initio/<genoma>/proteins.faa` | proteoma deducido |
| `data/regulation/<genoma>/proteins.faa` | alternativa para K-12 |
| `protein_paths.tsv` / `genes.tsv` | etiqueta conocida/desconocida (heurística) |
| Tabla de costes | Akashi & Gojobori 2002, tabla 4 |

## Salidas

```text
out/protein_cost/<genoma>_proteins.tsv   una fila por proteína
out/protein_cost/<genoma>_grid.tsv       longitud × clase de coste
out/protein_cost/<genoma>_summary.json   estadísticos, desconocidas vs anotadas, top flags
```

## Herramientas y bases de datos

| Recurso | Uso | Licencia | Crédito |
|---|---|---|---|
| **Tabla de coste** | ~P por residuo | publicación | [Akashi & Gojobori 2002, PNAS 99:3695](https://doi.org/10.1073/pnas.052705399) |
| **NCBI RefSeq / GenBank** | proteomas de partida | datos públicos | [NCBI](https://www.ncbi.nlm.nih.gov/) |
| **pyrodigal** | CDS que generan el proteoma | GPL-3.0-or-later | [Hyatt et al. 2022](https://doi.org/10.1093/bioinformatics/btac032) |

La tabla de costes es una **fuente curada de publicación**, no una herramienta
automática. La etiqueta conocida/desconocida es una heurística declarada.

## Cómo se ejecuta

```bash
# GUI: Módulos → Coste de aminoácidos → elegir genoma
python -m modules --selftest protein_cost
```

También existe la vista **Coste de aminoácidos** en la GUI, que calcula el mapa
de densidad en memoria; el módulo produce las tablas reproducibles.

## Opciones

| Opción | Default | Qué controla |
|---|---|---|
| `detail` | `true` | guarda una fila por proteína |
| `top` | `20` | proteínas marcadas en el resumen |

## Límites

- Cobertura: 401 proteomas, 1.342.045 proteínas (cálculo del proyecto).
- El coste es un descriptor de secuencia; no mide expresión, plegado ni función.
- La comparación de coste es intra-especie (`cost_z`), no entre especies.
- La etiqueta conocida/desconocida depende de la anotación y puede estar sesgada.
- No sustituye la medición experimental de costo metabólico.

## Benchmark

**Estado:** `descriptive` · **Dataset:** 401 proteomas · **Métrica:** contraste conocidas vs desconocidas · **Valor:** Δcoste +0,53 ~P; Δlongitud -108 aa.

Fuente: [`docs/PROTEIN_COST.md`](../../docs/PROTEIN_COST.md). Registro: [`benchmarks/registry.tsv`](../../benchmarks/registry.tsv).

## Documentación relacionada

- [Perfil de coste](../../docs/PROTEIN_COST.md)
- [Vista de coste](../../webapp/protein_cost_view.py)
- [Créditos](../../CREDITOS.md)

<!-- auto:contract:start -->

## Contrato del módulo (generado)

> Generado por `tools/modules/docgen.py` a partir de `module.py`, `modules/artifacts.py`, `provenance/sources.tsv` y `benchmarks/registry.tsv`.
> No editar a mano: edita el contrato y ejecuta `python3 tools/modules/docgen.py --write`.

| Campo | Valor |
|---|---|
| `id` | `protein_cost` |
| `name` | Coste de aminoácidos |
| `version` | `1.0` |
| `scope` | `species` — solo especie activa (genoma/FASTA/proteínas). |
| `modes` | `species` (Especie) |
| `input_kind` | `genome` — id del genoma activo (lo elige la GUI). |
| `deliverable` | `protein_cost_grid` |
| `experimental` | no |
| `gpu` | no |

### Entradas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `proteins` | `data/annotations_ab_initio/{genome}/proteins.faa` | Proteoma derivado de la anotación. |

### Salidas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `protein_cost_grid` | `out/<módulo>/<genoma>/ (id lógico)` | artefacto lógico sin `ArtifactSpec`; deuda declarada en `modules/artifacts.py`. |

- **Principal** (`deliverable`): `protein_cost_grid`.
- **Carpeta de ejecución**: `out/protein_cost/<genoma>/` (o `out/protein_cost/` si la salida no es por genoma).
- **Manifiesto**: cada ejecución deja `run_manifest.json` con el contrato, las opciones, las entradas, las salidas, las métricas y los créditos (ver `modules/store.py`).
- **Deuda de registro**: `protein_cost_grid` son ids lógicos fuera de `data_root`; ver `docs/MODULE_CONTRACT.md`.

### Créditos

- **Akashi & Gojobori 2002** (`SRC:akashi-gojobori-2002`) — coste aminoacídico (decorador `@credit`) · [https://doi.org/10.1073/pnas.052705399](https://doi.org/10.1073/pnas.052705399)
- **NCBI RefSeq / GenBank** (`SRC:ncbi`) — proteomas de referencia (decorador `@credit`) · [https://www.ncbi.nlm.nih.gov/](https://www.ncbi.nlm.nih.gov/)
- **pyrodigal** (`SRC:pyrodigal`) — predicción de CDS (decorador `@credit`) · [https://github.com/althonos/pyrodigal](https://github.com/althonos/pyrodigal)

### Benchmark

| Estado | Dataset | Métrica | Valor | Fuente |
|---|---|---|---|---|
| descriptive | 401 proteomas | contraste conocidas vs desconocidas | Δcoste +0,53 ~P; Δlongitud -108 aa | `docs/PROTEIN_COST.md` |

### GUI

- Autodescubierto en la página **Módulos** (`modules/registry.py`); no hay registro central que editar.
- **2 opciones**: `detail`, `top`.
- Botón de ejecución: «Calcular coste»; `input_kind=genome`.

### Enlaces

- [`module.py`](module.py) — contrato y ejecución.
- [`docs/MODULE_CONTRACT.md`](../../docs/MODULE_CONTRACT.md) — plantilla y ciclo de vida de un módulo.
- [`docs/MODULE_REGISTRY.md`](../../docs/MODULE_REGISTRY.md) — registro generado (contrato + DAG).
- [`docs/CREDITS_MODULES.md`](../../docs/CREDITS_MODULES.md) — créditos por módulo y cobertura.
- [`provenance/sources.tsv`](../../provenance/sources.tsv) — registro de fuentes.

<!-- auto:contract:end -->
