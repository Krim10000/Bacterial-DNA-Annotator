# Origen de replicación (oriC) (`oric`)

> **Última modificación:** 2026-11-27
> **Tipo:** módulo GUI · **Orden:** 15 · **Categoría:** genómica
> **Fuente de verdad del comportamiento:** [`module.py`](module.py) y
> `scripts/oric/`.

## Qué hace

Predice el origen de replicación de un genoma nuevo combinando ORCA (Random
Forest), GC skew, cajas DnaA/iterones y, si aportas un accession, DoriC como
verdad curada. Devuelve posición, estado (`validated`, `consensus`,
`lineage_specific`, `anomalous`, `unresolved`) y confianza.

## Entradas

| Entrada | Obligatoria | Uso |
|---|---|---|
| FASTA | sí | secuencia del genoma |
| Modelo ORCA | sí | `data/models/ORCA_RFC_model_1_4_0.pkl.gz` |
| DoriC | no | solo con `accession` conocido |

## Salidas

```text
out/oric/<genoma>.json
out/oric/oric_summary.json
```

## Herramientas y bases de datos

| Recurso | Uso | Licencia | Crédito |
|---|---|---|---|
| **ORCA / orcapy** | predicción de oriC | GPL-3.0 | [ORCA](https://github.com/linsalrob/orca) |
| **DoriC** | verdad curada | académico; licencia no explícita | [Dong et al. 2022](https://doi.org/10.1093/nar/gkab1040) |
| **pyrodigal** | CDS de partida | GPL-3.0-or-later | [Hyatt et al. 2022](https://doi.org/10.1093/bioinformatics/btac032) |

## Cómo se ejecuta

```bash
# GUI: Módulos → Origen de replicación (oriC) → subir FASTA
python -m modules --selftest oric
```

## Límites

- ORCA es un prior estadístico; no confirma un oriC experimental.
- DoriC solo se usa si el usuario aporta un accession; no se inventa.
- En linajes sin `dnaA` el estado puede ser `lineage_specific`; no es un error.
- El lote de 389 genomas se regenera con `scripts/oric/`; este módulo formaliza
  la consulta de un genoma nuevo.

## Benchmark

**Estado:** `partial` · **Dataset:** DoriC (verdad curada) · **Métrica:** estado y distancia a DoriC · **Valor:** 271 validated / 77 consensus de 400.

Fuente: [`docs/ORIC.md`](../../docs/ORIC.md). Registro: [`benchmarks/registry.tsv`](../../benchmarks/registry.tsv).

## Documentación relacionada

- [Componente oriC](../../scripts/oric/README.md)
- [oriC: estados y métricas](../../docs/ORIC.md)
- [Créditos](../../CREDITOS.md)

<!-- auto:contract:start -->

## Contrato del módulo (generado)

> Generado por `tools/modules/docgen.py` a partir de `module.py`, `modules/artifacts.py`, `provenance/sources.tsv` y `benchmarks/registry.tsv`.
> No editar a mano: edita el contrato y ejecuta `python3 tools/modules/docgen.py --write`.

| Campo | Valor |
|---|---|
| `id` | `oric` |
| `name` | Origen de replicación (oriC) |
| `version` | `1.0` |
| `scope` | `species` — solo especie activa (genoma/FASTA/proteínas). |
| `modes` | `species` (Especie) |
| `input_kind` | `fasta` — FASTA (uno o varios; `.fna`, `.fa`, `.fasta`, `.fas`, `.gz`). |
| `deliverable` | `oric_prediction` |
| `experimental` | no |
| `gpu` | no |

### Entradas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `genome` | `data/genomes/{genome}.fna` | FASTA de entrada; lo aporta el usuario y puede no estar en data_root. |
| `orca_model` | `data/models/ORCA_RFC_model_1_4_0.pkl.gz` | Modelo ORCA para predicción de oriC. |

### Salidas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `oric_prediction` | `out/<módulo>/<genoma>/ (id lógico)` | artefacto lógico sin `ArtifactSpec`; deuda declarada en `modules/artifacts.py`. |

- **Principal** (`deliverable`): `oric_prediction`.
- **Carpeta de ejecución**: `out/oric/<genoma>/` (o `out/oric/` si la salida no es por genoma).
- **Manifiesto**: cada ejecución deja `run_manifest.json` con el contrato, las opciones, las entradas, las salidas, las métricas y los créditos (ver `modules/store.py`).
- **Deuda de registro**: `oric_prediction` son ids lógicos fuera de `data_root`; ver `docs/MODULE_CONTRACT.md`.

### Créditos

- **DoriC** (`SRC:doric`) — verdad curada (decorador `@credit`) · [https://tubic.org/doric/](https://tubic.org/doric/)
- **ORCA / orcapy** (`SRC:orca`) — predicción de oriC (decorador `@credit`) · [https://github.com/linsalrob/orca](https://github.com/linsalrob/orca)
- **pyrodigal** (`SRC:pyrodigal`) — composición/skew del genoma (decorador `@credit`) · [https://github.com/althonos/pyrodigal](https://github.com/althonos/pyrodigal)
- **NCBI RefSeq / GenBank** (`SRC:ncbi`) (registro de procedencia) · [https://www.ncbi.nlm.nih.gov/](https://www.ncbi.nlm.nih.gov/)

### Benchmark

| Estado | Dataset | Métrica | Valor | Fuente |
|---|---|---|---|---|
| partial | DoriC (verdad curada) | estado y distancia a DoriC | 271 validated / 77 consensus de 400 | `docs/ORIC.md` |

### GUI

- Autodescubierto en la página **Módulos** (`modules/registry.py`); no hay registro central que editar.
- **1 opciones**: `accession`.
- Botón de ejecución: «Predecir oriC»; `input_kind=fasta`.

### Enlaces

- [`module.py`](module.py) — contrato y ejecución.
- [`docs/MODULE_CONTRACT.md`](../../docs/MODULE_CONTRACT.md) — plantilla y ciclo de vida de un módulo.
- [`docs/MODULE_REGISTRY.md`](../../docs/MODULE_REGISTRY.md) — registro generado (contrato + DAG).
- [`docs/CREDITS_MODULES.md`](../../docs/CREDITS_MODULES.md) — créditos por módulo y cobertura.
- [`provenance/sources.tsv`](../../provenance/sources.tsv) — registro de fuentes.

<!-- auto:contract:end -->
