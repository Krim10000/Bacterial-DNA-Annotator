# ARN ribosómico (rRNA) (`rrna`)

> **Última modificación:** 2026-11-27
> **Tipo:** módulo GUI · **Orden:** 11 · **Categoría:** anotación
> **Fuente de verdad del comportamiento:** [`module.py`](module.py) y
> `webapp/rrna_calling.py`.

## Qué hace

Llama 16S/23S/5S con **Infernal/cmsearch** contra modelos Rfam locales y usa
**barrnap** como respaldo. Declara la herramienta, la estrategia y el motivo si
no hay features. Es la misma llamada que usa `annotation`, pero como módulo
pequeño e independiente.

## Entradas

| Entrada | Obligatoria | Uso |
|---|---|---|
| FASTA | sí | secuencia |
| `data/rfam_models/bac_rRNA.cm` | recomendada | modelos Rfam |
| `cmsearch` o `barrnap` | sí (uno) | motor de búsqueda |

## Salidas

```text
out/rrna/rrna.tsv
out/rrna/rrna_summary.json
```

## Herramientas y bases de datos

| Recurso | Uso | Licencia | Crédito |
|---|---|---|---|
| **Infernal / cmsearch** | búsqueda de rRNA | BSD-3-Clause | [Nawrocki & Eddy 2013](https://doi.org/10.1093/bioinformatics/btt509) |
| **Rfam** | modelos 16S/23S/5S | CC0 | [Rfam 15](https://doi.org/10.1093/nar/gkad1078) |
| **barrnap** | respaldo | GPL-3.0-or-later | [Seemann](https://github.com/tseemann/barrnap) |

## Cómo se ejecuta

```bash
# GUI: Módulos → ARN ribosómico (rRNA) → subir FASTA
python -m modules --selftest rrna
```

## Opciones

| Opción | Default | Qué controla |
|---|---|---|
| `strategy` | `recall` | `recall` (copias), `balanced`, `exact` (bordes), `fast` |
| `cpu` | `2` | hilos de cmsearch |

## Límites

- `recall` prioriza copias sobre bordes exactos; para bordes usa `exact`.
- rRNA duplicado o parcial se declara; no se fuerza un conteo.
- No infiere función más allá del tipo de rRNA.
- No sustituye la curación de Rfam ni la verificación experimental.

## Benchmark

**Estado:** `partial` · **Dataset:** genomas de referencia RefSeq · **Métrica:** coordenadas/conteos 16S/23S/5S · **Valor:** paridad por clase.

Fuente: [`docs/ANNOTATION_PARITY.md`](../../docs/ANNOTATION_PARITY.md). Registro: [`benchmarks/registry.tsv`](../../benchmarks/registry.tsv).

## Documentación relacionada

- [Componente rRNA](../../scripts/rrna/README.md)
- [ARN y oriC](../../docs/RNA_AND_ORIC.md)
- [GO ARN](../ncrna_go/README.md)
- [Créditos](../../CREDITOS.md)

<!-- auto:contract:start -->

## Contrato del módulo (generado)

> Generado por `tools/modules/docgen.py` a partir de `module.py`, `modules/artifacts.py`, `provenance/sources.tsv` y `benchmarks/registry.tsv`.
> No editar a mano: edita el contrato y ejecuta `python3 tools/modules/docgen.py --write`.

| Campo | Valor |
|---|---|
| `id` | `rrna` |
| `name` | ARN ribosómico (rRNA) |
| `version` | `1.0` |
| `scope` | `species` — solo especie activa (genoma/FASTA/proteínas). |
| `modes` | `species` (Especie) |
| `input_kind` | `fasta` — FASTA (uno o varios; `.fna`, `.fa`, `.fasta`, `.fas`, `.gz`). |
| `deliverable` | `rrna_features` |
| `experimental` | no |
| `gpu` | no |

### Entradas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `genome` | `data/genomes/{genome}.fna` | FASTA de entrada; lo aporta el usuario y puede no estar en data_root. |
| `rfam_rrna_model` | `data/rfam_models/bac_rRNA.cm` | Modelo Infernal/Rfam de rRNA bacteriano. |

### Salidas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `rrna_features` | `out/<módulo>/<genoma>/ (id lógico)` | artefacto lógico sin `ArtifactSpec`; deuda declarada en `modules/artifacts.py`. |

- **Principal** (`deliverable`): `rrna_features`.
- **Carpeta de ejecución**: `out/rrna/<genoma>/` (o `out/rrna/` si la salida no es por genoma).
- **Manifiesto**: cada ejecución deja `run_manifest.json` con el contrato, las opciones, las entradas, las salidas, las métricas y los créditos (ver `modules/store.py`).
- **Deuda de registro**: `rrna_features` son ids lógicos fuera de `data_root`; ver `docs/MODULE_CONTRACT.md`.

### Créditos

- **barrnap** (`SRC:barrnap`) — detección de rRNA contra Rfam (decorador `@credit`) · [https://github.com/tseemann/barrnap](https://github.com/tseemann/barrnap)
- **Infernal** (`SRC:infernal`) — detección de rRNA contra Rfam (decorador `@credit`) · [http://eddylab.org/infernal/](http://eddylab.org/infernal/)
- **Rfam** (`SRC:rfam`) — detección de rRNA contra Rfam (decorador `@credit`) · [https://rfam.org/](https://rfam.org/)
- **NCBI RefSeq / GenBank** (`SRC:ncbi`) (registro de procedencia) · [https://www.ncbi.nlm.nih.gov/](https://www.ncbi.nlm.nih.gov/)
- **pyrodigal** (`SRC:pyrodigal`) (registro de procedencia) · [https://github.com/althonos/pyrodigal](https://github.com/althonos/pyrodigal)

### Benchmark

| Estado | Dataset | Métrica | Valor | Fuente |
|---|---|---|---|---|
| partial | genomas de referencia RefSeq | coordenadas/conteos 16S/23S/5S | paridad por clase | `docs/ANNOTATION_PARITY.md` |

### GUI

- Autodescubierto en la página **Módulos** (`modules/registry.py`); no hay registro central que editar.
- **2 opciones**: `strategy`, `cpu`.
- Botón de ejecución: «Anotar rRNA»; `input_kind=fasta`.

### Enlaces

- [`module.py`](module.py) — contrato y ejecución.
- [`docs/MODULE_CONTRACT.md`](../../docs/MODULE_CONTRACT.md) — plantilla y ciclo de vida de un módulo.
- [`docs/MODULE_REGISTRY.md`](../../docs/MODULE_REGISTRY.md) — registro generado (contrato + DAG).
- [`docs/CREDITS_MODULES.md`](../../docs/CREDITS_MODULES.md) — créditos por módulo y cobertura.
- [`provenance/sources.tsv`](../../provenance/sources.tsv) — registro de fuentes.

<!-- auto:contract:end -->
