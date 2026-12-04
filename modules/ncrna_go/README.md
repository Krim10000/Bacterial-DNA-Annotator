# GO ARN (`ncrna_go`)

> **Última modificación:** 2026-11-27
> **Tipo:** módulo GUI · **Orden:** 29 · **Categoría:** anotación
> **Fuente de verdad del comportamiento:** [`module.py`](module.py) y
> `webapp/ncrna_go.py`.

## Qué hace

Anota GO para **rRNA, tRNA y ncRNA** a partir de las features de ARN ya
detectadas (Infernal/cmsearch, tRNAscan-SE) y del tipo/Rfam de cada una. Es
independiente de proteína: no usa accesión UniProt ni ortología.

Términos que asigna:

| Tipo | GO | Aspecto |
|---|---|---|
| rRNA | `GO:0005840` ribosome | CC |
| rRNA | `GO:0003735` structural constituent of ribosome | MF |
| rRNA | `GO:0006412` translation | BP |
| tRNA | `GO:0006412` translation | BP |
| tRNA | `GO:0006399` tRNA metabolic process | BP |
| ncRNA con Rfam | p. ej. `RF00011` → `GO:0001682` | BP |

ncRNA sin Rfam conocido **no recibe GO**: queda `no_data`.

## Entradas

| Entrada | Ruta | Uso |
|---|---|---|
| GFF de anotación | `data/annotations*` o `data/regulation/` | features tRNA/rRNA/ncRNA |
| Salida ncRNA | `results/<genoma>/<genoma>.ncrna.tsv` | tipo y Rfam |
| Modelos Rfam | `rfam_models/bac_ncRNA.cm`, `bac_rRNA.cm` | búsqueda |
| GBFF | K-12 y referencias | respaldo de features |

## Salidas

```text
out/ncrna_go/<genoma>/ncrna_go.tsv
out/ncrna_go/<genoma>/ncrna_summary.json
```

## Herramientas y bases de datos

| Recurso | Uso | Licencia | Crédito |
|---|---|---|---|
| **Infernal / cmsearch** | búsqueda de ncRNA | BSD-3-Clause | [Nawrocki & Eddy 2013](https://doi.org/10.1093/bioinformatics/btt509) |
| **Rfam** | modelos y familias de ncRNA | CC0 | [Rfam 15](https://doi.org/10.1093/nar/gkad1078) |
| **tRNAscan-SE** | tRNA | GPL-3.0 | [Chan & Lowe 2019](https://doi.org/10.1093/nar/gky1007) |
| **Gene Ontology** | términos asignados | CC BY 4.0 | [GO Consortium 2023](https://doi.org/10.1093/nar/gkac1009) |

## Cómo se ejecuta

```bash
# GUI: Módulos → GO ARN → Anotar GO ARN
python -m modules --selftest ncrna_go
```

## Límites

- La asignación es por tipo de feature/Rfam, no experimental.
- Un ncRNA sin Rfam conocido queda fuera; no se inventa una familia.
- No sustituye la curación de Rfam ni la verificación de estructura.
- La cobertura depende de que la anotación de ARN se haya ejecutado antes.

## Benchmark

**Estado:** `no_gold` · **Dataset:** features Rfam/tipo · **Métrica:** cobertura GO de ARN · **Valor:** sin gold experimental.

Fuente: [`docs/NCRNA_GO.md`](../../docs/NCRNA_GO.md). Registro: [`benchmarks/registry.tsv`](../../benchmarks/registry.tsv).

## Documentación relacionada

- [GO ARN (detalle)](../../docs/NCRNA_GO.md)
- [ARN y oriC](../../docs/RNA_AND_ORIC.md)
- [Módulos](../README.md)
- [Créditos](../../CREDITOS.md)

<!-- auto:contract:start -->

## Contrato del módulo (generado)

> Generado por `tools/modules/docgen.py` a partir de `module.py`, `modules/artifacts.py`, `provenance/sources.tsv` y `benchmarks/registry.tsv`.
> No editar a mano: edita el contrato y ejecuta `python3 tools/modules/docgen.py --write`.

| Campo | Valor |
|---|---|
| `id` | `ncrna_go` |
| `name` | GO ARN |
| `version` | `1.0` |
| `scope` | `reference_species` — especie activa + referencia/modelo externo. |
| `modes` | `species` (Especie) |
| `input_kind` | `genome` — id del genoma activo (lo elige la GUI). |
| `deliverable` | `ncrna_go` |
| `experimental` | no |
| `gpu` | no |

### Entradas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `genome_annotation` | `data/annotations_ab_initio/{genome}/annotation.gff3` | GFF3 de CDS/tRNA/rRNA/ORFs de la anotación ab initio. |
| `genes` | `data/regulation/{genome}/genes.tsv` | Genes normalizados con coordenadas, hebra y producto. |
| `go_ontology` | `data/labels/external/go/go.obo` | Ontología GO local (go.obo). |
| `go_rfam2go` | `data/labels/external/go/rfam2go` | Mapa Rfam2GO para GO de ncRNA. |

### Salidas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `ncrna_go` | `data/labels/ncrna_go/{genome}/ncrna_go.tsv` | GO de rRNA/tRNA/ncRNA desde Rfam2GO. |

- **Principal** (`deliverable`): `ncrna_go`.
- **Carpeta de ejecución**: `out/ncrna_go/<genoma>/` (o `out/ncrna_go/` si la salida no es por genoma).
- **Manifiesto**: cada ejecución deja `run_manifest.json` con el contrato, las opciones, las entradas, las salidas, las métricas y los créditos (ver `modules/store.py`).

### Créditos

- **Gene Ontology** (`SRC:go`) — términos GO (decorador `@credit`) · [https://geneontology.org/](https://geneontology.org/)
- **GOA / UniProt-GOA** (`SRC:goa`) — términos GO (decorador `@credit`) · [https://www.ebi.ac.uk/GOA/](https://www.ebi.ac.uk/GOA/)
- **Infernal** (`SRC:infernal`) — ncRNA contra Rfam (decorador `@credit`) · [http://eddylab.org/infernal/](http://eddylab.org/infernal/)
- **Rfam** (`SRC:rfam`) — ncRNA contra Rfam (decorador `@credit`) · [https://rfam.org/](https://rfam.org/)
- **tRNAscan-SE** (`SRC:trnascan`) — ncRNA contra Rfam (decorador `@credit`) · [https://github.com/UCSC-LoweLab/tRNAscan-SE](https://github.com/UCSC-LoweLab/tRNAscan-SE)

### Benchmark

| Estado | Dataset | Métrica | Valor | Fuente |
|---|---|---|---|---|
| no_gold | features Rfam/tipo | cobertura GO de ARN | sin gold experimental | `docs/NCRNA_GO.md` |

### GUI

- Autodescubierto en la página **Módulos** (`modules/registry.py`); no hay registro central que editar.
- **0 opciones**: sin opciones.
- Botón de ejecución: «Anotar GO ARN»; `input_kind=genome`.

### Enlaces

- [`module.py`](module.py) — contrato y ejecución.
- [`docs/MODULE_CONTRACT.md`](../../docs/MODULE_CONTRACT.md) — plantilla y ciclo de vida de un módulo.
- [`docs/MODULE_REGISTRY.md`](../../docs/MODULE_REGISTRY.md) — registro generado (contrato + DAG).
- [`docs/CREDITS_MODULES.md`](../../docs/CREDITS_MODULES.md) — créditos por módulo y cobertura.
- [`provenance/sources.tsv`](../../provenance/sources.tsv) — registro de fuentes.

<!-- auto:contract:end -->
