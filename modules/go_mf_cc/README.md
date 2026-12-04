# GO MF/CC (`go_mf_cc`)

> **Última modificación:** 2026-11-27
> **Tipo:** módulo GUI · **Orden:** 31 · **Categoría:** anotación
> **Fuente de verdad del comportamiento:** [`module.py`](module.py) y
> `webapp/go_mf_cc.py`.

## Qué hace

Anota **Molecular Function (MF)** y **Cellular Component (CC)** a partir de la
accesión UniProt de cada proteína. La transferencia es por accesión, no por
ortología: si la proteína del genoma nuevo tiene una accesión con anotaciones
GO, se usan esas anotaciones.

No inventa MF/CC cuando no hay accesión o no hay GO: escribe `no_data`.

## Entradas

| Entrada | Ruta | Uso |
|---|---|---|
| Genes con accesión | `data/regulation/<genoma>/genes.tsv` | columna `acc` |
| GOA por código de evidencia | `data/labels/external/goa/by_code/*.gaf.gz` | anotaciones MF/CC |
| Ontología | `data/labels/external/go/go-basic.obo` | nombres y jerarquía |

## Salidas

```text
out/go_mf_cc/<genoma>/gene_go.tsv
out/go_mf_cc/<genoma>/go_summary.json
```

`gene_go.tsv` incluye `genome, gene_id, gene_name, acc, go_id, go_name, aspect,
namespace, evidence, source, confidence`.

## Herramientas y bases de datos

| Recurso | Uso | Licencia | Crédito |
|---|---|---|---|
| **Gene Ontology** | términos y jerarquía | CC BY 4.0 | [GO Consortium 2023](https://doi.org/10.1093/nar/gkac1009) |
| **GOA / UniProt-GOA** | anotaciones por accesión y código ECO | CC BY 4.0 | [UniProt-GOA](https://www.ebi.ac.uk/GOA/) |
| **UniProt** | accesiones y nombres | CC BY 4.0 | [UniProt 2025](https://doi.org/10.1093/nar/gkae1010) |

## Cómo se ejecuta

```bash
# GUI: Módulos → GO MF/CC → Anotar GO MF/CC
python -m modules --selftest go_mf_cc
```

## Límites

- Es transferencia por accesión: no es ortología ni prueba experimental.
- Si la accesión no existe o no tiene GO, el gen queda `no_data`.
- No se infiere BP desde MF/CC aquí; para eso está `go_bp`.
- La calidad depende del código de evidencia; IEA no equivale a experimental.

## Benchmark

**Estado:** `partial` · **Dataset:** GOA por accesión · **Métrica:** cobertura de MF/CC · **Valor:** sin gold independiente.

Fuente: [`docs/GO_MF_CC.md`](../../docs/GO_MF_CC.md). Registro: [`benchmarks/registry.tsv`](../../benchmarks/registry.tsv).

## Documentación relacionada

- [GO MF/CC (detalle)](../../docs/GO_MF_CC.md)
- [Cobertura GOA](../../docs/GOA_COVERAGE.md)
- [Módulos](../README.md)
- [Créditos](../../CREDITOS.md)

<!-- auto:contract:start -->

## Contrato del módulo (generado)

> Generado por `tools/modules/docgen.py` a partir de `module.py`, `modules/artifacts.py`, `provenance/sources.tsv` y `benchmarks/registry.tsv`.
> No editar a mano: edita el contrato y ejecuta `python3 tools/modules/docgen.py --write`.

| Campo | Valor |
|---|---|
| `id` | `go_mf_cc` |
| `name` | GO MF/CC |
| `version` | `1.0` |
| `scope` | `reference_species` — especie activa + referencia/modelo externo. |
| `modes` | `species` (Especie) |
| `input_kind` | `genome` — id del genoma activo (lo elige la GUI). |
| `deliverable` | `go_mf_cc` |
| `experimental` | no |
| `gpu` | no |

### Entradas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `genes` | `data/regulation/{genome}/genes.tsv` | Genes normalizados con coordenadas, hebra y producto. |
| `go_mf_cc_index` | `data/labels/go_mf_cc/goa.sqlite` | Índice SQLite GOA para GO MF/CC; opcional (sin él la salida queda vacía). |

### Salidas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `go_mf_cc` | `data/labels/go_mf_cc/{genome}/gene_go.tsv` | GO MF/CC por gen. |

- **Principal** (`deliverable`): `go_mf_cc`.
- **Carpeta de ejecución**: `out/go_mf_cc/<genoma>/` (o `out/go_mf_cc/` si la salida no es por genoma).
- **Manifiesto**: cada ejecución deja `run_manifest.json` con el contrato, las opciones, las entradas, las salidas, las métricas y los créditos (ver `modules/store.py`).

### Créditos

- **Gene Ontology** (`SRC:go`) — ontología y anotaciones (decorador `@credit`) · [https://geneontology.org/](https://geneontology.org/)
- **GOA / UniProt-GOA** (`SRC:goa`) — ontología y anotaciones (decorador `@credit`) · [https://www.ebi.ac.uk/GOA/](https://www.ebi.ac.uk/GOA/)
- **UniProt / Swiss-Prot** (`SRC:uniprot`) — ontología y anotaciones (decorador `@credit`) · [https://www.uniprot.org/](https://www.uniprot.org/)

### Benchmark

| Estado | Dataset | Métrica | Valor | Fuente |
|---|---|---|---|---|
| partial | GOA por accesión | cobertura de MF/CC | sin gold independiente | `docs/GO_MF_CC.md` |

### GUI

- Autodescubierto en la página **Módulos** (`modules/registry.py`); no hay registro central que editar.
- **0 opciones**: sin opciones.
- Botón de ejecución: «Anotar GO MF/CC»; `input_kind=genome`.

### Enlaces

- [`module.py`](module.py) — contrato y ejecución.
- [`docs/MODULE_CONTRACT.md`](../../docs/MODULE_CONTRACT.md) — plantilla y ciclo de vida de un módulo.
- [`docs/MODULE_REGISTRY.md`](../../docs/MODULE_REGISTRY.md) — registro generado (contrato + DAG).
- [`docs/CREDITS_MODULES.md`](../../docs/CREDITS_MODULES.md) — créditos por módulo y cobertura.
- [`provenance/sources.tsv`](../../provenance/sources.tsv) — registro de fuentes.

<!-- auto:contract:end -->
