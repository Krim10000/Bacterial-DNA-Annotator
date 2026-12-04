# GO BP (`go_bp`)

> **Última modificación:** 2026-11-27
> **Tipo:** módulo GUI · **Orden:** 33 · **Categoría:** anotación
> **Fuente de verdad del comportamiento:** [`module.py`](module.py) y
> `webapp/go_bp.py`.

## Qué hace

Propaga **Biological Process (BP)** desde MF usando la única relación oficial
permitida:

```text
MF --part_of--> BP
GO_REF:0000108 · GORULE:0000023
```

La propagación solo ocurre si el enlace `part_of` existe en `go.obo`. No se
infiere BP desde CC, EC, Rhea, KEGG ni ruta: esas rutas no tienen una relación
oficial automática.

## Entradas

| Entrada | Ruta | Uso |
|---|---|---|
| Ontología completa | `data/labels/external/go/go.obo` | enlaces inter-aspecto (`part_of`) |
| Genes | `data/regulation/<genoma>/genes.tsv` | identificadores |
| MF/CC anotados | `data/labels/go_mf_cc/<genoma>/gene_go.tsv` | términos MF de partida |

Se exige `go.obo`, no `go-basic.obo`: la versión básica elimina los enlaces
inter-aspecto y haría imposible la propagación oficial.

## Salidas

```text
out/go_bp/<genoma>/gene_bp.tsv
out/go_bp/<genoma>/bp_summary.json
```

## Herramientas y bases de datos

| Recurso | Uso | Licencia | Crédito |
|---|---|---|---|
| **Gene Ontology** | ontología y enlaces `part_of` | CC BY 4.0 | [GO Consortium 2023](https://doi.org/10.1093/nar/gkac1009) |
| **GOA / UniProt-GOA** | MF de partida | CC BY 4.0 | [UniProt-GOA](https://www.ebi.ac.uk/GOA/) |

## Cómo se ejecuta

```bash
# GUI: Módulos → GO BP → Propagar BP
python -m modules --selftest go_bp
```

## Límites

- Solo se propaga MF→BP; no hay CC→BP, EC→BP ni ruta→BP.
- Una enzima del ciclo de Krebs no justifica `GO:0006099` por sí sola.
- La cobertura depende de que exista MF previa; sin MF no hay BP.
- El código de evidencia se conserva; no se convierte IEA en experimental.

## Benchmark

**Estado:** `partial` · **Dataset:** go.obo (MF→BP) · **Métrica:** cobertura de propagación · **Valor:** sin gold independiente.

Fuente: [`docs/GO_BP.md`](../../docs/GO_BP.md). Registro: [`benchmarks/registry.tsv`](../../benchmarks/registry.tsv).

## Documentación relacionada

- [GO BP (detalle)](../../docs/GO_BP.md)
- [Transición BP](../../docs/BP_TRANSITION.md)
- [Módulos](../README.md)
- [Créditos](../../CREDITOS.md)

<!-- auto:contract:start -->

## Contrato del módulo (generado)

> Generado por `tools/modules/docgen.py` a partir de `module.py`, `modules/artifacts.py`, `provenance/sources.tsv` y `benchmarks/registry.tsv`.
> No editar a mano: edita el contrato y ejecuta `python3 tools/modules/docgen.py --write`.

| Campo | Valor |
|---|---|
| `id` | `go_bp` |
| `name` | GO BP |
| `version` | `1.0` |
| `scope` | `reference_species` — especie activa + referencia/modelo externo. |
| `modes` | `species` (Especie) |
| `input_kind` | `genome` — id del genoma activo (lo elige la GUI). |
| `deliverable` | `go_bp` |
| `experimental` | no |
| `gpu` | no |

### Entradas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `genes` | `data/regulation/{genome}/genes.tsv` | Genes normalizados con coordenadas, hebra y producto. |
| `go_mf_cc` | `data/labels/go_mf_cc/{genome}/gene_go.tsv` | GO MF/CC por gen. |
| `go_ontology` | `data/labels/external/go/go.obo` | Ontología GO local (go.obo). |

### Salidas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `go_bp` | `data/labels/go_bp/{genome}/gene_bp.tsv` | GO BP directo y propagado desde MF. |

- **Principal** (`deliverable`): `go_bp`.
- **Carpeta de ejecución**: `out/go_bp/<genoma>/` (o `out/go_bp/` si la salida no es por genoma).
- **Manifiesto**: cada ejecución deja `run_manifest.json` con el contrato, las opciones, las entradas, las salidas, las métricas y los créditos (ver `modules/store.py`).

### Créditos

- **Gene Ontology** (`SRC:go`) — ontología y anotaciones (decorador `@credit`) · [https://geneontology.org/](https://geneontology.org/)
- **GOA / UniProt-GOA** (`SRC:goa`) — ontología y anotaciones (decorador `@credit`) · [https://www.ebi.ac.uk/GOA/](https://www.ebi.ac.uk/GOA/)

### Benchmark

| Estado | Dataset | Métrica | Valor | Fuente |
|---|---|---|---|---|
| partial | go.obo (MF→BP) | cobertura de propagación | sin gold independiente | `docs/GO_BP.md` |

### GUI

- Autodescubierto en la página **Módulos** (`modules/registry.py`); no hay registro central que editar.
- **0 opciones**: sin opciones.
- Botón de ejecución: «Propagar BP»; `input_kind=genome`.

### Enlaces

- [`module.py`](module.py) — contrato y ejecución.
- [`docs/MODULE_CONTRACT.md`](../../docs/MODULE_CONTRACT.md) — plantilla y ciclo de vida de un módulo.
- [`docs/MODULE_REGISTRY.md`](../../docs/MODULE_REGISTRY.md) — registro generado (contrato + DAG).
- [`docs/CREDITS_MODULES.md`](../../docs/CREDITS_MODULES.md) — créditos por módulo y cobertura.
- [`provenance/sources.tsv`](../../provenance/sources.tsv) — registro de fuentes.

<!-- auto:contract:end -->
