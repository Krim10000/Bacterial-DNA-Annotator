# `case_template_transfer`

> **Última modificación:** 2026-12-01
> **Tipo:** integración · **Orden:** 63

Usa los casos documentados como **plantillas** para un genoma destino:

```text
TF de la plantilla
operón diana
genes
ligando/efector
```

Salida:

```text
out/case_template_transfer/<genoma>/case_instances.tsv
```

Estados:

```text
template_complete
template_partial
no_transfer
```

`template_complete` no es cierre. `motif_match` queda `no` si no se aporta una
arista TF→operón específica.

## Límite

La coincidencia por nombre/familia es débil. Para especies lejanas se necesita
un mapa de ortólogos:

```text
out/case_template_transfer/<genoma>/template_orthologs.tsv
```

## Benchmark

`partial/no_gold`. No valida unión ni regulación.

## Herramientas y bases de datos

Casos documentados y tablas locales; ver [`CREDITOS.md`](../../CREDITOS.md).

<!-- auto:contract:start -->

## Contrato del módulo (generado)

> Generado por `tools/modules/docgen.py` a partir de `module.py`, `modules/artifacts.py`, `provenance/sources.tsv` y `benchmarks/registry.tsv`.
> No editar a mano: edita el contrato y ejecuta `python3 tools/modules/docgen.py --write`.

| Campo | Valor |
|---|---|
| `id` | `case_template_transfer` |
| `name` | Transferencia de plantillas de circuitos |
| `version` | `0.1.0` |
| `scope` | `species` — solo especie activa (genoma/FASTA/proteínas). |
| `modes` | `species` (Especie) |
| `input_kind` | `genome` — id del genoma activo (lo elige la GUI). |
| `deliverable` | `case_instances` |
| `experimental` | sí |
| `gpu` | no |

### Entradas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `documented_loops` | `?` | **falta registrar o declarar la deuda**. |
| `genes` | `data/regulation/{genome}/genes.tsv` | Genes normalizados con coordenadas, hebra y producto. |
| `operons` | `data/regulation/{genome}/operons.tsv` | Operones por reglas deterministas. |
| `tf_candidates` | `data/tf_candidates/{genome}/tf_candidates.tsv` | Candidatos de factor de transcripción. |

### Salidas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `case_instances` | `?` | **falta registrar o declarar la deuda**. |

- **Principal** (`deliverable`): `case_instances`.
- **Carpeta de ejecución**: `out/case_template_transfer/<genoma>/` (o `out/case_template_transfer/` si la salida no es por genoma).
- **Manifiesto**: cada ejecución deja `run_manifest.json` con el contrato, las opciones, las entradas, las salidas, las métricas y los créditos (ver `modules/store.py`).
- **Deuda de registro**: `case_instances` son ids lógicos fuera de `data_root`; ver `docs/MODULE_CONTRACT.md`.

### Créditos

Sin fuentes externas verificables para este módulo. No se inventan créditos: la deuda está documentada en `docs/CREDITS_MODULES.md`.

### Benchmark

| Estado | Dataset | Métrica | Valor | Fuente |
|---|---|---|---|---|
| partial | documented_loops+genes/operons | plantillas | K-12 12 instancias/2 completas; Bsub 7/3 | `modules/case_template_transfer/README.md` |

### GUI

- Autodescubierto en la página **Módulos** (`modules/registry.py`); no hay registro central que editar.
- **2 opciones**: `include_partial`, `min_gene_fraction`.
- Botón de ejecución: «Transferir plantillas»; `input_kind=genome`.

### Enlaces

- [`module.py`](module.py) — contrato y ejecución.
- [`docs/MODULE_CONTRACT.md`](../../docs/MODULE_CONTRACT.md) — plantilla y ciclo de vida de un módulo.
- [`docs/MODULE_REGISTRY.md`](../../docs/MODULE_REGISTRY.md) — registro generado (contrato + DAG).
- [`docs/CREDITS_MODULES.md`](../../docs/CREDITS_MODULES.md) — créditos por módulo y cobertura.
- [`provenance/sources.tsv`](../../provenance/sources.tsv) — registro de fuentes.

<!-- auto:contract:end -->
