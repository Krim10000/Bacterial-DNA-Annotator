# GO por ortología (`go_orthology`)

> **Última modificación:** 2026-11-29
> **Tipo:** módulo GUI · **Orden:** 36 · **Categoría:** anotación
> **Fuente de verdad del comportamiento:** [`module.py`](module.py) y
> [`tests/test_go_orthology.py`](../../tests/test_go_orthology.py).
> **Estado:** productor del DAG; transferencia inferida, **no** anotación
> curada local.

## Qué hace

Transfiere anotaciones **GO MF/CC** desde genomas/proteomas curados a un
proteoma nuevo. Hay dos caminos:

```text
gen nuevo ── accesión UniProt propia ──────────────► GOA (evidencia original)
         └─ sin accesión ── DIAMOND/RBH Swiss-Prot ─► GOA de la referencia
                                                      (ISS o IEA)
```

- Si el gen ya trae accesión UniProt, se conserva la anotación GOA de esa
  accesión con su evidencia original.
- Si no trae accesión, se busca el mejor hit recíproco contra Swiss-Prot y se
  transfiere el GO de la referencia con `evidence=ISS` (o `IEA` si la fuente
  era electrónica y `allow_iea=true`).
- Si no hay hit o no se pudo buscar, el gen queda `not_checked`.
- Si hay hit pero la referencia no tiene GO transferible, el gen queda
  `no_data`.

Nunca se inventa un término GO para rellenar una fila.

## Entradas

| Entrada | Ruta | Uso | Obligatoria |
|---|---|---|---|
| Proteoma | `data/annotations_ab_initio/<genoma>/proteins.faa` | secuencias y `protein_id` | una de las dos |
| Genes/accesiones | `data/regulation/<genoma>/genes.tsv` | `gene_id`, `gene_name`, `acc` | una de las dos |
| Panel GOA | `data/labels/go_mf_cc/goa.sqlite` | columnas `acc, go_id, go_name, aspect, namespace, evidence, evidence_class, source, taxon, assigned_by` | sí |
| Swiss-Prot DIAMOND | `data/db/swissprot.dmnd` | búsqueda de homólogos sin accesión | opcional |

El módulo acepta `proteins.faa` en `regulation/<genoma>/` como respaldo. No
descarga nada y no escribe en el panel GOA.

## Salidas

```text
out/go_orthology/<genoma>/go_orthology.tsv
out/go_orthology/<genoma>/go_orthology_summary.json
out/go_orthology/<genoma>/query.faa          # solo si se ejecutó DIAMOND
out/go_orthology/<genoma>/diamond_hits.tsv   # solo si se ejecutó DIAMOND
```

TSV canónico, en este orden:

```text
genome  gene_id  gene_name  protein_id  go_id  go_name  aspect  namespace
evidence  evidence_class  source  source_taxon  source_genome  identity
coverage  with_from  assignment  assigned_by
```

Los genes sin anotación se publican con **una fila vacía de GO** para que el
estado sea explícito; `n_rows` cuenta esas filas y `n_go_rows` solo las que
tienen `go_id`.

`go_orthology_summary.json` registra parámetros, rutas, estado de DIAMOND,
conteos por asignación y limitaciones. `is_local_curation` es siempre `false`.

## Asignaciones

| `assignment` | Significado | `go_id` |
|---|---|---|
| `direct` | la proteína tiene accesión propia con GOA | filas GOA originales |
| `transferred` | GO transferido por ortología/RBH | filas de la referencia |
| `not_checked` | sin accesión y sin hit utilizable, o búsqueda no disponible | vacío |
| `no_data` | se consultó pero no hay GO transferible | vacío |

`not_checked` no es un negativo: puede significar que falta DIAMOND, que el gen
no tiene secuencia o que ningún hit superó los umbrales.

## Evidencia y procedencia

| Campo | `direct` | `transferred` |
|---|---|---|
| `evidence` | código GOA original (`IDA`, `IEA`, …) | `ISS`, o `IEA` si la fuente era IEA |
| `evidence_class` | clase GOA original | `transferred` (o `electronic` para IEA) |
| `assigned_by` | el de GOA | `go_orthology` |
| `source` | GAF/fuente GOA original | GAF/fuente GOA de la referencia |
| `source_taxon` | taxón GOA | taxón del hit o de la fila GOA |
| `source_genome` | vacío | `swissprot` (o el nombre de la referencia) |
| `identity` | vacío | `pident` de DIAMOND (0–100) |
| `coverage` | vacío | fracción de la consulta alineada (0–1) |
| `with_from` | vacío | `UniProtKB:<accesión de referencia>` |

Una transferencia `ISS` **no** se convierte en evidencia experimental ni en
anotación curada local. La procedencia queda visible en la tabla, no solo en el
resumen.

## Opciones

| Opción | Default | Qué controla |
|---|---|---|
| `min_identity` | `40.0` | identidad mínima (%) del hit DIAMOND |
| `min_coverage` | `0.70` | fracción mínima de la proteína consulta alineada |
| `allow_iea` | `true` | transferir también evidencia electrónica IEA |
| `max_targets` | `5` | sujetos de referencia considerados por consulta |
| `threads` | `4` | hilos de DIAMOND |

Los filtros se aplican antes del RBH. El RBH exige que el hit sea el mejor para
la consulta **y** que la consulta sea la mejor para el sujeto.

## Herramientas y bases de datos

| Recurso | Uso | Licencia | Crédito |
|---|---|---|---|
| **Gene Ontology (GO)** | términos, aspecto y namespace | CC BY 4.0 | [GO Consortium 2023](https://doi.org/10.1093/nar/gkac1009) |
| **GOA / UniProt-GOA** | anotaciones por accesión y evidencia | CC BY 4.0 | [UniProt-GOA](https://www.ebi.ac.uk/GOA/) |
| **UniProt / Swiss-Prot** | proteínas de referencia y taxón | CC BY 4.0 | [UniProt 2025](https://doi.org/10.1093/nar/gkae1010) |
| **DIAMOND** | homología proteica y RBH | GPL-3.0 | [Buchfink et al. 2021](https://doi.org/10.1038/s41592-021-01101-x) |
| **SQLite** | panel GOA local | dominio público | [sqlite.org](https://www.sqlite.org/) |

El registro central y las licencias completas están en
[`CREDITOS.md`](../../CREDITOS.md). Este módulo no redistribuye GOA,
Swiss-Prot ni la base DIAMOND.

## Cómo se ejecuta

```bash
# GUI: Módulos → GO por ortología → Transferir GO
python -m modules --selftest go_orthology
```

Desde Python:

```python
from modules import get
from modules.base import RunContext
from pathlib import Path

mod = get("go_orthology")
ctx = RunContext(data_root=Path("data"), out_root=Path("out"),
                 config=mod.defaults())
result = mod.run(ctx, "GCF_000006685.1_ASM668v1")
```

API estable del módulo:

```text
status_fn(data_root) -> ModuleStatus
run_fn(ctx, genome) -> ModuleResult
selftest_fn() -> str
build_for_genome(data_root, genome, out_dir, config=..., diamond_hits=...)
load_go_index(db_path)
load_targets(data_root, genome)
reciprocal_best_hits(hits, max_targets=5)
run_diamond(query_faa, db_path, out_tsv, threads=..., max_targets=...)
```

`diamond_hits` permite inyectar hits en pruebas sin ejecutar DIAMOND.

## Benchmark

**Estado:** `partial` · **Gold:** `no_gold`.

No existe un gold GO universal para un genoma nuevo. GOA es una referencia
curada por especie, no una verdad independiente para el proteoma de entrada.
Por eso no se reporta precisión contra un gold: solo cobertura, estados de
asignación y trazabilidad. Ver [`docs/GO_ORTHOLOGY_METHOD.md`](../../docs/GO_ORTHOLOGY_METHOD.md)
y [`benchmarks/registry.tsv`](../../benchmarks/registry.tsv).

## Límites y TODO

- **No es anotación local curada**: es transferencia por accesión u ortología.
- Un hit RBH no demuestra función, reacción ni fenotipo; la función puede
  divergir tras la especiación.
- `IEA` es evidencia electrónica, no experimental.
- `not_checked` y `no_data` no son negativos biológicos.
- Solo se transfiere MF/CC porque el panel es MF/CC; no se propaga BP.
- La búsqueda contra **proteomas bacterianos curados** (segundo panel, además
  de Swiss-Prot) no está cableada: `TODO` definir manifiesto y DB DIAMOND.
- El artefacto `go_orthology` ya está registrado en `modules/artifacts.py`
  (`labels/go_orthology/<genoma>/go_orthology.tsv`) y el DAG lo incluye. La
  ejecución desde la GUI escribe en `out/`; no hay staging automático al árbol
  `data/` (mismo patrón que `go_mf_cc`).
- No hay gold GO universal; el benchmark es `partial`/`no_gold`.
- DIAMOND solo corre para genes sin accesión y con secuencia; los demás no se
  rebuscan.
- Si DIAMOND falla, el módulo degrada a `not_checked` y conserva las
  anotaciones directas; el error queda en el resumen.

## Documentación relacionada

- [Método de transferencia GO por ortología](../../docs/GO_ORTHOLOGY_METHOD.md)
- [GO MF/CC por accesión](../../docs/GO_MF_CC.md)
- [Módulos](../README.md)
- [Créditos](../../CREDITOS.md)

---

_Última modificación: 2026-11-29._

<!-- auto:contract:start -->

## Contrato del módulo (generado)

> Generado por `tools/modules/docgen.py` a partir de `module.py`, `modules/artifacts.py`, `provenance/sources.tsv` y `benchmarks/registry.tsv`.
> No editar a mano: edita el contrato y ejecuta `python3 tools/modules/docgen.py --write`.

| Campo | Valor |
|---|---|
| `id` | `go_orthology` |
| `name` | GO por ortología |
| `version` | `1.0.0` |
| `scope` | `catalog_species` — especie activa + catálogo del proyecto. |
| `modes` | `species` (Especie) |
| `input_kind` | `genome` — id del genoma activo (lo elige la GUI). |
| `deliverable` | `go_orthology` |
| `experimental` | no |
| `gpu` | no |

### Entradas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `proteins` | `data/annotations_ab_initio/{genome}/proteins.faa` | Proteoma derivado de la anotación. |
| `go_mf_cc_index` | `data/labels/go_mf_cc/goa.sqlite` | Índice SQLite GOA para GO MF/CC; opcional (sin él la salida queda vacía). |

### Salidas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `go_orthology` | `data/labels/go_orthology/{genome}/go_orthology.tsv` | GO transferida por accesión/ortología con evidencia ISS/IEA. |

- **Principal** (`deliverable`): `go_orthology`.
- **Carpeta de ejecución**: `out/go_orthology/<genoma>/` (o `out/go_orthology/` si la salida no es por genoma).
- **Manifiesto**: cada ejecución deja `run_manifest.json` con el contrato, las opciones, las entradas, las salidas, las métricas y los créditos (ver `modules/store.py`).

### Créditos

- **DIAMOND** (`SRC:diamond`) — homología (decorador `@credit`) · [https://github.com/bbuchfink/diamond](https://github.com/bbuchfink/diamond)
- **Gene Ontology** (`SRC:go`) — ontología y anotaciones (decorador `@credit`) · [https://geneontology.org/](https://geneontology.org/)
- **GOA / UniProt-GOA** (`SRC:goa`) — ontología y anotaciones (decorador `@credit`) · [https://www.ebi.ac.uk/GOA/](https://www.ebi.ac.uk/GOA/)
- **UniProt / Swiss-Prot** (`SRC:uniprot`) — ontología y anotaciones (decorador `@credit`) · [https://www.uniprot.org/](https://www.uniprot.org/)

### Benchmark

| Estado | Dataset | Métrica | Valor | Fuente |
|---|---|---|---|---|
| partial | K-12 y GCF_000010305 | cobertura GO directa/transferida | K-12 16.047 filas GO; GCF 4.696; transferidos 0 en esta corrida | `docs/GO_ORTHOLOGY_COVERAGE.md` |

### GUI

- Autodescubierto en la página **Módulos** (`modules/registry.py`); no hay registro central que editar.
- **5 opciones**: `min_identity`, `min_coverage`, `allow_iea`, `max_targets`, `threads`.
- Botón de ejecución: «Transferir GO»; `input_kind=genome`.

### Enlaces

- [`module.py`](module.py) — contrato y ejecución.
- [`docs/MODULE_CONTRACT.md`](../../docs/MODULE_CONTRACT.md) — plantilla y ciclo de vida de un módulo.
- [`docs/MODULE_REGISTRY.md`](../../docs/MODULE_REGISTRY.md) — registro generado (contrato + DAG).
- [`docs/CREDITS_MODULES.md`](../../docs/CREDITS_MODULES.md) — créditos por módulo y cobertura.
- [`provenance/sources.tsv`](../../provenance/sources.tsv) — registro de fuentes.

<!-- auto:contract:end -->
