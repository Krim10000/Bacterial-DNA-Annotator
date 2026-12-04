# Aristas de transporte (`transport_edges`)

> **Última modificación:** 2026-11-29
> **Tipo:** módulo GUI · **Orden:** 81 · **Categoría:** metabolismo
> **Alcance:** `catalog_species` · **Modos:** `catalog`, `species`
> **Fuente de verdad del comportamiento:** [`module.py`](module.py).

## Qué hace

Publica, para un genoma, las aristas de **transporte/importe de metabolitos**
que ya están respaldadas por las tablas del proyecto, para que un consumidor
(por ejemplo `regulatory_cycles`) las reutilice **sin recalcular**:

```text
data/metabolism/transport*.tsv                  evidencia por genoma/metabolito
data/metabolism/transport_t1/ref/chebi_transport_rhea.tsv
                                                 ChEBI → Rhea de transporte
data/metabolism/transport_t1/ref/rhea2acc_transport.tsv
                                                 Rhea → accesión/organismo
data/metabolism/tsv/chebiId_name.tsv             ChEBI → nombre (opcional)
data/regulation/<genoma>/genes.tsv               accesión → gen/proteína local
out/effector_consensus/<genoma>/tf_effector_edges.tsv
                                                 efectores condition/import
        │
        ▼
out/transport_edges/<genoma>/transport_edges.tsv
out/transport_edges/<genoma>/summary.json
```

No se inventa un transportador ni una dirección. Si no hay evidencia aplicable,
la fila queda `not_checked`; si la evidencia es negativa, se conserva
`no_transport`.

## Reglas de evidencia

| Nivel | Evidencia | Estado publicado | ¿Permite `import`? |
|---|---|---|---|
| T1 | `t1_bacterial` / `imported` / homólogo aceptado | `transport_reviewed` | sí, con `effector_type=import` |
| T1 revisión | `t1_review` (eucariota o baja identidad) | `transport_review` | no |
| T2 | `transport_reaction_only`: existe reacción Rhea de transporte | `transport_reaction_only` | no |
| T3 | `no_transport` / `not_found` | `no_transport` | no |
| sin cobertura | no hay tabla aplicable | `not_checked` | no |

- Una tabla con columna `genome` solo se aplica a ese genoma.
- `chebi_transport_rhea.tsv` es **global**: aporta la reacción de transporte,
  no un transportador local.
- `rhea2acc_transport.tsv` se usa para mapear una reacción a una accesión; el
  gen local solo se asigna si la accesión coincide **exactamente** con
  `genes.tsv`.
- La dirección no se deduce de una tabla que no la declara. Solo T1 +
  `effector_type=import` produce `direction=import`; el resto es `transport`
  (evidencia presente) o `unknown` (sin evidencia).
- `effector_type=condition` se publica como contexto de condición; su
  transporte no se inventa.

## Entradas

| Entrada | Ruta real | Obligatoria | Uso |
|---|---|---|---|
| Tablas de transporte | `data/metabolism/transport*.tsv` | sí (al menos una) | evidencia por genoma: estado, Rhea, transportador, `tier` |
| ChEBI → Rhea | `data/metabolism/transport_t1/ref/chebi_transport_rhea.tsv` | no | reacción de transporte global |
| Rhea → accesión | `data/metabolism/transport_t1/ref/rhea2acc_transport.tsv` | no | mapeo a accesión local |
| Nombres ChEBI | `data/metabolism/tsv/chebiId_name.tsv` | no | nombre de metabolito |
| Genes | `data/regulation/<genoma>/genes.tsv` | sí | `acc` → `gene_id`/`gene_name` |
| Consenso de efectores | `out/effector_consensus/<genoma>/tf_effector_edges.tsv` | no | candidatos `effector_type=condition/import` |

Se leen todas las tablas `data/metabolism/transport*.tsv` existentes
(`transport_evidence.tsv`, `transport_audit.tsv`, `transport_audit2.tsv`, etc.).
Las tablas de otras especies/genomas se ignoran.

## Salida

`transport_edges.tsv` tiene exactamente estas columnas:

```text
genome, gene, protein_id, metabolite, direction, transporter,
rhea_id, source, evidence, status
```

- `gene` / `protein_id`: vacíos si la accesión del transportador no coincide con
  un gen local.
- `transporter`: accesión o identificador declarado por la tabla; si se resolvió
  por Rhea→accesión, la accesión local.
- `rhea_id`: `RHEA:<id>` cuando la evidencia declara reacción.
- `direction`: `import`, `transport`, `condition` o `unknown`.
- `status`: `transport_reviewed`, `transport_review`,
  `transport_reaction_only`, `no_transport` o `not_checked`.
- `source`: tablas de evidencia, consenso y genes usados.
- `evidence`: tipo/estado del efector, estado de transporte, `tier`, ChEBI,
  Rhea, transportador, `pident`/`qcov`/`evalue`/organismo si existen y gen
  local.

Un consumidor conservador debe aceptar como importe solo:

```text
status=transport_reviewed AND direction=import
```

`transport_reaction_only` y `transport_review` son cola de revisión; no son
transporte demostrado en el genoma.

`summary.json` declara disponibilidad de entradas, filas por tabla, conteos por
estado/dirección/fuente, transportadores mapeados, truncamiento, reglas y
límites. El bloque `benchmark` es `partial`/`no_gold`.

## API

```python
from pathlib import Path
from modules import get
from modules.base import RunContext

mod = get("transport_edges")
ctx = RunContext(Path("data"), Path("out"), mod.defaults())
result = mod.run(ctx, "ecoli_k12")
print(result.ok, result.outputs["tsv"], result.metrics)
```

Funciones reutilizables:

```python
from modules.transport_edges.module import (
    DEFAULTS, OUTPUT_COLUMNS, build_rows, load_effectors, load_evidence,
    load_genes, resolve_inputs,
)
```

- `status_fn(data_root)` exige al menos una tabla `transport*.tsv` y algún
  `genes.tsv`; el consenso de efectores y los mapas Rhea se informan en
  `detail`, pero no bloquean.
- `selftest_fn()` usa tablas temporales mínimas, sin red.
- `mode=catalog` lee la salida existente y **no recalcula**; `mode=species`
  cruza las tablas.

## Opciones

| Opción | Default | Rango | Qué controla |
|---|---:|---|---|
| `mode` | `species` | `species`/`catalog` | derivar o reutilizar la salida |
| `include_negative` | `true` | bool | emitir filas `no_transport` |
| `include_not_checked` | `true` | bool | emitir candidatos sin cobertura |
| `include_condition` | `true` | bool | emitir candidatos `condition` |
| `max_rows` | `0` | 0–1.000.000 | cota de filas; `0` = todas |

## Cómo se ejecuta

```bash
python -m modules --describe transport_edges
python -m modules --selftest transport_edges
```

Desde la GUI: **Módulos → Aristas de transporte → Construir aristas de
transporte**. Solo lee tablas; no ejecuta DIAMOND ni descarga bases. Si el
genoma no tiene consenso de efectores, publica las filas de las tablas de
transporte; si tampoco hay filas para ese genoma, falla de forma explícita.

## Herramientas y bases de datos

| Recurso | Uso en este módulo | Licencia / crédito |
|---|---|---|
| **Rhea** | reacciones de transporte y mapeo Rhea → UniProt | CC BY 4.0 · [Bansal et al. 2022](https://doi.org/10.1093/nar/gkab1016) |
| **ChEBI** | identificadores y nombres de metabolito | CC BY 4.0 · [ChEBI](https://www.ebi.ac.uk/chebi/) |
| **UniProt / Swiss-Prot** | accesiones de transportadores | CC BY 4.0 · [UniProt 2025](https://doi.org/10.1093/nar/gkae1010) |
| **TRANSPORT_LAYER del proyecto** | niveles T1/T2/T3 y tablas `transport*` | datos internos del proyecto; ver [`TRANSPORT_LAYER.md`](../../data/metabolism/TRANSPORT_LAYER.md) |
| **NCBI RefSeq / GenBank** | genes y proteínas del genoma consultado | dominio público (NCBI) |

El proyecto **no redistribuye** bases comerciales. Los créditos completos y las
licencias están en [`CREDITOS.md`](../../CREDITOS.md); las condiciones de uso,
en [`DATA_NOTICE.md`](../../DATA_NOTICE.md). El módulo no ejecuta TMHMM,
SignalP, DIAMOND ni P2Rank.

## Benchmark

**Estado:** `partial` · **Dataset:** genomas con tablas `transport*` y/o
consenso de efectores · **Métrica:** metabolitos con evidencia de transporte /
metabolitos candidatos · **Gold:** `no_gold`.

No existe un gold universal transporte→gen por genoma. La métrica mide
cobertura de evidencia declarada, no importe medido ni actividad. No se reporta
F1.

## Límites

- Las tablas no declaran dirección; solo T1 con `import` se publica como
  importe.
- `transport_reaction_only` demuestra una reacción Rhea, no un transportador
  local.
- `t1_review` puede ser un homólogo eucariota o de baja identidad; no es un
  importe demostrado.
- Una tabla que no cubre el genoma produce `not_checked`, no ausencia.
- Una accesión de otra especie no se convierte en gen local.
- No se usa expresión, localización, estructura ni flux: es evidencia de
  secuencia, no de actividad.
- El consenso de efectores no demuestra unión TF–metabolito.
- El modo catálogo no revalida las tablas: reutiliza lo escrito.
- El artefacto `transport_edges` todavía no está registrado en
  `modules/artifacts.py`; el módulo declara su producción, pero el registro del
  DAG es deuda de integración.

## Documentación relacionada

- [Contrato compartido de aristas](../../docs/METABOLIC_TRANSPORT_EDGES.md)
- [Capa de transporte del proyecto](../../data/metabolism/TRANSPORT_LAYER.md)
- [Ciclos regulatorios](../regulatory_cycles/README.md)
- [Aristas metabólicas](../metabolic_edges/README.md)
- [Alcance de módulos](../../docs/MODULE_SCOPES.md)
- [Modos de ejecución](../../docs/MODULE_MODES.md)
- [Módulos](../README.md)
- [Créditos](../../CREDITOS.md)

<!-- auto:contract:start -->

## Contrato del módulo (generado)

> Generado por `tools/modules/docgen.py` a partir de `module.py`, `modules/artifacts.py`, `provenance/sources.tsv` y `benchmarks/registry.tsv`.
> No editar a mano: edita el contrato y ejecuta `python3 tools/modules/docgen.py --write`.

| Campo | Valor |
|---|---|
| `id` | `transport_edges` |
| `name` | Aristas de transporte |
| `version` | `0.1.0` |
| `scope` | `catalog_species` — especie activa + catálogo del proyecto. |
| `modes` | `catalog` (Catálogo) · `species` (Especie) |
| `input_kind` | `genome` — id del genoma activo (lo elige la GUI). |
| `deliverable` | `transport_edges` |
| `experimental` | no |
| `gpu` | no |

### Entradas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `genes` | `data/regulation/{genome}/genes.tsv` | Genes normalizados con coordenadas, hebra y producto. |
| `effector_consensus` | `out/effector_consensus/<genoma>/tf_effector_edges.tsv` | salida lógica bajo `out_root` (sin `ArtifactSpec`). |
| `transport` | `out/<módulo>/<genoma>/ (id lógico)` | entrada lógica sin `ArtifactSpec` (deuda declarada). |

### Salidas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `transport_edges` | `out/transport_edges/<genoma>/transport_edges.tsv` | salida lógica bajo `out_root` (sin `ArtifactSpec`). |

- **Principal** (`deliverable`): `transport_edges`.
- **Carpeta de ejecución**: `out/transport_edges/<genoma>/` (o `out/transport_edges/` si la salida no es por genoma).
- **Manifiesto**: cada ejecución deja `run_manifest.json` con el contrato, las opciones, las entradas, las salidas, las métricas y los créditos (ver `modules/store.py`).

### Créditos

- **ChEBI** (`SRC:chebi`) — reacciones y metabolitos (decorador `@credit`) · [https://www.ebi.ac.uk/chebi/](https://www.ebi.ac.uk/chebi/)
- **NCBI RefSeq / GenBank** (`SRC:ncbi`) — anotación y genomas (decorador `@credit`) · [https://www.ncbi.nlm.nih.gov/](https://www.ncbi.nlm.nih.gov/)
- **Rhea** (`SRC:rhea`) — reacciones y metabolitos (decorador `@credit`) · [https://www.rhea-db.org/](https://www.rhea-db.org/)
- **UniProt / Swiss-Prot** (`SRC:uniprot`) — anotación y genomas (decorador `@credit`) · [https://www.uniprot.org/](https://www.uniprot.org/)

### Benchmark

| Estado | Dataset | Métrica | Valor | Fuente |
|---|---|---|---|---|
| partial | tablas transporte + consenso | importe/transporte | 44 aristas K-12; cobertura limitada | `docs/METABOLIC_TRANSPORT_EDGES.md` |

### GUI

- Autodescubierto en la página **Módulos** (`modules/registry.py`); no hay registro central que editar.
- **5 opciones**: `mode`, `include_negative`, `include_not_checked`, `include_condition`, `max_rows`.
- Botón de ejecución: «Construir aristas de transporte»; `input_kind=genome`.

### Enlaces

- [`module.py`](module.py) — contrato y ejecución.
- [`docs/MODULE_CONTRACT.md`](../../docs/MODULE_CONTRACT.md) — plantilla y ciclo de vida de un módulo.
- [`docs/MODULE_REGISTRY.md`](../../docs/MODULE_REGISTRY.md) — registro generado (contrato + DAG).
- [`docs/CREDITS_MODULES.md`](../../docs/CREDITS_MODULES.md) — créditos por módulo y cobertura.
- [`provenance/sources.tsv`](../../provenance/sources.tsv) — registro de fuentes.

<!-- auto:contract:end -->
