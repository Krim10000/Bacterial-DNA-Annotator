# `genome_ir`: representación intermedia única

> **Última modificación:** 2026-12-01
> **Tipo:** módulo de integración · **Orden:** 62
> **Contrato:** [`contract.py`](contract.py) · **Adaptadores:** [`adapters.py`](adapters.py)
> **Fuente de verdad del comportamiento:** [`module.py`](module.py) y
> [`docs/GENOME_IR_REFACTOR.md`](../../docs/GENOME_IR_REFACTOR.md).

Consolida en tres tablas la representación intermedia del genoma:

```text
ir_nodes.tsv     genes, operones, TF, sigma, proteínas, reacciones,
                 metabolitos, condiciones y ambiente
ir_edges.tsv     aristas con fuente, claim, signo y estado
ir_circuits.tsv  circuitos candidatos con nodos, aristas resueltas y faltantes
```

No descubre datos nuevos: lee tablas ya publicadas y las normaliza al contrato
del IR. `strong_suspicion` no es cierre.

## Entradas

```text
data/regulation/<genoma>/genes.tsv            genes (nodos estructurales)
data/regulation/<genoma>/operons.tsv          operones (nodos estructurales)
data/regulation/<genoma>/operon_genes.tsv     operón → gen
out/regulatory_network/<genoma>/edges.tsv     conector canónico de aristas
out/control_loops/<genoma>/control_edges.tsv  aristas del grafo de control
out/control_loops/<genoma>/control_loops.tsv  caminos de los lazos CASES
out/regulatory_cycles/<genoma>/cycles.tsv     circuitos topológicos
out/regulatory_cycles/<genoma>/cycle_edges.tsv aristas exactas por ciclo
out/operon_regulator_candidates/<genoma>/theoretical_regulators.tsv
                                              candidatos teóricos TF→operón
out/case_template_transfer/<genoma>/case_instances.tsv
                                              transferencias de plantilla
```

Cada fuente expone un adaptador público `export_ir_edges(data_root, out_root,
genome)`; ver el contrato en [`adapters.py`](adapters.py). Si una tabla falta,
el IR se construye igual y lo declara en `summary.json` (`sources.<fuente>`).

## Salidas

```text
out/genome_ir/<genoma>/ir_nodes.tsv     nodos tipados (tipo:etiqueta)
out/genome_ir/<genoma>/ir_edges.tsv     aristas (clave source,target,edge_type)
out/genome_ir/<genoma>/ir_circuits.tsv  circuitos con columna edges resuelta
out/genome_ir/<genoma>/summary.json     conteos, fuentes y validación
out/genome_ir/<genoma>/run_manifest.json (lo escribe modules/store.py)
```

La columna `ir_circuits.edges` usa el formato compacto
`source->target(edge_type,sign)` separado por `;`. Un campo vacío es un dato
válido: el camino publicado por la fuente no tenía aristas en el IR y **no se
inventan**. Todas las aristas de circuito existen en `ir_edges.tsv`.

## Contrato

- `contract.py` define columnas estables, vocabulario de `edge_type`, formato
  de aristas, reglas de mezcla y validación; no conoce fuentes.
- `adapters.py` tiene una función documentada por fuente; importa el
  adaptador de cada módulo fuente de forma perezosa (sin ciclos de import).
- `module.py` solo coordina: adaptadores en orden, deduplicación de circuitos
  (misma regla histórica) y escritura. La API `build(data_root, out_root,
  genome, *, include_theoretical=True)` y `run_fn` se mantienen.
- Nodo: la primera fila fija `label`/`claim_level`/`status`; las fuentes se
  acumulan en `source`.
- Arista: clave `(source, target, edge_type)`; la primera gana. Las fuentes
  que se suman al consolidado usan `overwrite=False` y no reescriben estados.
- Circuito: `circuit_id`; el primero gana. No se recalculan número ni estado.
- La validación (`validate_ir`) comprueba unicidad, vocabulario y que toda
  arista de circuito exista en `ir_edges.tsv`.

## Estados de circuito

```text
strong_suspicion
signed_loop_candidate
candidate
incomplete
```

`strong_suspicion` no es cierre.

## Números de control (congelados)

```text
K-12         140 circuitos · 2 strong_suspicion
B. subtilis   65 circuitos · 0 strong_suspicion
```

El refactor no los cambia. El detalle de qué crece (nodos/aristas por las
fuentes que antes no entraban) está en
[`docs/GENOME_IR_REFACTOR.md`](../../docs/GENOME_IR_REFACTOR.md).

## Consumidores

- GUI: `webapp/control_view.py` prefiere `ir_circuits.tsv` + `ir_edges.tsv`;
  si no hay IR avisa y cae a las tablas legacy.
- Herramientas: `tools/regulation/loop_hypothesis_catalog.py` y
  `tools/regulation/compare_hypotheses_to_benchmark.py` aceptan
  `--source auto|ir|legacy` (por defecto `auto` prefiere IR).

## Límites

- No crea evidencia ni reescribe claims ya publicados.
- No exige cierre.
- No interpreta unión.
- Benchmark `partial/no_gold`.

## Herramientas y bases de datos

Tablas locales del proyecto; ver [`CREDITOS.md`](../../CREDITOS.md).

## Benchmark

**Estado:** `partial` / `no_gold`. Consolida tablas existentes; no mide unión
ni cierre.

<!-- auto:contract:start -->

## Contrato del módulo (generado)

> Generado por `tools/modules/docgen.py` a partir de `module.py`, `modules/artifacts.py`, `provenance/sources.tsv` y `benchmarks/registry.tsv`.
> No editar a mano: edita el contrato y ejecuta `python3 tools/modules/docgen.py --write`.

| Campo | Valor |
|---|---|
| `id` | `genome_ir` |
| `name` | GenomeIR |
| `version` | `0.2.0` |
| `scope` | `species` — solo especie activa (genoma/FASTA/proteínas). |
| `modes` | `species` (Especie) |
| `input_kind` | `genome` — id del genoma activo (lo elige la GUI). |
| `deliverable` | `ir_circuits` |
| `experimental` | sí |
| `gpu` | no |

### Entradas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `genes` | `data/regulation/{genome}/genes.tsv` | Genes normalizados con coordenadas, hebra y producto. |
| `operons` | `data/regulation/{genome}/operons.tsv` | Operones por reglas deterministas. |
| `operon_genes` | `data/regulation/{genome}/operon_genes.tsv` | Membresía gen → operón. |
| `regulatory_network` | `out/regulatory_network/<genoma>/edges.tsv` | salida lógica bajo `out_root` (sin `ArtifactSpec`). |
| `control_loops` | `?` | **falta registrar o declarar la deuda**. |
| `regulatory_cycles` | `out/regulatory_cycles/<genoma>/cycles.tsv` | salida lógica bajo `out_root` (sin `ArtifactSpec`). |
| `operon_regulator_candidates` | `?` | **falta registrar o declarar la deuda**. |
| `case_instances` | `?` | **falta registrar o declarar la deuda**. |

### Salidas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `ir_nodes` | `?` | **falta registrar o declarar la deuda**. |
| `ir_edges` | `?` | **falta registrar o declarar la deuda**. |
| `ir_circuits` | `?` | **falta registrar o declarar la deuda**. |

- **Principal** (`deliverable`): `ir_circuits`.
- **Carpeta de ejecución**: `out/genome_ir/<genoma>/` (o `out/genome_ir/` si la salida no es por genoma).
- **Manifiesto**: cada ejecución deja `run_manifest.json` con el contrato, las opciones, las entradas, las salidas, las métricas y los créditos (ver `modules/store.py`).
- **Deuda de registro**: `ir_nodes`, `ir_edges`, `ir_circuits` son ids lógicos fuera de `data_root`; ver `docs/MODULE_CONTRACT.md`.

### Créditos

Sin fuentes externas verificables para este módulo. No se inventan créditos: la deuda está documentada en `docs/CREDITS_MODULES.md`.

### Benchmark

| Estado | Dataset | Métrica | Valor | Fuente |
|---|---|---|---|---|
| partial | red/control_loops/cycles | IR y circuitos | K-12 9959 nodos/140 circuitos; Bsub 6653/65 | `modules/genome_ir/README.md` |

### GUI

- Autodescubierto en la página **Módulos** (`modules/registry.py`); no hay registro central que editar.
- **2 opciones**: `include_theoretical`, `max_nodes`.
- Botón de ejecución: «Construir GenomeIR»; `input_kind=genome`.

### Enlaces

- [`module.py`](module.py) — contrato y ejecución.
- [`docs/MODULE_CONTRACT.md`](../../docs/MODULE_CONTRACT.md) — plantilla y ciclo de vida de un módulo.
- [`docs/MODULE_REGISTRY.md`](../../docs/MODULE_REGISTRY.md) — registro generado (contrato + DAG).
- [`docs/CREDITS_MODULES.md`](../../docs/CREDITS_MODULES.md) — créditos por módulo y cobertura.
- [`provenance/sources.tsv`](../../provenance/sources.tsv) — registro de fuentes.

<!-- auto:contract:end -->
