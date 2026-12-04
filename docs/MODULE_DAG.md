# DAG de módulos y artefactos

> **Última modificación:** 2026-11-29
> **Qué es este archivo:** el grafo ejecutable que convierte
> `Module.consumes` / `Module.produces` en dependencias comprobables, con rutas
> por genoma y un plan que **no ejecuta nada**.
> **Código:** `modules/artifacts.py`, `modules/dag.py`
> **Pruebas:** `tests/test_module_dag.py`

## 1. Qué resuelve

El contrato de `modules/base.py` dice qué consume y qué produce cada módulo,
pero no dónde vive cada dato ni quién lo materializa. Este DAG añade:

1. un catálogo de artefactos con plantilla de ruta (`{genome}`), productor,
   obligatoriedad y descripción;
2. un registro que resuelve rutas por genoma;
3. detección de ciclos y orden topológico estable;
4. productores faltantes y artefactos no registrados;
5. `plan(genome, data_root)` y `resolve(module_id, genome, data_root)` con
   productores a ejecutar, presentes/faltantes y motivo de omisión;
6. distinción explícita entre **derived**, **external** y **gold**.

No es un orquestador: no llama a `Module.run`, no lanza subprocess, no crea
directorios y no escribe archivos. Solo consulta `Path.exists()`.

La **capa de orquestación por ramas** (lo que el usuario elige en la GUI) está
en [`modules/branches.py`](../modules/branches.py) y se documenta en
[`ORCHESTRATION.md`](ORCHESTRATION.md): las ramas eligen módulos, este DAG
resuelve sus dependencias y `modules/executor.py` ejecuta. No dupliques en una
rama el orden de dependencias que ya declara este documento.

## 2. Los 90 módulos

El DAG se construye con `modules.registry.discover()`, así que un módulo nuevo
aparece sin editar listas. La tabla fija el contrato de los **34 módulos** de
2026-11-29; `*` marca lo declarado en `Module.produces` (el resto de
producciones las aporta el catálogo). Los consumos documentados que aún no
están en `Module.consumes` viven en `DOCUMENTED_CONSUMES` y se reportan como
deuda de contrato; no se editaron los módulos existentes.

| Módulo | Consume | Produce |
|---|---|---|
| `annotation` | `genome` | `genome_annotation`, `proteins`, `functional_annotation` |
| `rrna` | `genome`, `rfam_rrna_model` | — |
| `oric` | `genome`, `orca_model` | — |
| `metabolism` | `proteins`, `swissprot_db`, `rhea_panel` | `gaps` |
| `evidence` | `gap_evidence` | — |
| `gap_evidence` | `gaps`, `proteins`, `pfam_panel` | `gap_evidence`* |
| `protein_cost` | `proteins` | — |
| `go_orthology` | `proteins`, `go_mf_cc_index` | `go_orthology`* |
| `curated_pathways` | `proteins`, `target_catalog` | `curated_pathways`* |
| `tf_candidates` | `proteins`, `genes`, `operons`, `sigma_promoters`, `functional_annotation`, `complexes`, `tf_panel` | `tf_candidates` |
| `protein_class` | `protein_class_table` | — |
| `ncrna_go` | `genome_annotation`, `genes`, `go_ontology`, `go_rfam2go` | `ncrna_go` |
| `regulation` | `genome` | `genes`, `operons`, `operon_genes`, `promoters` |
| `go_mf_cc` | `genes`, `go_mf_cc_index` | `go_mf_cc` |
| `labels` | `genes`, `operons`, `labels_external` | `labels` |
| `go_bp` | `genes`, `go_mf_cc`, `go_ontology` | `go_bp` |
| `regulon` | `operons`, `genes` | `regulon`* |
| `sigma` | `genes`, `operons`, `promoters`, `labels`, `regulondb_pwms`, `expression`, `dbtbs_pwms` | `sigma_promoters` |
| `sigma_general` | `genes`, `operons`, `promoter_pwms`, `tf_pwms` | `sigma_general_promoters`, `sigma_general_tfbs`, `sigma_general_convergence` |
| `structure` | `structure_filters` | — |
| `pockets` | `structures` | `pockets` |
| `structure_fetch` | `proteins`, `pdb_panel` | `structures`* |
| `pocket_metals` | `pockets`, `metal_evidence` | — |
| `pocket_allostery` | `pockets`, `allostery_prior` | — |
| `pocket_evidence` | `pockets`, `pocket_catalysis`, `metal_evidence`, `allostery_prior` | `pocket_multievidence`, `pocket_metal_v3` |
| `complexes` | `genome` | `complexes` |
| `gap_target` | `gaps`, `gap_evidence`, `proteins` | `gap_target`* |
| `gap_context` | `gap_target`, `operons`, `complexes` | — |
| `control_loops` | `regulon`, `sigma_promoters`, `operons`, `genes`, `tf_candidates`, `external_edges`, `regulondb_gt` | — |
| `mobile` | `mobile_typing` | — |
| `mobile_typing` | `proteins`, `pfam_panel` | `mobile_typing`* |
| `ghost` | `genome` | — |
| `taxonomy` | `taxonomy` | — |
| `taxonomy_assign` | `genome`, `refpanel` | `taxonomy`* |
| `membrane` | `genome` | `membrane` |
| `targets` | `target_map`, `target_catalog` | — |
| `target_map` | `gaps`, `target_catalog` | `target_map`* |
| `validation` | `regulondb_gt`, `dbtbs_gt` | — |

Los módulos sin artefacto de salida registrado (`rrna`, `oric`, `protein_cost`,
`evidence`, `structure`, `pocket_metals`, `pocket_allostery`, `gap_context`,
`control_loops`, `targets`, `validation`) escriben resúmenes en `out_root` o
solo leen tablas; el DAG no inventa para ellos una salida en `data_root`.

## 3. Grafo

Aristas principales (`productor → consumidor`; el artefacto va entre corchetes).
Las aristas de `annotation` hacia varios consumidores se resumen para no repetir
el dibujo.

```mermaid
flowchart LR
    genome([genome])
    genome --> annotation
    annotation -->|proteins| metabolism
    annotation -->|proteins| structure_fetch
    annotation -->|functional_annotation| tf_candidates
    annotation -->|genome_annotation| ncrna_go

    regulation -->|genes, operons, promoters| regulon
    regulation -->|genes, operons, promoters| sigma
    regulation -->|genes, operons| labels
    complexes -->|complexes| tf_candidates
    regulation -->|genes, operons| go_mf_cc
    regulation -->|genes, operons| go_bp
    regulation -->|genes, operons| tf_candidates
    regulation -->|genes, operons| control_loops
    regulation -->|operons| gap_context

    labels -->|labels| sigma
    go_mf_cc -->|go_mf_cc| go_bp
    sigma -->|sigma_promoters| tf_candidates
    sigma -->|sigma_promoters| control_loops
    regulon -->|regulon| control_loops
    tf_candidates -->|tf_candidates| control_loops

    metabolism -->|gaps| gap_evidence
    metabolism -->|gaps| gap_target
    metabolism -->|gaps| target_map
    gap_evidence -->|gap_evidence| evidence
    gap_evidence -->|gap_evidence| gap_target
    gap_target -->|gap_target| gap_context
    target_map -->|target_map| targets

    structure_fetch -->|structures| pockets
    pockets -->|pockets| pocket_metals
    pockets -->|pockets| pocket_allostery
    pockets -->|pockets| pocket_evidence

    mobile_typing -->|mobile_typing| mobile
    taxonomy_assign -->|taxonomy| taxonomy
```

Orden topológico estable actual (desempate por `(order, id)`):

```text
annotation, rrna, oric, metabolism, gap_evidence, evidence, protein_cost,
protein_class, regulation, ncrna_go, go_mf_cc, labels, go_bp, regulon, sigma,
structure, structure_fetch, pockets, pocket_metals, pocket_allostery,
pocket_evidence, complexes, tf_candidates, gap_target, gap_context,
control_loops, mobile_typing, mobile, ghost, taxonomy_assign, taxonomy,
membrane, target_map, targets, validation
```

`pocket_evidence` forma parte de los 35 y produce
`pocket_multievidence`/`pocket_metal_v3`.

## 4. API

```python
from modules.artifacts import ArtifactSpec, ArtifactRegistry, DEFAULT_REGISTRY
from modules.dag import DAG, build_dag, plan, resolve

dag = build_dag()                       # desde discover()
dag.cycles                              # () si no hay ciclos
dag.topological_order()                 # productores antes que consumidores
dag.produces("regulon")                 # ('regulon',)
dag.consumes("control_loops")           # incluye 'regulon', 'sigma_promoters', ...

p = plan("ecoli_k12", "data")           # Plan completo; no ejecuta nada
r = resolve("control_loops", "ecoli_k12", "data")
```

### `ArtifactSpec`

Campos: `id`, `path_template`, `producer`, `required`, `description`,
`kind` (`derived|external|gold`) y `scope` (`genome|project|global`).
`path_template` es relativa a `data_root` y usa `{genome}` cuando aplica.

```python
from modules.artifacts import DEFAULT_REGISTRY

regulon = DEFAULT_REGISTRY.spec("regulon")
regulon.kind                 # 'derived'
regulon.producer             # 'regulon'
regulon.path("ecoli_k12")    # data/regulation/ecoli_k12/regulon.json

DEFAULT_REGISTRY.path("proteins", "GCF_000006685.1_ASM668v1")
# data/annotations_ab_initio/GCF_000006685.1_ASM668v1/proteins.faa

DEFAULT_REGISTRY.path("swissprot_db", "ecoli_k12")
# data/db/swissprot.dmnd          (external, global)
DEFAULT_REGISTRY.path("regulondb_gt", "ecoli_k12")
# data/regulondb/gt/gt_operons.tsv (gold, global)
```

### `ArtifactRegistry`

- `get(id)` / `spec(id)` / `path(id, genome, data_root)` / `path_for(spec, ...)`;
- `producer_of(id)`, `produced_by(module_id)`;
- `documented_consumes(module_id)`, `optional_consumes(module_id)`,
  `required_for(module_id, id)`, `merged_consumes(module)`;
- `validate()` detecta consumos documentados u opcionales desconocidos;
- `describe(genome, data_root)` devuelve el inventario con `present`.

Las rutas se validan: no admiten rutas absolutas, `..` ni genomas con `/` o
`\`. Un id de genoma inválido lanza `ValueError`.

### `DAG`

- `DAG.from_discovery()` / `DAG.from_modules(modules, registry=...)`;
- `cycles`, `edges`, `topological_order(strict=True|False)`;
- `declared_consumes/produces(id)` frente a `consumes/produces(id)` efectivos;
- `producers_of(artifact)`, `consumers_of(artifact)`, `dependency_order(id)`;
- `missing_producers`, `unknown_artifacts`, `contract_issues`, `contract_gaps`;
- `resolve(...)`, `plan(...)`, `executable(genome, data_root)`, `describe(...)`.

### `Plan` y `Resolution`

`plan(genome, data_root, module_ids=None)` devuelve un `Plan` con:

- `order`: orden topológico;
- `modules`: una `Resolution` por módulo;
- `executable` / `ready` / `waiting` / `skipped`;
- `producers_to_execute`: unión de productores pendientes, en orden;
- `present_artifacts`, `missing_artifacts`;
- `external_skips`, `gold_skips`, `cycles`, `contract_issues`;
- `as_dict()` serializable a JSON.

`resolve(module_id, genome, data_root)` devuelve una `Resolution` con
`status`, `executable`, `skip_reason`, `present_artifacts`,
`missing_artifacts`, `required_missing`, `optional_missing`,
`producers_to_execute`, `external_skips`, `gold_skips`, `warnings` y el detalle
por artefacto en `artifacts`.

Estados:

| `status` | Significado |
|---|---|
| `ready` | No falta ningún artefacto requerido; los productores ya están materializados. |
| `waiting` | Faltan derivados, pero el DAG sabe qué productores ejecutar. |
| `skipped_external` | Falta un recurso externo requerido; no lo produce ningún módulo. |
| `skipped_gold` | Falta verdad curada requerida (RegulonDB/DBTBS); no se genera ejecutando módulos. |
| `blocked_missing_producer` | Un derivado requerido no tiene productor en el grafo. |
| `blocked_unknown` | Se consume un artefacto que no está en el registro. |
| `blocked_cycle` | El módulo está dentro de un ciclo. |

## 5. Ejemplos

### Un genoma del proyecto

```python
from modules.dag import plan

p = plan("ecoli_k12", "data")
p.by_module["regulation"].status       # 'ready' si existen genes.tsv/proteins.faa
p.by_module["control_loops"].status    # 'ready' si regulón, sigma y tf_candidates existen
p.by_module["pocket_metals"].status    # 'skipped_external' si falta metal_evidence
```

### Genoma nuevo sin tablas del proyecto

```python
from modules.dag import resolve

r = resolve("metabolism", "nuevo_genoma", "/tmp/staging/data")
r.status            # 'skipped_external'
r.skip_reason       # menciona db/swissprot.dmnd y rhea2uniprot_sprot.tsv
r.external_skips    # ('swissprot_db', 'rhea_panel')
```

No se afirma que `metabolism` corra sobre un FASTA crudo sin base Swiss-Prot.
La política de qué corre sobre un FASTA sigue en `modules/graph.py`
(`FASTA_POLICY`) y `docs/FASTA_PIPELINE.md`; este DAG solo dice qué artefactos
faltan y quién los produce.

### Productores pendientes

```python
r = resolve("gap_target", "nuevo_genoma", "/tmp/staging/data")
r.status                    # 'waiting'
r.producers_to_execute      # ('annotation', 'metabolism', 'gap_evidence')
```

Si `gaps` y `gap_evidence` ya existieran y solo faltara el proteoma, el único
productor pendiente sería `annotation`.

### Verdad curada

```python
r = resolve("validation", "ecoli_k12", "/tmp/data_vacia")
r.status        # 'skipped_gold'
r.gold_skips    # ('regulondb_gt',)
```

## 6. Pruebas

```bash
python -m pytest tests/test_module_dag.py -q
```

Cubren, sin depender de `data/`:

- los 34 módulos están en el DAG y no aparecen `broken:*`;
- el registro cubre consumos/producciones y no tiene ids desconocidos;
- `regulon` produce `regulon`; `control_loops` consume `regulon`;
  `gap_target` consume `gaps`; `pocket_metals` consume `pockets`;
- no hay ciclos; el orden es estable y respeta todas las aristas;
- detección de ciclos con módulos sintéticos;
- rutas por genoma, rutas globales y rechazo de `..`;
- `plan`/`resolve` no crean ni modifican archivos;
- presentes/faltantes, productores pendientes y `skip_reason` de recursos
  externos y gold.

Resultado esperado: **21 passed**.

## 7. Limitaciones

- **Contrato incompleto**: solo `regulon`, `gap_evidence`, `gap_target`,
  `structure_fetch`, `mobile_typing`, `taxonomy_assign` y `target_map`
  declaran `consumes`/`produces`. Los demás consumos están documentados en
  `modules/artifacts.py` y marcados como deuda (`contract_gaps`). La solución
  definitiva es migrar cada módulo a `Module.consumes/produces`.
- **Módulos resumen**: varios módulos leen tablas ya calculadas y escriben un
  resumen en `out_root`; no crean una capa nueva en `data_root`. El DAG no les
  inventa una salida: o no tienen `produces`, o consumen una tabla externa.
- **Alcance proyecto**: artefactos como `gaps`, `gap_evidence`, `gap_target`,
  `target_map` o `pockets` son tablas agregadas. Que existan no garantiza que
  tengan filas para el genoma consultado; `resolve()` lo advierte cuando están
  presentes (`Alcance proyecto...`).
- **`pockets`**: el módulo trabaja por estructura y el artefacto canónico del
  proyecto es una tabla agregada (`sigma/structures/pocket_candidates_enriched.tsv`).
  El DAG usa esa ruta para conectar `pockets → pocket_metals/pocket_allostery`,
  no para prometer detección por genoma sin estructuras.
- **`executable` es artifact-only**: no llama a `Module.status` ni comprueba
  binarios, licencias o datos internos del módulo. Un módulo `ready` puede
  fallar al ejecutarse por una herramienta ausente; eso lo decide `status()`.
- **No es un planificador**: no ordena trabajos, no paraleliza, no reanuda y no
  escribe resultados. La ejecución sigue en `webapp/module_pipeline.py` y el
  pipeline base.
- **Rutas canónicas**: el catálogo apunta a las rutas canónicas del proyecto.
  Algunos envoltorios nuevos escriben rutas relativas con prefijo extra
  (`data/...` dentro de `data_root`); no se modificaron esos módulos y el DAG
  usa la ruta canónica documentada, no la que escribe el envoltorio.
- **Integración con `discover()`**: `artifacts.py` y `dag.py` no son módulos de
  la GUI. Para que `discover()` no los registre como `broken:*` sin modificar
  `registry.py`, ambos se declaran *package-like* con un submódulo vacío. Es un
  detalle de compatibilidad, no una API pública.
