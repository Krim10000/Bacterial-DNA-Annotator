# GenomeIR como fuente única: contrato, adaptadores y aristas de circuito

> **Última modificación:** 2026-12-01
> **Qué es este archivo:** el contrato del refactor de `genome_ir` (task-1 del
> refactor 2026-12). No cambia evidencia, umbrales, estados ni conclusiones:
> cambia **dónde y cómo** se almacena y se consume la representación
> intermedia.
> **Documentos hermanos:** [`REFACTOR_2026-12.md`](REFACTOR_2026-12.md),
> [`MODULE_CONTRACT.md`](MODULE_CONTRACT.md), [`DATA_LAYOUT.md`](DATA_LAYOUT.md).
> **Código:** [`modules/genome_ir/contract.py`](../modules/genome_ir/contract.py),
> [`modules/genome_ir/adapters.py`](../modules/genome_ir/adapters.py),
> [`modules/genome_ir/module.py`](../modules/genome_ir/module.py).

## 1. Problema que cierra

Antes de este refactor:

- `ir_circuits.tsv` tenía la columna `edges` **vacía en sus 205 filas**
  (140 K-12 + 65 B. subtilis).
- La GUI y las herramientas seguían leyendo tablas paralelas
  (`control_loops/*`, `regulatory_cycles/*`).
- Varias fuentes del esquema (`control_loops`, `regulatory_cycles`,
  `case_template_transfer`) no alimentaban el IR; los adaptadores no existían
  como contrato público.
- `module.py` mezclaba lectura, consolidación y escritura en un solo bloque.

Ahora:

- `ir_circuits.edges` se resuelve contra `ir_edges.tsv` y contra las tablas
  publicadas por la fuente; **204 de 205 circuitos** tienen aristas y el único
  vacío está justificado (§7).
- Hay un contrato único (`contract.py`) y un adaptador documentado por fuente
  (`adapters.py`), con funciones públicas `export_ir_edges` en cada módulo
  fuente.
- La GUI y las herramientas prefieren el IR y avisan cuando caen al legado.
- `module.py` es un coordinador delgado; la API `build`/`run_fn` no cambia.

**Números de control congelados** (no cambian con el refactor):

```text
K-12        140 circuitos · 2 strong_suspicion
B. subtilis  65 circuitos · 0 strong_suspicion
```

## 2. Contrato de las tablas

Definido en `modules/genome_ir/contract.py`. Las columnas son **estables**:

```text
ir_nodes.tsv
  genome  node_id  node_type  label  source  claim_level  status  metadata
ir_edges.tsv
  genome  edge_id  source  target  edge_type  sign  source_artifact
  claim_level  status  evidence
ir_circuits.tsv
  genome  circuit_id  circuit_type  status  suspicion  sign  condition
  nodes  edges  evidence  missing  claim_level
```

- `node_id` = `tipo:etiqueta` con tipo en `NODE_PREFIX`
  (`tf`, `operon`, `gene`, `sigma`, `protein`, `reaction`, `metabolite`,
  `condition`, `environment`).
- `edge_type` pertenece al vocabulario canónico `EDGE_TYPES`:
  `tf_operon`, `sigma_operon`, `metabolite_tf`, `condition_tf`, `protein_tf`,
  `gene_tf`, `operon_gene`, `gene_metabolite`, `gene_reaction`,
  `reaction_metabolite`, `reaction_consumes`, `environment_metabolite`.
- `sign` ∈ `{+ , - , unknown, bend, ""}`.

### Formato de `ir_circuits.edges`

Compacto y parseable:

```text
source->target(edge_type,sign);source->target(edge_type,sign);...
```

Ejemplo real (K-12, `control:lac`):

```text
tf:LacI->operon:ecoli_k12:NC_000913.3:361249:-(tf_operon,-);
metabolite:allolactose->tf:LacI(metabolite_tf,unknown);
tf:CRP->operon:ecoli_k12:NC_000913.3:361249:-(tf_operon,unknown);
metabolite:cyclic-AMP->tf:CRP(metabolite_tf,unknown);
operon:ecoli_k12:NC_000913.3:361249:-->gene:NP_414878.1(operon_gene,+);
gene:NP_414878.1->metabolite:allolactose(gene_metabolite,unknown)
```

Funciones de contrato: `format_edge`, `format_circuit_edges`,
`parse_circuit_edges`, `split_circuit_nodes`, `parse_source_nodes`,
`validate_ir`. El parser tolera `→` de datos históricos y descarta fragmentos
inválidos para que el IR no quede corrupto.

### Reglas de mezcla (documentadas en `contract.IR`)

| Objeto | Clave | Regla |
|---|---|---|
| Nodo | `node_id` | primer registro fija `label`/`claim_level`/`status`; las fuentes se acumulan en `source` sin duplicar |
| Arista | `(source, target, edge_type)` | la primera gana; solo reemplaza si `overwrite=True` y el claim es `documented`/`curated_reference` |
| Circuito | `circuit_id` | el primero gana; el IR no recalcula número, estado ni sospecha |

Los adaptadores que **se suman** a un IR ya consolidado usan
`overwrite=False`: nunca reescriben un claim ni un estado ya publicado.

### Validación

`contract.validate_ir(nodes, edges, circuits)` devuelve
`{ok, errors, warnings, circuit_edge_refs}` y `summary.json` lo publica. Es
error:

- nodos/aristas/circuitos duplicados por su clave;
- `edge_type` fuera del vocabulario o `sign` no admitido;
- `nodes` de circuito ilegible o `status`/`suspicion` no listados;
- **arista de circuito que no existe en `ir_edges.tsv`** (se reporta como
  warning de referencialidad, no como excepción).

## 3. Adaptadores: una función pública por fuente

Contrato normativo (también en el docstring de `modules/genome_ir/adapters.py`):

> Toda fuente nueva que quiera alimentar el IR debe exponer en su propio módulo
> `export_ir_edges(data_root, out_root, genome) -> dict` con, al menos,
> `module`, `present`, `source`, `edges` y `warnings`. Las aristas usan el
> esquema del IR (`source`, `target`, `edge_type`, `sign`, `artifact`,
> `claim_level`, `status`, `evidence`). **No recalcula ni inventa**: solo lee
> tablas ya publicadas; si la tabla falta, `present=False` y listas vacías.
> **No reescribe** el IR consolidado (`overwrite=False`). `genome_ir` las
> importa de forma perezosa (import dentro de la función) para evitar ciclos.

| Adaptador (`adapters.py`) | Módulo fuente | Tabla que lee | Aporta al IR | Mapeo de `edge_type` |
|---|---|---|---|---|
| `adapt_base` | tablas de `data/regulation/` | `genes.tsv`, `operons.tsv`, `operon_genes.tsv` | nodos estructurales y `operon_gene` | nativo |
| `adapt_regulatory_network` | `regulatory_network` | `out/regulatory_network/<g>/edges.tsv` | todas las aristas del conector | nativo |
| `adapt_control_loops` | `control_loops` | `export_ir_edges` → `control_edges.tsv` + `control_loops.tsv` | aristas normalizadas y circuitos `control_loop` | `tf_regulon→tf_operon`, `sigma_promoter→sigma_operon`, `metabolite_modulates→metabolite_tf`, `condition_enables→condition_tf`, `operon_encodes→operon_gene`, `enzyme_produces→gene_metabolite`, `protein_modulates→protein_tf` |
| `adapt_regulatory_cycles` | `regulatory_cycles` | `export_ir_edges` → `cycle_edges.tsv` + `cycles.tsv` | aristas por ciclo (tipo ya canónico) y circuitos topológicos | nativo |
| `adapt_operon_regulator_candidates` | `operon_regulator_candidates` | `export_ir_edges` → `theoretical_regulators.tsv` | `tf_operon` con `claim_level=theoretical_candidate` + actualización del nodo TF (DBD) | nativo (`tf_operon`) |
| `adapt_case_template_transfer` | `case_template_transfer` | `export_ir_edges` → `case_instances.tsv` | `tf_operon` con `claim_level=template_transfer` y estado de plantilla | nativo (`tf_operon`) |

Cada `export_ir_edges` conserva `claim_level`, `status`, signo y evidencia de
origen; la procedencia viaja en `source_artifact` (`control_loops`,
`regulatory_cycles`, `operon_regulator_candidates`, `case_template_transfer`).

## 4. Cómo se resuelven las aristas de un circuito

`adapters.resolve_circuit_edges(...)`, en orden:

1. **Ciclos**: si la fuente publica las aristas exactas del ciclo
   (`cycle_edges.tsv`), se usan en el orden de `position`, canonicalizando los
   extremos contra los nodos del IR. Son las aristas que la fuente ya publicó:
   no se reinterpretan.
2. **Caminos** (`control_loops` y respaldo de ciclos): se recorren los pares
   consecutivos del camino de nodos y se buscan en `ir_edges` (índice del IR
   consolidado) y, como reserva, en las aristas normalizadas de la propia
   fuente.
3. **Lo que no resuelve se omite**. Un `edges` vacío es un dato válido y
   significa que el camino publicado no tenía aristas en las tablas
   consolidadas. No se inventan aristas.

Los nodos del camino se canonicalizan con `build_canonicalizer`:

- si el token ya es `node_id` del IR, se conserva;
- si no, se busca una etiqueta **única** `(tipo, etiqueta)` en el propio IR
  (p. ej. `gene:lacZ` → `gene:NP_…`, porque `control_loops.tsv` publica
  nombres de gen y `control_edges.tsv` publica ids);
- los ids de operón sin prefijo se convierten en `operon:…` si ese nodo existe.

Es una normalización documentada, no una equivalencia inventada: las aristas
resueltas siempre existen en `ir_edges.tsv` (la validación lo verifica).

## 5. Números: antes y después

Medido regenerando el IR con el módulo para ambos genomas (`out/genome_ir/`,
gitignored). Las columnas que no son `edges` de `ir_circuits.tsv` son
**idénticas** fila a fila al IR anterior; las aristas y nodos preexistentes no
cambian de contenido (verificado).

| Genoma | Tabla | Antes | Después | Δ |
|---|---|---:|---:|---:|
| K-12 | nodos | 9 959 | 10 033 | +74 |
| K-12 | aristas | 15 608 | 16 828 | +1 220 |
| K-12 | circuitos | 140 | 140 | 0 |
| K-12 | `strong_suspicion` | 2 | 2 | 0 |
| B. subtilis | nodos | 6 653 | 6 759 | +106 |
| B. subtilis | aristas | 4 492 | 4 692 | +200 |
| B. subtilis | circuitos | 65 | 65 | 0 |
| B. subtilis | `strong_suspicion` | 0 | 0 | 0 |

**Por qué crecen aristas y nodos (y por qué no cambia la ciencia):**

- `control_loops`: sus 2 785 aristas publicadas en K-12 entran normalizadas;
  tras deduplicar contra el conector aportan **+1 073** aristas nuevas
  (principalmente `sigma_operon` y `tf_operon` que el conector no publicaba).
  B. subtilis no tiene tabla de control publicada → +0.
- `regulatory_cycles`: sus aristas publicadas (916 filas K-12, 338 B. subtilis)
  entran para que los circuitos sean referencialmente cerrados; tras
  deduplicar aportan **+142** (K-12) y **+196** (B. subtilis). Son aristas que
  el módulo ya había derivado de las tablas metabólicas/transporte; antes el
  IR no las tenía.
- `case_template_transfer`: aporta **+5** (K-12) y **+4** (B. subtilis)
  `tf_operon` con `claim_level=template_transfer`. El resto de sus instancias
  propone relaciones que el conector ya publicaba: no se duplican.
- `operon_regulator_candidates`: ya formaba parte del IR anterior (509/143
  aristas con `theoretical_candidate`); el adaptador solo formaliza el camino.
- Nodos nuevos = extremos de esas aristas que el IR no tenía: en K-12 +2 TF,
  +67 metabolitos, +4 condiciones y +1 proteína (p. ej. `protein:RecA`,
  `condition:DNA-damage`); en B. subtilis +46 TF, +24 reacciones, +31
  metabolitos y +5 condiciones (los ciclos topológicos traen nodos
  metabólicos que antes no entraban).
- Los nodos preexistentes **no cambian** `label`, `claim_level` ni `status`;
  solo su columna `source` acumula la nueva procedencia (2 849 nodos en K-12,
  130 en B. subtilis), porque ahora también aparecen en las tablas que el IR
  consolidó. Es trazabilidad, no evidencia nueva.

Números de aristas de circuito en el IR regenerado:

```text
K-12         140 circuitos · 139 con aristas · 557 aristas de circuito
B. subtilis   65 circuitos ·  65 con aristas · 250 aristas de circuito
```

## 6. Consumidores

### GUI — `webapp/control_view.py`

- Pestaña **Ciclos CASES**: prefiere `out/genome_ir/<genoma>/ir_circuits.tsv`
  (+`ir_edges.tsv`); muestra condición, aristas del circuito, faltantes y
  nodos del camino. Un circuito `strong_suspicion` sigue sin ser cierre.
- Pestaña **Aristas**: muestra las aristas de control del IR
  (`tf_operon`, `sigma_operon`, `metabolite_tf`, `condition_tf`, `protein_tf`,
  `gene_metabolite`) con procedencia y claim.
- Pestaña **Ciclos detectados**: circuitos topológicos del IR con conteo de
  aristas resueltas.
- Sin IR: aviso explícito (`No hay GenomeIR en …; se usan las tablas legacy`)
  y se mantiene el comportamiento anterior con `control_loops` /
  `regulatory_cycles`.

### Herramientas — `tools/regulation/`

`loop_hypothesis_catalog.py` y `compare_hypotheses_to_benchmark.py` aceptan:

```text
--source auto     (por defecto) prefiere IR; si no existe, legacy
--source ir       fuerza IR (falla con aviso si no está generado)
--source legacy   fuerza regulatory_cycles / catálogo legacy
```

Columnas y salidas se conservan: no se rompen benchmarks. El único campo
nuevo es `source` en `summary.json`.

Mapeo documentado de estados del IR al catálogo (misma semántica):

| IR (`status`/`suspicion`) | Catálogo |
|---|---|
| `strong_suspicion` | `strong_suspicion` |
| sin TF identificado | `regulator_missing` |
| rol de prior/ortólogo sin signo | `role_suspected` |
| sin `missing` y ≥3 canales | `multi_evidence` |
| con `missing` | `topology_partial` |
| resto | `candidate` |

Verificación de equivalencia: con `--source legacy` la salida del catálogo y
del benchmark es **idéntica celda a celda** a la histórica (220 filas K-12,
49 casos); con `--source auto` (IR) el resumen del benchmark de K-12 reproduce
los mismos números (`closed`: 3 strong / 12 matched / 24 no / 15 missing;
`open`: 22 no / 3 matched / 19 missing).

## 7. Qué quedó vacío y por qué

De los 205 circuitos, **1** queda con `edges` vacío:

```text
K-12 control:fur_regulon  (circuit_type=control_loop, suspicion=weak_suspicion)
```

Motivo: `control_loops.tsv` publica ese caso como una **lista de operones
diana** (ids sueltos, sin `tf:` ni camino de aristas) y su `missing` ya declara
`dirección individual` y `enzima/efector de ruta`. No hay pares consecutivos
que resolver y **no se inventa** la arista `tf:Fur→operón`. Es un dato válido:
el IR conserva el circuito y su estado, no su topología.

## 8. Compatibilidad y migración

| Pieza | Estado |
|---|---|
| `build(data_root, out_root, genome, *, include_theoretical=True)` | se mantiene (firma y opción) |
| `run_fn` / `MODULE`/ `get("genome_ir")` | se mantiene; `MODULE.deliverable="ir_circuits"` y `produces=("ir_nodes","ir_edges","ir_circuits")` |
| Columnas de las tres tablas | idénticas a las anteriores |
| `ir_circuits` (circuitos, estados, sospecha) | idénticos; solo cambia `edges` |
| `summary.json` | mismas claves + `circuit_edges`, `edge_sources`, `sources`, `warnings`, `validation` |
| `out/regulatory_cycles/`, `out/control_loops/` | **no se borran**: el IR las referencia y son la reserva |
| Salidas de las herramientas | mismas columnas; `--source legacy` reproduce byte a byte el comportamiento anterior |
| `run_manifest.json` | lo escribe `modules/store.py` en cada ejecución (no se desactiva) |

Regenerar el IR (después de que existan las tablas fuente):

```bash
cd dna_poc
python3 - <<'PY'
from pathlib import Path
from modules import get
from modules.base import RunContext
m = get("genome_ir")
for g in ("ecoli_k12", "subtilis"):
    r = m.run(RunContext(data_root=Path("data"), out_root=Path("out"),
                         config={}), g)
    assert r.ok, r.error
    print(g, r.metrics["nodes"], r.metrics["edges"], r.metrics["circuits"],
          r.metrics["by_suspicion"].get("strong_suspicion", 0))
PY
```

Orden recomendado: `regulatory_network` → `operon_regulator_candidates` /
`control_loops` / `regulatory_cycles` / `case_template_transfer` →
`genome_ir`. Si falta una fuente, el IR se construye igual (`sources.<x>` con
`present=false`) y lo advierte en `summary.json`.

## 9. Pruebas

```bash
cd dna_poc
python3 -m pytest tests/test_genome_ir.py tests/test_genome_ir_adapters.py \
  tests/test_module_dag.py tests/test_i18n.py -q
python3 -m pytest tests/test_store_manifest.py -q
```

Cubren: formato ida/vuelta de aristas, validación y referencialidad,
construcción sintética con las cuatro fuentes, contrato `export_ir_edges`
(presente/ausente), mapeo de tipos de `control_loops`, aristas vacías sin
inventar, y los números reales congelados cuando existen `data/` y `out/`
(si no existen, se saltan con `skip`).

## 10. Deuda y riesgos

1. **Etiquetas de metabolito sin normalizar en la fuente.** `regulatory_cycles`
   publica (según cuándo se generó su tabla) etiquetas como
   `metabolite:L-arabinose` mientras `regulatory_network` usa
   `metabolite:arabinose`. El IR **no fusiona** esas etiquetas para no inventar
   equivalencias; deuda: normalizar en la fuente o en un paso documentado.
2. **Datos de `out/` precalculados.** Los adaptadores leen lo publicado; no
   recalculan. Si una tabla de `out/` es antigua respecto al código de su
   módulo, el IR hereda esa antigüedad (y lo declara en `sources`).
3. **Doble vocabulario de ids en `control_loops`.** `control_loops.tsv` usa
   nombres (`gene:lacZ`) y `control_edges.tsv` usa ids (`gene:NP_…`). El IR
   resuelve por etiqueta única; deuda: unificar identificadores en la fuente.
4. **Deduplicación de ciclos (regla histórica).** `regulatory_cycles` publica
   217 ciclos (K-12) y 86 (B. subtilis), pero el IR publica 140 y 65 circuitos
   porque colapsa por `(TF, operón)`. La regla **no se toca** aquí: cambiarla
   cambiaría los números congelados y requiere decisión explícita.
5. **Aporte sin circuitos.** `case_template_transfer` (y
   `operon_regulator_candidates`) aportan aristas, no circuitos, para no mover
   los números congelados. Si se quisiera publicar sus instancias como
   circuitos, habría que redefinir los invariantes.
6. **Una fila por relación.** Las aristas se deduplican por
   `(source, target, edge_type)`; si dos fuentes discrepan en `claim_level`, la
   primera gana y la otra solo suma procedencia. Deuda: permitir filas por
   claim si algún consumidor lo pide.
7. **GUI parcialmente migrada.** La pestaña de lazos ya lee el IR, pero el
   dataframe de sigma/ruta sigue construyéndose con `control_loops.build`
   (legado). Deuda: derivar ese dataframe del IR.
8. **Registro de artefactos.** Los ids nuevos (`ir_nodes`/`ir_edges`/
   `ir_circuits`, `control_edges`, `cycle_edges` ya estaba, `case_instances`,
   `theoretical_regulators`, etc.) aún no tienen `ArtifactSpec` en
   `modules/artifacts.py`; los 5 módulos del refactor están exentos del check
   estricto de la task-3. Coordinar con esa tarea antes de cerrarla.

## 11. Checklist de aceptación

- [x] `modules/genome_ir/contract.py` con columnas, IO TSV, parseo y validación.
- [x] `modules/genome_ir/adapters.py` con una función documentada por fuente.
- [x] `module.py` delgado; `build`/`run_fn`/`MODULE` compatibles;
      `deliverable="ir_circuits"`.
- [x] `export_ir_edges` público en `control_loops`, `regulatory_cycles`,
      `operon_regulator_candidates` y `case_template_transfer`.
- [x] `ir_circuits.edges` resuelto; 139/140 y 65/65 circuitos con aristas;
      el único vacío está justificado.
- [x] Aristas de `control_loops` normalizadas en `ir_edges`; aristas de
      `regulatory_cycles` y `case_template_transfer` incorporadas.
- [x] GUI prefiere IR con aviso y reserva legacy.
- [x] Herramientas con `--source auto|ir|legacy`; `legacy` idéntico al anterior.
- [x] Tests nuevos/ampliados y números reales congelados verificados.
- [x] Números: K-12 140/2 y B. subtilis 65/0 sin cambios.
