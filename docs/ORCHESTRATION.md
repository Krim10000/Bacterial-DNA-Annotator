# Orquestación por ramas

> **Última modificación:** 2026-12-01
> **Qué es este archivo:** la referencia de la cadena canónica
> `modules/branches.py → modules/dag.py → modules/executor.py`, su relación con
> `webapp/pipeline_adapter.py`, `webapp/module_pipeline.py`, `modules/planner.py`
> y la política legacy `modules/graph.py`.
> **Código:** `modules/branches.py`, `webapp/pages.py`,
> `webapp/module_ui.py`, `webapp/module_pipeline.py`
> **Pruebas:** `tests/test_branches.py`, `tests/test_pages.py`,
> `tests/test_module_pipeline.py`

Estado: **v1 declarativa + GUI de módulos integrada**. La ejecución de módulos
sigue siendo la del `modules.executor` (sandbox/staging); las ramas no ejecutan
ciencia nueva: solo **agrupan, ordenan y muestran** módulos que ya existen.

Este documento es la referencia de la cadena canónica
`branches → dag → executor` y de cómo se relaciona con las capas heredadas
(`pipeline_adapter`, `module_pipeline`, `graph`, `planner`).

---

## 1. Qué es una rama (y qué no es)

Una **rama** (`modules/branches.py`) es una cadena ordenada de módulos ya
existentes que corresponde a algo que el usuario puede elegir en la GUI:

- qué análisis quiere hacer (anotar un FASTA, red de regulación, metabolismo,
  estructura, candidatos, GenomeIR, validación);
- qué pantalla lo muestra (`screen`: clave de modo de `webapp/pages.py`);
- qué datos necesita (`input_kind`: `fasta`, `genome` o `None`, y banderas
  `requires`: `genome`, `fasta`, `catalog`);
- qué artefactos pretende dejar (`targets`, ids lógicos).

Una rama **no**:

- no define algoritmos, umbrales, estados ni conclusiones;
- no es un «coordinador de scripts»: cada paso es un `Module` del contrato
  (`modules/<id>/module.py`) con opciones, estado, autoprueba y `run_fn`;
- no duplica la lista de dependencias: el orden y las dependencias internas se
  derivan del DAG (`modules.dag`);
- no escribe al importarse ni al planificarse (`plan_branch` solo lee
  `Path.exists`);
- no inventa módulos: `tests/test_branches.py` exige que todos existan en
  `discover()` y en el DAG.

---

## 2. Cadena canónica

```
FASTA crudo subido por el usuario
  └─ webapp/pipeline_adapter.run_in_memory      capa 0: anota en memoria
       └─ webapp/module_pipeline.run_chain      rama post_anotacion
            └─ modules.branches.ordered_modules orden topológico del DAG
                 └─ Module.run(ctx, inputs)     un paso por módulo

Genoma/catálogo ya anotado (out/ y data/)
  └─ modules.branches.plan_branch               rama + DAG.resolve (no ejecuta)
       └─ modules.branches.run_branch           ejecuta la rama (informe)
            └─ modules.executor.execute         sandbox/staging/reporte
                 └─ modules.dag.Plan/Resolution plan y estados por artefacto
                      └─ modules.artifacts       rutas y productores
                           └─ modules.registry.discover  90 módulos
```

### branches (`modules/branches.py`)

Registro declarativo y API:

| Función | Qué hace |
|---|---|
| `list_branches()` | Todas las ramas, en orden estable para la GUI. |
| `get_branch(id)` | Rama por id o `None` (no lanza). |
| `require_branch(id)` | Rama por id o `KeyError` legible. |
| `branches_for_screen(screen)` | Ramas de una pantalla (`"control"`, `"metabolism"`…). |
| `branches_for_module(mid)` | Ramas que incluyen el módulo. |
| `branch_for_module(mid)` | Primera rama del módulo o `None`. |
| `ordered_modules(branch)` | Módulos en orden topológico del DAG. |
| `branch_dependencies(branch)` | Dependencias **internas** de cada módulo, según el DAG. |
| `plan_branch(branch_id, genome, data_root, out_root=None)` | Plan sin ejecutar ni escribir. |
| `run_branch(branch_id, genome, data_root, out_root, config=None, dry_run=False, sandbox=False)` | Ejecuta con el executor y devuelve informe serializable; **nunca lanza**. |
| `validate_branches()` | Lista de problemas de coherencia (vacía = ok). |

`plan_branch` devuelve un dict serializable con:

```json
{
  "branch": "red_regulacion",
  "genome": "ecoli_k12",
  "order": ["regulation", "labels", "regulon", "sigma"],
  "modules": [
    {"module": "regulation", "status": "ready", "cached": true,
     "optional": false, "dag_status": "ready", "reason": "",
     "producers": [], "missing": []}
  ],
  "counts": {"ready": 4, "waiting": 2, "skipped": 2, "cached": 4, "total": 8},
  "runnable": true,
  "complete": false,
  "missing_required": ["regulatory_network"],
  "dry_run": true
}
```

Semántica de estados del plan:

- `ready`: los artefactos requeridos ya están (o no requiere ninguno).
- `waiting`: faltan artefactos derivados que produce otro módulo
  (`producers`); puede ser un productor de la misma rama o de fuera.
- `skipped`: no se puede ejecutar ahora. `reason` explica el motivo: recurso
  externo/gold ausente, artefacto derivado sin productor registrado, módulo
  desconocido o artefacto no registrado en `modules/artifacts.py`.
- `optional`: el módulo está en `Branch.optional`; omitirlo no invalida la
  rama.
- `cached`: sus artefactos declarados (`produces`/`deliverable` registrados) ya
  existen en `data_root`/`out_root`. Es informativo: el executor **no** salta
  módulos por caché (cache-first real vive en `modules.planner`).
- `runnable`: hay al menos un módulo `ready`/`waiting`.
- `complete`: ningún módulo obligatorio quedó `skipped`.

`run_branch` devuelve `status` (`ok`/`partial`/`error`/`blocked`/`skipped`/
`planned`), `counts` (`done`/`skipped`/`blocked`/`error`/`planned`), `elapsed`,
`steps` (una fila por módulo con `status`, `elapsed`, `outputs`,
`skip_reason`, `error`) y, en seco, el `plan`.

### dag (`modules/dag.py`)

Construye el grafo productor→consumidor con `Module.consumes/produces` +
`modules/artifacts.py` y responde `plan()`/`resolve()` sin ejecutar ni escribir.
Es la única fuente del orden topológico y de los estados por artefacto. Las
ramas **no** reordenan a mano: filtran `dag.topological_order()`.

### executor (`modules/executor.py`)

Convierte un plan en ejecución: `resolve` antes de cada módulo, resolución de
entradas por `input_kind` (FASTA/genoma/proteínas/estructura), `Module.run`,
staging de artefactos sin sobrescribir y degradación explícita (`skipped` con
motivo, `blocked` si un productor falló). `run_branch` llama a
`execute(module_ids=branch.modules)`: la rama solo acota el conjunto; el
ejecutor sigue siendo el mismo de siempre.

### planner (`modules/planner.py`)

Planificación **cache-first por artefactos** (`build_artifact_plan`): dado un
artefacto o módulo objetivo, resuelve productores y si el resultado ya está en
disco. No ejecuta. Es la pieza que un futuro executor «cache-first» usaría para
saltarse módulos `cached`; hoy `run_branch` no la necesita.

### module_pipeline (`webapp/module_pipeline.py`)

Capa 1 del flujo de FASTA: recibe el `res` en memoria de
`pipeline_adapter.run_in_memory`, construye el staging
(`webapp/staging.build`) y ejecuta la rama **`post_anotacion`** con los módulos
y dependencias que declara `modules/branches.py`. `run_chain(...)` conserva sus
argumentos y su return (informe `{"genome", "staging", "ok", "steps",
"elapsed"}`); el antiguo tuple `DERIVED` ya no existe.

### pipeline_adapter (`webapp/pipeline_adapter.py`)

Sigue siendo la **capa 0**: convierte FASTA crudo en anotación en memoria
(GFF, proteínas, features, regulación, funcional…). No se toca en esta tarea y
no debe confundirse con una rama: es el punto de entrada del que cuelga la rama
`anotar_fasta`/`post_anotacion`.

### graph (`modules/graph.py`) — política legacy

`FASTA_POLICY` documenta qué corría en el adapter y qué podía derivarse. Es
**legacy**: `module_pipeline` ya no lo usa (sus dependencias salen del DAG) y la
GUI nueva usa `modules.branches`. Se conserva para lectura histórica y para
`python -m` de diagnóstico; no es la fuente de verdad del orden. Si hay
conflicto entre `FASTA_POLICY` y el DAG, manda el DAG.

---

## 3. Cómo se conecta con la GUI

- `webapp/pages.py` es el registro declarativo de páginas/modos: etiquetas
  (claves de `textos.py`), bloques del menú, `?modo=` canónicos y alias,
  requisito por pantalla (`species`/`catalog`/`none`) y **ramas asociadas**
  (`PAGE_BRANCHES`). `app.py` puede sustituir sus dicts por imports de aquí.
- `webapp/module_ui.py` (pantalla «Módulos») muestra la sección
  **«🔀 Ramas de análisis»**: selector de rama, descripción, pantalla asociada,
  requisitos visibles, plan ordenado con estado/caché/motivo, botón
  «Ejecutar rama» e informe (éxitos/omitidos/errores). Al elegir rama, la tabla
  y el selector de módulos se filtran; la ficha de cada módulo muestra sus
  ramas con botones para saltar.
- Las cadenas nuevas de UI se escriben con `tr()`; las traducciones de
  `webapp/locales/` las integra el Lead/i18n (esta tarea no edita los JSON).

---

## 4. Tabla de ramas

Módulos en orden topológico del DAG (el DAG lo recalcula en cada plan).
«Opc.» = módulos que pueden omitirse sin invalidar la rama.

| Rama | Pantalla GUI | Entrada | Módulos (orden del DAG) | Opc. | Artefactos objetivo |
|---|---|---|---|---|---|
| `anotar_fasta` | `annotate` — Anotar FASTA | FASTA | `annotation → rrna → oric → complexes → ghost → membrane` | complexes, ghost, membrane | genome_annotation, proteins, functional_annotation, membrane, complexes |
| `post_anotacion` | `annotate` — Anotar FASTA | genoma anotado | `metabolism → protein_cost → protein_class → ncrna_go → go_mf_cc → labels → go_bp → regulon → sigma → tf_candidates → control_loops` | metabolism, protein_class, ncrna_go | gaps, ncrna_go, go_mf_cc, go_bp, labels, sigma_promoters, regulon, control_loops |
| `red_regulacion` | `control` — Ciclos regulatorios | genoma | `regulation → labels → regulon → sigma → tf_candidates → control_loops → regulatory_network → regulatory_cycles` | labels, control_loops, regulatory_cycles | regulon, sigma_promoters, labels, tf_candidates, control_loops, regulatory_network, regulatory_cycles |
| `integracion_ir` | `control` — Ciclos regulatorios | genoma | `regulation → regulon → sigma → tf_candidates → control_loops → regulatory_network → genome_ir` | sigma, control_loops | ir_nodes, ir_edges, ir_circuits |
| `metabolismo` | `metabolism` — Metabolismo | genoma + catálogo | `metabolism → gap_evidence → evidence → metabolic_edges → gap_target → gap_context → transport_edges → transport_inference → curated_pathways` | evidence, gap_evidence, gap_target, gap_context, curated_pathways | gaps, gap_evidence, gap_target, metabolic_edges, transport_edges, transport_inference, curated_pathways |
| `estructura_bolsillos` | `structure` — Estructura | genoma + catálogo | `structure_catalog → structure_fetch → pockets → pocket_metals → pocket_allostery → pocket_evidence` | structure_catalog, pocket_metals, pocket_allostery | structures, pockets, pocket_multievidence, pocket_metal_v3 |
| `candidatos_operon` | `modules` — Módulos | genoma + catálogo | `regulation → sigma_general → effector_consensus → tf_candidates → condition_edges → de_novo_tfbs → motif_tf_assignment → functional_prior → operon_regulator_candidates → case_template_transfer` | condition_edges, functional_prior, case_template_transfer | effector_consensus, de_novo_tfbs, motif_tf_assignment, operon_regulator_candidates, case_instances |
| `sigmas_promotores` | `sigma` — Sigmas | genoma | `regulation → sigma → sigma_general → sigma_pwm_learning → tf_candidates → prodoric_pwms` | sigma_pwm_learning, prodoric_pwms | sigma_promoters, promoter_candidates, tfbs_candidates, learned_pwms, prodoric_pwms |
| `composicion_proteoma` | `composition` — Composición | genoma | `protein_cost → protein_class → gene_symbols` | protein_class, gene_symbols | protein_class_table, gene_symbols |
| `validacion` | `modules` — Módulos | catálogo | `catalog_protein_classifier → closure_audit → validation` | catalog_protein_classifier | closure_audit |

Requisitos por rama (`Branch.requires`): `anotar_fasta` → FASTA; las de especie
→ `genome`; metabolismo/estructura/candidatos/validación añaden `catalog`.
`validacion` no usa especie activa (`input_kind=None`).

---

## 5. Cómo añadir una rama

1. Comprueba que los módulos existen y en qué orden los pone el DAG:

   ```bash
   python -m modules --list          # ids reales
   python -c "from modules.dag import build_dag; print(build_dag().order)"
   ```

2. Añade un `Branch(...)` a `BRANCHES` en `modules/branches.py` con:
   `id` único, `name`/`summary` en español, `screen` (clave de page),
   `scope`, `input_kind`, `modules` (ids sin duplicados), `optional`
   (subconjunto), `requires` (`genome|fasta|catalog`) y `targets` (ids
   lógicos de artefactos; si el artefacto no está registrado en
   `modules/artifacts.py`, queda como deuda declarada y el plan lo mostrará
   como `skipped` cuando algún módulo lo consuma).
3. Asocia la rama a su pantalla en `PAGE_BRANCHES` de `webapp/pages.py`
   (la coherencia la exige `tests/test_pages.py`).
4. Añade cadenas nuevas a `tr()` y pide al Lead/i18n que las integre en
   `webapp/locales/` (no editar los JSON desde otra tarea).
5. `python3 -m pytest tests/test_branches.py tests/test_pages.py -q`.
6. Actualiza la tabla de la sección 4 y `docs/MODULE_DAG.md` si cambió el
   contrato de artefactos.

No hace falta tocar `app.py`, `module_ui.py` ni `module_pipeline.py`: la GUI de
módulos descubre las ramas del registro; solo `module_pipeline` fija la rama
`post_anotacion` por id.

---

## 6. Estado de madurez y deuda

| Pieza | Estado |
|---|---|
| `modules/branches.py` | v1 estable; 10 ramas declaradas; API y plan secuencial probados. |
| `modules/dag.py` / `modules/executor.py` | Ya existían; sin cambios en esta tarea. Siguen siendo la autoridad de orden y ejecución. |
| `webapp/module_ui.py` | Sección de ramas integrada, filtro por rama, plan, ejecución e informe; funcionalidad previa intacta. |
| `webapp/pages.py` | Registro declarativo listo y probado; `app.py` **aún despacha inline** (el Lead lo migrará a imports). |
| `webapp/module_pipeline.py` | Migrado: sin `DERIVED`; usa `post_anotacion` y dependencias del DAG. |
| `modules/graph.py` | Política legacy documentada; ya no gobierna la cadena. |
| `modules/planner.py` | Cache-first por artefactos; no conectado al executor (ver deuda). |

Deuda abierta (fuera del alcance de esta tarea):

1. **`app.py` despacha inline.** `pages.py` deja listos `MODE_LABELS`,
   `MENU_GROUPS`, `MODE_QUERY_ALIASES`, `MODE_QUERY_VALUES`, `flat_menu_modes`,
   `menu_group_for`, `mode_from_query` y `page`; el Lead debe sustituir los
   dicts/funciones y decidir si el despacho usa `requirement_for()`.
2. **Traducciones.** Los textos nuevos de ramas (nombre, resumen, requisitos,
   informe) usan `tr()`; las claves deben entrar en `_source.json`, `en.json` y
   `zh.json`.
3. **Artefactos no registrados.** Varias ramas tienen módulos que consumen
   artefactos todavía fuera de `modules/artifacts.py` (`sigma`, `control_loops`,
   `de_novo_tfbs`, `ir_*`, `regulatory_*`…). El plan los marca `skipped` con el
   motivo «Artefactos no registrados»; registrarlos es deuda de contrato, no de
   orquestación. `targets` es la lista de lo que la rama pretende producir,
   aunque algún id aún no tenga `ArtifactSpec`.
4. **Ejecución desde la GUI sin sandbox.** El botón «Ejecutar rama» llama a
   `run_branch(..., sandbox=False)` para publicar con las mismas reglas que el
   resto de la app (`staging.publish` sin sobrescribir). No hay cancelación ni
   límite de tiempo (`max_modules` no se expone); un módulo lento bloquea la
   petición de Streamlit.
5. **`cached` es informativo.** Solo se puede calcular si el módulo declara
   `produces`/`deliverable` y el artefacto está registrado; el executor no se
   salta módulos cacheados. Un executor cache-first debería apoyarse en
   `modules.planner`.
6. **`post_anotacion` cambia el bloqueo interno.** Antes `module_pipeline` usaba
   `after` de `graph.py`; ahora usa productores internos del DAG. Por ejemplo,
   si `labels` falla, `sigma` se omite y `tf_candidates` queda bloqueado (antes
   podía intentarse). Es el comportamiento consecuente con los consumos
   documentados; `run_chain` conserva argumentos y forma del informe.
7. **Una rama = una pantalla.** `Branch.screen` es singular; `pages.py` asocia
   cada rama a su pantalla. Si una rama debe aparecer en dos, se declaran dos
   ramas o se amplía el modelo (no se duplica la lista de módulos).

---

## 7. Pruebas

```bash
python3 -m pytest tests/test_branches.py tests/test_pages.py \
                 tests/test_module_pipeline.py tests/test_i18n.py -q
```

- `tests/test_branches.py`: registro no vacío, ids únicos, módulos en
  `discover()`/DAG, sin duplicados, subrama acíclica y orden topológico válido,
  pantallas registradas, `plan_branch` sin datos no escribe ni lanza,
  `run_branch` en seco no escribe ni lanza y es serializable.
- `tests/test_pages.py`: toda page tiene etiqueta en `textos.py`, todo modo del
  menú existe, `?modo=` canónicos únicos y con ida/vuelta, requisitos válidos,
  toda rama apunta a una page y toda page referencia ramas de su pantalla.
- `tests/test_module_pipeline.py`: la cadena derivada respeta `only=` y ejecuta
  `protein_cost` después de la anotación (la rama `post_anotacion`).
- `tests/test_i18n.py`: los catálogos siguen completos (no se editaron locales
  aquí).
