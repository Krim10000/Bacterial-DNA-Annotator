# Refactor 2026-12: orden, contrato y GenomeIR

> **Última modificación:** 2026-12-01
> **Qué es este archivo:** el informe maestro del refactoring de
> orden/legibilidad del proyecto. No cambia evidencia, umbrales, estados ni
> conclusiones: **solo la forma en que se almacena y se consume**.
> **Versión:** 1.6.0.
> **Documentos hermanos:** [`GENOME_IR_REFACTOR.md`](GENOME_IR_REFACTOR.md),
> [`MODULE_CONTRACT.md`](MODULE_CONTRACT.md), [`ORCHESTRATION.md`](ORCHESTRATION.md),
> [`DATA_LAYOUT.md`](DATA_LAYOUT.md), [`REPO_LAYOUT.md`](REPO_LAYOUT.md),
> [`I18N.md`](I18N.md), [`MODULE_QUARANTINE.md`](MODULE_QUARANTINE.md).

## 1. Problema (auditoría al inicio del refactor)

El sistema funciona, pero el repositorio había acumulado deuda de orden:

| Área | Síntoma |
|---|---|
| Representación intermedia | `ir_circuits.tsv` tenía la columna `edges` **vacía en las 205 filas** (140 K-12 + 65 B. subtilis); la GUI y los benchmarks seguían leyendo tablas paralelas (`control_loops`, `regulatory_cycles`). |
| Contrato de módulo | 86 módulos, pero solo ~40 declaraban `produces` y ~45 `consumes`; 33 artefactos producidos y 28 consumidos no estaban registrados; ningún módulo declaraba su **entregable principal**. |
| Documentación de módulos | Todas las fichas existen, pero con secciones heterogéneas: 22 fichas sin `## Entradas` y 11 sin `## Salidas`; créditos en tres sistemas paralelos. |
| Orquestación | Varios coordinadores parciales (`graph.FASTA_POLICY`, `module_pipeline.DERIVED`, `planner`, `executor`, `pipeline_adapter`, `orchestrator.py` en la raíz): no estaba claro cuál era el canónico ni cómo se conectaba con lo que el usuario elige en la GUI. |
| GUI | `app.py` (≈3000 líneas) mezcla navegación y despacho; la vista de módulos es genérica, pero no había registro de páginas ni forma de ejecutar una "rama" completa de módulos. |
| i18n | `en.json`/`zh.json` completos para las cadenas extraídas (1715), pero el extractor ignoraba muchas vistas y todo el contrato de módulos; la UI en español mostraba estados técnicos crudos (`assigned`, `ambiguous`) y el placeholder de Streamlit ("choose option") en inglés. |
| Datos/salidas | Cada módulo escribía en `out/` a su manera; sin convención única de carpeta ni manifiesto de ejecución; `data/` y `out/` convivían con `results/`, `reports/` y scripts sueltos en la raíz. |
| Orden del repositorio | 674 entradas sin commitear (90 archivos trackeados modificados + cientos de untracked); scripts históricos numerados, tests de raíz, planes `.md` y archivos sueltos convivían con el código. |
| Versión | `VERSION` decía 1.1.4, `pyproject.toml` y `webapp/__init__.py` 1.5.0, `CITATION.cff` 1.1.4. |

**Línea roja del refactor:** no cambiar evidencia, umbrales, estados ni
conclusiones. Los números de control se congelan:

```text
K-12       140 circuitos · 2 strong_suspicion
B. subtilis 65 circuitos · 0 strong_suspicion
```

## 2. Decisiones de arquitectura

1. **GenomeIR es la única fuente de verdad** para nodos, aristas y circuitos.
   Los módulos fuente no se reescriben: exponen adaptadores (`export_ir_*`) y
   `genome_ir` los consume. La GUI y los benchmarks leen el IR con reserva
   documentada a las tablas legacy mientras éstas se retiran.
2. **Un módulo, un contrato**. Todo módulo declara `consumes`, `produces`,
   `deliverable`, `scope`, `modes`, `input_kind`, opciones, autoprueba, estado y
   fuentes. La documentación de esas piezas es **generada** (`tools/modules/docgen.py`),
   no mantenida a mano.
3. **Créditos por decorador**: `@credit("SRC:...")` sobre `run_fn`; el registro
   `provenance/sources.tsv` sigue siendo la fuente canónica de metadatos y
   `docs/CREDITS_MODULES.md` el índice por módulo.
4. **Una sola orquestación declarativa por ramas** (`modules/branches.py`):
   rama = unidad que el usuario elige en la GUI; el plan/ejecución se delega en
   `modules/dag.py` y `modules/executor.py`. `module_pipeline` y la GUI consumen
   la misma definición (sin listas duplicadas).
5. **Salidas bajo contrato**: `out/<module_id>/<genoma>/` + `run_manifest.json`
   por ejecución (`modules/store.py`). `data/` es solo lectura para módulos.
6. **i18n como proceso, no como traducción puntual**: extraer → traducir JSON →
   tests de cobertura. La clave es el texto en español; los estados técnicos se
   traducen en la capa de presentación (`webapp/status_i18n.py`).
7. **Cuarentena explícita**: los paquetes que no cumplen el contrato se aíslan
   (`docs/MODULE_QUARANTINE.md`), no se borran ni contaminan el DAG.

## 3. Entregables

| Deliberable | Dónde |
|---|---|
| GenomeIR única fuente + aristas de circuito | `modules/genome_ir/`, `docs/GENOME_IR_REFACTOR.md` |
| Contrato de módulo + docgen | `modules/base.py`, `tools/modules/docgen.py`, `docs/MODULE_CONTRACT.md` |
| Créditos por decoradores | `modules/credits.py`, `docs/CREDITS_MODULES.md`, `webapp/credits.py` |
| Orquestador por ramas + página GUI | `modules/branches.py`, `webapp/pages.py`, `webapp/module_ui.py`, `docs/ORCHESTRATION.md` |
| Layout de datos/salidas | `modules/store.py`, `docs/DATA_LAYOUT.md`, `docs/REPO_LAYOUT.md` |
| i18n completo | `webapp/i18n.py`, `webapp/status_i18n.py`, `webapp/locales/`, `docs/I18N.md` |
| Versión y changelog | `VERSION`, `pyproject.toml`, `webapp/__init__.py`, `CITATION.cff`, `CHANGELOG.md` |

## 4. Compatibilidad y migración

- Las tablas legacy (`control_loops/*`, `regulatory_cycles/*`) **no se borran**:
  el IR las referencia y la GUI las usa como reserva si el IR no existe.
- Las salidas antiguas de `out/` se mantienen; el manifiesto es aditivo.
- `results/` y `reports/` quedan como legado de solo lectura; no se escriben
  nuevos resultados ahí.
- Los scripts históricos de `scripts/` no se migran en este refactor; se
  documenta su estatus en `docs/REPO_LAYOUT.md`.
- Módulos en cuarentena (`dna_loop_discovery`) quedan aislados hasta repararse.

## 5. Cómo se usa el sistema refactorizado

```bash
# 1) Un módulo: contrato y ficha generada (86/86)
python tools/modules/docgen.py --check          # --write para regenerar
python -m modules --describe control_loops

# 2) Créditos por módulo (69/86 verificados; el resto es deuda)
python tools/modules/sync_credits.py --check

# 3) Orquestación por ramas (plan sin escribir, ejecución con el DAG)
python -c "from modules.branches import list_branches, plan_branch; \
print([b.id for b in list_branches()]); \
print(plan_branch('red_regulacion', 'ecoli_k12', 'data')['counts'])"

# 4) GenomeIR como fuente única (K-12 y B. subtilis)
python -m modules --selftest genome_ir
# o desde la GUI: Módulos → GenomeIR

# 5) Layout de salidas: out/<módulo>/<genoma>/ + run_manifest.json
python tools/audit_data_layout.py --check

# 6) i18n: extraer → traducir → test
python tools/extract_ui_strings.py --check
python -m pytest tests/test_i18n.py tests/test_status_i18n.py -q

# 7) Puerta de calidad del refactor
python -m pytest tests/test_module_contract.py tests/test_genome_ir.py \
  tests/test_branches.py tests/test_app_integration.py \
  tests/test_data_layout.py tests/test_i18n.py -q
```

La GUI no necesita pasos extra: **Módulos** muestra las ramas, planifica y
ejecuta; la ficha de cada módulo muestra su entregable, entradas/salidas,
fuentes y ruta de documentación; **Créditos** tiene la sección por módulo.

## 6. Qué no se hizo (deuda explícita)

1. **Artefactos lógicos fuera del registro `data/`** (72 ids en
   `modules/artifacts.UNREGISTERED_ARTIFACTS`): son salidas out-root o entradas
   externas que el DAG no planifica todavía. `planner.OUT_ARTIFACTS` sigue
   siendo la lista legacy de rutas out-root. El contrato de módulo ya los
   declara (`produces`) y la documentación los marca como deuda.
2. **17 módulos sin crédito verificado** (no se inventaron fuentes):
   `gap_evidence`, `condition_edges`, `gap_target`, `substrate_scan`,
   `substrate_search`, `control_loops`, `regulatory_cycles`, `dna_topology`,
   `dna_architectural`, `dna_loop`, `dna_supercoiling`, `gene_symbols`,
   `closure_audit`, `operon_regulator_candidates`, `genome_ir`,
   `case_template_transfer`, `target_map`. Varios README sobredeclaran
   herramientas que el código no usa; se dejaron sin `@credit` a propósito.
3. **GUI de control parcialmente migrada**: la pestaña CASES/Aristas/Ciclos ya
   lee el IR; el dataframe de sigma/ruta sigue usando `control_loops.build`. El
   chrome de Altair/Plotly y de `st.file_uploader` no es traducible desde
   Python (documentado en `docs/I18N.md`).
4. **Datos precalculados**: los adaptadores leen lo publicado (p. ej.
   `cycle_edges.tsv` de una corrida anterior); no fusionan etiquetas de
   metabolitos (`L-arabinose` vs `arabinose`) para no inventar equivalencias.
   Normalizar en la fuente.
5. **`scripts/` históricos**: 340 scripts numerados no se migran; quedan en
   cuarentena documentada (`scripts/README.md`, `docs/REPO_LAYOUT.md`).
   `orchestrator.py` es un shim deprecado (delega en `python -m modules …`).
6. **Legado trackeado en la raíz de `dna_poc/`**: `app_dashboard.py`,
   `modal_train*.py`, `test_*.py` de raíz, `PLAN_*.md`, `metabolic_graph.html`,
   etc. siguen ahí (trackeados por git) y están documentados en
   `docs/REPO_LAYOUT.md`; moverlos requiere decisión del autor.
7. **Baseline de layout**: `tools/audit_data_layout.py --check` está verde con
   `docs/DATA_LAYOUT_BASELINE.json`; `--strict` sigue mostrando la deuda
   conocida (2 carpetas out-root legado y 1 README sin `## Salidas`).
8. **Dedup histórico de circuitos**: la regla `(TF, operón)` (217→133 ciclos
   K-12; 86→65 B. subtilis) no se tocó para no mover los números congelados.
9. **Sin commit**: el refactor quedó en el *working tree* (los agentes no
   hicieron `git add/commit`), conviviendo con cambios previos de otras
   sesiones. No se commiteó nada generado (`data/`, `out/`, `cache/`).

## 7. Verificación

Fecha: **2026-12-01**, versión **1.6.0**. No se hizo `git commit`: el entregable
es el árbol de trabajo (convive con cambios previos de otras sesiones).

### 7.1 Criterios de aceptación

| Criterio | Resultado |
|---|---|
| GenomeIR se construye desde el contrato | ✅ `contract.py` + `adapters.py` + `module.py` coordinador; `validation.ok=true` en ambos genomas |
| `ir_circuits.edges` ya no está vacío | ✅ K-12 **139/140** circuitos (557 aristas), B. subtilis **65/65** (250 aristas) |
| K-12 mantiene 140 circuitos y 2 `strong_suspicion` | ✅ 140 / 2 |
| B. subtilis mantiene 65 circuitos y 0 `strong_suspicion` | ✅ 65 / 0 |
| La GUI lee `ir_circuits.tsv` | ✅ `webapp/control_view.py` (`_ir_circuits`, `_ir_loops`, `_ir_edge_table`, `_ir_cycles`) con reserva a legacy |
| Los benchmarks consumen el IR | ✅ `--source auto` prefiere IR; reproduce 49 casos: cerrados 3 strong / 12 matched / 24 no / 15 missing; abiertos 22 / 3 / 19 |
| Tests de contrato en verde | ✅ 275 pruebas del refactor (ver 7.3) |
| No se cambian claims ni estados | ✅ circuitos y estados idénticos; solo se añaden aristas/nodos procedentes de fuentes ya existentes (documentado en `GENOME_IR_REFACTOR.md`) |
| Migración y deuda documentadas | ✅ `GENOME_IR_REFACTOR.md`, `MODULE_CONTRACT.md`, `DATA_LAYOUT.md`, este documento |

Solo queda vacío `control:fur_regulon` (K-12, `weak_suspicion`): su fuente
publica dianas sueltas sin camino de aristas; no se inventan.

### 7.2 Validadores del proyecto (todos exit 0)

```text
python tools/extract_ui_strings.py --check   → en 2863/2863 (100 %), zh 2863/2863 (100 %)
python tools/docs/stamp_docs.py --check      → 633/633 documentos con fecha
python tools/docs/check_links.py --fail      → 0 enlaces rotos
python tools/docs/check_credits.py --strict  → 0 problemas (86 módulos)
python tools/modules/docgen.py --check       → 86 README al día
python tools/modules/sync_credits.py --check → créditos por módulo al día
python tools/modules/generate_registry.py --check → registro actualizado
python tools/modules/audit_contract.py --check    → contrato completo, deuda declarada
python tools/audit_data_layout.py --check    → 0 error nuevo (deuda conocida en baseline)
python orchestrator.py --help                → rc 0 (shim deprecado)
```

### 7.3 Tests

```text
# Núcleo del refactor (contrato, GenomeIR, GUI, datos, i18n, docs)
pytest tests/test_module_contract.py tests/test_credits.py tests/test_docgen.py \
       tests/test_genome_ir.py tests/test_genome_ir_adapters.py \
       tests/test_store_manifest.py tests/test_branches.py tests/test_pages.py \
       tests/test_app_integration.py tests/test_data_layout.py \
       tests/test_module_dag.py tests/test_graph.py tests/test_version.py \
       tests/test_i18n.py tests/test_i18n_ux.py tests/test_status_i18n.py \
       tests/test_docs.py
→ 189 passed

# Verificación ampliada (añade control_loops, ciclos, adaptadores, pipeline, GUI)
→ 275 passed
```

Suite completa (`python -m pytest tests/ -q --continue-on-collection-errors`):

```text
2667 passed · 16 failed · 8 skipped · 4 errores de colección (2691 pruebas)
```

Los 16 fallos y 4 errores **no están en las rutas del refactor** y se explican
por el entorno o por deuda previa:

| Fallos | Causa | ¿Del refactor? |
|---|---|---|
| `test_modules` (2), `test_module_summaries::ghost` | falta `pyrodigal` en el entorno | no |
| `test_ncrna_go`, `test_mapping`, `test_tf_composition`, `test_external_benchmark*` (3) | falta `biopython` (`Bio`) | no |
| `test_oric` (2), `test_allopred_py3`, `test_pocket_allosteric` | faltan `orcapy`/`prody` | no |
| `test_sigma_modules::test_enrichment…` | API de SciPy distinta (`fisher_exact` devuelve tupla) | no |
| `test_compressed_structures` (2) | `webapp.structure_viewer.py3Dmol` no importable sin runtime | no |
| `test_ligand_review::test_real_counts` | `data/` cambió en una sesión previa (26 filas vs 25) | no |
| `test_small_modules::test_pocket_metals…` | comportamiento de la variante LMetalSite previa (sin genoma) | no |
| `test_browser_strands` | test desactualizado frente al layout actual (falla igual con `HEAD`) | no |

### 7.4 Comprobaciones de GUI y CLI

- `python -m modules --list` → **86 módulos, 0 `broken:*`**.
- `python -m modules --plan-genome ecoli_k12` → 43 ejecutables / 16 esperando / 27 omitidos (con motivo).
- `AppTest` de `webapp/app.py`: carga sin excepciones (51 bloques markdown); navegación desde `webapp/pages.py`.
- `AppTest` de `webapp/module_ui.py`: renderiza la sección **Ramas de análisis**, plan de la rama y ficha de módulo con contrato/créditos, sin excepciones.
- `python tools/regulation/compare_hypotheses_to_benchmark.py --source auto` → `"source": "ir"`, mismos números que el catálogo legacy.

### 7.5 Números del IR (regenerado con el módulo)

| Genoma | Nodos | Aristas | Circuitos | strong | edges de circuito |
|---|---:|---:|---:|---:|---:|
| K-12 | 10 033 (antes 9 959) | 16 828 (antes 15 608) | 140 | 2 | 139/140 |
| B. subtilis | 6 759 (antes 6 653) | 4 692 (antes 4 492) | 65 | 0 | 65/65 |

El crecimiento de nodos/aristas es trazable: `control_loops` normalizado
(+1 073 aristas K-12), `regulatory_cycles` (+142/+196) y
`case_template_transfer` (+5/+4); no cambia ningún circuito, estado ni claim.

### 7.6 Estado del repositorio

- `git status`: **249 archivos trackeados modificados** y **134 untracked**
  (al inicio del refactor eran 674 entradas, incluidas cientos de salidas
  generadas); la bajada principal viene de `.gitignore` y de mover restos no
  referenciados a `archive/` (gitignored) — ver `docs/ARCHIVE_MOVES.md`.
- Sin `git add`/`commit`; sin datos generados versionados.
- `docs/` suma 12 documentos nuevos de contrato/migración y 11 módulos/piezas
  nuevas de código (`modules/branches.py`, `modules/credits.py`,
  `modules/store.py`, `modules/genome_ir/{contract,adapters}.py`,
  `webapp/pages.py`, `webapp/status_i18n.py`, `tools/modules/{docgen,
  sync_credits,audit_contract}.py`, `tools/audit_data_layout.py`).

## 8. Instalación para terceros (v1.6.1)

Después del refactor, el siguiente cuello era que **otra persona pudiera
instalar y usar el proyecto**. En 1.6.1 se cierra:

- `bash install.sh --full` instala en el orden correcto: entorno Python →
  herramientas del sistema (apt, tolerante a paquetes ausentes) → datos
  públicos (~220 MB) → paneles curados incluidos (offline, ~6 MB) → lanzador.
  Antes, `--with-data` abortaba sin descargar nada en una máquina limpia.
- `python -m webapp.doctor` (solo stdlib) diagnostica Python, paquetes,
  binarios, datos, paneles y permisos, con el comando de arreglo por fila;
  `install.sh --check` lo ejecuta sin instalar nada.
- **Paneles Pfam/Rfam incluidos** en `webapp/panels/` (CC0, ~6 MB), instalables
  sin red con `setup_data --panels`; `--panels` a secas ya NO descarga los
  ~220 MB de datos.
- **GUI de primera vez** (`webapp/onboarding.py`): panel colapsado con estado
  del sistema, botones de descarga/paneles y tabla de capas omitidas por FASTA.
- **Docker completo** (`webapp/Dockerfile`, `docker/entrypoint.sh`): copia los
  scripts que las capas necesitan, instala paneles al arrancar, admite
  `DNA_AUTO_SETUP=1` y tiene job de CI que construye y arranca la imagen.
  Probado con build real, healthcheck y doctor dentro del contenedor.
- Documentación: [`INSTALL.md`](INSTALL.md) reescrita, `INSTALL_DOCKER.md`
  actualizada, quickstarts de los tres README y `CHANGELOG.md`.

Deuda que queda: tRNAscan-SE no está empaquetado en Debian (Docker lo intenta
y avisa), los diagnósticos del doctor se muestran en español también en la GUI
EN/ZH (documentado en `I18N.md`), la imagen pesa ~1.28 GB (stmol arrastra
Jupyter) y los datos del catálogo siguen sin redistribuirse por licencias.
