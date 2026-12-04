# Alcance (`scope`) y modos (`modes`) de los módulos

**Versión:** 2026-11-29. **Contrato:** `modules/base.py`.
**Objetivo:** que un agente sepa **qué necesita** un módulo, **qué backends
existen** y **cuándo se reutiliza el catálogo** sin recalcular.

## 1. Tres ejes que no son lo mismo

| Campo | Responde | Ejemplo |
|---|---|---|
| `category` | área biológica/UI | `anotación`, `metabolismo`, `estructura` |
| `input_kind` | qué entrada dibuja la GUI | `genome`, `fasta`, `structure` |
| **`scope`** | **qué artefactos necesita para tener sentido** | `catalog_species` |
| **`modes`** | **qué backends están implementados** | `("catalog", "species")` |

`scope` no es una categoría biológica. Es un **contrato de dependencias**.
`modes` evita fingir que un lector de catálogo es una herramienta de especie.

## 2. Taxonomía de `scope`

| `scope` | Especie activa | Catálogo | Referencia | Ejemplo |
|---|---:|---:|---:|---|
| `species` | sí | no | no | operones, oriC |
| `catalog` | no | sí | no | resumen de metales |
| `catalog_species` | sí | sí | no | `pocket_metals`, `target_map` |
| `reference_species` | sí | no | sí | GO, sigma/PWM |
| `benchmark` | no | no | sí | `validation` |

## 3. Modos de ejecución

| `mode` | Qué significa |
|---|---|
| `catalog` | Lee tablas precalculadas; no calcula una especie nueva. |
| `species` | Calcula o recupera el resultado de la especie activa. |
| `comparative` | Cruza con árbol/ortología. **Aún no implementado.** |
| `benchmark` | Evalúa un modelo; no usa especie activa. |

### Política cache-first

En `mode=species`:

1. Si el genoma ya está en el catálogo, se **filtra y reutiliza**; no se
   recalculan P2Rank, PASSer, AlloPred, targets ni complejos.
2. Si no está:
   - `pocket_metals` puede correr **LMetalSite de novo** (opt-in,
     `allow_denovo=False` por defecto, límite);
   - `target_map` puede correr el **pipeline aislado por genoma** (opt-in,
     `allow_denovo=False` por defecto);
   - `pocket_allostery` puede correr PASSer/AlloPred de novo (opt-in,
  `allow_denovo=False` por defecto, límite);
   - `complexes` **bloquea**.
3. La salida registra `mode`, `genome` y `source` (`catalog_cache`,
   `de_novo_lmetalsite` o `de_novo_targets`).

## 4. Mapa actual (90 módulos)

### Especie (`species`) — 20

| id | modos | nombre |
|---|---|---|
| `annotation` | species | Anotación de FASTA |
| `rrna` | species | ARN ribosómico (rRNA) |
| `oric` | species | Origen de replicación (oriC) |
| `protein_cost` | species | Coste de aminoácidos |
| `regulation` | species | Regulación y operones |
| `regulon` | species | Aristas TF→operón |
| `structure_fetch` | species | Descargar estructuras AFDB |
| `pockets` | species | Bolsillos (P2Rank/fpocket) |
| `metal_regulatory_elements` | species | Elementos reguladores de metal |
| `gap_target` | species | Gen diana por brecha |
| `gap_context` | species | Contexto de brechas |
| `control_loops` | species | Ciclos regulatorios (no loops de ADN) |
| `dna_topology` | species | Topología y arquitectura del ADN (features) |
| `dna_architectural` | species | Proteínas arquitectónicas (NAPs) |
| `dna_loop` | species | Loops físicos de ADN (geometría) |
| `ghost` | species | Genes fantasma |
| `metabolic_completeness_audit` | species | Completitud metabólica paso a paso y candidatas multicanal |
| `autopoiesis_audit` | species | Autopoiesis por subsistemas (6 subsistemas, sin score global) |
| `metabolic_closure_cycle` | species | Ciclo de vacíos → proteínas candidatas → recomendaciones (sin cierre experimental) |
| `autopoiesis_closure_workflow` | species | Flujo automático: auditorías → cierre → plegado opt-in → informe único |

### Catálogo (`catalog`) — 8

| id | modos | nombre |
|---|---|---|
| `evidence` | catalog | Evidencia de brechas |
| `effector_curated` | catalog | Efectores TF curados |
| `structure_catalog` | catalog | Catálogo de estructuras |
| `pocket_catalog` | catalog | Catálogo de pockets K-12 |
| `structure` | catalog | Estructura y filtros |
| `pocket_pipeline` | catalog | Pipeline de bolsillos (productor base) |
| `pocket_evidence` | catalog | Evidencia de bolsillos |
| `targets` | catalog | Targets esenciales |

### Catálogo × especie (`catalog_species`) — 17

| id | modos | nombre |
|---|---|---|
| `metabolic_edges` | catalog, species | Aristas metabólicas |
| `go_orthology` | species | GO por ortología |
| `sigma_general` | species | Promotores sigma y sitios TF |
| `effector_context` | species | Contexto de efectores |
| `effector_consensus` | species | Consenso de efectores |
| `pocket_metals` | catalog, species | Metales en bolsillos |
| `pocket_allostery` | catalog, species | Alostería en bolsillos |
| `complexes` | species | Complejos proteicos |
| `effector_structure` | species | Estructura de efectores |
| `tf_ligand_evidence` | species | Evidencia de ligando TF |
| `substrate_scan` | species | Sustratos candidatos de proteasas |
| `substrate_search` | species | Sustratos candidatos |
| `regulatory_network` | species | Red regulatoria canónica |
| `regulatory_cycles` | species | Ciclos regulatorios |
| `transport_edges` | catalog, species | Aristas de transporte |
| `target_map` | catalog, species | Mapa de targets |
| `curated_pathways` | species | Rutas curadas por especie |

### Referencia × especie (`reference_species`) — 15

| id | modos | nombre |
|---|---|---|
| `metabolism` | species | Red metabólica y brechas |
| `gap_evidence` | species | Evidencia de brechas |
| `tf_candidates` | species | Proteínas reguladoras candidatas (TF) |
| `protein_class` | species | Clases de proteína |
| `ncrna_go` | species | GO ARN |
| `go_mf_cc` | species | GO MF/CC |
| `labels` | species | Etiquetas de proceso |
| `go_bp` | species | GO BP |
| `sigma` | species | Factores sigma y promotores |
| `effector_orthology` | species | Efectores TF por ortología |
| `mobile` | species | Móviles y defensa |
| `mobile_typing` | species | Tipado móvil |
| `taxonomy` | species | Taxonomía y ANI |
| `taxonomy_assign` | species | Asignación taxonómica |
| `membrane` | species | Membrana y transporte |

### Benchmark (`benchmark`) — 1

| id | modos | nombre |
|---|---|---|
| `validation` | benchmark | Validación y benchmarks |

## 5. Correcciones aplicadas

### P0 — contratos rotos

| Módulo | Corrección |
|---|---|
| `pocket_pipeline` | `catalog`; el pipeline es project-only, no de especie |
| `pocket_evidence` | `catalog`; 126/134 leen tablas globales |
| `pocket_evidence.NEEDS` | completado con las 10 tablas que consume |

### Backends de especie con cache-first

| Módulo | Scope | Modos | Comportamiento |
|---|---|---|---|
| `pocket_metals` | `catalog_species` | `catalog`, `species` | `species` filtra cache; si falta, LMetalSite de novo opcional (`max_proteins`) |
| `pocket_allostery` | `catalog_species` | `catalog`, `species` | `species` filtra cache; si falta, PASSer/AlloPred de novo opcional (`max_structures`) |
| `target_map` | `catalog_species` | `catalog`, `species` | `species` filtra cache; si falta, pipeline aislado por genoma (`allow_denovo`) |
| `complexes` | `catalog_species` | `species` | Lee `complexes/<genome>.tsv`; no recalcula |

Ninguno recalcula si el genoma ya está en el catálogo. Si falta:
`pocket_metals`, `pocket_allostery` y `target_map` pueden hacer de novo con
opt-in; `complexes` bloquea.

## 6. Sigma y árbol de la vida

- **`sigma`** es `reference_species`; **`sigma_general`** es
  `catalog_species` (PWMs/referencias + especie).
- Cruzar con el árbol de la vida sería un modo **`comparative`**:
  especie activa + árbol/ortología + PWMs.
- **No está implementado**; no se declara disponible.
- La regla general: especie como unidad base, catálogo para comparar, árbol para
  contextualizar.

## 7. Pendientes reales

| Módulo | Scope | Modos | Falta |
|---|---|---|---|
| `pocket_pipeline` | catalog | catalog | modo especie/project explícito |
| `pocket_evidence` | catalog | catalog | backend de especie |
| `structure` | catalog | catalog | modo especie |
| `evidence` | catalog | catalog | modo especie |
| `targets` | catalog | catalog | modo especie |
| `sigma` | reference_species | species | modo `comparative` |
| `sigma_general` | catalog_species | species | modo `comparative` |

## 8. Cómo asignar un módulo nuevo

1. Elegir `scope` con el árbol de decisión.
2. Declarar `scope` y `modes`:
   ```python
   MODULE = Module(..., scope="catalog_species",
                   modes=("catalog", "species"))
   ```
3. Implementar `status()` por modo.
4. En `species`, aplicar cache-first; si no hay cache, `blocked`.
5. Si `modes` incluye `comparative`, exigir árbol/ortología.
6. Documentarlo en README y aquí.
7. Añadir test en `tests/test_module_modes.py` y
   `tests/test_species_modes.py`.

## 9. Regla

> **`scope` dice qué necesita; `modes` dice qué está implementado.**
> Un `catalog_species` sin `species` es un diseño dual incompleto.
> Un `species` sin cache debe bloquear, no recalcular en silencio.

---

_Última modificación: 2026-11-29._
