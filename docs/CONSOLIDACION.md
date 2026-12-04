# Consolidación documental

> **Última modificación:** 2026-11-27
> **Qué es este archivo:** el mapa de qué documento manda en cada tema, qué
> documentos son históricos y dónde vive la documentación nueva. Nace de la
> fusión de 334 documentos de `docs/` que se solapaban entre agentes.
> **Regla:** no se borra historia. Lo histórico se marca y se deja accesible;
> lo canónico se enlaza desde aquí y desde las fichas de módulo.

## 1. Qué cambió

| Antes | Ahora |
|---|---|
| 15 módulos sin ficha propia | `modules/<id>/README.md` para cada uno + índice `modules/README.md` |
| Literatura sigma en `docs/literature/` | `literatura/literatura_sigma.md` + 7 documentos con nombres auto-explicativos |
| Literatura de bolsillos dispersa en `docs/` | `literatura/literatura_bolsillos.md` + bases/herramientas/coordinación |
| Créditos repartidos en 3 archivos | `CREDITOS.md` central + fichas por módulo |
| Fechas inconsistentes | `tools/docs/stamp_docs.py`; 366 documentos con fecha |
| Enlaces sin verificar | `tools/docs/check_links.py` |
| Fichas sin contrato | `tools/docs/check_credits.py` |
| `structure` hacía demasiado | `pockets` (geometría) y `pocket_metals` (iones) separados |
| Pipelines de ~400 sin módulo | auditoría en [`MODULE_AUDIT.md`](MODULE_AUDIT.md); 7 nuevos módulos |
| oriC/rRNA/complejos solo por CLI | módulos `oric`, `rrna` y `complexes` |

## 2. Mapa por tema

### Anotación

| Rol | Documentos |
|---|---|
| **Canónico** | [`PIPELINE_LOGIC.md`](PIPELINE_LOGIC.md), [`NCRNA_GO.md`](NCRNA_GO.md), [`GO_BP.md`](GO_BP.md), [`GO_MF_CC.md`](GO_MF_CC.md), [`LABELS_MODULE.md`](LABELS_MODULE.md) |
| **Fichas** | [`modules/annotation`](../modules/annotation/README.md), [`ghost`](../modules/ghost/README.md), [`ncrna_go`](../modules/ncrna_go/README.md), [`go_mf_cc`](../modules/go_mf_cc/README.md), [`go_bp`](../modules/go_bp/README.md), [`labels`](../modules/labels/README.md) |
| **Componentes** | [`scripts/rrna`](../scripts/rrna/README.md), [`scripts/oric`](../scripts/oric/README.md) |
| **Histórico** | `AGENT_REANNOTATION_BUILDER.md`, `SIGMA_*` de anotación, `UNKNOWN_REDUCTION_PLAN.md` |

### Metabolismo

| Rol | Documentos |
|---|---|
| **Canónico** | [`PIPELINE_LOGIC.md`](PIPELINE_LOGIC.md), [`PATHWAY_STATE_MODEL.md`](PATHWAY_STATE_MODEL.md), [`PATHWAY_UNCERTAINTY.md`](PATHWAY_UNCERTAINTY.md), [`BREACH_CLOSURE.md`](BREACH_CLOSURE.md), [`ABSENCE_HYPOTHESES.md`](ABSENCE_HYPOTHESES.md) |
| **Fichas** | [`metabolism`](../modules/metabolism/README.md), [`targets`](../modules/targets/README.md) |
| **Componentes** | [`scripts/evidence`](../scripts/evidence/README.md) |
| **Histórico** | `AGENT_CHAIN_BUILDER.md`, `AGENT_GAP_*`, `GAP_*`, `MCSA_*` |

### Regulación y sigma

| Rol | Documentos |
|---|---|
| **Canónico** | [`L2_INTERFACE.md`](L2_INTERFACE.md), [`REGULATORY_NETWORK.md`](REGULATORY_NETWORK.md), [`REGULATORY_EDGES.md`](REGULATORY_EDGES.md), [`TF_MOTIF_EVIDENCE.md`](TF_MOTIF_EVIDENCE.md), [`SIGMA_SPEC.md`](SIGMA_SPEC.md), [`SIGMA_STRATEGIES.md`](SIGMA_STRATEGIES.md) |
| **Fichas** | [`regulation`](../modules/regulation/README.md), [`sigma`](../modules/sigma/README.md), [`labels`](../modules/labels/README.md) |
| **Literatura** | [`literatura/literatura_sigma.md`](../literatura/literatura_sigma.md) |
| **Histórico** | los 24 documentos listados en [`SIGMA_DOCS_INDEX.md`](SIGMA_DOCS_INDEX.md), `AGENT_REGULON_*` |

### Estructura, bolsillos y alostería

| Rol | Documentos |
|---|---|
| **Canónico** | [`FIVE_STRUCTURAL_FILTERS.md`](FIVE_STRUCTURAL_FILTERS.md), [`STRUCTURE_IDENTITY_CRITERION.md`](STRUCTURE_IDENTITY_CRITERION.md), [`POCKET_PIPELINE_V2.md`](POCKET_PIPELINE_V2.md), [`POCKET_DICTIONARY.md`](POCKET_DICTIONARY.md), [`POCKET_ALLOSTERIC.md`](POCKET_ALLOSTERIC.md) |
| **Fichas** | [`structure`](../modules/structure/README.md) |
| **Componentes** | [`scripts/allostery`](../scripts/allostery/README.md) |
| **Literatura** | [`literatura/literatura_bolsillos.md`](../literatura/literatura_bolsillos.md) |
| **Metal (activo)** | `POCKET_METAL_*.md` — los lleva el agente de metales; no se fusionan aquí |

### Genómica comparada y validación

| Rol | Documentos |
|---|---|
| **Canónico** | [`BENCHMARK.md`](BENCHMARK.md), [`BENCHMARK_V4.md`](BENCHMARK_V4.md), [`CALIBRATION_PROTOCOL.md`](CALIBRATION_PROTOCOL.md), [`ANNOTATION_PARITY.md`](ANNOTATION_PARITY.md), [`REFERENCE_GENOMES.md`](REFERENCE_GENOMES.md) |
| **Fichas** | [`taxonomy`](../modules/taxonomy/README.md), [`validation`](../modules/validation/README.md) |
| **Componentes** | [`scripts/reference`](../scripts/reference/README.md) |
| **Histórico** | `BENCHMARK_V2*`, `BENCHMARK_V3*`, `CALIBRATION_*` anteriores a V4 |

### Móviles, membrana y taxonomía

| Rol | Documentos |
|---|---|
| **Canónico** | [`MOBILE_COVERAGE.md`](MOBILE_COVERAGE.md), [`AGENT_MOBILE_BUILDER.md`](AGENT_MOBILE_BUILDER.md), [`AGENT_MEMBRANE_BUILDER.md`](AGENT_MEMBRANE_BUILDER.md), [`AGENT_TAXONOMY_BUILDER.md`](AGENT_TAXONOMY_BUILDER.md) |
| **Fichas** | [`mobile`](../modules/mobile/README.md), [`membrane`](../modules/membrane/README.md), [`taxonomy`](../modules/taxonomy/README.md) |
| **Histórico** | `AGENT_MAPPING_VALIDATOR.md`, `TAXONOMY_AUTO.md` |

### Coordinación de agentes

| Rol | Documentos |
|---|---|
| **Canónico** | [`AGENT_BUS.md`](AGENT_BUS.md), [`ACTIVE_WORK.md`](ACTIVE_WORK.md) |
| **Histórico** | `AGENT_*_BUILDER.md` (prompts de agentes ya cerrados), `NEXT_STEP_HANDOFF.md`, `PLAN_*` |

## 2.1 Módulos pequeños: estructura

La capa de estructura se separó para que cada módulo responda una pregunta:

| Módulo | Pregunta | No hace |
|---|---|---|
| `structure` | ¿qué filtros 3D existen y qué pasaron? | no detecta bolsillos nuevos |
| `pockets` | ¿dónde están las cavidades? | no dice qué tipo de sitio es |
| `pocket_metals` | ¿este bolsillo tiene evidencia de ion? | no predice el ion de novo |
| `pocket_allostery` | ¿este bolsillo tiene prior alostérico? | no demuestra alostería |
| `complexes` | ¿qué subunidades forman un complejo? | no predice interfaz ni estequiometría |

Siguiente separación pendiente: `pocket_catalytic` (M-CSA/EnzyMM),
`pocket_dna` (contactos ADN) y `pocket_effector`, para que `structure` quede
solo como resumen.

## 3. Qué documentos son históricos

La lista completa de documentos sigma históricos está en
[`SIGMA_DOCS_INDEX.md`](SIGMA_DOCS_INDEX.md). Además, se consideran históricos:

- los `AGENT_*_BUILDER.md` cuando su capa ya está implementada;
- los `PLAN_*` y `NEXT_STEP_HANDOFF.md` de fases cerradas;
- los benchmarks `V2`/`V3` cuando existe un `V4` cerrado;
- los `*_HANDOFF.md` de agentes que ya entregaron.

**No se borran**: se marcan aquí y se mueven a `docs/archivo/` con un índice.
En esta fase se archivaron 23 documentos sigma en
[`docs/archivo/sigma/`](archivo/README.md); los enlaces se actualizaron y
`check_links.py` queda en 0 rotos.

## 4. Reglas para el siguiente agente

1. Antes de escribir un documento nuevo, busca en este mapa y en
   [`literatura/README.md`](../literatura/README.md).
2. Si el tema ya tiene canónico, **amplía el canónico**; no crees un `V5` sin
   declarar qué reemplaza.
3. Toda ficha de módulo va en `modules/<id>/README.md`; todo componente sin
   `module.py`, en `scripts/<grupo>/README.md`.
4. Toda literatura va en `literatura/literatura_<tema>.md`; los detalles largos
   pueden quedar al lado.
5. Toda herramienta o base nueva se acredita en [`CREDITOS.md`](../CREDITOS.md)
   **antes** de usarla en un resultado.
6. Fecha de modificación: `python tools/docs/stamp_docs.py --write`.
7. Enlaces: `python tools/docs/check_links.py`.
8. Fichas y créditos: `python tools/docs/check_credits.py --strict`.

## 5. Inventario

```text
docs/                 334 .md + docs/archivo/sigma/ (23 históricos)
modules/              24 fichas + índice
literatura/           13 .md (sigma + bolsillos + índice)
scripts/              7 fichas de componentes
CREDITOS.md            registro central
tools/docs/            3 verificadores
docs/MODULE_AUDIT.md   pipelines de ~400 vs módulos
provenance/            registro de fuentes y contrato de procedencia
tools/catalog/         catálogo SQLite derivado (prototipo)
benchmarks/            registro de benchmarks por módulo
```

## 6. Pendiente

- Fusionar los temas que aún viven solo en `docs/` (regulación, metabolismo,
  benchmarks) en hubs `literatura_*` cuando su revisión cierre.
- Decidir si los `AGENT_*_BUILDER.md` cerrados se archivan en `docs/archivo/`.
- Añadir un índice generado con fechas (`docs/INDICE.md`) y un chequeo en CI.
- Revisar los enlaces rotos preexistentes de los 334 documentos (el chequeo
  actual cubre las fichas nuevas; el resto puede tener deuda histórica).
