# Ciclo de cierre metabólico (`metabolic_closure_cycle`)

> **Tipo:** módulo GUI de análisis · **Orden:** 95 · **Categoría:** metabolismo
> **Ficha conceptual:** [`docs/METABOLIC_CLOSURE_CYCLE.md`](../../docs/METABOLIC_CLOSURE_CYCLE.md)
> **Fuente de verdad del comportamiento:** [`module.py`](module.py)

## Qué hace

Convierte la auditoría de completitud metabólica en un **plan de trabajo en
tres etapas**, sin inventar cierres. Parte de las tablas que ya produce
`metabolic_completeness_audit`:

```text
out/metabolic_completeness_audit/<genoma>/
    pathway_completeness.tsv
    missing_enzyme_candidates.tsv
    review_priority.tsv
        ↓
metabolic_closure_cycle
        ├─ closure_gaps.tsv            red, vacíos y explicación
        ├─ closure_candidates.tsv      proteínas candidatas y evidencia
        ├─ closure_recommendations.tsv etapa 3: prioridades y tamaño
        ├─ closure_report.md           informe legible
        └─ summary.json                trazabilidad y conteos
```

### Etapa 1 — red y vacíos

Clasifica cada paso auditado:

- `present` / `enzyme_present`: ya está en la red anotada;
- `environment_supplied` / `auxotrophy_candidate`: depende del medio;
- `missing_transport`: paso de transporte o metabolito transportable;
- `missing_annotation`: hueco de mapeo/anotación, no prueba de enzima ausente;
- `known_exception`: excepción curada;
- `missing_enzyme`: sin explicación por medio/transporte/anotación;
- `unknown`: no comprobado.

Cruza los huecos `missing_enzyme` con las proteínas no descritas que ya priorizó
la auditoría. La sospecha se etiqueta **débil / moderada / fuerte** a partir de
los canales declarados; **no es una probabilidad ni una función demostrada**.

### Etapa 2 — plegar y caracterizar (opt-in)

Con `allow_fold=true`:

1. selecciona candidatas sin analizar que estén en el rango del backend local
   (ESMFold CPU, 50–400 aa en esta instalación);
   - tras plegar, si `analyze_pockets=true` y `p2rank` está instalado, predice
     bolsillos sobre el PDB y los guarda como evidencia geométrica;
2. las pliega con `webapp.folding_everywhere`;
3. las caracteriza con el catálogo de funciones, DIAMOND/Pfam y las tablas
   locales disponibles;
4. repite la evaluación hasta `fold_rounds`.

Nunca modifica la red ni convierte un hueco en «cerrado». Si ESMFold no está
instalado, la etapa 2 no se ejecuta y el informe lo dice.

### Etapa 3 — recomendaciones

Para cada hueco que sigue abierto produce una recomendación explícita:

- qué enzima falta (EC/Rhea), accesión de referencia y tamaño conocido si está
  en `refs.tsv` + UniProt;
- proteína candidata, longitud y sospecha;
- si es plegable en local o no (`demasiado corta/larga`, ya plegada/analizada);
- qué hacer: plegar localmente, buscar estructura/homología externa, revisar
  contexto/dominios o validar experimentalmente.

## Qué no hace

- **No declara cierres experimentales.** `status=hipotesis_no_cierre`.
- **No añade reacciones ni enzimas** a la red metabólica.
- **No inventa secuencias ni tamaños**: si falta `proteins.faa` o la longitud,
  lo declara.
- **No usa red** para el flujo por defecto; el plegado local es opt-in y no
  envía datos.
- **No interpreta el medio como defecto**: una auxotrofía o dependencia de
  transporte es una condición del entorno, no una prueba de «no autopoiético».

## Entradas

| Entrada | Obligatoria | Uso |
|---|---|---|
| `out/metabolic_completeness_audit/<genoma>/pathway_completeness.tsv` | sí | red y vacíos |
| `.../missing_enzyme_candidates.tsv` | no | candidatas |
| `.../review_priority.tsv` | no | tipo de candidata y canales |
| `data/regulation/<genoma>/proteins.faa` | no | secuencias para plegar |
| `out/autopoiesis_audit/<genoma>/autopoiesis_summary.tsv` | no | contexto por subsistema |
| `out_fl/function_catalog/analysis_registry.json` | no | análisis de catálogo ya hechos |
| `data/metabolism/targets/refs.tsv` + `data/db/uniprot_sprot.fasta` | no | tamaño de referencia de la enzima que falta |

## Salidas

- `closure_gaps.tsv`: una fila por vacío con explicación, etapa 1, candidata
  principal y recomendación de etapa 3.
- `closure_candidates.tsv`: candidata por hueco con sospecha, longitud,
  canales, si está analizada/plegada y si es plegable en local.
- `closure_recommendations.tsv`: etapa 3 para revisión humana.
- `closure_report.md`: informe con red, vacíos, etapas y límites.
- `summary.json`: conteos, rondas, configuración, avisos y límites.

### Herramientas y bases de datos

Este módulo reutiliza datos y herramientas de terceros; sus condiciones están
en [`CREDITOS.md`](../../CREDITOS.md) y en `provenance/sources.tsv`:

- **KEGG, Rhea, UniProt/Swiss-Prot, ChEBI** — rutas, reacciones, EC y nombres
  de metabolitos;
- **Pfam/HMMER, DIAMOND** — dominios y homología cuando hay tablas locales;
- **ESMFold / Folding Everywhere, Foldseek, M-CSA/EnzyMM** — plegado y
  caracterización local **opt-in**;
- el resto de tablas internas del proyecto.

Los datos con licencia no se redistribuyen: se descargan o se generan en el
equipo del usuario según [`docs/FULL_CAPACITY.md`](../../docs/FULL_CAPACITY.md).

## Límites

- Una candidata es una **prioridad de validación**, no una función demostrada.
- Plegar solo da una geometría/modelo; no demuestra catálisis.
- `missing_enzyme` significa «sin evidencia en la red anotada», no ausencia
  real de la enzima.
- Los pasos `unknown` no se convierten en `missing_enzyme`.
- La etapa 2 depende de que ESMFold local esté instalado; si no, la etapa 3
  seguirá recomendando candidatas y plegado externo/validación.

<!-- auto:contract:start -->

## Contrato del módulo (generado)

> Generado por `tools/modules/docgen.py` a partir de `module.py`, `modules/artifacts.py`, `provenance/sources.tsv` y `benchmarks/registry.tsv`.
> No editar a mano: edita el contrato y ejecuta `python3 tools/modules/docgen.py --write`.

| Campo | Valor |
|---|---|
| `id` | `metabolic_closure_cycle` |
| `name` | Ciclo de cierre metabólico |
| `version` | `0.1.0` |
| `scope` | `species` — solo especie activa (genoma/FASTA/proteínas). |
| `modes` | `species` (Especie) |
| `input_kind` | `genome` — id del genoma activo (lo elige la GUI). |
| `deliverable` | `closure_cycle_recommendations` |
| `experimental` | no |
| `gpu` | no |

### Entradas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `pathway_completeness` | `out/metabolic_completeness_audit/<genoma>/pathway_completeness.tsv` | salida lógica bajo `out_root` (sin `ArtifactSpec`). |
| `missing_enzyme_candidates` | `out/metabolic_completeness_audit/<genoma>/missing_enzyme_candidates.tsv` | salida lógica bajo `out_root` (sin `ArtifactSpec`). |
| `review_priority` | `out/metabolic_completeness_audit/<genoma>/review_priority.tsv` | salida lógica bajo `out_root` (sin `ArtifactSpec`). |
| `autopoiesis_summary` | `out/autopoiesis_audit/<genoma>/autopoiesis_summary.tsv` | salida lógica bajo `out_root` (sin `ArtifactSpec`). |

### Salidas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `closure_cycle_gaps` | `out/metabolic_closure_cycle/<genoma>/closure_gaps.tsv` | salida lógica bajo `out_root` (sin `ArtifactSpec`). |
| `closure_cycle_candidates` | `out/metabolic_closure_cycle/<genoma>/closure_candidates.tsv` | salida lógica bajo `out_root` (sin `ArtifactSpec`). |
| `closure_cycle_recommendations` | `out/metabolic_closure_cycle/<genoma>/closure_recommendations.tsv` | salida lógica bajo `out_root` (sin `ArtifactSpec`). |
| `closure_cycle_summary` | `out/metabolic_closure_cycle/<genoma>/summary.json` | salida lógica bajo `out_root` (sin `ArtifactSpec`). |

- **Principal** (`deliverable`): `closure_cycle_recommendations`.
- **Carpeta de ejecución**: `out/metabolic_closure_cycle/<genoma>/` (o `out/metabolic_closure_cycle/` si la salida no es por genoma).
- **Manifiesto**: cada ejecución deja `run_manifest.json` con el contrato, las opciones, las entradas, las salidas, las métricas y los créditos (ver `modules/store.py`).

### Créditos

- **ChEBI** (`SRC:chebi`) — rutas, reacciones, EC y nombres de metabolitos (decorador `@credit`) · [https://www.ebi.ac.uk/chebi/](https://www.ebi.ac.uk/chebi/)
- **DIAMOND** (`SRC:diamond`) — plegado/caracterización local opt-in (decorador `@credit`) · [https://github.com/bbuchfink/diamond](https://github.com/bbuchfink/diamond)
- **ESMFold** (`SRC:esmfold`) — plegado/caracterización local opt-in (decorador `@credit`) · [https://github.com/facebookresearch/esm](https://github.com/facebookresearch/esm)
- **Foldseek** (`SRC:foldseek`) — plegado/caracterización local opt-in (decorador `@credit`) · [https://github.com/steineggerlab/foldseek](https://github.com/steineggerlab/foldseek)
- **KEGG** (`SRC:kegg`) — rutas, reacciones, EC y nombres de metabolitos (decorador `@credit`) · [https://www.kegg.jp/](https://www.kegg.jp/)
- **P2Rank** (`SRC:p2rank`) — bolsillos sobre modelos plegados (decorador `@credit`) · [https://github.com/rdk/p2rank](https://github.com/rdk/p2rank)
- **Pfam / InterPro** (`SRC:pfam`) — plegado/caracterización local opt-in (decorador `@credit`) · [https://www.ebi.ac.uk/interpro/](https://www.ebi.ac.uk/interpro/)
- **Rhea** (`SRC:rhea`) — rutas, reacciones, EC y nombres de metabolitos (decorador `@credit`) · [https://www.rhea-db.org/](https://www.rhea-db.org/)
- **UniProt / Swiss-Prot** (`SRC:uniprot`) — rutas, reacciones, EC y nombres de metabolitos (decorador `@credit`) · [https://www.uniprot.org/](https://www.uniprot.org/)

### Benchmark

| Estado | Dataset | Métrica | Valor | Fuente |
|---|---|---|---|---|
| no_gold | pruebas sintéticas de las etapas 1–3 | estados y recomendaciones | pruebas unitarias; sin gold de cierre experimental | `modules/metabolic_closure_cycle/README.md` |

### GUI

- Autodescubierto en la página **Módulos** (`modules/registry.py`); no hay registro central que editar.
- **11 opciones**: `include_environment`, `max_gaps`, `max_candidates_per_gap`, `allow_fold`, `fold_rounds`, `max_fold`, `analyze_folded`, `analyze_pockets`, `use_reference_lengths`, `max_report_recommendations`, `include_autopoiesis`.
- Botón de ejecución: «Ejecutar ciclo de cierre»; `input_kind=genome`.

### Enlaces

- [`module.py`](module.py) — contrato y ejecución.
- [`docs/MODULE_CONTRACT.md`](../../docs/MODULE_CONTRACT.md) — plantilla y ciclo de vida de un módulo.
- [`docs/MODULE_REGISTRY.md`](../../docs/MODULE_REGISTRY.md) — registro generado (contrato + DAG).
- [`docs/CREDITS_MODULES.md`](../../docs/CREDITS_MODULES.md) — créditos por módulo y cobertura.
- [`provenance/sources.tsv`](../../provenance/sources.tsv) — registro de fuentes.

<!-- auto:contract:end -->

---

_Última modificación: 2026-12-04._
