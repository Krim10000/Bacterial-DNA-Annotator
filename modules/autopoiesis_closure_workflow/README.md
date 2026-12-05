# Autopoiesis y cierre automático (`autopoiesis_closure_workflow`)

> **Tipo:** orquestador GUI · **Orden:** 96 · **Categoría:** metabolismo
> **Ficha:** [`docs/AUTOPOIESIS_CLOSURE_WORKFLOW.md`](../../docs/AUTOPOIESIS_CLOSURE_WORKFLOW.md)
> **Fuente de verdad del comportamiento:** [`module.py`](module.py)

## Qué hace

Un solo botón para una persona ocupada:

1. comprueba la red reacción→metabolito y, si falta y el genoma tiene
   `genes.tsv`, la construye automáticamente con `metabolic_edges`; después
   ejecuta las auditorías que falten (`metabolic_completeness_audit` y
   `autopoiesis_audit`);
2. ejecuta el ciclo de cierre (`metabolic_closure_cycle`) con etapa 1 y, si
   ESMFold local está disponible, etapa 2 automática de plegado/
   caracterización;
3. reúne todo en un informe con la red, los vacíos explicados por el medio,
   las proteínas candidatas y las prioridades de la etapa 3;
4. recalcula los ciclos regulatorios y compara con la corrida anterior para
   mostrar solo los nuevos (hipótesis topológicas, nunca cierres).

No es una nueva capa científica: **no duplica umbrales ni estados**, solo
ordena y ejecuta los módulos existentes y deja un resumen único.

## Salidas

```text
out/autopoiesis_closure_workflow/<genoma>/
    workflow_summary.json
    autopoiesis_closure_report.md
    state.json
```

Además enlaza las salidas del ciclo de cierre:
`closure_recommendations.tsv`, `closure_candidates.tsv`, `closure_gaps.tsv`.
La GUI muestra el resumen y permite descargar el informe y las prioridades.

## Automatismo y degradación

- **Red metabólica**: si falta `out/metabolic_edges/<genoma>/reaction_metabolite.tsv`
  y hay `genes.tsv`, se construye sola con `metabolic_edges`; si no hay genes,
  el aviso indica que hay que anotar el genoma primero. Si la red sale con
  **0 aristas** (sin EC/UniProt mapeables a Rhea), el flujo se detiene y lo
  explica: no se inventan reacciones.
- **Auditorías**: si faltan, se ejecutan; si existen, se reutilizan. Con
  `force_audits` se recalculan.
- **Plegado**: solo si `auto_fold` está activo **y** ESMFold local está
  instalado. Si no, el flujo continúa y lo declara; nunca falla por ello.
- **Secuencias**: busca `proteins.faa` de especie y, si no existe,
  `data/annotations/<genoma>.faa.gz` del catálogo. Si el `gene_id` de la
  auditoría no coincide con la cabecera del FASTA, lo mapea por coordenadas
  del GFF/`locus_tag`; así la etapa 2 puede funcionar con genomas
  precalculados.
- **Estado del plegado**: la GUI muestra si ESMFold local está disponible; el
  informe distingue backend ausente, plegado desactivado y ausencia de
  candidatas plegables.
- **P2Rank**: si se pliega, predice bolsillos en cada PDB (opción
  `analyze_pockets`, activada por defecto) y los añade a la evidencia; un
  bolsillo no asigna función ni cierra la ruta.
- **Progreso en vivo**: la GUI marca los pasos 1–5 (red, auditoría,
  autopoiesis, cierre y ciclos regulatorios) y cada pliegue de la etapa 2.
- **Ventana de ciclos**: si hay ciclos nuevos, se abre un diálogo con la tabla
  y queda un panel persistente con descarga; no son lazos demostrados.
- **Diagrama de autopoiesis**: cajas verdes/amarillas/naranjas/rojas por
  componente y subsistema, con leyenda; no hay veredicto global.
- **Hallazgos del plegado**: por ronda y candidata, muestra qué cambió de rojo
  a amarillo, qué función/evidencia apareció y cuántos bolsillos P2Rank hay.
- **Presupuesto**: `max_minutes` es orientativo; `max_folds`/`fold_rounds`
  limitan el plegado. Si se agota, el resultado es parcial y reanudable.
- **Estado**: `state.json` guarda fases, opciones y salidas para reanudar.
- **Datos**: no descarga nada; si faltan datos mínimos, devuelve un error
  accionable con enlace a Sistema → Estado.

## Qué no hace

- **No declara un cierre experimental.**
- **No modifica la red metabólica** ni anota enzimas automáticamente.
- **No inventa secuencias, tamaños ni reacciones.**
- **No oculta la falta de backend**: si ESMFold no está, lo dice y mantiene la
  recomendación de plegado externo/validación.

## Herramientas y bases de datos

Reutiliza KEGG, Rhea, UniProt/Swiss-Prot, ChEBI, ESMFold/Folding Everywhere,
Foldseek, Pfam/HMMER, DIAMOND, GO/GOA y las tablas internas del proyecto.
Condiciones y citas en [`../../CREDITOS.md`](../../CREDITOS.md) y
[`../../DATA_NOTICE.md`](../../DATA_NOTICE.md); los datos con licencia no se
redistribuyen.

<!-- auto:contract:start -->

## Contrato del módulo (generado)

> Generado por `tools/modules/docgen.py` a partir de `module.py`, `modules/artifacts.py`, `provenance/sources.tsv` y `benchmarks/registry.tsv`.
> No editar a mano: edita el contrato y ejecuta `python3 tools/modules/docgen.py --write`.

| Campo | Valor |
|---|---|
| `id` | `autopoiesis_closure_workflow` |
| `name` | Autopoiesis y cierre automático |
| `version` | `0.1.0` |
| `scope` | `species` — solo especie activa (genoma/FASTA/proteínas). |
| `modes` | `species` (Especie) |
| `input_kind` | `genome` — id del genoma activo (lo elige la GUI). |
| `deliverable` | `autopoiesis_closure_report` |
| `experimental` | no |
| `gpu` | no |

### Entradas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `pathway_completeness` | `out/metabolic_completeness_audit/<genoma>/pathway_completeness.tsv` | salida lógica bajo `out_root` (sin `ArtifactSpec`). |
| `missing_enzyme_candidates` | `out/metabolic_completeness_audit/<genoma>/missing_enzyme_candidates.tsv` | salida lógica bajo `out_root` (sin `ArtifactSpec`). |
| `autopoiesis_summary` | `out/autopoiesis_audit/<genoma>/autopoiesis_summary.tsv` | salida lógica bajo `out_root` (sin `ArtifactSpec`). |

### Salidas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `autopoiesis_closure_summary` | `out/autopoiesis_closure_workflow/<genoma>/workflow_summary.json` | salida lógica bajo `out_root` (sin `ArtifactSpec`). |
| `autopoiesis_closure_report` | `out/autopoiesis_closure_workflow/<genoma>/autopoiesis_closure_report.md` | salida lógica bajo `out_root` (sin `ArtifactSpec`). |
| `autopoiesis_closure_state` | `out/autopoiesis_closure_workflow/<genoma>/state.json` | salida lógica bajo `out_root` (sin `ArtifactSpec`). |

- **Principal** (`deliverable`): `autopoiesis_closure_report`.
- **Carpeta de ejecución**: `out/autopoiesis_closure_workflow/<genoma>/` (o `out/autopoiesis_closure_workflow/` si la salida no es por genoma).
- **Manifiesto**: cada ejecución deja `run_manifest.json` con el contrato, las opciones, las entradas, las salidas, las métricas y los créditos (ver `modules/store.py`).

### Créditos

- **ChEBI** (`SRC:chebi`) — red, reacciones, EC y metabolitos (decorador `@credit`) · [https://www.ebi.ac.uk/chebi/](https://www.ebi.ac.uk/chebi/)
- **DIAMOND** (`SRC:diamond`) — plegado/caracterización local opt-in (decorador `@credit`) · [https://github.com/bbuchfink/diamond](https://github.com/bbuchfink/diamond)
- **ESMFold** (`SRC:esmfold`) — plegado/caracterización local opt-in (decorador `@credit`) · [https://github.com/facebookresearch/esm](https://github.com/facebookresearch/esm)
- **Foldseek** (`SRC:foldseek`) — plegado/caracterización local opt-in (decorador `@credit`) · [https://github.com/steineggerlab/foldseek](https://github.com/steineggerlab/foldseek)
- **Gene Ontology** (`SRC:go`) — subsistemas de información (decorador `@credit`) · [https://geneontology.org/](https://geneontology.org/)
- **GOA / UniProt-GOA** (`SRC:goa`) — subsistemas de información (decorador `@credit`) · [https://www.ebi.ac.uk/GOA/](https://www.ebi.ac.uk/GOA/)
- **KEGG** (`SRC:kegg`) — red, reacciones, EC y metabolitos (decorador `@credit`) · [https://www.kegg.jp/](https://www.kegg.jp/)
- **Pfam / InterPro** (`SRC:pfam`) — plegado/caracterización local opt-in (decorador `@credit`) · [https://www.ebi.ac.uk/interpro/](https://www.ebi.ac.uk/interpro/)
- **Rhea** (`SRC:rhea`) — red, reacciones, EC y metabolitos (decorador `@credit`) · [https://www.rhea-db.org/](https://www.rhea-db.org/)
- **UniProt / Swiss-Prot** (`SRC:uniprot`) — red, reacciones, EC y metabolitos (decorador `@credit`) · [https://www.uniprot.org/](https://www.uniprot.org/)

### Benchmark

| Estado | Dataset | Métrica | Valor | Fuente |
|---|---|---|---|---|
| no_gold | flujo sintético con auditorías y cierre simulados | estado por etapa y recomendaciones | pruebas unitarias; sin gold de cierre experimental | `modules/autopoiesis_closure_workflow/README.md` |

### GUI

- Autodescubierto en la página **Módulos** (`modules/registry.py`); no hay registro central que editar.
- **11 opciones**: `auto_audit`, `auto_network`, `auto_fold`, `analyze_pockets`, `max_minutes`, `max_folds`, `fold_rounds`, `include_environment`, `include_regulatory_cycles`, `force_audits`, `resume`.
- Botón de ejecución: «🦠 Analizar autopoiesis y cerrar brechas»; `input_kind=genome`.

### Enlaces

- [`module.py`](module.py) — contrato y ejecución.
- [`docs/MODULE_CONTRACT.md`](../../docs/MODULE_CONTRACT.md) — plantilla y ciclo de vida de un módulo.
- [`docs/MODULE_REGISTRY.md`](../../docs/MODULE_REGISTRY.md) — registro generado (contrato + DAG).
- [`docs/CREDITS_MODULES.md`](../../docs/CREDITS_MODULES.md) — créditos por módulo y cobertura.
- [`provenance/sources.tsv`](../../provenance/sources.tsv) — registro de fuentes.

<!-- auto:contract:end -->

---

_Última modificación: 2026-12-04._
