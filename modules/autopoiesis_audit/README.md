# Auditoría de autopoiesis (`autopoiesis_audit`)

> **Última modificación:** 2026-12-01
> **Tipo:** módulo GUI de auditoría · **Orden:** 94 · **Categoría:** metabolismo
> **Ficha conceptual:** [`docs/AUTOPOIESIS_AUDIT.md`](../../docs/AUTOPOIESIS_AUDIT.md)
> **Fuente de verdad del comportamiento:** [`module.py`](module.py)

## Qué hace

Audita, para **un genoma**, la autopoiesis como propiedad de la red y **no**
como una lista de genes ni como un número. Escribe dos tablas: una fila por
componente de cada subsistema (`autopoiesis_subsystems.tsv`) y una fila por
subsistema con su estado agregado (`autopoiesis_summary.tsv`), más un
`summary.json` de trazabilidad.

Los seis subsistemas son:

| `subsystem` | Qué cubre | Componentes auditados |
|---|---|---|
| `precursor_metabolism` | biosíntesis de aminoácidos, nucleótidos, cofactores, precursores centrales | rutas curadas del catálogo esencial (o reacciones KEGG como respaldo) |
| `energy_redox` | glucólisis, TCA, pentosas, anaplerosis, fosforilación oxidativa, quinonas, glutatión/redox | rutas curadas del catálogo esencial |
| `membrane_transport` | lípidos, pared, LPS, amino azúcares y maquinaria de transporte | rutas de envoltura + componente `transport_machinery` |
| `information` | replicación, transcripción, traducción/ribosoma, aminoacil-tRNA, plegamiento | 5 conjuntos GO (o familias génicas de respaldo) |
| `regulation_homeostasis` | regulación transcripcional, transducción de señal, estrés, homeostasis de metales | 4 conjuntos GO (o familias/TF de respaldo) |
| `repair_replication` | reparación de ADN, recombinación, división celular | 3 conjuntos GO (o familias génicas de respaldo) |

## Qué no hace

Estas reglas son parte del contrato, no notas opcionales:

- **No declara autopoiesis global.** Sin un medio/condición experimental
  validada no se puede afirmar que la red se sostenga. El módulo audita
  subsistemas y deja constancia de la condición declarada.
- **No usa un score único** ni una suma ponderada: cada subsistema y cada
  componente se evalúa por separado. No hay fila agregada de genoma con un
  estado global.
- **No prueba ausencia.** Una ausencia de anotación se reporta `unknown`,
  `partial` o `requires_environment`; nunca «no autopoiético», «ausente» ni
  «cerrado».
- **No completa rutas** ni copia K-12: solo lee evidencia local.
- **No interpreta la dependencia como defecto.** Ser auxótrofo, simbionte o
  parásito cambia **qué** componentes sostiene la red con lo que fabrica y qué
  importa del entorno; no la convierte en «no autopoiética».
- **No usa red, subprocess ni bases externas**: solo tablas locales.

## Componentes de los subsistemas metabólicos

### Catálogo y clasificación

El catálogo de rutas es `data/metabolism/essential/essential_pathways.tsv`
(35 rutas curadas). Cada ruta se asigna a un subsistema:

```text
membrane_transport   biosynthesis_vs_degradation == "envelope"
                     o el nombre encaja (?i)lipopolysaccharide|peptidoglycan|
                     lipid|membrane|teichoic|amino sugar
energy_redox         biosynthesis_vs_degradation en {energy, redox, anaplerosis}
                     o map_id en {map00010, map00020, map00030, map00620,
                                  map00190, map00130, map00480, map00630}
precursor_metabolism el resto (aminoácidos, nucleótidos, cofactores,
                     terpenoides, one carbon, etc.)
```

La ruta se emite como componente con su `map_id` (por ejemplo `map00230`).
Si el catálogo esencial no existe, se derivan rutas de
`data/kegg/pathway_reactions.tsv` agrupando por `pathway_id` con la misma
regex de envoltura y los mismos mapas de energía (respaldo declarado, sin
`tier` ni excepción curada). Si tampoco hay KEGG, los tres subsistemas
metabólicos emiten un componente `essential_catalog` en estado `unknown`.

### Unidades de una ruta

Cada ruta se audita como unidades tomadas de
`data/metabolism/essential/essential_priority_targets.tsv` (103 targets
curados: `target`, `rhea`, `ec`, `transport`, `tier`, `known_exception`). Si
la ruta no tiene targets curados, se usan sus reacciones Rhea de
`data/kegg/pathway_reactions.tsv`.

Una unidad está:

- `present`: alguna de sus Rhea aparece en
  `out/metabolic_edges/<genoma>/reaction_metabolite.tsv` con `gene` o
  `protein_id` no vacío.
- `annotation_only`: no aparece la Rhea pero su EC sí está anotada en
  `genes.tsv` o en la red metabólica (anotación sin reacción asociada).
- `missing`: ninguna de las dos cosas.
- sin Rhea ni EC: no comprobable; se reporta `unknown`.

La presencia de una Rhea no es una medición de flujo ni de actividad
enzimática: es anotación de una reacción con un gen/proteína.

### Estados de la ruta

| Estado | Condición |
|---|---|
| `self_maintaining` | todas las unidades presentes |
| `partial` | hay unidades presentes y ausentes (o anotación sin reacción) |
| `requires_environment` | hay evidencia de suministro del entorno para las unidades ausentes |
| `unknown` | sin unidades evaluables, sin datos, o ausencia no demostrada |

Reglas finas:

- Con **alguna** unidad presente, el estado es `partial` salvo que **todas**
  las ausentes estén cubiertas por el entorno, en cuyo caso es
  `requires_environment`.
- Sin ninguna unidad presente, es `requires_environment` si hay evidencia de
  suministro para algún target/producto. Si la cobertura del entorno es
  parcial, `missing` lo declara (`cobertura_entorno=parcial(n/m)`): el estado
  describe la existencia de dependencia del entorno, no que todas las unidades
  estén cubiertas. Si la ruta declara una excepción documentada
  (`exception`/`known_exception`), el estado es `unknown` con
  `excepcion_documentada=true`; si no, `unknown` con
  `ausencia_no_demostrada=true`.
- Una ruta sin unidades en el catálogo queda `unknown` con
  `not_checked=sin_unidades_para_<map_id>`.

### Maquinaria de transporte

El componente `transport_machinery` cuenta, para el genoma:

```text
transportadores inferidos   out/transport_inference/<genoma>/transport_inference.tsv
                            (filas con gen/proteína y direction != unknown)
transporte curado           data/metabolism/transport_curated.tsv (filas del genoma)
proteínas de membrana       data/membrane/<genoma>.tsv (filas type contiene "transport")
```

Con `>= 10` evidencias es `self_maintaining`; con `1..9`, `partial`; con
fuentes presentes pero 0 evidencias, `unknown` (`ausencia_no_demostrada`); sin
ninguna fuente, `unknown` (`not_checked=sin_fuentes_de_transporte`).

## Componentes de información, regulación y reparación

El mapeo es **curado y fijo** (cambiarlo es cambiar la definición operativa
del módulo):

| Subsistema | Componente | Términos GO | Mín. genes GO | Familias de respaldo | Mín. familias |
|---|---|---|---|---|---|
| `information` | `dna_replication` | `GO:0006260`, `GO:0006270` | 10 | dnaA, dnaB, dnaE, dnaG, dnaN, dnaQ, polA, gyrA, gyrB, topA, ligA, ssb, priA | 8 |
| `information` | `rna_transcription` | `GO:0006351`, `GO:0003899` | 10 | rpoA, rpoB, rpoC, rpoD, rho, nusA, nusG, rpoS, rpoH | 6 |
| `information` | `translation_ribosome` | `GO:0006412`, `GO:0005840` | 10 | tsf, tufA, tufB, fusA, infA, infB, infC + regex `^rp[sml][a-z]` | 8 |
| `information` | `trna_aminoacylation` | `GO:0006418`, `GO:0004812` | 3 | alaS…valS (aminoacil-tRNA sintetasas) | 12 |
| `information` | `protein_folding` | `GO:0006457`, `GO:0051082` | 5 | groEL, groES, dnaK, dnaJ, grpE, clpB, htpG, tig, ibpA, ibpB | 5 |
| `regulation_homeostasis` | `transcriptional_regulation` | `GO:0006355`, `GO:0003700` | 20 | `tf_candidates.tsv` (external_tf/hmm_dbd) o producto `transcription\|regulator\|sigma` | 20 |
| `regulation_homeostasis` | `signal_transduction` | `GO:0007165`, `GO:0000155`, `GO:0000160` | 10 | envZ…liaR (dos componentes y quimiotaxis) | 8 |
| `regulation_homeostasis` | `stress_response` | `GO:0006950`, `GO:0006979` | 8 | rpoS…gor (sigma de estrés y detoxificación) | 7 |
| `regulation_homeostasis` | `metal_homeostasis` | `GO:0010038`, `GO:0006826`, `GO:0030001` | 4 | fur, zur, mntR, mntH, copA, zntA, znuA, feoA/B, entA/B, fepA, tonB, exbB/D | 6 |
| `repair_replication` | `dna_repair` | `GO:0006281`, `GO:0006302` | 10 | recA…ung (reparación y mutación) | 10 |
| `repair_replication` | `recombination` | `GO:0006310`, `GO:0006312` | 8 | recA…ssb (recombinación homóloga) | 8 |
| `repair_replication` | `cell_division` | `GO:0051301`, `GO:0000910` | 5 | ftsZ…mreD (divisoma y forma celular) | 8 |

Con `include_go=true` y `data/labels/gene_evidence/<genoma>.tsv` presente se
cuentan **genes únicos** con algún término del componente (se normaliza el
sufijo `_transcribed` de `gene_id`). Estado: `count >= mín` →
`self_maintaining`; `0 < count < mín` → `partial`; `count == 0` → `unknown`
(la ausencia de GO no es ausencia de función).

Sin GO (o con `include_go=false`) se usa el respaldo de familias génicas de
`data/regulation/<genoma>/genes.tsv` (nombre de gen; en `transcriptional_regulation`
se prefieren `data/tf_candidates/<genoma>/tf_candidates.tsv` y, si no existe,
el producto). Ese respaldo es una **heurística declarada**: no es una prueba.
Con 0 familias detectadas el estado se mantiene `unknown`.

## Reglas de estado (solo cuatro)

| `status` | Significado operativo |
|---|---|
| `self_maintaining` | los componentes auditables del subsistema están anotados |
| `partial` | hay componentes presentes y ausentes; la red no se cierra con lo auditado |
| `requires_environment` | hay evidencia local de suministro desde el entorno |
| `unknown` | no hay datos suficientes para decidir; la ausencia **no** está demostrada |

`self_maintaining` significa «los componentes auditables están presentes en la
anotación», no «la bacteria está viva» ni «el subsistema funciona».

## Agregación del resumen

```text
todos los componentes self_maintaining      -> self_maintaining
algún componente partial                    -> partial
sin partial y algún requires_environment    -> requires_environment
en cualquier otro caso                      -> unknown
```

- `n_components` = filas del subsistema.
- `n_present` = componentes `self_maintaining`.
- `n_missing` = `n_components - n_present`; **no** significa que falte el
  componente en el genoma.
- `notes` declara la condición de medio, el conteo por estado, que no se
  declara autopoiesis global y que la ausencia no está demostrada; si
  `max_components` truncó, lo indica con `truncado_por_max_components`.

## Condición y medio

`requires_environment` exige una condición y una fuente de suministro. El
módulo la construye solo con evidencia local:

- `out/transport_inference/<genoma>/transport_inference.tsv`: candidatos de
  importación (`direction` contiene `import`; se excluye `unknown`).
- `data/metabolism/transport_curated.tsv`: transporte curado del genoma.
- `data/metabolism/boundaries.json`: fuentes del medio declarado por el
  proyecto (`sources`); con 3 o más fuentes la condición se etiqueta
  `mineral_definido`, si no `declarado`, y siempre con
  `no_validada_experimentalmente`.

Los nombres se normalizan (minúsculas, sin acentos, espacios ni puntuación) y
se comparan por **nombre completo o palabra completa**, no por subcadena
libre: así `citrate` no cubre `homocitrate`. Esta es una decisión de
honestidad deliberada; el contrato conceptual habla de coincidencia
exacta/subcadena y aquí se restringe a tokens para no inventar dependencias.

La cobertura usa `data/metabolism/tsv/rhea_participants.tsv` +
`chebiId_name.tsv` con tres precauciones documentadas:

1. solo se comparan **productos** de la reacción; importar un sustrato no
   sustituye una reacción ausente;
2. un target curado solo se cubre si el entorno aporta **ese target** (su
   nombre o un alias de producto de Rhea que coincida con él); el resto de
   productos de la reacción no cubren al target;
3. una reacción de respaldo (sin target curado) se cubre si el entorno aporta
   alguno de sus productos.

Además se ignoran co-sustratos universales (agua, protones, iones, cofactores
de transferencia), que aparecerían en casi cualquier reacción.

Sin medio declarado no se puede afirmar que el entorno cubra una ausencia; el
resumen lo dice en `notes` y con `include_environment=false` el suministro no
se usa en absoluto.

## Salidas

```text
out/autopoiesis_audit/<genoma>/autopoiesis_subsystems.tsv
out/autopoiesis_audit/<genoma>/autopoiesis_summary.tsv
out/autopoiesis_audit/<genoma>/summary.json
out/autopoiesis_audit/<genoma>/run_manifest.json   (lo escribe modules/store.py)
```

`autopoiesis_subsystems.tsv`, columnas exactas en este orden:

```text
genome, subsystem, component, status, missing, evidence
```

| Columna | Contenido |
|---|---|
| `genome` | id del genoma auditado |
| `subsystem` | uno de los seis subsistemas |
| `component` | id estable del componente (`map_id` o nombre curado) |
| `status` | uno de los cuatro estados |
| `missing` | unidades ausentes/no comprobadas en pares `clave=valor`; lectura: «no demostrado» |
| `evidence` | pares `clave=valor` (rutas, go_terms, conteos, fuentes); sin tabs/saltos y ≤ 300 caracteres |

`autopoiesis_summary.tsv`, columnas exactas en este orden:

```text
genome, subsystem, n_components, n_present, n_missing, status, notes
```

`summary.json` (extra, no es la entrega principal) guarda genoma, configuración,
condición de medio, fuentes leídas con su ruta, conteos por estado, resumen por
subsistema, `global_status="not_declared_without_condition"`, advertencias,
reglas y límites. No guarda fechas ni valores que rompan el determinismo.

## Opciones

| Opción | Default | Rango | Qué controla |
|---|---:|---|---|
| `include_go` | `true` | bool | usar GO local como evidencia de información/regulación/reparación; si no, familias génicas de respaldo |
| `include_environment` | `true` | bool | usar transporte/medio para `requires_environment`; si `false`, una ausencia nunca se declara cubierta por el entorno |
| `max_components` | `0` | 0–10000 | máximo de componentes por subsistema; `0` = sin límite; el resumen refleja el subconjunto y se avisa del truncamiento |

## Cómo se ejecuta

```bash
# Autoprueba rápida, sin red y sin datos del proyecto
python -m modules --selftest autopoiesis_audit

# Desde la GUI: Módulos → Auditoría de autopoiesis → Ejecutar
```

La corrida real de referencia de K-12 y B. subtilis:

```bash
cd dna_poc && python - <<'PY'
import tempfile
from pathlib import Path
from modules import get
from modules.base import RunContext

m = get("autopoiesis_audit")
out = Path(tempfile.mkdtemp(prefix="autopoiesis_audit_"))
for genome in ("ecoli_k12", "subtilis"):
    res = m.run(RunContext(Path("data"), out, m.config({})), genome)
    print(genome, res.ok, res.metrics["by_subsystem"])
PY
```

No se escribe nunca en `data/` ni en `dna_poc/out/`: el módulo lee las tablas
derivadas del proyecto desde `<proyecto>/out/` (o desde `out_root`) y escribe
solo bajo `out_root/autopoiesis_audit/<genoma>/`.

## Herramientas y bases de datos

| Recurso | Uso en este módulo | Licencia | Crédito |
|---|---|---|---|
| **KEGG** (`map#####`, nombres de ruta) | identificadores y nombres del catálogo curado; respaldo de reacciones de ruta | uso académico; no se redistribuye | [Kanehisa et al. 2023](https://doi.org/10.1093/nar/gkac963) |
| **Rhea** (`RHEA:#####`) | reacciones y participantes de reacción | CC BY 4.0 | [Bansal et al. 2022](https://doi.org/10.1093/nar/gkab1016) |
| **Gene Ontology (GO)** | términos GO de `data/labels/gene_evidence/<genoma>.tsv` | CC BY 4.0 | [GO Consortium 2023](https://doi.org/10.1093/nar/gkac1052) |
| **GOA / UniProt-GOA** | anotación gen–término que alimenta las tablas GO locales | CC BY 4.0 | [UniProt-GOA](https://www.ebi.ac.uk/GOA/) |
| **ChEBI** | nombres de metabolitos para comparar participantes y medio | CC BY 4.0 | [Hastings et al. 2016](https://doi.org/10.1093/nar/gkv1031) |

El proyecto **no redistribuye** KEGG, MetaCyc ni BRENDA. Los créditos
completos, la procedencia y las licencias de datos están en
[`CREDITOS.md`](../../CREDITOS.md); las limitaciones de uso, en
[`DATA_NOTICE.md`](../../DATA_NOTICE.md). Los identificadores de crédito que
declara el decorador `@credit` de `run_fn` son `SRC:kegg`, `SRC:rhea`,
`SRC:go`, `SRC:goa` y `SRC:chebi`; se pueden comprobar contra
[`provenance/sources.tsv`](../../provenance/sources.tsv).

## Créditos y agradecimientos

Este módulo no existiría conceptualmente sin la obra de **Humberto Maturana** y
**Francisco Varela**. Su definición de autopoiesis —la organización de un
sistema vivo como una red de procesos que se produce a sí misma— es la
perspectiva que orienta el diseño: no puntuar «vida», sino auditar qué
componentes de la red están y qué condiciones requiere la red para seguir
produciéndose. Les agradecemos esa mirada, que convierte una lista de genes en
una pregunta por la red.

Referencias:

- Varela, F. J., Maturana, H. R., & Uribe, R. (1974). *Autopoiesis: the
  organization of living systems, its characterization and a model*.
  BioSystems 5(4):187–196. DOI:
  [10.1016/0303-2647(74)90031-8](https://doi.org/10.1016/0303-2647(74)90031-8).
- Maturana, H. R., & Varela, F. J. (1980). *Autopoiesis and Cognition: The
  Realization of the Living*. D. Reidel.
- Maturana, H. R., & Varela, F. J. (1973). *De máquinas y seres vivos: una
  teoría sobre la organización biológica*. Editorial Universitaria.

**Nota de honestidad:** las referencias son el marco conceptual del módulo; los
autores no participaron en el diseño ni en la implementación, y los errores o
interpretaciones son responsabilidad del proyecto. La sección y el
agradecimiento están integrados en
[`CREDITOS.md`](../../CREDITOS.md) («Perspectiva conceptual: autopoiesis»)
desde la integración del 2026-12-01.

## Límites

- No demuestra autopoiesis: audita componentes y declara el estado.
- No demuestra ausencia de función: una ruta no detectada puede ser anotación
  incompleta, homología remota, pérdida real o dependencia ecológica.
- GO es evidencia de anotación, no de actividad; su ausencia no es ausencia.
- Las familias génicas de respaldo usan nombre/producto (y `tf_candidates`):
  son una heurística declarada, no una prueba.
- No hay medio experimental por genoma; `requires_environment` usa el medio del
  proyecto (`boundaries.json`) y el transporte inferido/curado.
- `rhea_participants.tsv` solo aporta productos con nombre ChEBI; una Rhea sin
  nombre resoluble no se puede comprobar por participantes.
- No hay gold universal de autopoiesis ni de rutas para los 400 genomas.
- Un `self_maintaining` significa «los componentes auditables están presentes
  en la anotación», no «la bacteria está viva» ni «el subsistema funciona».
- El contrato declara `consumes` que esta primera versión aún no lee como
  evidencia (`operons`, `operon_genes`, `proteins`, `curated_pathways`,
  `regulatory_network`): quedan documentados como entradas declaradas y no se
  inventa su lectura.

## Deuda de integración

El contrato declara dos artefactos lógicos nuevos que viven bajo `out_root` y no
en `data_root`:

```text
autopoiesis_subsystems -> autopoiesis_audit/<genoma>/autopoiesis_subsystems.tsv
autopoiesis_summary    -> autopoiesis_audit/<genoma>/autopoiesis_summary.tsv
```

Estado verificado en el árbol de trabajo (2026-12-01):

- los dos ids están declarados en
  `modules/artifacts.py::UNREGISTERED_ARTIFACTS` (deuda visible); el bloque
  generado al final de este archivo lo refleja;
- `modules/graph.py::FASTA_POLICY` incluye el módulo, `benchmarks/registry.tsv`
  tiene una fila `no_gold` y `docs/MODULE_REGISTRY.*`/`docs/CREDITS_MODULES.*`
  están regenerados;
- los créditos se declaran con `@credit` en `run_fn` y la prosa de
  [`CREDITOS.md`](../../CREDITOS.md) ya incluye la sección de Maturana/Varela;
- opcional para el lead: registrar los dos ids en
  `modules/planner.py::OUT_ARTIFACTS` para que el DAG los resuelva; no es
  imprescindible porque `ModuleResult.outputs` usa las claves de artefacto.
- Este módulo **no** edita `modules/artifacts.py`, `modules/planner.py`,
  `modules/graph.py`, `docs/MODULE_REGISTRY.*`, `docs/CREDITS_MODULES.*` ni
  `CREDITOS.md`.

## Documentación relacionada

- [Ficha conceptual de la auditoría](../../docs/AUTOPOIESIS_AUDIT.md)
- [Autopoiesis: definición y capas](../../docs/AUTOPOIESIS.md)
- [Brechas y cierre autopoiético](../../docs/AUTOPOIETIC_GAP_ANALYSIS.md)
- [Autopoiesis con GO y rutas curadas](../../docs/AUTOPOIETIC_CURATED_PATHWAYS.md)
- [Estado global y auditoría de módulos](../../docs/GLOBAL_STATE_AND_MODULE_AUDIT.md)
- [Créditos del proyecto](../../CREDITOS.md)
- [Módulos](../README.md)

<!-- auto:contract:start -->

## Contrato del módulo (generado)

> Generado por `tools/modules/docgen.py` a partir de `module.py`, `modules/artifacts.py`, `provenance/sources.tsv` y `benchmarks/registry.tsv`.
> No editar a mano: edita el contrato y ejecuta `python3 tools/modules/docgen.py --write`.

| Campo | Valor |
|---|---|
| `id` | `autopoiesis_audit` |
| `name` | Auditoría de autopoiesis |
| `version` | `0.1.0` |
| `scope` | `species` — solo especie activa (genoma/FASTA/proteínas). |
| `modes` | `species` (Especie) |
| `input_kind` | `genome` — id del genoma activo (lo elige la GUI). |
| `deliverable` | `autopoiesis_subsystems` |
| `experimental` | sí |
| `gpu` | no |

### Entradas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `genes` | `data/regulation/{genome}/genes.tsv` | Genes normalizados con coordenadas, hebra y producto. |
| `metabolic_edges` | `out/metabolic_edges/<genoma>/reaction_metabolite.tsv` | salida lógica bajo `out_root` (sin `ArtifactSpec`). |
| `transport_inference` | `out/<módulo>/<genoma>/ (id lógico)` | entrada lógica sin `ArtifactSpec` (deuda declarada). |
| `regulatory_network` | `out/regulatory_network/<genoma>/edges.tsv` | salida lógica bajo `out_root` (sin `ArtifactSpec`). |
| `tf_candidates` | `data/tf_candidates/{genome}/tf_candidates.tsv` | Candidatos de factor de transcripción. |
| `membrane` | `data/membrane/{genome}.tsv` | Clasificación de membrana, señal péptido y transporte. |

### Salidas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `autopoiesis_subsystems` | `out/autopoiesis_audit/<genoma>/autopoiesis_subsystems.tsv` | salida lógica bajo `out_root` (sin `ArtifactSpec`). |
| `autopoiesis_summary` | `out/autopoiesis_audit/<genoma>/autopoiesis_summary.tsv` | salida lógica bajo `out_root` (sin `ArtifactSpec`). |

- **Principal** (`deliverable`): `autopoiesis_subsystems`.
- **Carpeta de ejecución**: `out/autopoiesis_audit/<genoma>/` (o `out/autopoiesis_audit/` si la salida no es por genoma).
- **Manifiesto**: cada ejecución deja `run_manifest.json` con el contrato, las opciones, las entradas, las salidas, las métricas y los créditos (ver `modules/store.py`).

### Créditos

- **ChEBI** (`SRC:chebi`) — nombres de metabolitos para el suministro del entorno (decorador `@credit`) · [https://www.ebi.ac.uk/chebi/](https://www.ebi.ac.uk/chebi/)
- **Gene Ontology** (`SRC:go`) — anotación génica de información/regulación (decorador `@credit`) · [https://geneontology.org/](https://geneontology.org/)
- **GOA / UniProt-GOA** (`SRC:goa`) — anotación génica de información/regulación (decorador `@credit`) · [https://www.ebi.ac.uk/GOA/](https://www.ebi.ac.uk/GOA/)
- **KEGG** (`SRC:kegg`) — rutas y reacciones (decorador `@credit`) · [https://www.kegg.jp/](https://www.kegg.jp/)
- **Rhea** (`SRC:rhea`) — rutas y reacciones (decorador `@credit`) · [https://www.rhea-db.org/](https://www.rhea-db.org/)

### Benchmark

| Estado | Dataset | Métrica | Valor | Fuente |
|---|---|---|---|---|
| partial | K-12 y B. subtilis con datos locales | estado por subsistema | K-12 20 self/19 partial/3 requires_env/6 unknown; Bsub 19/21/0/8 (48 componentes) | `modules/autopoiesis_audit/README.md` |

### GUI

- Autodescubierto en la página **Módulos** (`modules/registry.py`); no hay registro central que editar.
- **3 opciones**: `include_go`, `include_environment`, `max_components`.
- Botón de ejecución: «Ejecutar módulo»; `input_kind=genome`.

### Enlaces

- [`module.py`](module.py) — contrato y ejecución.
- [`docs/MODULE_CONTRACT.md`](../../docs/MODULE_CONTRACT.md) — plantilla y ciclo de vida de un módulo.
- [`docs/MODULE_REGISTRY.md`](../../docs/MODULE_REGISTRY.md) — registro generado (contrato + DAG).
- [`docs/CREDITS_MODULES.md`](../../docs/CREDITS_MODULES.md) — créditos por módulo y cobertura.
- [`provenance/sources.tsv`](../../provenance/sources.tsv) — registro de fuentes.

<!-- auto:contract:end -->
