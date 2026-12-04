# Candidatos teóricos de reguladores por operón (`operon_regulator_candidates`)

> **Última modificación:** 2026-12-01
> **Tipo:** módulo GUI · **Orden:** 61 · **Categoría:** regulación
> **Alcance:** `catalog_species` · **Modos:** `species`
> **Fuente de verdad del comportamiento:** [`module.py`](module.py) y
> [`docs/OPERON_REGULATOR_CANDIDATES.md`](../../docs/OPERON_REGULATOR_CANDIDATES.md).

## Qué hace

Guarda, para cada operón, el **espacio de metabolitos** (sustratos/productos)
de las reacciones de sus genes y propone **candidatos teóricos de reguladores**
usando la evidencia TF–ligando, de bolsillo/estructura y de dominio DBD ya
calculada. Incluye proteínas poco caracterizadas: candidatos rescatados por
predictor externo (`tf_candidate=yes`) sin familia HMM y TFs con DBD pero sin
ligando conocido.

No hace docking, no ejecuta Rhea/RegulonDB/PRODORIC/P2Rank, no consulta la red
y no escribe en `data/`.

```text
data/regulation/<genoma>/operon_genes.tsv      operón → gen (orden interno)
data/regulation/<genoma>/genes.tsv             alias del gen (locus, acc, producto)
out/metabolic_edges/<genoma>/reaction_metabolite.tsv
                                               gen → reacción → metabolito
data/tf_candidates/<genoma>/tf_candidates.tsv  DBD, familia, contexto, TF poco caracterizado
out/effector_consensus/<genoma>/tf_effector_edges.tsv
                                               TF → ligando/efector conocido
out/tf_ligand_evidence/<genoma>/tf_ligand_edges.tsv
                                               TF → ligando y bolsillo publicado
out/pocket_catalog/<genoma>/pockets.tsv        bolsillos P2Rank (opcional)
        │
        ├── espacio de metabolitos por operón (todos los sustratos/productos)
        │        │
        │        ├── ligando conocido que coincide (exacto/normalizado/alias)
        │        │        → known_ligand_match · candidate
        │        └── TF codificado en el operón, sin ligando conocido:
        │                 con bolsillo → structural_pocket · theoretical_candidate
        │                 con DBD     → theoretical_dbd · theoretical_candidate
        │
        ▼
out/operon_regulator_candidates/<genoma>/operon_metabolites.tsv
out/operon_regulator_candidates/<genoma>/theoretical_regulators.tsv
out/operon_regulator_candidates/<genoma>/summary.json
```

## Qué no hace

- No afirma unión, afinidad, Kd, activación ni represión.
- No cierra ciclos regulatorios ni conecta metabolito → TF de vuelta.
- No inventa reacciones, metabolitos ni parejas TF–ligando.
- No trata la ausencia de un dato como ausencia biológica: un operón sin
  reacciones queda con `missing=metabolites` en el resumen y **no** produce
  filas teóricas.
- No atribuye al TF la regulación del operón: la asociación es el espacio de
  ligandos (conocido) o la posición genómica (contexto de operón).
- No recalcula fuentes ni escribe fuera de `out/`.

## Entradas

| Entrada | Uso | Obligatoria |
|---|---|---|
| `data/regulation/<genoma>/operon_genes.tsv` | operón → gen y orden interno | sí |
| `data/regulation/<genoma>/genes.tsv` | alias de gen (`gene_id`/`locus_tag`/`acc`) | recomendada |
| `out/metabolic_edges/<genoma>/reaction_metabolite.tsv` | gen → reacción → metabolito (`role=consume/product`) | sí |
| `data/tf_candidates/<genoma>/tf_candidates.tsv` | `hmm_dbd`, `tf_candidate`, contexto de operón, confianza | sí |
| `out/effector_consensus/<genoma>/tf_effector_edges.tsv` | ligando/efector conocido declarado | una de dos |
| `out/tf_ligand_evidence/<genoma>/tf_ligand_edges.tsv` | ligando y bolsillo publicado | una de dos |
| `out/pocket_catalog/<genoma>/pockets.tsv` | bolsillos P2Rank ya calculados | no |

`input_root` permite leer los artefactos `out/` desde otra raíz ya calculada
(p. ej. `results/five_species`) sin copiarlos. La escritura sigue siendo
`out/operon_regulator_candidates/<genoma>/`.

## Salidas

### `operon_metabolites.tsv`

Exactamente 8 columnas, en este orden:

```text
genome, operon_id, operon_label, gene, reaction, metabolite, role, source
```

Una fila por **operón × metabolito × rol**, deduplicada. `role` conserva el rol
de la tabla de entrada: `consume` (sustrato consumido) o `product` (producto).
`source` es la tabla de procedencia del metabolismo.

### `theoretical_regulators.tsv`

Exactamente 15 columnas, en este orden:

```text
genome, operon_id, operon_label, operon_metabolites, n_metabolites,
candidate_tf, protein_id, dbd, known_ligand, matched_metabolite,
evidence_type, score, claim_level, status, missing
```

| Campo | Semántica |
|---|---|
| `genome` | genoma consultado |
| `operon_id` | operón evaluado |
| `operon_label` | etiqueta legible: `gen` o `primer_gen..último_gen` |
| `operon_metabolites` | espacio de metabolitos del operón, `; `-separado |
| `n_metabolites` | metabolitos únicos del espacio (sin repetir por rol) |
| `candidate_tf` | nombre del gen del TF candidato |
| `protein_id` | proteína del candidato |
| `dbd` | familia `hmm_dbd` o `external_tf_candidate` si el rescate fue externo |
| `known_ligand` | ligando declarado por la fuente TF–ligando (vacío si no hay) |
| `matched_metabolite` | metabolito del operón que coincide (vacío si no hay) |
| `evidence_type` | `known_ligand_match`, `structural_pocket` o `theoretical_dbd` |
| `score` | heurística 1.0/0.8/0.6/0.4/0.2; **no** es probabilidad ni afinidad |
| `claim_level` | constante `theoretical_candidate` |
| `status` | `candidate` o `theoretical_candidate` |
| `missing` | `ligand` si el TYPE teórico carece de ligando; vacío en known match |

### `summary.json`

Conteos, procedencia de las entradas, cobertura, tipos de evidencia,
histogramas (`by_ligand_group`, `by_candidate_tf`, `by_dbd_family`),
`missing` (metabolitos/ligando/ligand_evidence), benchmark `partial/no_gold`,
reglas, limitaciones y `warnings`. Incluye `binding_claim=false`,
`regulatory_link_claim=false` y `cycle_closure=false`.

## Tipos de evidencia y estados

| `evidence_type` | Cuándo se emite | `status` | `missing` |
|---|---|---|---|
| `known_ligand_match` | TF con ligando conocido que coincide con un metabolito del operón (exacto, normalizado o alias curado) | `candidate` | vacío |
| `structural_pocket` | TF codificado en el operón, con bolsillo/estructura publicado y **sin** ligando conocido | `theoretical_candidate` | `ligand` |
| `theoretical_dbd` | TF codificado en el operón, con DBD y **sin** ligando conocido ni bolsillo | `theoretical_candidate` | `ligand` |

`claim_level=theoretical_candidate` es una constante de la capa: incluso un
`known_ligand_match` es una hipótesis textual, no una unión demostrada.
`missing=metabolites` no se emite como fila: un operón sin reacciones no
produce filas teóricas y el motivo queda en `summary.json`.

## Filtro de metabolitos ubicuos

`GENERIC_LIGANDS` excluye de la coincidencia específica los ligandos
ubicuos (ATP/ADP, GTP, H+/H2O, fosfato, NAD/NADH, CoA, O2/CO2, amonio, …).
Siguen en `operon_metabolites.tsv` como espacio metabólico del operón, pero
no elevan una coincidencia a `known_ligand_match`: un TF cuyo único ligando
declarado sea ubicuo no se propone por esa vía. El filtro compara el nombre
normalizado y el alias (p. ej. `Inorganic phosphate`/`Phospate` caen en el
mismo grupo ubicuo). Los descartes se publican en `summary.json`:
`n_generic_ligand_skipped` e
`input_stats.ligand_matching.generic_ligand_skipped`.

## Asociación de candidatos

Hay dos vías explícitas, sin inventar aristas:

1. **Espacio de ligandos (global).** Para cada operón se compara su espacio de
   metabolitos con los ligandos declarados para **todos** los TF del genoma
   que pasan el filtro DBD/`tf_candidate=yes`. Un TF cuyo ligando conocido
   aparece en el operón es candidato a regularlo (hipótesis de sensor
   metabólico). Es la vía de `known_ligand_match`.
2. **Contexto de operón (posicional).** Un TF codificado en el operón
   (`context_operon`) y sin ligando conocido se propone por cercanía genómica:
   `structural_pocket` si además tiene bolsillo/estructura, o `theoretical_dbd`
   si solo tiene DBD. Es una hipótesis posicional (posible autorregulación o
   regulador asociado a la vía), **no** una arista regulatoria.

Un TF con DBD que no está codificado en el operón y no tiene un ligando en su
espacio de metabolitos no se propone: no hay evidencia que lo asocie a ese
operón. Un TF con ligando conocido que no coincide con ningún metabolito del
operón no se etiqueta como "sin ligando".

## Coincidencia y `score`

| Nivel | Regla | Ejemplo | `score` |
|---|---|---|---|
| `exact` | misma cadena tras recortar espacios | `L-tryptophan` = `L-tryptophan` | `1.0` |
| `normalized` | igual tras NFKC, minúsculas y separadores | `L-Arabinose` ≈ `L-arabinose` | `0.8` |
| `alias` | mismo grupo curado de alias | `Arabinose` ≈ `L-arabinose`; `cAMP` ≈ `3',5'-cyclic AMP` | `0.6` |
| `structural_pocket` | evidencia de bolsillo, ligando desconocido | — | `0.4` |
| `theoretical_dbd` | solo DBD, sin ligando conocido | — | `0.2` |

Alias curados principales: `Tryptophan`/`L-tryptophan`, `cAMP`/`cyclic-AMP`,
`Arabinose`/`L-arabinose`, `Glucose`/`D-glucose`, `Xylose`/`D-xylose`,
`Trehalose`/`alpha,alpha-trehalose`, `Citrate`/`citric acid`, `H2O2`/
`hydrogen peroxide`, `phosphate`/`inorganic phosphate`, aminoácidos con su
forma `L-` y abreviaturas `ATP`/`GTP`/`CoA`/`NADH`.

El alias acepta el nombre base sin estereoquímica (p. ej. `Tryptophan` ≈
`L-tryptophan`) y no mezcla enantiómeros con nombre propio (`D-tryptophan` no
es `L-tryptophan`). Un alias es apoyo textual revisable, no identidad química.

## Reglas

- **Solo sustratos/productos reales.** El espacio de ligandos sale de
  `reaction_metabolite.tsv`; no se inventan metabolitos.
- **Solo TF candidatos.** Candidato válido = `tf_candidate=yes` o `hmm_dbd` de
  familia concreta (se excluyen familias genéricas, HTH móvil/transposasa,
  arquitectura `non_tf_mobile` y `family_action=veto`).
- **Ligandos ubicuos.** `GENERIC_LIGANDS` impide que ATP, fosfato, CoA y
  similares eleven una coincidencia a `known_ligand_match`; no se borran del
  espacio de metabolitos.
- **Prioridad de evidencia.** known ligand > bolsillo > DBD.
- **Deduplicación.** `operon_metabolites`: por operón × metabolito × rol.
  `theoretical_regulators`: por operón × TF × tipo de evidencia (y metabolito
  coincidente normalizado), conservando la mejor coincidencia.
- **Sin metabolismo no hay filas teóricas.** `missing=metabolites` en resumen.
- **Sin unión ni cierre.** `claim_level=theoretical_candidate` en todas las
  filas; el resumen declara `binding_claim=false`, `cycle_closure=false`.
- **Transporte explícito.** Las reacciones `status=transport_reaction` se
  incluyen por defecto; la opción `include_transport=false` las excluye.

## Resumen (`summary.json`)

Claves principales:

```text
module, version, genome, status, claim_level, evidence_types, statuses
binding_claim: false, regulatory_link_claim: false, cycle_closure: false
benchmark: {status: "partial", gold: false, no_gold: true, metric, note}
columns: {operon_metabolites: [...], theoretical_regulators: [...]}
score_heuristic, inputs, input_stats
n_operons, n_operons_with_metabolites, n_operons_without_metabolites
n_operon_metabolite_rows, n_operons_with_candidates
n_theoretical_rows, n_candidate, n_theoretical_candidate
n_tf_pool, n_tfs_with_known_ligand, n_tfs_with_known_match,
n_operons_with_known_match, n_generic_ligand_skipped
input_stats.ligand_matching: {generic_ligand_skipped, matches,
                              unique_matches, tfs_with_match,
                              operons_with_match}
by_evidence_type, by_status, by_missing, by_ligand_group,
by_ligand_source, by_candidate_tf, by_dbd_family
coverage: {operons_with_metabolites_over_total,
           operons_with_candidates_over_with_metabolites}
missing: {metabolites: {...}, ligand: {...}, ligand_evidence: {...}}
rules, limitations, warnings
```

`coverage` es cobertura de datos, no accuracy. Los ligandos ubicuos se
descartan de la coincidencia específica (ver
[Filtro de metabolitos ubicuos](#filtro-de-metabolitos-ubicuos)); el
histograma `by_ligand_group` muestra solo los ligandos que quedan y el README
no los interpreta como biología demostrada.

## Benchmark `partial` / `no_gold`

**Estado:** `partial` · **Gold:** no · **Métrica:** cobertura de operones con
espacio de metabolitos y candidatos teóricos por tipo de evidencia, sin F1.

No existe un gold universal de reguladores teóricos por operón construido
desde el espacio de metabolitos: las relaciones dependen de condición, cepa,
transporte y cobertura de las tablas. Los estados `candidate` y
`theoretical_candidate` describen procedencia/cobertura, **no** son positivos
de benchmark.

## Ejemplos locales (2026-12-01)

Artefactos locales del árbol, sin recalcular fuentes:

| Genoma | Operones | Con metabolitos | Filas metabolitos | Filas teóricas | `known_ligand_match` | `structural_pocket` | `theoretical_dbd` | Descartes ubicuos |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `ecoli_k12` | 2544 | 997 | 7096 | 514 | 485 | 0 | 29 | 6979 |
| `subtilis` | 2252 | 520 | 4016 | 147 | 104 | 0 | 43 | 3120 |

- **K-12** (todas las entradas presentes): 298 TFs pasan el filtro DBD;
  105 tienen ligando conocido en las fuentes; 48 producen al menos una
  coincidencia específica en 314 operones, y 336 operones tienen algún
  candidato (cobertura 0.337 de los 997 con metabolitos). Ejemplos:
  TrpR/L-tryptophan sobre `trpL..trpA` (`exact`, `1.0`, `candidate`);
  AraC/Arabinose sobre `araF..araH` (`alias`, `0.6`); CRP/cAMP sobre `cyaA`
  (`alias`, `0.6`); y `theoretical_dbd` para TFs codificados en operones
  metabólicos sin ligando declarado (`eutR` en `eutB..eutR`, `yfaX` en
  `yfaX..rhmD`, entre otros). No hay `structural_pocket` en K-12: los TFs
  con bolsillo (`lacI`, `lexA`, `rpoD`, `rpoS`) no están codificados en
  operones con metabolitos, o ya tienen ligando conocido (`araC`, `crp`,
  `fnr`, `fur`).
- **B. subtilis**: se ejecutó sin `out/tf_ligand_evidence/subtilis/` ni
  `out/pocket_catalog/subtilis/` en el árbol local; solo
  `effector_consensus`. Por eso no hay `structural_pocket` y
  `known_ligand_match` usa únicamente consenso (p. ej. Rex/NADH,
  CcpA/glucose, GltC/glutamate). El módulo emite `warnings` por esas
  ausencias; no las interpreta como ausencia biológica.

Estos conteos no son accuracy ni F1.

## API

```python
from modules.operon_regulator_candidates.module import (
    METABOLITE_COLUMNS, REGULATOR_COLUMNS, build)

result = build("data", "ecoli_k12", "out")
result["rows"]["operon_metabolites"]      # list[dict] 8 columnas
result["rows"]["theoretical_regulators"]  # list[dict] 15 columnas
result["summary"]                         # dict serializable

# Artefactos precalculados en otra raíz; se sigue escribiendo en out/
result = build("data", "subtilis", "out",
               input_root="results/five_species")
```

`build()` no escribe archivos. La ejecución del módulo escribe
`out/operon_regulator_candidates/<genoma>/operon_metabolites.tsv`,
`theoretical_regulators.tsv` y `summary.json` bajo `ctx.out_root`.

CLI:

```bash
python -m modules --selftest operon_regulator_candidates
python -m modules --describe operon_regulator_candidates
```

## Opciones

| Opción | Default | Qué controla |
|---|---|---|
| `input_root` | `""` | raíz alternativa de artefactos `out/`; vacío = `out_root` |
| `include_transport` | `true` | incluye `status=transport_reaction` en el espacio de metabolitos |

## Herramientas

| Recurso | Uso en este módulo | Licencia / crédito |
|---|---|---|
| **Rhea** | reacciones y participantes ya publicados por `metabolic_edges` | ver [`CREDITOS.md`](../../CREDITOS.md) |
| **ChEBI** | nombres de metabolitos ya publicados | ver [`CREDITOS.md`](../../CREDITOS.md) |
| **RegulonDB / PRODORIC / RegPrecise / UniProt** | efectores/ligandos TF ya publicados por `effector_consensus` | ver [`CREDITOS.md`](../../CREDITOS.md) |
| **P2Rank** | bolsillos ya publicados por `pocket_catalog` | ver [`CREDITOS.md`](../../CREDITOS.md) |
| **Python 3 / `csv` / `json`** | lectura, normalización y escritura | estándar |
| **pytest** | pruebas sintéticas | MIT |

El módulo no incorpora código de terceros ni descarga datos. La procedencia
legal y las restricciones de redistribución están en
[`CREDITOS.md`](../../CREDITOS.md) y [`DATA_NOTICE.md`](../../DATA_NOTICE.md).

## Créditos

- Tablas de reacciones y metabolitos: [`metabolic_edges`](../metabolic_edges/README.md).
- Candidatos y contexto TF: [`tf_candidates`](../tf_candidates/README.md).
- Evidencia TF–ligando: [`tf_ligand_evidence`](../tf_ligand_evidence/README.md)
  y [`effector_consensus`](../effector_consensus/README.md).
- Bolsillos opcionales: [`pocket_catalog`](../pocket_catalog/README.md).
- Regulón/operones: tablas `data/regulation/<genoma>/` del proyecto
  ([`regulation`](../regulation/README.md)).
- Módulo afín de calces suaves: [`ligand_pathway_match`](../ligand_pathway_match/README.md).
- Autoría, licencias y agradecimientos: [`CREDITOS.md`](../../CREDITOS.md).

## Herramientas y bases de datos

TF candidatos, metabolismo, ligandos/efectores, bolsillos y operones locales;
ver [`CREDITOS.md`](../../CREDITOS.md).

## Pruebas

```bash
python -m pytest tests/test_operon_regulator_candidates.py -q
python -m modules --selftest operon_regulator_candidates
```

Las pruebas son sintéticas y cubren operón con 2 enzimas → 3 metabolitos,
deduplicación por operón+metabolito+rol, ligando conocido exacto/normalizado/
alias, filtro de ligandos ubicuos, TF con bolsillo y ligando desconocido, TF
con DBD sin ligando, filtro DBD/`tf_candidate=yes`, operón sin metabolismo
(`missing=metabolites`), ausencia de fuentes de ligando y la escritura del
módulo.

<!-- auto:contract:start -->

## Contrato del módulo (generado)

> Generado por `tools/modules/docgen.py` a partir de `module.py`, `modules/artifacts.py`, `provenance/sources.tsv` y `benchmarks/registry.tsv`.
> No editar a mano: edita el contrato y ejecuta `python3 tools/modules/docgen.py --write`.

| Campo | Valor |
|---|---|
| `id` | `operon_regulator_candidates` |
| `name` | Candidatos teóricos de reguladores por operón |
| `version` | `0.1.0` |
| `scope` | `catalog_species` — especie activa + catálogo del proyecto. |
| `modes` | `species` (Especie) |
| `input_kind` | `genome` — id del genoma activo (lo elige la GUI). |
| `deliverable` | `theoretical_regulators` |
| `experimental` | no |
| `gpu` | no |

### Entradas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `operon_genes` | `data/regulation/{genome}/operon_genes.tsv` | Membresía gen → operón. |
| `genes` | `data/regulation/{genome}/genes.tsv` | Genes normalizados con coordenadas, hebra y producto. |
| `metabolic_edges` | `out/metabolic_edges/<genoma>/reaction_metabolite.tsv` | salida lógica bajo `out_root` (sin `ArtifactSpec`). |
| `tf_candidates` | `data/tf_candidates/{genome}/tf_candidates.tsv` | Candidatos de factor de transcripción. |
| `effector_consensus` | `out/effector_consensus/<genoma>/tf_effector_edges.tsv` | salida lógica bajo `out_root` (sin `ArtifactSpec`). |
| `tf_ligand_evidence` | `out/tf_ligand_evidence/<genoma>/tf_ligand_edges.tsv` | salida lógica bajo `out_root` (sin `ArtifactSpec`). |
| `pocket_catalog` | `out/pocket_catalog/<genoma>/pockets.tsv` | salida lógica bajo `out_root` (sin `ArtifactSpec`). |

### Salidas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `operon_regulator_candidates` | `?` | **falta registrar o declarar la deuda**. |
| `theoretical_regulators` | `?` | **falta registrar o declarar la deuda**. |

- **Principal** (`deliverable`): `theoretical_regulators`.
- **Carpeta de ejecución**: `out/operon_regulator_candidates/<genoma>/` (o `out/operon_regulator_candidates/` si la salida no es por genoma).
- **Manifiesto**: cada ejecución deja `run_manifest.json` con el contrato, las opciones, las entradas, las salidas, las métricas y los créditos (ver `modules/store.py`).
- **Deuda de registro**: `operon_regulator_candidates`, `theoretical_regulators` son ids lógicos fuera de `data_root`; ver `docs/MODULE_CONTRACT.md`.

### Créditos

Sin fuentes externas verificables para este módulo. No se inventan créditos: la deuda está documentada en `docs/CREDITS_MODULES.md`.

### Benchmark

| Estado | Dataset | Métrica | Valor | Fuente |
|---|---|---|---|---|
| partial | metabolic_edges+tf_candidates | reguladores teóricos | K-12 997 operones/968 filas; Bsub 520/278 | `docs/OPERON_REGULATOR_CANDIDATES.md` |

### GUI

- Autodescubierto en la página **Módulos** (`modules/registry.py`); no hay registro central que editar.
- **2 opciones**: `input_root`, `include_transport`.
- Botón de ejecución: «Proponer reguladores teóricos»; `input_kind=genome`.

### Enlaces

- [`module.py`](module.py) — contrato y ejecución.
- [`docs/MODULE_CONTRACT.md`](../../docs/MODULE_CONTRACT.md) — plantilla y ciclo de vida de un módulo.
- [`docs/MODULE_REGISTRY.md`](../../docs/MODULE_REGISTRY.md) — registro generado (contrato + DAG).
- [`docs/CREDITS_MODULES.md`](../../docs/CREDITS_MODULES.md) — créditos por módulo y cobertura.
- [`provenance/sources.tsv`](../../provenance/sources.tsv) — registro de fuentes.

<!-- auto:contract:end -->
