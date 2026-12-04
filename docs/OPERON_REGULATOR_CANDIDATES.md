# Candidatos teóricos de reguladores por operón (`operon_regulator_candidates`)

> **Última modificación:** 2026-12-01
> **Módulo:** [`modules/operon_regulator_candidates/`](../modules/operon_regulator_candidates/)
> **Salidas:** `out/operon_regulator_candidates/<genoma>/operon_metabolites.tsv`,
> `theoretical_regulators.tsv` y `summary.json`
> **Estado:** implementado, `claim_level=theoretical_candidate`,
> `status=candidate|theoretical_candidate`, benchmark `partial/no_gold`.

## 1. Propósito

El proyecto ya publica, por separado, el metabolismo gen→reacción→metabolito
(`metabolic_edges`), los candidatos a factor de transcripción con dominio DBD y
contexto de operón (`tf_candidates`) y la evidencia TF–ligando
(`effector_consensus`, `tf_ligand_evidence`), además de bolsillos opcionales
(`pocket_catalog`). Este documento describe la capa que:

1. guarda, para cada operón, el **espacio de metabolitos** (todos los
   sustratos/productos de las reacciones de sus genes), y
2. propone **candidatos teóricos de reguladores**, incluyendo proteínas poco
   caracterizadas: TFs sin ligando conocido, TFs rescatados por predictor
   externo sin familia HMM y TFs con bolsillo pero ligando desconocido.

El resultado es una hipótesis explícita y verificable, **no** una unión, una
afinidad, una activación/represión ni un cierre de ciclo.

## 2. Qué no hace

- No ejecuta docking, P2Rank, fpocket, AlphaFill, BioMetAll ni LMetalSite.
- No consulta Rhea, RegulonDB, PRODORIC, RegPrecise, UniProt, ChEBI ni P2Rank
  en línea.
- No recalcula reacciones, operones, ligandos ni bolsillos: reutiliza tablas
  ya calculadas.
- No escribe en `data/` ni modifica módulos, webapp, docs o créditos.
- No afirma unión, identidad química, afinidad ni Kd.
- No cierra ciclos ni infiere signo de regulación.
- No convierte un operón sin reacciones en “operón sin metabolismo”: publica
  `missing=metabolites` en el resumen.
- No declara ausencia de ligando cuando falta la fuente de ligandos: distingue
  `missing=ligand` (dato presente y sin ligando) de
  `missing=ligand_evidence` (fuentes ausentes).

## 3. Arquitectura

```text
data/regulation/<genoma>/operon_genes.tsv        operón → gen (orden)
data/regulation/<genoma>/genes.tsv               alias gen (locus/acc/producto)
out/metabolic_edges/<genoma>/reaction_metabolite.tsv
        gen → reacción → metabolito (role=consume|product, status)
data/tf_candidates/<genoma>/tf_candidates.tsv
        hmm_dbd, tf_candidate, family_action, architecture, context_operon
out/effector_consensus/<genoma>/tf_effector_edges.tsv
        TF → efector/ligando conocido (curado/ortólogo/contexto/estructura)
out/tf_ligand_evidence/<genoma>/tf_ligand_edges.tsv
        TF → ligando y bolsillo publicado por la capa estructural
out/pocket_catalog/<genoma>/pockets.tsv (opcional)
        bolsillos P2Rank ya calculados por proteína
        │
        ▼
modules/operon_regulator_candidates
        ├─ espacio de metabolitos por operón (todos los sustratos/productos)
        ├─ filtro de candidatos TF (DBD concreto o tf_candidate=yes)
        ├─ coincidencia conocida ligando ↔ metabolito (exacta/normalizada/alias)
        ├─ candidatos de contexto con bolsillo o solo DBD
        │
        ├─ out/operon_regulator_candidates/<genoma>/operon_metabolites.tsv
        ├─ out/operon_regulator_candidates/<genoma>/theoretical_regulators.tsv
        └─ out/operon_regulator_candidates/<genoma>/summary.json
```

El módulo es *cache-first*: `input_root` permite leer artefactos `out/` de una
raíz alternativa ya calculada (por ejemplo `results/five_species`); la salida
se escribe siempre bajo `out/operon_regulator_candidates/`.

## 4. Contrato de salidas

### 4.1 `operon_metabolites.tsv`

8 columnas exactas, en este orden:

```text
genome, operon_id, operon_label, gene, reaction, metabolite, role, source
```

| Campo | Tipo | Regla |
|---|---|---|
| `genome` | texto | genoma consultado |
| `operon_id` | texto | identificador del operón de `operon_genes.tsv` |
| `operon_label` | texto | etiqueta legible: `gen` o `primer_gen..último_gen` |
| `gene` | texto | gen de la reacción que aporta el metabolito |
| `reaction` | texto | `reaction_id` (normalmente `RHEA:<id>`) |
| `metabolite` | texto | etiqueta metabólica de `reaction_metabolite.tsv` |
| `role` | enum | `consume` (sustrato consumido) o `product` (producto) |
| `source` | texto | tabla de procedencia del metabolismo |

Deduplicación: una fila por **operón × metabolito × rol**. Si el mismo
metabolito y rol aparece por varias enzimas o reacciones del operón, se
conserva la primera aparición determinista y se cuenta en el resumen
(`operon_metabolites_duplicates_removed`). El mismo metabolito con roles
distintos (p. ej. transportado y consumido) produce dos filas.

### 4.2 `theoretical_regulators.tsv`

15 columnas exactas, en este orden:

```text
genome, operon_id, operon_label, operon_metabolites, n_metabolites,
candidate_tf, protein_id, dbd, known_ligand, matched_metabolite,
evidence_type, score, claim_level, status, missing
```

| Campo | Tipo | Regla |
|---|---|---|
| `genome` | texto | genoma consultado |
| `operon_id` | texto | operón evaluado |
| `operon_label` | texto | etiqueta legible del operón |
| `operon_metabolites` | texto | espacio del operón, `; `-separado |
| `n_metabolites` | entero | metabolitos únicos del operón (sin repetir por rol) |
| `candidate_tf` | texto | gen del TF candidato |
| `protein_id` | texto | proteína del candidato |
| `dbd` | texto | familia `hmm_dbd` o `external_tf_candidate` |
| `known_ligand` | texto | ligando declarado por la fuente (vacío en teóricos) |
| `matched_metabolite` | texto | metabolito coincidente (vacío en teóricos) |
| `evidence_type` | enum | `known_ligand_match`, `structural_pocket`, `theoretical_dbd` |
| `score` | número | heurística 1.0/0.8/0.6/0.4/0.2; no probabilidad |
| `claim_level` | texto | constante `theoretical_candidate` |
| `status` | enum | `candidate` o `theoretical_candidate` |
| `missing` | enum | `ligand`, `ligand_evidence` o vacío |

Deduplicación: por operón × TF × tipo de evidencia y metabolito coincidente
normalizado, conservando la mejor coincidencia (exacta > normalizada > alias).
Un TF con dos ligandos de grupos distintos puede generar dos filas: son dos
hipótesis distintas.

### 4.3 `summary.json`

Publica conteos, procedencia, cobertura y límites. Claves destacadas:

```text
module, version, genome, status, claim_level, evidence_types, statuses
binding_claim: false, regulatory_link_claim: false, cycle_closure: false
benchmark: {status: "partial", gold: false, no_gold: true, metric, note}
columns, score_heuristic
inputs: {operon_genes, genes, tf_candidates, metabolic_edges,
         effector_consensus, tf_ligand_evidence, pocket_catalog}
input_stats: {operon_genes, genes, metabolic_edges, tf_candidates,
              ligands, ligand_matching, pockets, context_skipped}
n_operons, n_operons_with_metabolites, n_operons_without_metabolites
n_operon_metabolite_rows, n_operons_with_candidates
n_theoretical_rows, n_candidate, n_theoretical_candidate
n_tf_pool, n_tfs_with_known_ligand, n_tfs_with_known_match,
n_operons_with_known_match, n_generic_ligand_skipped
by_evidence_type, by_status, by_missing, by_ligand_group,
by_ligand_source, by_candidate_tf, by_dbd_family
coverage, missing, rules, limitations, warnings
```

`missing` registra explícitamente los tres motivos:

```text
missing.metabolites      {n_operons, sample, note}   operones sin reacciones
missing.ligand           {n_rows, note}              filas con ligando desconocido
missing.ligand_evidence  {n_rows, note}              fuentes de ligando ausentes
```

## 5. Reglas de decisión

1. **Espacio de metabolitos.** Para cada operón se reúnen los genes de
   `operon_genes.tsv` y sus reacciones en `reaction_metabolite.tsv`. Todos los
   sustratos/productos son el espacio de ligandos candidatos del operón.
   Resolución gen → operón por prioridad: `protein_id`/`gene_id`, accesión,
   `locus_tag` y, solo si resuelve a un único operón, `gene_name` (en genomas
   con nombres de característica repetidos no se inventa la pertenencia).
2. **Candidato TF.** Solo se proponen TFs con `hmm_dbd` de familia concreta
   (se descartan familias genéricas), sin HTH móvil/transposasa, sin
   arquitectura `non_tf_mobile` y sin `family_action=veto`; o con
   `tf_candidate=yes` (rescate externo/homología). Un TF sin DBD ni rescate no
   es candidato.
3. **Ligando conocido.** Se acepta como ligando declarado el valor no vacío de
   `tf_ligand_edges.ligand` o `tf_effector_edges.effector` con estado distinto
   de `no_data`/`not_checked`. Si coincide con un metabolito del operón
   (exacto, normalizado o alias curado) la fila es `known_ligand_match` y
   `status=candidate`.
4. **Bolsillo sin ligando.** Un TF codificado en el operón, con bolsillo
   publicado (`pocket_catalog` o `pocket_id` en `tf_ligand_edges`) y sin
   ligando conocido, produce `structural_pocket`/`theoretical_candidate` con
   `missing=ligand`.
5. **DBD sin ligando.** Un TF codificado en el operón, con DBD y sin ligando
   conocido ni bolsillo, produce `theoretical_dbd`/`theoretical_candidate` con
   `missing=ligand`. Si no existe ninguna fuente de ligando, el motivo es
   `missing=ligand_evidence` (no se afirma ausencia de ligando).
6. **Operón sin metabolismo.** No produce filas teóricas. El motivo
   `missing=metabolites` queda en `summary.json` (`n_operons` y muestra).
7. **Transporte.** Las reacciones `status=transport_reaction` se incluyen por
   defecto con su rol; `include_transport=false` las excluye.
8. **Sin unión ni cierre.** Todo es `claim_level=theoretical_candidate`; el
   resumen declara `binding_claim=false`, `regulatory_link_claim=false` y
   `cycle_closure=false`.

## Filtro de metabolitos ubicuos

`GENERIC_LIGANDS` excluye ATP, ADP, H+, H2O, fosfato, NAD, CoA, O2/CO2,
amonio y similares de la coincidencia específica. Siguen en
`operon_metabolites.tsv` como espacio metabólico, pero no elevan una
coincidencia a `known_ligand_match`: un TF cuyo único ligando declarado sea
ubicuo no se propone por esa vía (aunque puede seguir apareciendo como
candidato de contexto si está codificado en un operón metabólico y no tiene
ligando específico conocido). El filtro compara el nombre normalizado y el
alias, para cubrir variantes como `Inorganic phosphate` o `Phospate`. Los
descartes se publican en `summary.json` (`n_generic_ligand_skipped` e
`input_stats.ligand_matching.generic_ligand_skipped`); el filtro es una
heurística editorial, no una regla química.

## 6. Asociación de candidatos (explícita)

| Vía | Qué asocia | Evidencia | Qué no demuestra |
|---|---|---|---|
| Espacio de ligandos | ligando conocido del TF presente en un metabolito del operón | textual (nombre/alias), global al genoma | que el TF regule el operón o una el ligando |
| Contexto de operón | TF codificado en el operón (`context_operon`) con bolsillo o DBD, sin ligando conocido | posicional/genómica | que el TF regule su propio operón |

Un TF con DBD que no está codificado en el operón y no tiene ligando en su
espacio metabólico **no** se propone: no hay evidencia que lo asocie a ese
operón. Un TF con ligando conocido que no coincide con ningún metabolito del
operón no se etiqueta como “sin ligando”; se omite y se cuenta en
`input_stats.context_skipped.con_ligando_sin_coincidencia`.

## 7. Evidencia, puntajes y alias

| Nivel / evidencia | Regla | `score` | `status` |
|---|---|---|---|
| `exact` | misma cadena tras recortar espacios | 1.0 | `candidate` |
| `normalized` | igual tras NFKC, minúsculas y separadores | 0.8 | `candidate` |
| `alias` | mismo grupo curado (`Tryptophan`≈`L-tryptophan`, `cAMP`≈`3',5'-cyclic AMP`, `Arabinose`≈`L-arabinose`, …) | 0.6 | `candidate` |
| `structural_pocket` | bolsillo/estructura, ligando desconocido | 0.4 | `theoretical_candidate` |
| `theoretical_dbd` | solo DBD, sin ligando | 0.2 | `theoretical_candidate` |

El `score` es una heurística de coincidencia textual y de tipo de evidencia:
no es una probabilidad, ni una afinidad, ni un Kd, y no se suma entre fuentes.
Los alias aceptan el nombre base sin estereoquímica y no mezclan enantiómeros
con nombre propio.

## 8. Benchmark `partial` / `no_gold`

**Estado:** `partial` · **Gold:** no · **Métrica:** cobertura de operones y
estados por tipo de evidencia, sin F1.

No existe un gold universal de reguladores teóricos por operón construido a
partir del espacio de metabolitos. `candidate` y `theoretical_candidate`
describen cobertura y procedencia; `candidate` **no** es un positivo de
benchmark.

## 9. Ejemplos locales (2026-12-01)

Artefactos locales del árbol, sin recalcular fuentes:

| Genoma | Operones | Con metabolitos | Filas metabolitos | Filas teóricas | `known_ligand_match` | `structural_pocket` | `theoretical_dbd` | Descartes ubicuos |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `ecoli_k12` | 2544 | 997 | 7096 | 514 | 485 | 0 | 29 | 6979 |
| `subtilis` | 2252 | 520 | 4016 | 147 | 104 | 0 | 43 | 3120 |

- **K-12** (todas las entradas): 298 TFs pasan el filtro DBD, 105 con ligando
  conocido y 48 con al menos una coincidencia específica en 314 operones;
  336 operones tienen algún candidato (cobertura 0.337 de los 997 con
  metabolitos). Ejemplos: TrpR/L-tryptophan sobre `trpL..trpA` (`exact` 1.0),
  AraC/Arabinose sobre `araF..araH` (`alias` 0.6), CRP/cAMP sobre `cyaA`
  (`alias` 0.6) y `theoretical_dbd` para TFs codificados en operones
  metabólicos sin ligando declarado (`eutR` en `eutB..eutR`, `yfaX` en
  `yfaX..rhmD`). No hay `structural_pocket` en K-12 con los datos actuales:
  los TFs con bolsillo están fuera de operones metabólicos o ya tienen
  ligando conocido.
- **B. subtilis**: sin `out/tf_ligand_evidence/subtilis/` ni
  `out/pocket_catalog/subtilis/` en el árbol local; solo `effector_consensus`.
  El módulo emite warnings por esas ausencias y no las interpreta como
  ausencia biológica. Ejemplos de known match: Rex/NADH, CcpA/glucose,
  GltC/glutamate.

Los conteos no son accuracy ni F1.

## 10. Limitaciones

- La coincidencia de nombre ligando–metabolito no demuestra unión ni
  identidad química.
- Los candidatos estructurales/DBD son posicionales: estar codificado en el
  operón no es regularlo.
- El filtro de ligandos ubicuos es una heurística editorial: un TF cuyo
  único ligando declarado sea ATP/fosfato/CoA no se propone como
  `known_ligand_match` aunque el nombre coincida; el número de descartes se
  publica en `input_stats.ligand_matching.generic_ligand_skipped`.
- Un operón sin reacciones en `metabolic_edges` refleja cobertura incompleta
  de la tabla, no ausencia de metabolismo.
- Un TF sin ligando declarado puede deberse a falta de cobertura de las
  fuentes de ligando; el módulo distingue ambos motivos en `missing`.
- No hay gold universal: benchmark `partial/no_gold`, sin F1.

## 11. API y CLI

```python
from modules.operon_regulator_candidates.module import (
    METABOLITE_COLUMNS, REGULATOR_COLUMNS, build)

result = build("data", "ecoli_k12", "out")
result["rows"]["operon_metabolites"]      # 8 columnas
result["rows"]["theoretical_regulators"]  # 15 columnas
result["summary"]
```

```bash
python -m modules --selftest operon_regulator_candidates
python -m pytest tests/test_operon_regulator_candidates.py -q
```

## 12. Herramientas, créditos y pruebas

- Reacciones/metabolitos: [`metabolic_edges`](../modules/metabolic_edges/README.md)
  (Rhea/ChEBI ya publicados).
- Candidatos TF: [`tf_candidates`](../modules/tf_candidates/README.md).
- Ligandos: [`tf_ligand_evidence`](../modules/tf_ligand_evidence/README.md) y
  [`effector_consensus`](../modules/effector_consensus/README.md).
- Bolsillos opcionales: [`pocket_catalog`](../modules/pocket_catalog/README.md).
- Licencias, autoría y agradecimientos:
  [`CREDITOS.md`](../CREDITOS.md) y [`DATA_NOTICE.md`](../DATA_NOTICE.md).
- Pruebas sintéticas: [`tests/test_operon_regulator_candidates.py`](../tests/test_operon_regulator_candidates.py)
  (incluye el filtro de ligandos ubicuos).

El módulo no descarga datos ni incluye código de terceros.
