# Calces suaves ligando–vía (`ligand_pathway_match`)

> **Última modificación:** 2026-11-30
> **Módulo:** [`modules/ligand_pathway_match/`](../modules/ligand_pathway_match/)
> **Salida:** `out/ligand_pathway_match/<genoma>/ligand_pathway_match.tsv` y
> `summary.json`
> **Estado:** implementado, `claim_level=soft_match`,
> `status=candidate|insufficient|not_checked`, benchmark `partial/no_gold`.

## 1. Propósito

El proyecto ya publica, por separado, evidencia TF–ligando
(`effector_consensus`, `tf_ligand_evidence`), metabolismo gen→reacción→
metabolito (`metabolic_edges`) y regulación TF→operón→gen (`regulon`,
`regulatory_network`, `operon_genes`). Este módulo cruza esas capas para
proponer hipótesis **verificables y explícitas** del tipo:

> «El TF T tiene evidencia de unir el ligando A, y un operón que T regula
> contiene una enzima que produce (o consume) A.»

El resultado es un **calce suave**: una coincidencia textual entre el ligando
y un metabolito en el contexto regulatorio. No es una demostración de unión,
no es una probabilidad y no cierra un ciclo regulatorio.

## 2. Qué no hace

- No ejecuta docking, P2Rank, fpocket, AlphaFill, BioMetAll ni LMetalSite.
- No consulta Rhea, RegulonDB, PRODORIC, UniProt ni ChEBI en línea.
- No recalcula reacciones ni regulón: reutiliza tablas ya calculadas.
- No escribe en `data/` ni modifica módulos, webapp, docs o créditos.
- No enumera ciclos, no conecta metabolito→TF y no infiere activación o
  represión.
- No convierte `score` en una probabilidad ni en una afinidad.
- No declara ausencia cuando falta una entrada: publica `not_checked`.

## 3. Arquitectura

```text
out/effector_consensus/<genoma>/tf_effector_edges.tsv
        TF → efector, signo, claim_level/status
out/tf_ligand_evidence/<genoma>/tf_ligand_edges.tsv
        TF → ligando, bolsillo, claim_level/status
        │
        ├── pareja TF–ligando (unión de ambas fuentes)
        │
out/regulatory_network/<genoma>/edges.tsv (opcional)
        tf_operon
data/regulation/<genoma>/regulon.json (opcional)
        respaldo TF → operón
data/regulation/<genoma>/operon_genes.tsv
        operón → gen (gene_name/locus_tag/gene_id)
out/metabolic_edges/<genoma>/reaction_metabolite.tsv
        gen → reacción → metabolito, role=product/consume
data/metabolism/tsv/chebiId_name.tsv (opcional)
        nombre → ChEBI
        │
        ▼
modules/ligand_pathway_match
        │
        ├─ out/ligand_pathway_match/<genoma>/ligand_pathway_match.tsv
        └─ out/ligand_pathway_match/<genoma>/summary.json
```

El módulo es *cache-first*. `input_root` permite leer artefactos `out/` de una
raíz alternativa ya calculada (por ejemplo `results/five_species`); la salida
siempre se escribe bajo `out/ligand_pathway_match/`.

## 4. Contrato de salida

13 columnas exactas, en este orden:

```text
genome, tf, ligand, operon_id, enzyme_gene, reaction, metabolite, direction,
match_level, score, evidence, claim_level, status
```

| Campo | Tipo | Regla |
|---|---|---|
| `genome` | texto | genoma consultado |
| `tf` | texto | TF de la pareja; se conserva la etiqueta del enlace regulatorio |
| `ligand` | texto | ligando tal como lo declara la fuente TF–ligando; no se normaliza en la salida |
| `operon_id` | texto | operón enlazado al TF; vacío en filas sin calce |
| `enzyme_gene` | texto | gen del operón con la reacción metabólica |
| `reaction` | texto | `reaction_id` (normalmente `RHEA:<id>`) |
| `metabolite` | texto | etiqueta de la tabla `reaction_metabolite.tsv` |
| `direction` | enum | `produces` (`role=product`) o `consumes` (`role=consume`) |
| `match_level` | enum | `exact`, `normalized`, `alias`, `chebi`; vacío sin calce |
| `score` | número | `1.0`, `0.8` o `0.6`; heurística de nombre, no probabilidad |
| `evidence` | texto | procedencia TF–ligando, TF→operón, metabolismo y motivo del match |
| `claim_level` | texto | constante `soft_match` |
| `status` | enum | `candidate`, `insufficient`, `not_checked` |

### 4.1 Estados

| Estado | Cuándo se emite | Qué significa |
|---|---|---|
| `candidate` | hay pareja TF–ligando, operón enlazado y metabolito coincidente en una reacción de un gen del operón | calce suave propuesto |
| `insufficient` | hay pareja TF–ligando, pero el TF no tiene operones enlazados o ninguno contiene una reacción del ligando | se comprobó y no hay calce; no se inventa |
| `not_checked` | falta `metabolic_edges`, `operon_genes`, `regulon`/`regulatory_network`, o no hay TF–ligando declarado | no se pudo comprobar; **no es ausencia** |

`insufficient` no es un negativo biológico: puede deberse a que la reacción no
está en `metabolic_edges`, a que el operón no está en la red/regulón o a que el
nombre del metabolito no coincide. `evidence` explicita el motivo.

`claim_level=soft_match` es una constante de la capa. No significa que el
`status` sea `candidate`; el `status` distingue el resultado del cruce.

## 5. Reglas de decisión

1. **Parejas TF–ligando.** Se aceptan las filas con ligando/efector no vacío y
   estado distinto de `no_data`/`not_checked` en:
   - `tf_ligand_edges.tsv` (apoyo estructural/bolsillo);
   - `tf_effector_edges.tsv` (curado, ortólogo, contexto o estructura).
   Una misma pareja puede recibir ambas fuentes; `evidence` conserva las dos y
   `score` no se incrementa por tener más fuentes.
2. **TF → operón.** Se unen `tf_operon` de `regulatory_network/edges.tsv` y
   `regulon.json`. Las aristas duplicadas se deduplican por TF y operón,
   conservando la procedencia. El signo del TF se registra en `evidence` pero
   **no** se usa como dirección metabólica.
3. **Operón → gen.** `operon_genes.tsv` aporta `gene_name`, `locus_tag` y
   `gene_id`; el gen de `reaction_metabolite.tsv` se enlaza por cualquiera de
   esos alias. Un gen puede pertenecer a más de un operón; cada pertenencia se
   evalúa por separado.
4. **Gen → reacción → metabolito.** Solo se aceptan `role=product` y
   `role=consume`. La dirección se deriva del rol:
   - `product` → `produces`;
   - `consume` → `consumes`.
5. **Coincidencia de nombres.** Se compara el `ligand` de la pareja con el
   `metabolite` de la arista, en orden exacto → normalizado → alias → ChEBI.
6. **Solo se propone con contexto.** Si no hay operón enlazado o metabolito
   coincidente, no se emite `candidate`; se emite `insufficient`/`not_checked`
   según corresponda.

## 6. Normalización, alias y ChEBI

### 6.1 Normalización textual

`normalized` aplica NFKC, minúsculas y colapsa separadores (espacios, guiones,
comas, paréntesis, apóstrofos) a un espacio. Se conserva `+` porque distingue
estados de oxidación (`Cu(+)` no es `Cu`). No se eliminan prefijos
estereoquímicos de forma genérica: `D-tryptophan` y `L-tryptophan` no son el
mismo compuesto.

### 6.2 Alias curados

| Grupo canónico | Variantes principales |
|---|---|
| `tryptophan` | `Tryptophan`, `L-tryptophan`, `L-Tryptophan` |
| `camp` | `cAMP`, `cyclic-AMP`, `cyclic AMP`, `3',5'-cyclic AMP` |
| `arabinose` | `Arabinose`, `L-arabinose`, `alpha-L-arabinopyranose`, `beta-L-arabinopyranose`, `alpha-L-arabinopyanose` |
| `glucose` | `Glucose`, `D-glucose` |
| `xylose` | `Xylose`, `D-xylose` |
| `trehalose` | `Trehalose`, `alpha,alpha-trehalose` |
| `citrate` | `Citrate`, `citric acid` |

Los alias son apoyos textuales revisables. No demuestran identidad química ni
estequiometría.

### 6.3 ChEBI

`chebiId_name.tsv` aporta nombre→ChEBI. También se extraen los `CHEBI:<n>` del
campo `evidence` de `reaction_metabolite.tsv`. Dos nombres que comparten un
ChEBI pueden calzar aunque su texto no sea idéntico. Si la tabla falta, se usan
los ChEBI de respaldo de los alias principales y se advierte en el resumen.

## 7. `score`: heurística, no probabilidad

| `match_level` | Regla | Ejemplo | `score` |
|---|---|---|---|
| `exact` | misma cadena tras recortar espacios | `L-tryptophan` = `L-tryptophan` | `1.0` |
| `normalized` | igual tras normalización | `L-Tryptophan` ≈ `L-tryptophan` | `0.8` |
| `alias` | mismo grupo canónico | `Tryptophan` ≈ `L-tryptophan`; `cAMP` ≈ `cyclic-AMP` | `0.6` |
| `chebi` | comparten `CHEBI:<n>` | `L-Trp` y `L-tryptophan` con `CHEBI:57912` | `0.6` |

El `score` es una **heurística documentada de coincidencia de nombre**. No es
una probabilidad, no es una afinidad, no es un Kd y no se suma entre fuentes.
Un `score=1.0` no implica una unión real; solo indica que los textos coinciden
exactamente.

## 8. Resumen (`summary.json`)

Claves principales:

```text
module, version, genome, status
columns, claim_level, statuses, score_heuristic
benchmark: {status: "partial", gold: false, no_gold: true, metric, note}
inputs: {effector_consensus, tf_ligand_evidence, metabolic_edges,
         regulatory_network, operon_genes, regulon, chebi_names}
n_rows, n_rows_before_limit, truncated
n_candidate, n_insufficient, n_not_checked
n_tfs_with_ligand, n_ligand_pairs, n_pairs_with_candidate,
n_pairs_without_candidate, n_tf_operon_links, n_links_without_operon,
n_links_checked, n_operons_with_genes, n_metabolic_edges,
n_metabolic_edges_without_operon, n_metabolic_edges_by_status
by_status, by_match_level, by_direction, by_tf, by_ligand
coverage, pair_status, warnings
cycle_closure: false, binding_claim: false
regulon_present, network_present
rules, limitations
```

`coverage.pairs_with_candidate` es la fracción de parejas TF–ligando con al
menos un calce. Es cobertura, no accuracy.

## 9. API y opciones

```python
from modules.ligand_pathway_match.module import build, CONTRACT_COLUMNS

result = build("data", "ecoli_k12", "out")
result["rows"]       # list[dict] con las 13 columnas
result["summary"]    # dict serializable

# Reutilizar artefactos precalculados en otra raíz; se escribe en out/
result = build("data", "subtilis", "out",
               input_root="results/five_species")
```

`build()` no escribe archivos. `run_fn()` escribe el TSV y el `summary.json`
bajo `ctx.out_root`.

| Opción | Default | Qué controla |
|---|---|---|
| `input_root` | `""` | raíz alternativa de artefactos `out/`; vacío = `out_root` |
| `include_transport` | `true` | incluye `status=transport_reaction` con la dirección del rol |
| `include_insufficient` | `true` | emite una fila por pareja sin calce, con el motivo |
| `include_not_checked` | `true` | emite filas cuando falta una entrada |
| `max_rows` | `0` | cota de filas (0 = todas); el resumen declara truncamiento |

CLI:

```bash
python -m modules --selftest ligand_pathway_match
python -m modules --describe ligand_pathway_match
```

## 10. Benchmark `partial` / `no_gold`

**Estado:** `partial` · **Gold:** `no_gold` · **Métrica:** cobertura de parejas
y estados, sin F1.

No hay un gold universal de calces TF–ligando↔metabolismo: la respuesta
depende de la condición, la cepa, el transporte, la dirección fisiológica y la
anotación. Los `candidate` son hipótesis de cobertura, no positivos de
benchmark. El módulo reporta conteos por estado, `match_level`, dirección,
TF y ligando; no reporta accuracy ni F1.

## 11. Resultados locales (2026-11-30)

Se reutilizaron artefactos ya calculados; no se ejecutaron Rhea, RegulonDB,
PRODORIC ni docking.

| Genoma | Filas | `candidate` | `insufficient` | `not_checked` | Parejas TF–ligando | Parejas con calce |
|---|---:|---:|---:|---:|---:|---:|
| `ecoli_k12` | 238 | 86 | 152 | 0 | 176 | 24 |
| `subtilis` | 78 | 21 | 57 | 0 | 63 | 6 |

### 11.1 *E. coli* K-12

- TrpR/L-tryptophan sobre `trpLEDCBA`: `trpA`/`trpB`, `RHEA:10532`,
  `produces`, `match_level=exact`, `score=1.0`; `mtr` consume L-tryptophan
  (`consumes`).
- AraC/Arabinose sobre `araBAD` (`araA`, `consumes`) y `araFGH` (transporte,
  `consumes`/`produces` con `status=transport_reaction`).
- CRP/cAMP no tiene calce en estas tablas: sus operones enlazados no incluyen
  una reacción de cAMP. Queda `insufficient`, que **no** afirma ausencia
  biológica.

### 11.2 *B. subtilis*

`out/tf_ligand_evidence/subtilis/` no existe en el árbol local; se usó
`input_root=results/five_species` y solo `effector_consensus` (sin apoyo de
bolsillo). Calces principales:

- AraR/Arabinose sobre `araA` (`consumes`, `beta-L-arabinopyranose`, alias).
- CcpA/Glucose sobre genes de transporte/uso de glucosa (`D-glucose`, alias).
- FadR/CoA y FapR/CoA (`exact`), PerR/H2O2 (`exact`), entre otros.

La advertencia de `tf_ligand_evidence` ausente queda en `summary.json`. Los
conteos no son accuracy ni F1.

## 12. Pruebas

```bash
python -m pytest tests/test_ligand_pathway_match.py -q
```

Pruebas sintéticas, sin red ni datos del proyecto:

- contrato de 13 columnas y registro del módulo;
- TrpR/trp con `produces`, `exact` 1.0;
- AraC/ara con `consumes` y alias;
- CRP/cAMP con alias;
- alias L-tryptophan/Tryptophan y cAMP/cyclic-AMP;
- ChEBI compartido (`chebi` 0.6);
- metabolismo ausente → `not_checked`;
- sin calce metabólico → `insufficient`;
- solo `effector_consensus` (sin `tf_ligand_evidence`) sigue funcionando;
- deduplicación de aristas TF→operón;
- exclusión de transporte con `include_transport=false`;
- escritura de TSV + `summary.json` y banderas `cycle_closure=false`,
  `binding_claim=false`.

## 13. Herramientas y créditos

| Recurso | Uso | Licencia / crédito |
|---|---|---|
| **Rhea** | reacciones/participantes ya publicados por `metabolic_edges` | ver [`CREDITOS.md`](../CREDITOS.md) |
| **ChEBI** | nombres y alias de metabolitos | ver [`CREDITOS.md`](../CREDITOS.md) |
| **RegulonDB / PRODORIC** | regulón/efectores ya publicados | ver [`CREDITOS.md`](../CREDITOS.md) |
| **Python 3 / `csv` / `json`** | lectura, normalización y escritura | estándar |
| **pytest** | pruebas sintéticas | MIT |

El módulo no incorpora código de terceros ni descarga datos. La procedencia
legal y las restricciones de redistribución están en
[`CREDITOS.md`](../CREDITOS.md) y [`DATA_NOTICE.md`](../DATA_NOTICE.md).

## 14. Limitaciones

- Un calce suave no demuestra que el TF una el ligando ni que el operón esté
  activo en la misma condición.
- La dirección refleja el rol Rhea (`product`/`consume`), no el flujo
  fisiológico ni el signo de regulación.
- Las reacciones de transporte se incluyen por defecto; `transport_reaction`
  no es biosíntesis.
- La coincidencia de nombres no demuestra identidad química; alias y ChEBI son
  apoyos textuales revisables.
- Un gen puede pertenecer a más de un operón; cada pertenencia se evalúa por
  separado.
- Si falta una entrada, el estado es `not_checked`; no es ausencia.
- No hay gold universal: el benchmark es `partial/no_gold` y no se reporta F1.
- El módulo no cierra ciclos ni infiere una arista metabolito→TF.
