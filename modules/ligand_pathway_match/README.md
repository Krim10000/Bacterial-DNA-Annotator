# Calces ligando–vía (`ligand_pathway_match`)

> **Última modificación:** 2026-11-30
> **Tipo:** módulo GUI · **Orden:** 57 · **Categoría:** regulación
> **Alcance:** `catalog_species` · **Modos:** `species`
> **Fuente de verdad del comportamiento:** [`module.py`](module.py) y
> [`docs/LIGAND_PATHWAY_MATCH.md`](../../docs/LIGAND_PATHWAY_MATCH.md).

## Qué hace

Cruza evidencia **TF–ligando** con **metabolismo** y **regulón** para proponer
calces suaves del tipo «el TF une A y un operón que regula produce o consume
A». No hace docking, no ejecuta Rhea/RegulonDB/PRODORIC y no escribe en
`data/`.

```text
out/effector_consensus/<genoma>/tf_effector_edges.tsv    TF → efector
out/tf_ligand_evidence/<genoma>/tf_ligand_edges.tsv      TF → ligando
        │
        ├── pareja TF–ligando declarada por cualquiera de las dos fuentes
        │
out/regulatory_network/<genoma>/edges.tsv (opcional)     TF → operón
data/regulation/<genoma>/regulon.json (opcional)         respaldo TF → operón
data/regulation/<genoma>/operon_genes.tsv                operón → gen
out/metabolic_edges/<genoma>/reaction_metabolite.tsv     gen → reacción →
                                                          metabolito
        │
        ▼
out/ligand_pathway_match/<genoma>/ligand_pathway_match.tsv
out/ligand_pathway_match/<genoma>/summary.json
```

Un calce exige que el **mismo metabolito** (o un alias/ChEBI equivalente)
aparezca en una reacción de un gen de un operón enlazado al TF. Si no hay
pareja TF–ligando, operón enlazado o metabolito coincidente, no se inventa una
fila de calce: se publica `insufficient` o `not_checked` con el motivo.

## Entradas

| Entrada | Uso | Obligatoria |
|---|---|---|
| `out/effector_consensus/<genoma>/tf_effector_edges.tsv` | pareja TF→efector, signo, `claim_level`/`status` | una de dos |
| `out/tf_ligand_evidence/<genoma>/tf_ligand_edges.tsv` | pareja TF→ligando, bolsillo, `claim_level`/`status` | una de dos |
| `out/metabolic_edges/<genoma>/reaction_metabolite.tsv` | gen → reacción → metabolito, `role=product/consume` | sí |
| `out/regulatory_network/<genoma>/edges.tsv` | `tf_operon` ya publicado | no |
| `data/regulation/<genoma>/regulon.json` | respaldo de `TF → operón` | no |
| `data/regulation/<genoma>/operon_genes.tsv` | operón → gen | sí |
| `data/metabolism/tsv/chebiId_name.tsv` | nombres/alias ChEBI | no |

`input_root` permite leer los artefactos `out/` desde otra raíz ya calculada
(p. ej. `results/five_species`) sin copiarlos. La escritura sigue siendo
`out/ligand_pathway_match/<genoma>/`.

## Salida

`ligand_pathway_match.tsv` usa exactamente estas 13 columnas, en este orden:

```text
genome, tf, ligand, operon_id, enzyme_gene, reaction, metabolite, direction,
match_level, score, evidence, claim_level, status
```

| Campo | Semántica |
|---|---|
| `genome` | genoma consultado |
| `tf` | nombre del TF (se conserva la etiqueta del enlace regulatorio) |
| `ligand` | ligando tal como lo declara la fuente TF–ligando; no se normaliza en la salida |
| `operon_id` | operón enlazado al TF; vacío en `insufficient`/`not_checked` |
| `enzyme_gene` | gen del operón con la reacción |
| `reaction` | `reaction_id` (normalmente `RHEA:<id>`) |
| `metabolite` | etiqueta metabólica de la tabla de entrada |
| `direction` | `produces` si `role=product`; `consumes` si `role=consume` |
| `match_level` | `exact`, `normalized`, `alias` o `chebi`; vacío si no hay calce |
| `score` | `1.0`, `0.8` o `0.6`; heurística de nombre, **no** probabilidad |
| `evidence` | procedencia TF–ligando, TF→operón y metabolismo, con el motivo del match |
| `claim_level` | constante `soft_match` (nivel de evidencia del módulo) |
| `status` | `candidate`, `insufficient` o `not_checked` |

### Estados

| `status` | Significado |
|---|---|
| `candidate` | hay pareja TF–ligando y metabolito coincidente en un gen de un operón enlazado al TF |
| `insufficient` | se comprobó la pareja, pero no hay operón enlazado o metabolito coincidente; no se propone calce |
| `not_checked` | falta una entrada o no hay TF–ligando declarado; **no es ausencia** |

`claim_level=soft_match` describe el nivel de la capa, no una unión demostrada.
`score` solo mide la coincidencia de nombre; no se suma entre fuentes ni se
convierte en probabilidad.

## Reglas

- **Pareja declarada, no inventada.** La pareja TF–ligando sale de
  `tf_ligand_edges.tsv` o de `tf_effector_edges.tsv`; se registra de cuál.
- **Mismo operón o regulón.** El metabolito debe estar en una reacción de un
  gen de un operón enlazado al TF por `regulatory_network` o `regulon.json`.
- **Dirección por rol.** `role=product` → `produces`; `role=consume` →
  `consumes`. El signo del TF no se usa como dirección.
- **Sin cierre de ciclos.** El módulo no enumera ciclos, no conecta el
  metabolito de vuelta al TF y no infiere activación/represión.
- **Sin afirmar unión.** Un calce es una hipótesis textual; no demuestra
  afinidad, Kd, unión in vivo ni flujo metabólico.
- **Transporte explícito.** Las reacciones con `status=transport_reaction` se
  incluyen por defecto y conservan su estado en `evidence`; la opción
  `include_transport` permite excluirlas.
- **Sin datos no es ausencia.** Si falta una entrada, se emite `not_checked`
  con el motivo.

## Coincidencia y `score`

| `match_level` | Regla | Ejemplo | `score` |
|---|---|---|---|
| `exact` | misma cadena (tras recortar espacios) | `L-tryptophan` = `L-tryptophan` | `1.0` |
| `normalized` | igual tras NFKC, minúsculas y separadores | `L-Tryptophan` ≈ `L-tryptophan` | `0.8` |
| `alias` | mismo grupo curado de alias | `Tryptophan` ≈ `L-tryptophan`; `cAMP` ≈ `cyclic-AMP` | `0.6` |
| `chebi` | comparten un `CHEBI:<n>` | `L-Trp` y `L-tryptophan` con `CHEBI:57912` | `0.6` |

Alias curados principales: `Tryptophan`/`L-tryptophan`,
`cAMP`/`cyclic-AMP`/`3',5'-cyclic AMP`, `Arabinose`/`L-arabinose`,
`Glucose`/`D-glucose`, `Xylose`/`D-xylose`, `Trehalose`/`alpha,alpha-trehalose`
y `Citrate`/`citric acid`. No se mezclan enantiómeros distintos: por ejemplo,
`D-tryptophan` no es `L-tryptophan`.

## API

```python
from modules.ligand_pathway_match.module import build, CONTRACT_COLUMNS

result = build("data", "ecoli_k12", "out")
result["rows"]       # list[dict] con las 13 columnas
result["summary"]    # dict serializable

# Artefactos precalculados en otra raíz; se sigue escribiendo en out/
result = build("data", "subtilis", "out",
               input_root="results/five_species")
```

`build()` no escribe archivos. La ejecución del módulo escribe
`out/ligand_pathway_match/<genoma>/ligand_pathway_match.tsv` y `summary.json`
bajo `ctx.out_root`.

CLI:

```bash
python -m modules --selftest ligand_pathway_match
python -m modules --describe ligand_pathway_match
```

## Opciones

| Opción | Default | Qué controla |
|---|---|---|
| `input_root` | `""` | raíz alternativa de artefactos `out/`; vacío = `out_root` |
| `include_transport` | `true` | incluye `status=transport_reaction` con la dirección del rol |
| `include_insufficient` | `true` | emite una fila por pareja sin calce, con el motivo |
| `include_not_checked` | `true` | emite filas cuando falta una entrada y no se pudo comprobar |
| `max_rows` | `0` | cota de filas (0 = todas); el resumen declara truncamiento |

## Resumen (`summary.json`)

Claves principales:

```text
module, version, genome, status
columns, claim_level, statuses, score_heuristic
benchmark: {status: "partial", gold: false, no_gold: true, metric, note}
inputs: {effector_consensus, tf_ligand_evidence, metabolic_edges,
         regulatory_network, operon_genes, regulon, chebi_names}
n_rows, n_candidate, n_insufficient, n_not_checked
n_tfs_with_ligand, n_ligand_pairs, n_pairs_with_candidate,
n_pairs_without_candidate, n_tf_operon_links, n_links_without_operon
n_operons_with_genes, n_metabolic_edges, n_metabolic_edges_without_operon
by_status, by_match_level, by_direction, by_tf, by_ligand
coverage, pair_status, warnings
cycle_closure: false, binding_claim: false
rules, limitations
```

`coverage` es la fracción de parejas TF–ligando con al menos un calce. Es
cobertura, no accuracy.

## Benchmark `partial` / `no_gold`

**Estado:** `partial` · **Gold:** no · **Métrica:** cobertura de parejas y
estados, sin F1. Benchmark `partial/no_gold`.

No existe un gold universal de calces TF–ligando↔metabolismo para bacterias:
las relaciones dependen de condición, cepa, transporte y regulación. Los
estados `candidate`, `insufficient` y `not_checked` describen cobertura y
procedencia; `candidate` **no** es un positivo de benchmark.

## Ejemplos locales (2026-11-30)

Artefactos locales ya calculados, sin recalcular fuentes:

| Genoma | Filas | `candidate` | `insufficient` | `not_checked` | Parejas TF–ligando | Parejas con calce |
|---|---:|---:|---:|---:|---:|---:|
| `ecoli_k12` | 238 | 86 | 152 | 0 | 176 | 24 |
| `subtilis` | 78 | 21 | 57 | 0 | 63 | 6 |

- **K-12:** TrpR/L-tryptophan sobre `trpLEDCBA` (`trpA`, `trpB`;
  `RHEA:10532`, `produces`, `exact` 1.0) y sobre `mtr` (`consumes`); AraC/
  Arabinose sobre `araBAD` y `araFGH`; CRP/cAMP queda `insufficient` porque
  ninguno de sus operones enlazados contiene una reacción de cAMP en estas
  tablas.
- **B. subtilis:** se leyó con `input_root=results/five_species` porque
  `out/tf_ligand_evidence/subtilis/` no existe en el árbol local. Se usó solo
  `effector_consensus` (sin apoyo de bolsillo): AraR/Arabinose sobre `araA`
  (`consumes`), CcpA/Glucose, FadR/CoA, FapR/CoA y PerR/H2O2, entre otros.

Estos conteos no son accuracy ni F1.

## Herramientas

| Recurso | Uso en este módulo | Licencia / crédito |
|---|---|---|
| **Rhea** | reacciones y participantes ya publicados por `metabolic_edges` | ver [`CREDITOS.md`](../../CREDITOS.md) |
| **ChEBI** | nombres y alias de metabolitos | ver [`CREDITOS.md`](../../CREDITOS.md) |
| **RegulonDB / PRODORIC** | regulón/efectores ya publicados | ver [`CREDITOS.md`](../../CREDITOS.md) |
| **Python 3 / `csv` / `json`** | lectura, normalización y escritura | estándar |
| **pytest** | pruebas sintéticas | MIT |

El módulo no incorpora código de terceros ni descarga datos. La procedencia
legal y las restricciones de redistribución están en
[`CREDITOS.md`](../../CREDITOS.md) y [`DATA_NOTICE.md`](../../DATA_NOTICE.md).

## Créditos

- Tablas de reacciones y metabolitos: [`metabolic_edges`](../metabolic_edges/README.md)
  y [`regulatory_network`](../regulatory_network/README.md).
- Evidencia TF–ligando: [`tf_ligand_evidence`](../tf_ligand_evidence/README.md)
  y [`effector_consensus`](../effector_consensus/README.md).
- Regulón/operones: tablas `data/regulation/<genoma>/` del proyecto.
- Autoría, licencias y agradecimientos: [`CREDITOS.md`](../../CREDITOS.md).

## Pruebas

```bash
python -m pytest tests/test_ligand_pathway_match.py -q
```

Las pruebas son sintéticas y cubren TrpR/trp, AraC/ara, CRP/cAMP, metabolismo
ausente, alias, ChEBI, transporte, deduplicación y escritura del módulo.

## Herramientas y bases de datos

TF–ligando, metabolismo y regulón locales; ver [`CREDITOS.md`](../../CREDITOS.md).

<!-- auto:contract:start -->

## Contrato del módulo (generado)

> Generado por `tools/modules/docgen.py` a partir de `module.py`, `modules/artifacts.py`, `provenance/sources.tsv` y `benchmarks/registry.tsv`.
> No editar a mano: edita el contrato y ejecuta `python3 tools/modules/docgen.py --write`.

| Campo | Valor |
|---|---|
| `id` | `ligand_pathway_match` |
| `name` | Calces ligando–vía |
| `version` | `0.1.0` |
| `scope` | `catalog_species` — especie activa + catálogo del proyecto. |
| `modes` | `species` (Especie) |
| `input_kind` | `genome` — id del genoma activo (lo elige la GUI). |
| `deliverable` | `ligand_pathway_match` |
| `experimental` | no |
| `gpu` | no |

### Entradas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `effector_consensus` | `out/effector_consensus/<genoma>/tf_effector_edges.tsv` | salida lógica bajo `out_root` (sin `ArtifactSpec`). |
| `tf_ligand_evidence` | `out/tf_ligand_evidence/<genoma>/tf_ligand_edges.tsv` | salida lógica bajo `out_root` (sin `ArtifactSpec`). |
| `metabolic_edges` | `out/metabolic_edges/<genoma>/reaction_metabolite.tsv` | salida lógica bajo `out_root` (sin `ArtifactSpec`). |
| `regulatory_network` | `out/regulatory_network/<genoma>/edges.tsv` | salida lógica bajo `out_root` (sin `ArtifactSpec`). |
| `operon_genes` | `data/regulation/{genome}/operon_genes.tsv` | Membresía gen → operón. |
| `regulon` | `data/regulation/{genome}/regulon.json` | Regulón TF–operón con aristas y evidencia; lo produce ``regulon``. |

### Salidas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `ligand_pathway_match` | `out/<módulo>/<genoma>/ (id lógico)` | artefacto lógico sin `ArtifactSpec`; deuda declarada en `modules/artifacts.py`. |

- **Principal** (`deliverable`): `ligand_pathway_match`.
- **Carpeta de ejecución**: `out/ligand_pathway_match/<genoma>/` (o `out/ligand_pathway_match/` si la salida no es por genoma).
- **Manifiesto**: cada ejecución deja `run_manifest.json` con el contrato, las opciones, las entradas, las salidas, las métricas y los créditos (ver `modules/store.py`).
- **Deuda de registro**: `ligand_pathway_match` son ids lógicos fuera de `data_root`; ver `docs/MODULE_CONTRACT.md`.

### Créditos

- **ChEBI** (`SRC:chebi`) — reacciones y metabolitos (decorador `@credit`) · [https://www.ebi.ac.uk/chebi/](https://www.ebi.ac.uk/chebi/)
- **PRODORIC** (`SRC:prodoric`) — curaduría regulatoria (decorador `@credit`) · [https://www.prodoric.de/](https://www.prodoric.de/)
- **RegulonDB** (`SRC:regulondb`) — curaduría regulatoria (decorador `@credit`) · [https://regulondb.ccg.unam.mx/](https://regulondb.ccg.unam.mx/)
- **Rhea** (`SRC:rhea`) — reacciones y metabolitos (decorador `@credit`) · [https://www.rhea-db.org/](https://www.rhea-db.org/)

### Benchmark

| Estado | Dataset | Métrica | Valor | Fuente |
|---|---|---|---|---|
| partial | tf_ligand+metabolic_edges | calce ligando–operón | K-12 86 candidate/152 insufficient | `docs/LIGAND_PATHWAY_MATCH.md` |

### GUI

- Autodescubierto en la página **Módulos** (`modules/registry.py`); no hay registro central que editar.
- **5 opciones**: `input_root`, `include_transport`, `include_insufficient`, `include_not_checked`, `max_rows`.
- Botón de ejecución: «Buscar calces ligando–vía»; `input_kind=genome`.

### Enlaces

- [`module.py`](module.py) — contrato y ejecución.
- [`docs/MODULE_CONTRACT.md`](../../docs/MODULE_CONTRACT.md) — plantilla y ciclo de vida de un módulo.
- [`docs/MODULE_REGISTRY.md`](../../docs/MODULE_REGISTRY.md) — registro generado (contrato + DAG).
- [`docs/CREDITS_MODULES.md`](../../docs/CREDITS_MODULES.md) — créditos por módulo y cobertura.
- [`provenance/sources.tsv`](../../provenance/sources.tsv) — registro de fuentes.

<!-- auto:contract:end -->
