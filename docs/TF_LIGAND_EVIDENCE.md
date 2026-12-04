# Evidencia de ligando TF (`tf_ligand_evidence`)

> **Última modificación:** 2026-11-29
> **Fase:** estructura · **Estado:** implementado con benchmark `partial` /
> `no_gold`
> **Módulo:** [`tf_ligand_evidence`](../modules/tf_ligand_evidence/README.md)
> **Salida:** `out/tf_ligand_evidence/<genoma>/tf_ligand_edges.tsv` y
> `summary.json`

## 1. Objetivo

Producir una tabla **TF → ligando** a partir de evidencia ya calculada, sin
hacer docking y sin inventar uniones. La capa separa explícitamente:

1. un **holo curado** con identidad estructura↔proteína;
2. un **metal curado** con identidad;
3. una **predicción** de metal (BioMetAll/LMetalSite);
4. un **ligando estructural/AlphaFill** dentro de un bolsillo;
5. un **candidato** por co-ocurrencia de bolsillo y efector de consenso;
6. la **geometría** de un bolsillo sin ligando;
7. la **ausencia comprobada** (`no_data`) o no comprobada (`not_checked`).

El módulo implementa 1–7. No implementa “el TF une ese ligando in vivo” y no la
infiere.

## 2. Arquitectura

```text
out/effector_structure/<genoma>/tf_effector_structure.tsv
        │  (genome, tf, protein_id, pocket_id, ligand, metal,
        │   metal_evidence_level, pocket_score, identity, coverage,
        │   structure_source, evidence, claim_level, status)
        ▼
out/effector_consensus/<genoma>/tf_effector_edges.tsv
        │  (genome, tf, effector, effector_type, claim_level, status,
        │   conflict, sources, n_sources, …)  ← nivel TF
out/pocket_catalog/<genoma>/pockets.tsv
        │  (accession, genome, protein_id, pocket_rank, score,
        │   probability, residues, ligand, status)
out/pocket_catalog/<genoma>/structure_identity.tsv  (hermano opcional)
        │  (accession, genome, protein_id, identity, coverage,
        │   curated_join_allowed, source, evidence)
data/sigma/structures/pocket_metal_curated.tsv
data/sigma/structures/pocket_metal_predictions_by_pocket.tsv
data/sigma/structures/structure_identity.tsv
data/reference/tf_ligands.tsv                  (opcional)
data/regulation/<genoma>/genes.tsv
        │
        ▼
modules/tf_ligand_evidence
        │
        ├─ out/tf_ligand_evidence/<genoma>/tf_ligand_edges.tsv
        └─ out/tf_ligand_evidence/<genoma>/summary.json
```

El módulo es *cache-first*: no ejecuta P2Rank, fpocket, BioMetAll, LMetalSite,
AlphaFill ni docking, y no escribe en `data/`.

`effector_structure` es la base estructural. `effector_consensus` aporta el
efector de nivel TF; no aporta metal estructural y no se asigna a un bolsillo
concreto. `pocket_catalog` aporta el ligando crudo del bolsillo. Las tablas de
metal e identidad se consultan por `(accession, pocket_rank)` y por accesión o
secuencia, respectivamente.

## 3. Contrato de salida

11 columnas exactas, en este orden:

```text
genome
tf
protein_id
pocket_id
ligand
ligand_type
metal
source
evidence
claim_level
status
```

| Columna | Tipo | Regla |
|---|---|---|
| `genome` | texto | genoma local consultado |
| `tf` | texto | `gene`/`gene_name` del TF; si falta, `protein_id` |
| `protein_id` | texto | proteína local resuelta por `genes.tsv` o por la entrada |
| `pocket_id` | texto | `<accession>:p<pocket_rank>`; vacío en estados sin bolsillo |
| `ligand` | texto | ion curado/predicho, códigos HETATM (`ZN;POA`) o efector de consenso (`cAMP;cyclic-AMP`). Vacío si la fuente no declara ligando; no se inventa |
| `ligand_type` | enum | `metal`, `metabolite`, `ion`, `protein`, `condition`, `small_molecule`, `cofactor`, `mixed`, `unknown`; varios por `;` |
| `metal` | texto | iones con soporte estructural (`Zn;Mn`); vacío si no hay ion declarado o si solo hay consenso TF |
| `source` | texto | fuentes que aportan la fila, separadas por `;` |
| `evidence` | texto | detalle de cada fuente; incluye «no demuestra union in vivo» |
| `claim_level` | enum | igual a `status` si hay evidencia; `""` en `no_data`/`not_checked` |
| `status` | enum | estado de la fila |

`ligand` no es una afinidad ni una constante de disociación. `metal` no implica
que el ion esté presente en la célula ni que su estado redox sea el fisiológico.

## 4. Prioridad

```text
1. holo_structure / metal_curated (con identidad)
2. metal_predicted (BioMetAll/LMetalSite, o metal curado degradado)
3. ligand_alpha_fill (si el bolsillo trae ligando)
4. ligand_candidate (bolsillo + efector de consenso)
5. pocket_only (geometría)
6. no_data / not_checked
```

La prioridad se aplica **por TF × bolsillo**, no por TF. Si un bolsillo tiene
metal curado y además consenso, gana el metal curado y `evidence` conserva el
consenso. Si un TF tiene varios bolsillos, cada uno se evalúa por separado.

### 4.1 Holo y metal curado con identidad

`holo_structure` y `metal_curated` exigen identidad estructura↔proteína
utilizable:

1. `identity` numérica presente (escala 0–1);
2. si `min_identity > 0`, `identity >= min_identity`;
3. si la identidad trae `curated_join_allowed=False`, no se permite el join
   curado (`require_curated_join=true`).

No hay opción para desactivar la identidad: la regla es dura. Si falla, el
metal curado **no se elimina**: se degrada a `metal_predicted` y `evidence`
explica el motivo (`sin identidad`, `identity < min_identity`,
`curated_join_allowed=False`). Un holo sin identidad no se eleva; se informa y
el TF se decide con las demás fuentes.

La identidad se resuelve en este orden: columnas de `effector_structure` →
`out/pocket_catalog/<genoma>/structure_identity.tsv` → `data/sigma/structures/
structure_identity.tsv`. La primera fuente con valor gana; las demás completan
solo campos vacíos.

### 4.2 Metal predicho

- BioMetAll aporta `n_sites > 0`; normalmente **no declara el ion**, así que
  `metal=""`, `ligand=""` y `ligand_type="metal"`. El `evidence` dice
  `n_sites=…; tool=biometall`.
- LMetalSite, si está consolidado en
  `pocket_metal_predictions_by_pocket.tsv` (columna `tool`), se trata igual.
- La predicción no exige identidad: es una hipótesis geométrica/de secuencia,
  no un mapeo curado. Por eso puede aparecer en genomas sin `structure_identity`.

### 4.3 Ligando estructural/AlphaFill

La columna `ligand` de `pocket_catalog/pockets.tsv` (y la de
`effector_structure` cuando el estado es `structural_candidate`) se parsea como
códigos HETATM: `ZN(1ABC);POA(2DEF)` → `ZN;POA`. Se ignoran `HOH/WAT/DOD`. Un
código monoatómico reconocido se copia a `metal`; un ligando orgánico queda como
`small_molecule`. `ligand_type` es `metal`, `mixed` o `small_molecule`.

`ligand_alpha_fill` no significa que AlphaFill haya medido unión: es un
**trasplante** desde una estructura homóloga o un ligando ya presente en el
bolsillo del catálogo.

### 4.4 Candidato por consenso

`ligand_candidate` exige **bolsillo + efector de `effector_consensus`**. El
consenso es de nivel TF: no se asigna a un bolsillo concreto, no aporta `metal`
y no demuestra unión.

- Si el TF tiene varios efectores, se conservan todos separados por `;`
  (`cd;co;cu;fe;fe2+;mn`) y `evidence` lista cada uno con su tipo.
- Si el TF tiene varios bolsillos, el mismo conjunto de efectores se repite en
  cada fila de bolsillo; es una co-ocurrencia, no una asignación.
- Un efector de tipo `condition` o `protein` no es un ligando molecular del
  bolsillo. Se conserva con `ligand_type=condition/protein` para no perder la
  evidencia; el `evidence` lo advierte.
- Un TF con consenso pero **sin bolsillo** queda `no_data` (o `not_checked` sin
  cobertura); el consenso se conserva en `evidence`, no en `ligand`.

### 4.5 Geometría

Un bolsillo sin holo, metal, ligando estructural ni efector de consenso produce
`pocket_only` con `ligand=""`, `metal=""` y `ligand_type=""`. El score/`probability`
del catálogo queda en `evidence`; no se usa para “subir” el claim.
`pocket_only` **nunca** se convierte en `ligand_candidate` sin efector/ligando.

### 4.6 Ausencia

- `no_data`: se comprobó el TF/estructura y no hay bolsillo, o no hay
  metal/ligando/consenso cuando la geometría está excluida.
- `not_checked`: el genoma no tiene cobertura estructural comprobada (todas las
  filas de `effector_structure` son `not_checked` y no hay `pocket_catalog`).
  No es ausencia.
- Con `pocket_catalog` presente, un genoma con archivo pero sin pockets queda
  `no_data` para sus TF, no `not_checked`.

## 5. Entradas

| Entrada | Ruta real | Obligatoria | Uso |
|---|---|---|---|
| Estructura de efectores | `out/effector_structure/<genoma>/tf_effector_structure.tsv` | sí | base de TF, bolsillo, metal/ligando, identidad |
| Consenso | `out/effector_consensus/<genoma>/tf_effector_edges.tsv` | no | efector de nivel TF |
| Catálogo de pockets | `out/pocket_catalog/<genoma>/pockets.tsv` | no | ligando crudo, probabilidad, residuos |
| Identidad del catálogo | `out/pocket_catalog/<genoma>/structure_identity.tsv` | no | `curated_join_allowed` y refuerzo de identidad |
| Metal curado | `data/sigma/structures/pocket_metal_curated.tsv` | no | iones/residuos por `(accession, pocket_rank)` |
| Predicciones | `data/sigma/structures/pocket_metal_predictions_by_pocket.tsv` | no | BioMetAll/LMetalSite por `(accession, pocket_rank)` |
| Identidad global | `data/sigma/structures/structure_identity.tsv` | no | identidad/cobertura/join curado |
| Holo curado | `data/reference/tf_ligands.tsv` | no | `holo_structure`; si falta, no_data para holo |
| Genes | `data/regulation/<genoma>/genes.tsv` | no | resolución `gene_name ↔ gene_id` |

`data/reference/tf_ligands.tsv` es opcional. Si no existe, no hay
`holo_structure`; el estado del TF se decide con las demás fuentes y el
`summary.json` lo declara en `inputs.tf_ligands.present=false` y en `warnings`.
Columnas reconocidas (alias): `tf|gene|gene_name|tf_name`,
`ligand|ligand_code|holo_ligand|het_code|effector|compound`,
`ligand_type|type|effector_type`, `protein_id|protein|sequence_id|gene_id`,
`pocket_id|pocket`, `accession|pdb_id|pdb|structure_id|acc`,
`identity`, `coverage`, `curated_join_allowed`, `source|database|reference`,
`genome`.

## 6. Joins, deduplicación y conflicto

- El join base es `(genoma, tf, protein_id)`; el bolsillo se identifica por
  `pocket_id = <accession>:p<pocket_rank>`.
- El metal se busca por `(accession, pocket_rank)`; la identidad por
  `accession` o `(sequence_id/protein_id, genome)`.
- Una fila por **TF × bolsillo**. Si llegan varias fuentes para la misma clave,
  gana el estado prioritario y `evidence`/`source` conservan las demás.
- Un TF puede tener una fila `holo_structure` de nivel TF (sin `pocket_id`) y
  filas por bolsillo; son estructuras distintas y no se suprimen entre sí. Si el
  holo declara un `pocket_id`, se fusiona con esa fila y gana.
- Los TF se enumeran desde `effector_structure` (todos) y desde el consenso solo
  si tiene efector, `claim_level` o estado `consensus/conflict`; un consenso
  vacío no crea un TF nuevo.
- No hay voto, promedio ni F1: la prioridad es una regla explícita.

## 7. Resumen (`summary.json`)

Claves principales:

```text
module, version, genome
columns, priority
benchmark: {status: "partial", gold: false, metric, note}
inputs: {effector_structure, effector_consensus, pocket_catalog,
         pocket_catalog_identity, metal_curated, metal_predictions,
         structure_identity, tf_ligands, genes}
n_rows, n_tfs
n_tfs_with_pocket, n_tfs_with_ligand, n_tfs_with_metal
n_ligand_candidate, n_pocket_only, n_no_data, n_not_checked
n_curated_downgraded, n_holo_degraded, n_consensus_without_pocket
n_consensus_tfs
by_status, by_claim_level, by_ligand_type, n_tfs_by_status
coverage: {tfs_with_pocket, tfs_with_ligand, …, tfs_not_checked}
warnings
```

`coverage` son fracciones sobre el total de TF enumerados, no accuracy. El
benchmark es `partial/no_gold` y no se reporta F1.

## 8. API

```python
from modules.tf_ligand_evidence.module import build, CONTRACT_COLUMNS

result = build(
    data_root="data",
    genome="ecoli_k12",
    out_root="out",
    include_no_data=True,
    include_pocket_only=True,
    include_consensus=True,
    include_alpha_fill=True,
    include_holo=True,
    require_curated_join=True,
    min_identity=0.0,
)
result["rows"]       # list[dict] con las 11 columnas
result["summary"]    # dict serializable
```

`build()` no escribe archivos. La ejecución escribe
`out/tf_ligand_evidence/<genoma>/tf_ligand_edges.tsv` y `summary.json`.

CLI:

```bash
python -m modules --selftest tf_ligand_evidence
python -m modules --describe tf_ligand_evidence
```

## 9. Opciones

| Opción | Default | Qué controla |
|---|---|---|
| `include_no_data` | `true` | emite `no_data`/`not_checked` para TF sin evidencia |
| `include_pocket_only` | `true` | emite `pocket_only` por geometría sin elevar |
| `include_consensus` | `true` | usa `effector_consensus` para `ligand_candidate` |
| `include_alpha_fill` | `true` | usa el ligando estructural/AlphaFill del bolsillo |
| `include_holo` | `true` | lee `tf_ligands.tsv` si existe |
| `require_curated_join` | `true` | `curated_join_allowed=False` impide elevar |
| `min_identity` | `0.0` | umbral 0–1 para holo/metal curado; `0` lo desactiva |

## 10. Herramientas y créditos

| Recurso | Uso en este módulo | Licencia / crédito |
|---|---|---|
| **P2Rank** | geometría/score (vía catálogo) | MIT · [Krivák & Hoksza 2018](https://doi.org/10.1186/s13321-018-0285-8) |
| **fpocket** | bolsillos alternativos | MIT · [Le Guilloux et al. 2009](https://doi.org/10.1186/1471-2105-10-168) |
| **MetalPDB / BioLiP / UniProt** | metal curado | ver [`CREDITOS.md`](../CREDITOS.md) |
| **BioMetAll** | predicción de metal | LGPL-3.0 (verificar PyPI) · [Sánchez-Aparicio et al. 2021](https://doi.org/10.1021/acs.jcim.0c00827) |
| **LMetalSite** | predicción de metal | CC BY-NC-ND 4.0 · [Yuan et al. 2022](https://doi.org/10.1093/bib/bbac444) |
| **AlphaFill** | trasplante de ligandos | uso académico · [Hekkelman et al. 2023](https://doi.org/10.1038/s41592-022-01685-y) |
| **RegulonDB / PRODORIC** | efector de consenso | ver [`CREDITOS.md`](../CREDITOS.md) |

El detalle legal y las restricciones de redistribución están en
[`CREDITOS.md`](../CREDITOS.md).

## 11. Benchmark y ejemplo K-12

**Estado:** `partial` · **Gold:** no · **Métrica:** cobertura por estado y
procedencia, sin F1.

No hay un gold universal de unión TF–ligando in vivo para bacterias. Los
estados `ligand_candidate`, `ligand_alpha_fill`, `metal_predicted` y
`pocket_only` son hipótesis, no positivos de benchmark.

Ejecución de referencia (2026-11-29, `build("data", "ecoli_k12", "out")`):

| Métrica | Valor |
|---|---|
| filas | 316 |
| TF | 298 |
| `ligand_candidate` | 17 (araC 5, crp 3, fnr 6, fur 3) |
| `pocket_only` | 9 (lacI 2, lexA 1, rpoD 4, rpoS 2) |
| `no_data` | 290 |
| `metal_curated` | 0 |
| `metal_predicted` | 0 |
| `ligand_alpha_fill` | 0 |
| `holo_structure` | 0 |
| TF con bolsillo | 8 |
| TF con ligando propuesto | 4 |
| TF con metal | 0 |

Las tablas de metal no cubren las accesiones del `pocket_catalog` de K-12, por
eso no hay metal curado/predicho. Los 17 candidatos vienen de
`effector_consensus`. `fnr` queda `ligand_type=condition` (Oxygen): el consenso
lo declara efector, pero no es un ligando molecular del bolsillo.

## 12. Límites

- La cobertura es de los TF y bolsillos del catálogo, no de todo el proteoma.
- `ligand_candidate` es co-ocurrencia TF→efector × bolsillo; no asigna el
  efector a un bolsillo, no estima afinidad y no demuestra unión.
- Un efector `condition`/`protein` no es un ligando molecular; se conserva con
  su tipo para no borrar evidencia.
- `metal_curated` depende de la identidad global; en genomas con estructuras
  plegadas localmente puede degradar muchos metales.
- AlphaFill trasplanta ligandos; no mide afinidad ni estequiometría.
- BioMetAll/LMetalSite detectan propensión; no confirman el ion ni su estado
  redox.
- No se ejecutan predictores ni docking: solo se leen tablas precalculadas.
- Un bolsillo puede ser interfaz, cavidad, sitio catalítico o artefacto.

## 13. Documentación relacionada

- [Módulo](../modules/tf_ligand_evidence/README.md)
- [Efectores desde estructura](EFFECTOR_STRUCTURE.md)
- [Catálogo de pockets](POCKET_CATALOG.md)
- [Pockets en K-12](K12_POCKETS.md)
- [Metal curado en bolsillos](POCKET_METAL_CURATED.md)
- [Consenso de efectores](../modules/effector_consensus/README.md)
- [Créditos](../CREDITOS.md)
