# Efectores desde estructura (`effector_structure`)

> **Última modificación:** 2026-11-29
> **Fase:** estructura · **Estado:** implementado con benchmark `partial` /
> `no_gold`
> **Módulo:** [`effector_structure`](../modules/effector_structure/README.md)
> **Salida:** `out/effector_structure/<genoma>/tf_effector_structure.tsv` y
> `summary.json`

## 1. Objetivo

Proponer **efectores metálicos o ligandos** para los factores de transcripción
de un genoma, usando únicamente evidencia estructural ya calculada. El módulo
separa cuatro cosas que suelen confundirse:

1. un **bolsillo** existe en una estructura;
2. un **metal** está curado o predicho en ese bolsillo;
3. un **ligando** fue trasplantado por AlphaFill desde una estructura homóloga;
4. el TF **une** ese ligando in vivo.

El módulo implementa 1–3. **No implementa 4** y no la infiere.

## 2. Arquitectura

```text
data/tf_candidates/<genoma>/tf_candidates.tsv
        │  (genoma, protein_id, gene, tf_candidate)
        ▼
out/pocket_catalog/<genoma>/pockets.tsv                 ← preferente (cache-first)
        │  (accession, tier, genome, protein_id, pocket_rank, score,
        │   probability, residues, ligand, evidence, status, …)
        │  si no existe ↓
data/sigma/structures/pocket_candidates_enriched.tsv   ← fallback
        │  (genoma, protein_id, accession, pocket_rank, score, ligand, evidence)
        │
        ├── out/pocket_catalog/<genoma>/structure_identity.tsv  ← preferente
        │   (accession, genome, protein_id, identity, coverage,
        │    curated_join_allowed, source, evidence)
        ├── data/sigma/structures/structure_identity.tsv       ← fallback
        │   (accession, sequence_id/protein_id, identity, coverage, flags)
        ├── pocket_metal_curated.tsv ──────────────┐
        │   (accession, pocket_rank, ions, …)     │
        ├── pocket_metal_predictions_by_pocket.tsv ┤
        │   (accession, pocket_rank, n_sites, tool)│
        ├── pocket_lmetalsite.tsv (opcional) ──────┤
        │   (accession, pocket_rank, metales, …)   │
        └── data/structures/ (opcional) ───────────┘
        │
        ▼
modules/effector_structure
        │
        ├─ out/effector_structure/<genoma>/tf_effector_structure.tsv
        └─ out/effector_structure/<genoma>/summary.json
```

La elección es por genoma: si `out/pocket_catalog/<genoma>/pockets.tsv` existe,
se usa como **única** fuente de candidatos de ese genoma (no se mezcla con
`pocket_candidates_enriched.tsv`). El módulo es *cache-first*: no ejecuta
P2Rank/fpocket ni escribe en `data/`.

`out/effector_consensus/<genoma>/tf_effector_edges.tsv` es una entrada
**opcional de procedencia**. Si existe, el `summary.json` declara cuántos TF
coinciden, pero **no se lee como evidencia estructural**, no aporta ligandos y
no cambia `claim_level`.

## 3. Contrato de salida

14 columnas exactas, en este orden:

```text
genome
tf
protein_id
pocket_id
ligand
metal
metal_evidence_level
pocket_score
identity
coverage
structure_source
evidence
claim_level
status
```

| Columna | Tipo | Regla |
|---|---|---|
| `genome` | texto | genoma local consultado |
| `tf` | texto | `gene` del TF; si está vacío, `protein_id` |
| `protein_id` | texto | proteína local de `tf_candidates.tsv` |
| `pocket_id` | texto | `<accession>:p<pocket_rank>`; vacío en estados sin bolsillo |
| `ligand` | texto | propuesta: ion curado/predicho o códigos AlphaFill (`ZN;POA`). Vacío si la fuente no declara el ion; no se inventa |
| `metal` | texto | iones normalizados (`Zn;Mn`); vacío si no hay ion declarado |
| `metal_evidence_level` | enum | `curated`, `predicted`, `alphafill`, `ligand`, `geometry`, `""`; la herramienta concreta queda en `evidence` |
| `pocket_score` | texto | score P2Rank del catálogo, sin recalcular |
| `identity` | texto | identidad global de `structure_identity.tsv`, escala 0–1 |
| `coverage` | texto | cobertura global, escala 0–1 |
| `structure_source` | texto | `self_folded_kaggle`, `afdb_local`, `p2rank_local`, `catalog_structure` o el `source` de `structure_identity.tsv` (p. ej. `afdb_k12`); varios separados por `;` |
| `evidence` | texto | detalle de todas las fuentes; incluye el límite «no demuestra union in vivo» |
| `claim_level` | enum | igual a `status` si hay evidencia; `""` en `no_data`/`not_checked` |
| `status` | enum | `curated_pocket`, `predicted_metal`, `structural_candidate`, `pocket_only`, `no_data`, `not_checked` |

`ligand` no es una afinidad ni una constante de disociación. `metal` no implica
que el ion esté presente en la célula.

## 4. Prioridad

```text
1. metal curado con identidad          → curated_pocket
2. BioMetAll / LMetalSite              → predicted_metal
3. AlphaFill (ligando estructural)     → structural_candidate
4. geometría del bolsillo              → pocket_only
```

La prioridad se aplica **por bolsillo**, no por TF. Si un bolsillo tiene metal
curado y además AlphaFill, gana el metal curado, pero `evidence` conserva el
ligando AlphaFill. Si un TF tiene varios bolsillos, cada uno se evalúa por
separado.

### 4.1 Metal curado con identidad

`curated_pocket` exige las tres condiciones:

1. la fila curada declara ion, residuos metálicos o `n_metal_overlap > 0`;
2. existe una fila de `structure_identity.tsv` para el `accession`;
3. la identidad es utilizable:
   - `identity` no vacía;
   - si `min_identity > 0`, `identity >= min_identity`;
   - si la tabla trae `curated_join_allowed` y vale `False`, no se permite el
     join curado (`require_curated_join=true`).

Si falla 2 o 3, la fila **no se elimina**: se degrada a `predicted_metal` con
`metal_evidence_level=predicted` y `evidence` explica el motivo («degradado a
predicted_metal»). Esto evita presentar un metal curado como si el mapeo
estructura↔proteína estuviera verificado.

### 4.2 BioMetAll / LMetalSite

- BioMetAll aporta `n_sites > 0`; normalmente **no declara el ion**, así que
  `metal` puede quedar vacío y `ligand` también. El `evidence` dice
  `metales=no declarado`.
- LMetalSite aporta residuos, metales y probabilidad; si declara
  `CA;MG;MN;ZN`, se normalizan a `Ca;Mg;Mn;Zn`.
- Ambos son predicción geométrica o de secuencia, no medición.

### 4.3 AlphaFill

La columna `ligand` de `pocket_candidates_enriched.tsv` contiene códigos HETATM
con PDB de origen (`ZN(1ABC);POA(2DEF)`). Se parsean los códigos y se reconocen
iones monoatómicos por lista explícita (`METAL_CODES`). Un ligando orgánico
(`POA`) se propone como ligando, no como metal.

`metal_evidence_level=alphafill` (o `ligand` si la evidencia no menciona
AlphaFill) no significa que AlphaFill haya medido unión: es un **trasplante**
desde una estructura homóloga.

### 4.4 Geometría

Un bolsillo de P2Rank/fpocket sin metal ni ligando produce `pocket_only` con
`metal_evidence_level=geometry`, `ligand=""` y `metal=""`. Es una cavidad
candidata, no un sitio de unión y **no** es `predicted_metal`: tener score o
`probability` no convierte una cavidad en predicción de metal. Se puede excluir
con `include_geometry=false`; en ese caso el TF queda `no_data` (o `not_checked`
solo si tampoco hay cobertura de catálogo).

## 5. Estados y transiciones

| Estado | Se produce cuando | Qué **no** significa |
|---|---|---|
| `curated_pocket` | metal curado + identidad utilizable | que el metal esté unido in vivo |
| `predicted_metal` | BioMetAll/LMetalSite, o curado sin identidad | que el ion sea correcto |
| `structural_candidate` | AlphaFill u otro ligando estructural | que el ligando se una |
| `pocket_only` | solo geometría de bolsillo, sin metal/ligando declarados | que haya metal, ligando o unión; **no es `predicted_metal`** |
| `no_data` | el TF se comprobó y no tiene bolsillo (o no tiene metal/ligando con geometría excluida) | que no exista unión |
| `not_checked` | el genoma no está en el catálogo antiguo, o falta la tabla de TF | que no haya bolsillos en la naturaleza |

Reglas:

- `n_tfs_by_status` cuenta TF distintos, no filas.
- Un TF con bolsillos pero sin metal/ligando produce **una fila por bolsillo**;
  no se colapsa a `no_data`.
- `include_no_data=false` elimina las filas de estado, pero mantiene las filas
  con bolsillo.
- Si el genoma no tiene ninguna fila en `pocket_candidates_enriched.tsv` (modo
  antiguo), **todos** sus TF quedan `not_checked`.
- Si `out/pocket_catalog/<genoma>/pockets.tsv` existe pero no tiene filas para
  el genoma, sus TF quedan `no_data` (se comprobó), no `not_checked`.
- `pocket_only` se emite por bolsillo; no se colapsa a `no_data` ni se eleva a
  `predicted_metal`.

## 6. Join y normalización

### 6.1 Claves

| Join | Clave | Nota |
|---|---|---|
| TF ↔ bolsillo | `(genoma, protein_id)` | el `protein_id` de `tf_candidates.tsv` es el mismo que el del catálogo de bolsillos; se toleran prefijos `<genoma>\|` y `<genoma>:` solo si el alias es único |
| bolsillo ↔ metal | `(accession, pocket_rank)` | `pocket_rank` se normaliza a entero (`"1.0"` → `"1"`) |
| bolsillo ↔ identidad | `accession`; preferencia `(accession, genome, sequence_id/protein_id)` → `(accession, genome)` → `accession` | el catálogo nuevo usa `protein_id`; el antiguo, `sequence_id` |
| catálogo nuevo ↔ genoma | directorio `out/pocket_catalog/<genoma>/` y columna `genome` si existe | las filas de otro genoma se descartan |
| bolsillo ↔ AlphaFill | columna `ligand` de la misma fila del catálogo | no requiere join externo |
| consenso | `genoma` + nombre de TF normalizado | solo para el resumen de procedencia |

### 6.2 Normalizaciones

- `pocket_id`: `<accession>:p<rank>`.
- `metal`: símbolo de elemento con capitalización (`ZN` → `Zn`, `CA` → `Ca`).
- `ligand` AlphaFill: código antes del paréntesis, en mayúsculas; se excluyen
  `HOH`, `WAT`, `DOD`.
- `identity`/`coverage`: se copian como texto, sin multiplicar por 100. El vacío
  es «sin dato», no cero.
- `evidence`: una sola línea; tabs y saltos se convierten en espacios. En modo
  `pocket_catalog` empieza por `pocket_catalog:` y declara ruta relativa,
  `probability`, número de residuos y `status_catalogo`.
- `status=pocket_only` del catálogo se conserva como `pocket_only`; no se
  reinterpreta como `predicted_metal`.

## 7. Algoritmo

```text
si use_pocket_catalog y existe out/pocket_catalog/<genoma>/pockets.tsv:
    bolsillos = ese archivo (filtrando genome si la columna existe)
    identidad = out/pocket_catalog/<genoma>/structure_identity.tsv
                (si falta, fallback a sigma/structures/structure_identity.tsv)
    genoma_cubierto = el archivo existe (aunque tenga 0 pockets)
si no:
    bolsillos = data/sigma/structures/pocket_candidates_enriched.tsv
    identidad = data/sigma/structures/structure_identity.tsv
    genoma_cubierto = hay filas del genoma

para cada TF local (tf_candidate=yes, o unknown si se pide):
    bolsillos = catálogo[genoma, protein_id]
    si no hay bolsillos:
        emitir no_data (cubierto) o not_checked (sin cobertura antigua)
    para cada bolsillo:
        metal_curado = curado[accession, rank] declara ion/residuos/overlap
        prediccion   = BioMetAll (n_sites>0) y/o LMetalSite (has_site)
        alphafill    = ligando del catálogo, si include_alphafill
        identidad    = structure_identity[accession, genoma, protein_id]
        nivel = max(
            metal_curado + identidad_ok,
            prediccion,
            alphafill,
            geometria,        # → pocket_only, nunca predicted_metal
        )
        conservar todas las fuentes en evidence
        si viene de pocket_catalog, declarar pocket_catalog en evidence
        emitir una fila con el contrato de 14 columnas
ordenar por TF, prioridad de estado, score y pocket_id
resumir por estado, nivel, cobertura y procedencia
```

No hay suma de scores, voto mayoritario ni probabilidad combinada. La única
decisión es la prioridad explícita anterior. El catálogo nuevo se lee, no se
recalcula: el módulo no ejecuta P2Rank/fpocket y no escribe en `data/`.

## 8. `summary.json`

Campos principales:

```text
module, genome, columns
catalog.mode = "pocket_catalog" | "sigma_structures"
catalog.requested, catalog.present, catalog.available, catalog.cache_first
catalog.n_rows, catalog.identity_source
benchmark.status = "partial"
benchmark.gold = false
benchmark.metric
n_rows, n_tfs, n_tfs_selected
n_tfs_with_pocket, n_tfs_with_metal, n_tfs_with_ligand
n_pockets_linked
n_candidate_rows, n_candidate_rows_genome
n_candidate_rows_non_tf, n_candidate_rows_unknown_tf
n_curated_metal_linked, n_curated_upgraded, n_curated_downgraded
n_predicted_rows, n_alphafill_rows, n_geometry_rows
by_status, by_claim_level, by_metal_evidence_level
n_tfs_by_status
coverage.*  (incluye tfs_pocket_only)
inputs.pocket_catalog (path, present, available, requested, n_rows, n_used,
                       n_skipped_other_genome, identity_path, identity_present,
                       identity_source)
inputs.*
rules, limits, warnings
```

`catalog.available` indica que el archivo existe; `catalog.present`, que además
se usó con `use_pocket_catalog=true`. `inputs.pocket_catalog` declara si se usó
el catálogo nuevo y de dónde salió la identidad (`pocket_catalog` o
`sigma_structures`/`sigma_structures_fallback`).
`inputs` declara ruta, presencia, filas leídas y filas usadas de cada tabla. Un
`inputs.consensus.present=true` **no** cambia ninguna fila; solo deja
constancia de que existe.

## 9. API

```python
from modules.effector_structure.module import (
    CONTRACT_COLUMNS, MODULE, build, read_tsv, write_tsv,
)

result = build(
    data_root="data",
    genome="GCF_001611795.1_ASM161179v1",
    out_root="out",
    use_pocket_catalog=True,
    include_no_data=True,
    include_unknown_tf=False,
    include_geometry=True,
    include_alphafill=True,
    require_identity=True,
    require_curated_join=True,
    min_identity=0.0,
)
result["rows"]      # list[dict] de 14 claves
result["summary"]   # dict serializable; incluye catalog e inputs.pocket_catalog
```

`build()` es puro: no escribe. `MODULE.run(ctx, genome)` valida, escribe y
devuelve un `ModuleResult` con `outputs={"table", "summary"}`. `out_root` es
necesario para encontrar `out/pocket_catalog/<genoma>/`; si es `None`, se usa
el catálogo antiguo.

```bash
python -m modules --selftest effector_structure
python -m modules --describe effector_structure
```

## 10. Benchmark

**Estado:** `partial` · **Gold:** no · **Métrica:** cobertura y trazabilidad,
sin F1.

Motivos:

- No hay gold universal de unión TF–ligando in vivo en bacterias.
- Las tablas de metal curado tienen muy pocas filas con ion; la mayoría de los
  bolsillos no tienen evidencia metálica.
- BioMetAll/LMetalSite son predicciones y AlphaFill es trasplante; usarlos como
  positivos de un F1 mediría la herramienta, no la biología.
- La cobertura de bolsillos depende del catálogo (344 genomas con pockets en el
  catálogo antiguo; K-12 se integró después con `pocket_catalog`), no de todos
  los genomas.

Caso K-12 verificado el 2026-11-29 con
`out/pocket_catalog/ecoli_k12/pockets.tsv` (71 pockets P2Rank de 17
estructuras): 298 TF, 26 filas `pocket_only` y 290 TF `no_data`; ninguna fila
`not_checked`, `predicted_metal`, `curated_pocket` ni `structural_candidate`.
Las 17 estructuras incluyen proteínas que no son TF, por eso solo 8 TF tienen
pockets. `pocket_only` no es un positivo de benchmark.

Por eso el módulo reporta `by_status`, `coverage` y `n_*` en lugar de una
accuracy única. Un `pocket_only` o un `structural_candidate` **no** es un
positivo.

## 11. Límites y advertencias

- **Bolsillo ≠ unión.** La geometría de P2Rank/fpocket describe una cavidad;
  por eso se etiqueta `pocket_only`, no `predicted_metal`.
- **pocket_catalog no recalcula nada.** Solo lee TSV de `out/`; si el archivo
  falta o está incompleto, no se ejecutan P2Rank/fpocket desde este módulo.
- **Cobertura del catálogo ≠ cobertura del proteoma.** K-12 tiene 71 pockets en
  17 estructuras, pero solo 8 de esas proteínas son TF locales en el corte
  actual; el resto de los TF queda `no_data`, no `not_checked`.
- **Metal curado ≠ metal unido in vivo.** MetalPDB/BioLiP/UniProt recopilan
  evidencia experimental en estructuras, no el estado fisiológico.
- **Predicción ≠ medición.** BioMetAll y LMetalSite priorizan; no cuantifican
  afinidad.
- **AlphaFill ≠ unión.** Trasplanta ligandos desde estructuras homólogas; la
  pose y la identidad del ligando pueden ser incorrectas.
- **Identidad baja.** `structure_identity.tsv` tiene identidades globales bajas
  en muchas estructuras; por eso `curated_pocket` exige identidad y join
  permitido.
- **Cobertura desigual.** Un `not_checked` es falta de datos, no ausencia.
- **Licencias.** LMetalSite es CC BY-NC-ND 4.0; AlphaFill es de uso académico;
  no se redistribuyen modelos ni tablas crudas fuera del proyecto.
- **Sin docking ni MD.** El módulo no valida la pose ni la energía de unión.

## 12. Pruebas

`tests/test_effector_structure.py` cubre, con datos sintéticos:

- contrato de 14 columnas, descubrimiento, estado y autoprueba;
- prioridad curado > predicción > AlphaFill > geometría;
- degradación de metal curado sin identidad y con `curated_join_allowed=False`;
- `include_geometry`, `include_alphafill`, `include_unknown_tf`,
  `include_no_data`, `require_identity` y `min_identity`;
- `no_data` vs `not_checked`;
- catálogo nuevo presente: prioridad sobre el antiguo, identidad propia,
  `pocket_only` y `no_data`, `evidence` con `pocket_catalog`, sin
  `predicted_metal` inventado;
- catálogo nuevo sin `pocket_candidates_enriched.tsv` (cache-first);
- catálogo ausente y `use_pocket_catalog=false` (fallback al antiguo);
- catálogo sin `structure_identity.tsv` (identidad vacía, sin inventar);
- escritura de tabla + `summary.json`;
- el consenso opcional no cambia el claim;
- genoma vacío, tabla faltante y nombre de genoma inválido.

```bash
python -m pytest tests/test_effector_structure.py -q
```

## 13. Créditos y herramientas

| Recurso | Uso | Licencia / crédito |
|---|---|---|
| P2Rank | bolsillos y score | MIT · [Krivák & Hoksza 2018](https://doi.org/10.1186/s13321-018-0285-8) |
| fpocket | bolsillos alternativos | MIT · [Le Guilloux et al. 2009](https://doi.org/10.1186/1471-2105-10-168) |
| MetalPDB | metales curados | paper CC BY-NC; sitio sin licencia · [Putignano et al. 2018](https://doi.org/10.1093/nar/gkx922) |
| BioLiP3 | ligandos/iones | «freely available»; sin texto de licencia · [BioLiP3](https://zhanggroup.org/BioLiP/) |
| UniProt | sitios de unión | CC BY 4.0 · [UniProt 2025](https://doi.org/10.1093/nar/gkae1010) |
| BioMetAll | predicción de metal | LGPL-3.0 (verificar PyPI) · [Sánchez-Aparicio et al. 2021](https://doi.org/10.1021/acs.jcim.0c00827) |
| LMetalSite | predicción de metal | CC BY-NC-ND 4.0 · [Yuan et al. 2022](https://doi.org/10.1093/bib/bbac444) |
| AlphaFill | trasplante de ligandos | uso académico · [Hekkelman et al. 2023](https://doi.org/10.1038/s41592-022-01685-y) |
| Foldseek / EnzyMM | plantillas del catálogo | GPL-3.0 / MIT · ver [`CREDITOS.md`](../CREDITOS.md) |

Detalle completo: [`CREDITOS.md`](../CREDITOS.md).

## 14. Documentación relacionada

- [README del módulo](../modules/effector_structure/README.md)
- [Cierre de prioridad K-12](K12_PRIORITY_CLOSURE.md)
- [Pockets en K-12](K12_POCKETS.md)
- [Fase 1 de efectores](EFFECTOR_PHASE1.md)
- [Consenso de efectores](EFFECTOR_CONTEXT_CONSENSUS.md)
- [Metales curados](POCKET_METAL_CURATED.md)
- [Estado de metales](POCKET_METAL_STATUS.md)
- [Contrato de evidencia de bolsillos](POCKET_EVIDENCE_CONTRACT.md)
- [Criterio de identidad estructural](STRUCTURE_IDENTITY_CRITERION.md)
