# Contexto y consenso de efectores

> **Última modificación:** 2026-11-29
> **Fase:** 1 (contexto y consenso) · **Estado:** implementado con benchmark
> `partial`/`no_gold`
> **Módulos:** [`effector_context`](../modules/effector_context/README.md) y
> [`effector_consensus`](../modules/effector_consensus/README.md)

## 1. Objetivo

Separar tres cosas que suelen confundirse:

1. **contexto**: el TF regula un operón con un gen de un paso de ruta curado;
2. **consenso**: varias fuentes proponen el mismo efector, o no;
3. **demostración**: el efector une/regula al TF y produce un fenotipo.

Esta fase implementa 1 y 2. **No implementa 3.** Un `context_candidate` o un
`consensus` no es un efector demostrado.

## 2. Arquitectura de la Fase 1

```text
data/regulation/<genoma>/regulon.json
data/regulation/<genoma>/operon_genes.tsv
data/regulation/<genoma>/genes.tsv
data/metabolism/curated_pathways/<genoma>/curated_pathways.tsv
data/metabolism/targets/targets.tsv
data/metabolism/<genoma>_network.json (opcional)
        │
        ▼
modules/effector_context
        │  out/effector_context/<genoma>/tf_effector_context.tsv
        │
        ├──────────────┐
        ▼              ▼
out/effector_curated/effector_curated.tsv
out/effector_orthology/<genoma>/tf_effector_orthology.tsv
        │
        ▼
modules/effector_consensus
        │
        ├─ out/effector_consensus/<genoma>/tf_effector_edges.tsv
        ├─ out/effector_consensus/<genoma>/tf_effector_conflicts.tsv
        └─ out/effector_consensus/<genoma>/summary.json
```

`effector_structure` se declara como fuente opcional de la Fase 1, pero **no se
implementa**: si existe una salida, el consenso la detecta, avisa y no la lee.

## 3. Contrato canónico

Las filas de la cadena usan exactamente estas 22 columnas, en este orden:

```text
genome, tf, reference_tf, organism, source_taxon,
effector, effector_type, ion, condition, sign, mechanism,
source, pmid, identity, coverage, evalue,
evidence, claim_level, status, n_sources, sources, conflict
```

| Campo | Semántica |
|---|---|
| `genome` | genoma local; en curados de catálogo puede ser `__catalog__` o `all` |
| `tf` | TF local consultado |
| `reference_tf` | TF de la fuente de referencia, si aplica |
| `organism` | organismo de la fuente, no necesariamente el del genoma |
| `source_taxon` | taxón declarado por la fuente; vacío si no existe |
| `effector` | metabolito, condición o proteína propuesta; vacío en `no_data` |
| `effector_type` | `metabolite`, `condition`, `protein`, `ion` |
| `ion` | ion solo si la fuente lo declara explícitamente |
| `condition` | condición solo si la fuente la declara |
| `sign` | `+`, `-`, `unknown`; en contexto queda `unknown` |
| `mechanism` | mecanismo solo si la fuente lo declara |
| `source` | etiqueta de la fuente principal |
| `pmid` | PMID verificado; nunca se inventa desde una referencia corta |
| `identity`, `coverage`, `evalue` | alineamiento ya existente; vacío si no se ejecutó |
| `evidence` | detalle verificable de la fila |
| `claim_level` | nivel de la mejor fuente de la fila |
| `status` | estado de la fila |
| `n_sources` | número de fuentes/módulos que apoyan la fila |
| `sources` | lista de fuentes; no se borra al deduplicar |
| `conflict` | `yes`/`no` o detalle de conflicto de la fuente |

Los módulos añaden columnas propias **después** del contrato; nunca cambian el
orden de las 22 columnas comunes.

### 3.1 Niveles de evidencia

```text
curated_reference   (4)
> ortholog_candidate (3)
> context_candidate  (2)
> structural_candidate (1)
```

La prioridad es una regla explícita del proyecto, no una probabilidad
calibrada. `curated_reference` puede venir de otra especie: es una referencia
curada, no una prueba local.

### 3.2 Estados

| Estado | Significado |
|---|---|
| `context_candidate` | hay una cadena TF→operón→gen→paso curado→metabolito |
| `transferred` | la ortología ya existente en `effector_orthology` propone un efector |
| `curated_reference` | fila de una fuente curada; no es curación local |
| `consensus` | una sola propuesta en el mejor nivel, sin discrepancias |
| `conflict` | hay dos efectores distintos o atributos incompatibles |
| `no_data` | se comprobó y no hay efector |
| `not_checked` | faltó una tabla o un dato para comprobar; **no es ausencia** |

`effector_context` usa `claim_level=context_candidate` también en filas
`no_data`/`not_checked`: describe el nivel de la evidencia producida, no afirma
que exista un efector. `effector_consensus` deja `claim_level` vacío cuando no
hay efector.

## 4. `effector_context`: regla de asociación

El módulo solo propone un metabolito si puede reconstruir:

```text
TF --(regulon.json)--> operón
operón --(operon_genes.tsv)--> gen miembro
gen --(genes.tsv, si hace falta)--> identificador canónico
gen --(curated_pathways.tsv)--> paso curado --> target/metabolito
```

Reglas:

- **Sin arista TF→operón** no hay contexto: `no_data`.
- **Sin gen miembro** en `operon_genes.tsv`: `no_data` (`operon_sin_genes`).
- **Sin `curated_pathways.tsv`**: `not_checked`
  (`curated_pathways_ausente`), nunca `no_data`.
- **Con rutas pero sin gen enlazado**: `no_data` (`sin_paso_curado`).
- **Sin `genes.tsv` y con identificadores incompatibles**: `no_data`
  (`sin_genes_tsv`); no se enlaza por posición ni por vecindad.
- `targets.tsv` solo enriquece `priority`, `tier`, `ec`, `rhea` y `pathway` por
  `target_id`; no crea la asociación gen→ruta.
- La red metabólica solo comprueba si `step_rhea` existe. `not_checked` no es
  ausencia de reacción.
- `condition` e `ion` quedan vacíos porque las entradas de contexto no los
  declaran. No se convierten en texto libre ni se copian de otra fuente.
- `sign=unknown`. El signo de la arista TF→operón se conserva en
  `tf_edge_sign`; no se interpreta como activación/represión del efector.

Salida: [`tf_effector_context.tsv`](../modules/effector_context/README.md#salidas)
y `summary.json`.

## 5. `effector_consensus`: prioridad, deduplicación y conflicto

### 5.1 Agrupación

- Agrupa por TF normalizado (espacios y mayúsculas).
- Enlaza filas de catálogo (`__catalog__`, `all`) al genoma consultado **solo
  por nombre de TF** con la lista local de ortología/contexto/regulón.
- Descarta filas de otro genoma.
- No copia el catálogo completo a todos los genomas.
- Deduplica filas exactas por módulo, TF, efector, organismo, etiqueta de
  fuente, signo, tipo, condición e ion.

### 5.2 Decisión

```text
si no hay efector:
    status = not_checked si alguna fuente no pudo comprobar
             no_data si las fuentes comprobaron y no había efector
si hay un único efector en el mejor nivel:
    presentarlo, claim_level = mejor nivel
    status = conflict si otra fuente propone otro efector
             o si signo/tipo/ion/condición discrepan (strict_attributes)
             o si la fuente ya trae conflict
             consensus en caso contrario
si hay varios efectores en el mejor nivel:
    presentar cada uno con status=conflict y conflict=yes
    no elegir uno arbitrariamente
```

Las fuentes de menor prioridad **no se borran**: se agregan en `sources`,
`source_labels` y `evidence`, y cada alternativa se escribe en
`tf_effector_conflicts.tsv`.

### 5.3 Tipos de conflicto

| `conflict_type` | Cuándo |
|---|---|
| `different_effector` | dos fuentes proponen metabolitos/condiciones distintos |
| `different_sign` | mismo efector con `+` vs `-` |
| `different_effector_type` | mismo nombre con tipo distinto |
| `different_ion` | mismo efector/ion distinto |
| `different_condition` | misma propuesta con condición distinta |
| `input_conflict` | la fila de entrada ya traía `conflict` |
| `tie_at_best_level` | varias propuestas en el mejor nivel; no hay elección única |

Salidas: [`tf_effector_edges.tsv`](../modules/effector_consensus/README.md#salidas),
`tf_effector_conflicts.tsv` y `summary.json`.

## 6. Por qué no hay F1

No existe un gold universal de TF→efector para los genomas del proyecto. Las
fuentes curadas cubren organismos concretos; la ortología es una hipótesis y el
contexto no demuestra unión. Reportar F1 contra un subconjunto parcial daría una
falsa sensación de validación.

El benchmark es **`partial`/`no_gold`**:

- `effector_context`: cobertura de cadenas explícitas y conteo de
  `no_data`/`not_checked`.
- `effector_consensus`: cobertura, número de conflictos y fuentes conservadas.
- No se reporta precisión, recall ni F1.

## 7. Pruebas

```bash
python -m pytest tests/test_effector_context.py tests/test_effector_consensus.py -q
```

Las pruebas son **sintéticas**: crean `tmp_path`, TSV/JSON mínimos y no usan
red, datos reales, DIAMOND ni estructuras. Cubren:

- contrato del módulo, `scope`, `modes`, opciones y `selftest`;
- asociación explícita y estados `no_data`/`not_checked`;
- ausencia de rutas y de red;
- prioridad curado > ortólogo > contexto;
- deduplicación sin inflar `n_sources`;
- conflicto por efector distinto, por signo y empate en el mejor nivel;
- conservación de fuentes en `tf_effector_conflicts.tsv`;
- `effector_structure` declarado como no implementado.

## 8. Límites de la Fase 1

- No hay prueba experimental de unión TF–efector.
- No se ejecuta DIAMOND, FBA, docking ni análisis conformacional.
- `structural_candidate` no está implementado.
- El contexto depende de la calidad de `regulon.json`, `operon_genes.tsv` y
  `curated_pathways.tsv`.
- `no_data` no prueba que no exista efector; `not_checked` no prueba ausencia.
- Un efector curado en otra especie no se convierte en efector local.
- Un ortólogo no garantiza función idéntica.
- El consenso no resuelve conflictos biológicos: los hace visibles.
- No se usan PRODORIC/RegPrecise directamente en el contexto; entran por los
  módulos curados/ortología.
- `effector_consensus` necesita al menos una salida de la Fase 1; sin fuentes
  falla explícitamente.

## 9. Créditos y fuentes

- [`CREDITOS.md`](../CREDITOS.md)
- [`DATA_NOTICE.md`](../DATA_NOTICE.md)
- [`docs/PRODORIC_EFFECTORS.md`](PRODORIC_EFFECTORS.md)
- PRODORIC (CC BY-NC 4.0, uso académico): <https://www.prodoric.de/>
- RegulonDB GT: tabla en `data/regulondb/gt/gt_tfs.tsv`; ver créditos y
  [`EFFECTOR_PHASE1.md`](EFFECTOR_PHASE1.md).
- KEGG (suscripción), Rhea (CC BY 4.0), UniProt (CC BY 4.0): ver créditos.

Los módulos no descargan ni redistribuyen bases. Reutilizan tablas del proyecto
y las salidas de los módulos de la Fase 1.

## 10. Documentación relacionada

- [Fase 1 de efectores](EFFECTOR_PHASE1.md)
- [Módulo `effector_context`](../modules/effector_context/README.md)
- [Módulo `effector_consensus`](../modules/effector_consensus/README.md)
- [Alcance de módulos](MODULE_SCOPES.md)
- [Modos de módulos](MODULE_MODES.md)
- [Diccionario de módulos](../modules/README.md)
- [Créditos](../CREDITOS.md)
