# Red regulatoria canónica

> **Última modificación:** 2026-11-30
> **Módulo:** [`regulatory_network`](../modules/regulatory_network/README.md)
> **Código:** [`module.py`](../modules/regulatory_network/module.py)
> **Pruebas:** [`tests/test_regulatory_network.py`](../tests/test_regulatory_network.py)
> **Salida:** `out/regulatory_network/<genoma>/`

## Objetivo

Ser el **conector canónico de datos para ciclos**. La red no detecta ciclos:
expone nodos, aristas tipadas y procedencia para que otro consumidor
(`regulatory_cycles` o cualquier análisis posterior) no tenga que reconstruir
el grafo desde cero.

```text
TF / sigma → operón → gen → reacción → metabolito → TF
                                      ↑
condición / ambiente ─────────────────┘
```

El módulo sustituye el diseño previo de este documento (2026-11-27), que
describía fases y fuentes. La política de evidencia de esas fuentes sigue
vigente aguas arriba; lo que cambia es que ahora existe un contrato de
nodos/aristas externalizado y verificable.

**No** enumera ciclos, **no** lee `CASES` y **no** usa RegulonDB GT como
entrada. GT solo podría usarse en un benchmark aparte.

## Flujo

```text
data/regulation/<genoma>/regulon.json
data/regulation/<genoma>/sigma_promoters.tsv  (o data/sigma/<genoma>/)
data/regulation/<genoma>/operons.tsv
data/regulation/<genoma>/operon_genes.tsv
data/regulation/<genoma>/genes.tsv
        │
out/metabolic_edges/<genoma>/reaction_metabolite.tsv
out/transport_edges/<genoma>/transport_edges.tsv
out/effector_consensus/<genoma>/tf_effector_edges.tsv
out/tf_ligand_evidence/<genoma>/tf_ligand_edges.tsv
        │
        ▼
out/regulatory_network/<genoma>/nodes.tsv
out/regulatory_network/<genoma>/edges.tsv
out/regulatory_network/<genoma>/unresolved.tsv
out/regulatory_network/<genoma>/summary.json
```

La red es **dirigida**. Un nodo puede tener más de una arista del mismo tipo
con distinto origen; la deduplicación conserva la procedencia de todas las
fuentes.

## Contrato

### `nodes.tsv`

```text
node_id,node_type,label,source,evidence,status
```

Tipos cerrados:

```text
tf · sigma · operon · gene · reaction · metabolite · condition · environment
```

### `edges.tsv`

```text
edge_id,source,target,source_type,target_type,edge_type,sign,evidence,
source_artifact,source_ref,claim_level,status,conflict
```

Tipos cerrados:

```text
tf_operon · sigma_operon · operon_gene · gene_reaction ·
reaction_metabolite · metabolite_tf · condition_tf · environment_metabolite
```

### `unresolved.tsv`

```text
edge_type,source,target,source_type,target_type,reason,detail,
source_artifact,source_ref,evidence,status
```

No es una lista de ciclos incompletos: es una fila de entrada que no pudo
convertirse en arista, con el motivo (`status_transport_reaction`,
`sigma_unresolved`, `unsupported_effector_type`, `direction_export`, …).

### `summary.json`

Declara:

- `contract`: columnas exactas;
- `inputs`: ruta y disponibilidad de cada fuente;
- `inputs.sources`: `metabolic_edges` (`reused`/`rhea_fallback`/
  `not_available`/`disabled`), `sigma_promoters`,
  `operon_genes`, `transport_edges`, `effector_consensus`,
  `tf_ligand_evidence`;
- `counts`: nodos, aristas, no resueltos, conflictos, fusiones,
  `by_node_type`, `by_edge_type`, filas de entrada y descartes;
- `warnings`, `rules`, `limitations`;
- `benchmark`: `partial` / `no_gold`.

## Reglas de construcción

### TF → operón

`regulon.json` aporta TF, operón, signo, fuente y evidencia. Se normaliza el
signo a `+`/`-`/`bend`/`dual`/`unknown`. `source=documented` o
`status=validated` produce `status=documented` y claim `documented`;
`source=motif` produce `status=motif` y claim `motif`; el resto queda
`candidate`.

Un mismo par TF–operón con dos signos `+` y `-` se fusiona en **una** arista
con `conflict=yes`, `sign=unknown`, `status=conflict`,
`claim_level=unknown`. La evidencia de ambas filas se conserva.

### Sigma → operón

`sigma_promoters.tsv` se busca primero en
`data/regulation/<genoma>/sigma_promoters.tsv` y, si falta, en
`data/sigma/<genoma>/sigma_promoters.tsv`. Se publican las filas con
`sigma_status=assigned`/`ambiguous` y `status` distinto de `unresolved`;
`sigma_status=unresolved` o `status=unresolved` queda en `unresolved.tsv`.

Esta arista es **apoyo de promotor** (PWM/contexto), no una validación de
regulación. `status` conserva `consensus`/`novel`/`anomalous`; el claim es
`motif` para consenso y `candidate` para el resto.

### Operón → gen

Se usa `operon_genes.tsv`. Si falta, se cae a `operons.tsv`
(`genes`/`gene_names`). Es pertenencia estructural: `sign=+`, claim
`structural_candidate`, `status=structural`. No implica que el gen se exprese
ni que el operón esté regulado.

### Gen → reacción → metabolito

Se reutiliza `out/metabolic_edges/<genoma>/reaction_metabolite.tsv`:

- toda fila con gen y reacción produce `gene_reaction`;
- **solo** `role=product` y `status=edge` produce
  `reaction_metabolite`;
- `role=consume` se cuenta como diagnóstico y **no** produce metabolito;
- `status=transport_reaction` no es biosíntesis: queda en `unresolved.tsv`;
- la reacción se etiqueta con la primera EC válida de la fila; si no hay EC,
  con `RHEA:<master>`.

Solo si el archivo **no existe** se usa Rhea como respaldo
(`rhea2ec`/`rhea2uniprot` + `rhea_participants`), eligiendo una dirección por
maestro (`UN > LR > RL > BI`) y publicando solo productos. Una EC/accesión sin
mapa Rhea no genera arista: no se inventa una reacción.

### Metabolito / condición → TF

`tf_effector_edges.tsv` aporta efectores y condiciones:

- `effector_type=metabolite` o `ion` (o vacío con efector) → `metabolite_tf`;
- `effector_type=condition` o `environment` → `condition_tf`;
- `effector_type=protein` → `unresolved.tsv` (no es un metabolito pequeño);
- `status=no_data`/`not_checked` o sin efector no crea arista.

`tf_ligand_edges.tsv` aporta apoyo **estructural** (bolsillo/ligando
candidato). Se fusiona con la arista de consenso conservando ambas
procedencias; el claim máximo sigue siendo el de la fuente más fuerte. Un
`ligand_candidate`/`pocket_only` aislado se publica con claim
`structural_candidate` y no se presenta como unión in vivo.

### Ambiente → metabolito

Se reutiliza `out/transport_edges/<genoma>/transport_edges.tsv`. **Solo**
`status=transport_reviewed` y `direction=import` crea
`environment:extracellular → metabolite`. Cualquier otro estado o dirección
queda en `unresolved.tsv`: una tabla que no cubre el caso no demuestra un
importe.

### Deduplicación y procedencia

La clave es `(source, target, edge_type)`. Al fusionar:

- `source_artifact` y `source_ref` se unen sin perder entradas;
- `evidence` se une con ` | `;
- el mejor `status`/`claim_level` gana si no hay conflicto;
- signos `+`/`-` contradictorios producen conflicto explícito.

`edge_id` es determinista (`edge:` + SHA-1 truncado de tipo/origen/destino),
de modo que dos ejecuciones producen los mismos identificadores.

## Relación con `regulatory_cycles`

`regulatory_cycles` sigue siendo el detector de ciclos, motivos y lazos
incompletos. **No se modifica** en este cambio. La diferencia deliberada es:

| Aspecto | `regulatory_cycles` | `regulatory_network` |
|---|---|---|
| Objetivo | enumerar ciclos/motivos | publicar nodos/aristas/procedencia |
| `sigma` | apoyo de promotor en el nodo operón | arista `sigma_operon` explícita |
| `gene→tf` | arista de codificación para autoregulación | no se publica |
| Salida | `cycles.tsv`, `cycle_edges.tsv`, `cycle_missing.tsv` | `nodes.tsv`, `edges.tsv`, `unresolved.tsv` |
| Ciclos | sí | no |

Por eso los conteos de K-12 no son idénticos: este módulo tiene más aristas
`sigma_operon` y no crea `gene_tf`; además usa una sola etiqueta de reacción
por fila. El contrato es el que manda, no la paridad numérica.

## K-12 (conteos reales)

Construido en memoria sobre `data/` y `out/`, sin escribir la salida:

| Métrica | Valor |
|---|---:|
| nodos | 9411 |
| aristas | 11098 |
| no resueltos | 2208 |
| conflictos | 65 |
| fusiones | 11692 |
| `metabolic_edges` | `reused` |

Nodos: `tf 94 · sigma 6 · operon 2544 · gene 4533 · reaction 1317 ·
metabolite 913 · condition 4 · environment 0`.

Aristas: `tf_operon 65 · sigma_operon 1614 · operon_gene 4344 ·
gene_reaction 1931 · reaction_metabolite 3019 · metabolite_tf 120 ·
condition_tf 5 · environment_metabolite 0`.

No resueltos: `status_transport_reaction 1269 · sigma_unresolved 930 ·
unsupported_effector_type 5 · status_not_checked+direction_condition 4`.

Los 65 conflictos son de efector (62 `metabolite_tf`, 3 `condition_tf`). La
tabla de transporte de K-12 solo trae `not_checked`/`condition`, así que no
hay `environment_metabolite`.

## Benchmark

- **`partial`**: hay procedencia, estados y conflictos, pero no un gold
  universal de la red regulatoria por genoma.
- **`no_gold`**: no se reporta F1.
- **GT fuera de la entrada**: RegulonDB GT no se lee. Una comparación externa
  sería un benchmark aparte y no alteraría `nodes.tsv`/`edges.tsv`.

## Límites

- Un grafo topológico no demuestra un ciclo ni una regulación in vivo.
- `sigma_operon` es apoyo de promotor, no validación.
- La normalización de metabolitos descarta estereoquímica; la etiqueta y la
  evidencia la conservan.
- La reacción usa la primera EC de la fila; varias EC pueden compartir reacción.
- `role=consume` y `status=transport_reaction` son diagnóstico.
- El respaldo Rhea no recalcula `metabolic_edges`.
- `tf_ligand_evidence` no demuestra unión in vivo.
- Los nodos de gen se publican para todo `genes.tsv`; los aislados no implican
  función.
- No hay gold universal; no se reporta F1.

## Uso

```python
from pathlib import Path
from modules import get
from modules.base import RunContext

mod = get("regulatory_network")
ctx = RunContext(Path("data"), Path("out"), mod.defaults())
res = mod.run(ctx, "ecoli_k12")
print(res.ok, res.metrics)
```

```bash
python -m modules --describe regulatory_network
python -m modules --selftest regulatory_network
python -m pytest tests/test_regulatory_network.py -q
```

## Créditos

Este módulo no crea evidencia nueva: reorganiza artefactos de
`regulon`, `sigma`, `metabolic_edges`, `transport_edges`,
`effector_consensus` y `tf_ligand_evidence`.

| Recurso | Uso | Crédito |
|---|---|---|
| RegulonDB (`SRC:regulondb`) | TF→operón y evidencia curada K-12 | académico, no comercial; no redistribuir |
| PRODORIC (`SRC:prodoric`) | matrices/efectores curados vía consenso | académico; verificar licencia |
| DBTBS (`SRC:dbtbs`) | promotores/sigma *B. subtilis* vía capa sigma | académico; registro |
| Rhea (`SRC:rhea`) | respaldo reacción→metabolito | CC BY 4.0 |
| ChEBI (`SRC:chebi`) | nombres de metabolitos | CC BY 4.0 |
| Python | lectura/escritura, SHA-1 | PSF |

Registro completo: [`CREDITOS.md`](../CREDITOS.md) y
[`provenance/sources.tsv`](../provenance/sources.tsv). No se modifican en este
cambio.

## Archivos

```text
modules/regulatory_network/module.py     implementación
modules/regulatory_network/README.md     ficha del módulo
tests/test_regulatory_network.py         pruebas sintéticas
docs/REGULATORY_NETWORK.md               este documento
```
