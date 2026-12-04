# Ciclos regulatorios genéricos

> **Última modificación:** 2026-11-29
> **Módulo:** [`regulatory_cycles`](../modules/regulatory_cycles/README.md)
> **Código:** [`module.py`](../modules/regulatory_cycles/module.py) y
> [`graph.py`](../modules/regulatory_cycles/graph.py)
> **Pruebas:** [`tests/test_regulatory_cycles.py`](../tests/test_regulatory_cycles.py)

## Motivación

La capa existente de lazos de control (`control_loops`) trabaja con casos
curados de K-12 y declara explícitamente que una arista documentada no
demuestra el lazo. Este módulo cubre el caso complementario:

- **sin `CASES`**: no hay una lista de operones/TF cableada;
- **sin RegulonDB GT como entrada**: GT solo puede usarse como benchmark
  opcional;
- **genérico**: funciona con cualquier genoma que tenga los artefactos del
  proyecto;
- **conservador**: un ciclo topológico se publica como
  `topological_candidate`, no como lazo demostrado;
- **con faltantes**: cada signo o enlace ausente queda en `missing` y en
  `cycle_missing.tsv`.

El módulo no duplica la lógica de `regulon`, `sigma`, `effector_consensus` ni
`curated_pathways`: consume sus salidas.

## Entradas

| Entrada | Ruta | Obligatoria | Uso |
|---|---|---|---|
| Regulón | `data/regulation/<genoma>/regulon.json` | sí | TF→operón con signo y fuente |
| Operón→gen | `data/regulation/<genoma>/operon_genes.tsv` | sí* | pertenencia |
| Genes | `data/regulation/<genoma>/genes.tsv` | recomendada | nombre, EC, locus_tag |
| Sigma | `data/regulation/<genoma>/sigma_promoters.tsv` o `data/sigma/<genoma>/sigma_promoters.tsv` | no | apoyo de promotor |
| Consenso de efectores | `out/effector_consensus/<genoma>/tf_effector_edges.tsv` | no | metabolito/condición→TF |
| Rutas curadas | `data/metabolism/curated_pathways/<genoma>/curated_pathways.tsv` | no | EC→metabolito |
| Target table | `data/metabolism/targets/targets.tsv` y `targets_p3/targets.tsv` | no | EC→metabolito |
| Red metabólica | `data/metabolism/<genoma>_network.json` | no | se detecta; **no se usa** para reaction→metabolite porque sus JSON solo tienen protein/reaction |

\* Si falta `operon_genes.tsv`, se usa `operons.tsv` como respaldo y se declara
en `summary.json`.

No se lee `CASES`. No se lee `regulondb/gt/gt_tus.tsv` salvo que
`benchmark_gt=true`; en ese caso solo se usa para comparar y el resultado queda
en `summary.json`, sin agregar aristas al grafo.

## Grafo

### Nodos

| Tipo | Identificador | Etiqueta |
|---|---|---|
| `tf` | `tf:<nombre>` | nombre del TF |
| `operon` | `operon:<operon_id>` | `label` del operón |
| `gene` | `gene:<gene_id>` | `gene_name` |
| `reaction` | `reaction:<EC>` | EC de la enzima/reacción |
| `metabolite` | `metabolite:<nombre>` | nombre del metabolito |
| `condition` | `condition:<nombre>` | condición declarada |

Los TF y metabolitos se indexan por clave normalizada (minúsculas,
separadores estables) para que `cyclic-AMP` y `cyclic_AMP` no creen nodos
distintos. La etiqueta visible conserva la primera grafía encontrada.

### Aristas

| Tipo | Origen → destino | Signo | Evidencia |
|---|---|---|---|
| `tf_operon` | TF → operón | regulón | `regulon.json` (documented/motif) |
| `operon_gene` | operón → gen | `+` | `operon_genes.tsv`/`operons.tsv` |
| `gene_reaction` | gen → reacción | `+` | EC de `genes.tsv` |
| `reaction_metabolite` | reacción → metabolito | `+` | rutas/targets |
| `metabolite_tf` | metabolito → TF | efector | `tf_effector_edges.tsv` |
| `condition_tf` | condición → TF | efector/condición | `tf_effector_edges.tsv` |
| `gene_tf` | gen → TF | `+` | gen que codifica el TF |

`gene_tf` es una arista de **codificación**, no de regulación. Se agrega solo
cuando el `gene_name` coincide con un TF ya presente y permite cerrar
autoregulación. En `cycle_edges.tsv` queda con `mechanism=encoding`.

Las aristas duplicadas del mismo par/tipo se fusionan. Si dos fuentes declaran
signos opuestos, el resultado es `sign=unknown`, `status=conflict` y
`claim_level=unknown`; no se elige un lado. Las fuentes se conservan en
`evidence` y `source_ref`.

### Sigma

`sigma_promoters.tsv` se usa para:

- crear el nodo operón si el regulón no lo traía;
- guardar `sigma` en los detalles del operón;
- contar filas y asignaciones en `summary.json`.

No se crea una arista sigma→operón ni un nodo sigma: el modelo pedido no los
incluye y un promotor no demuestra regulación. Esto evita inflar ciclos con
nodos que no pueden formar parte de un lazo regulatorio.

## Detección

### Ciclos simples

Se enumeran ciclos dirigidos simples que empiezan y terminan en un nodo `tf`.
La búsqueda:

1. poda nodos que no pueden alcanzar ningún TF (reachability inversa);
2. limita la profundidad (`max_depth`) y el total (`max_cycles`);
3. canonicaliza por rotación de aristas para no duplicar el mismo ciclo
   encontrado desde otro TF;
4. conserva el camino y las aristas para serializar.

Un ciclo mínimo tiene 3 aristas (autoregulación `tf→operon→gene→tf`). Un lazo
metabólico típico tiene 5:

```text
tf → operon → gene → reaction → metabolite → tf
```

### Producto de signos

```text
producto = (-1)^(número de aristas con signo -)
```

Las aristas estructurales (`operon_gene`, `gene_reaction`,
`reaction_metabolite`, `gene_tf`) son `+`. Si cualquier arista regulatoria es
`unknown`, `bend` o `dual`, el producto es `unknown` y se registra
`signo:<tipo>:<origen>-><destino>`. Si hay conflicto, se registra
`conflicto:...` y no se calcula un signo.

### Clasificación

```text
autoregulation     un solo TF, operón que codifica ese TF, sin paso metabólico
feedback_negative  ciclo cerrado, sign_product = -
feedback_positive  ciclo cerrado, sign_product = +
feed_forward       motivo de dos brazos (no ciclo simple)
incomplete         ciclo cerrado sin signo o lazo abierto con enlace faltante
```

La autoregulación exige que el ciclo **no** tenga paso metabólico. Un ciclo
`tf→operon→gene(tf)→reaction→metabolite→tf` es feedback, no autoregulación,
porque el metabolito también participa.

### Feed-forward

Se detecta el motivo:

```text
tfA → operon1 → gene(tfB) → tfB → operon2
tfA ─────────────────────────────→ operon2
```

Condiciones: `tfA != tfB`, `operon1 != operon2`, ambos TF regulan `operon2`.
`cycle_edges.tsv` lista las 5 aristas. `summary.json` registra la coherencia:

- `coherent`: el signo del brazo directo coincide con el producto del brazo
  indirecto;
- `incoherent`: difieren;
- `unknown`: falta algún signo.

`feed_forward` **no** es un ciclo simple; se publica en `cycles.tsv` porque el
contrato de `cycle_type` lo incluye, y se documenta como motivo.

### Incompletos

Se emite **un representante por TF/efector** cuando:

1. existe `metabolite→tf` (efector conocido) y `tf→operon`;
2. **ningún** operón regulado por ese TF produce el efector por una ruta
   `gen→reacción→metabolito` (si algún operón lo produce, el lazo ya existe y
   se evalúa como ciclo cerrado);
3. el operón representante no tiene genes (`operon->gene`), ningún gen tiene
   EC/reacción (`gene->reaction`) o tiene reacción pero no produce el efector
   (`reaction->metabolite`).

Se elige el operón con el enlace más informativo: reacción conocida > gen >
operón sin genes. No se emiten filas por cada operón no productor, para no
confundir "no es este operón" con "el lazo no cierra". No se inventa un efector
para cerrar un ciclo. Si no hay `effector_consensus`, no se emiten incompletos
metabólicos; solo se detectan ciclos transcripcionales/autoregulación.

## Salidas

```text
out/regulatory_cycles/<genoma>/
  cycles.tsv
  cycle_edges.tsv
  cycle_missing.tsv
  summary.json
```

### `cycles.tsv`

Contrato exacto:

```text
genome, cycle_id, cycle_type, nodes, edges, sign_product, tf, operon,
enzyme, metabolite, condition, n_edges, n_missing, missing, claim_level,
status
```

Ejemplo sintético (positivo):

```text
g  rc:A:...  feedback_positive
tf:A → operon:O1 → gene:gA → reaction:1.1.1.1 → metabolite:M1 → tf:A
tf:A→operon:O1(tf_operon,-) | operon:O1→gene:gA(operon_gene,+) | ...
+  A  O1  1.1.1.1  M1   5  0   documented  topological_candidate
```

`nodes` usa identificadores tipados para evitar ambigüedad cuando un gen se
llama igual que su TF. En incompletos, el hueco se marca con `⇢ ? ⇢`.

### `cycle_edges.tsv`

Una fila por arista y ciclo:

```text
genome, cycle_id, cycle_type, position, source, target, source_type,
target_type, edge_type, sign, status, claim_level, confidence, condition,
source_ref, evidence, citation, mechanism
```

### `cycle_missing.tsv`

Una fila por faltante:

```text
genome, cycle_id, cycle_type, tf, operon, missing, missing_type, detail,
claim_level, status
```

### `summary.json`

Incluye, entre otros:

- `inputs`: disponibilidad, rutas, conteos y filas usadas;
- `graph`: nodos/aristas por tipo;
- `n_rows`, `n_simple_cycles`, `n_autoregulation`,
  `n_feedback_negative`, `n_feedback_positive`, `n_feed_forward`,
  `n_incomplete`;
- `n_cycle_edges`, `n_missing`, `n_missing_cycles`;
- `by_type`, `by_status`, `by_claim_level`;
- `search`: truncamientos, pasos, coherencia;
- `benchmark`: `no_gold` o `partial`, siempre `gold=false`;
- `benchmark_gt`: solo si se activó, con `used_as_input=false`;
- `warnings` y `limitations`.

## Claim y estado

`claim_level` describe la evidencia de las aristas regulatorias del ciclo:

| Claim | Significado |
|---|---|
| `documented` | todas las aristas regulatorias son documented/curated_reference |
| `mixed` | mezcla de evidencia fuerte y débil |
| `motif` | todas las aristas regulatorias son motif |
| `ortholog_candidate` | solo ortología de efector |
| `candidate` | evidencia débil de contexto/candidato |
| `structural` | solo topología (operón/gen/reacción), sin evidencia regulatoria |
| `unknown` | evidencia insuficiente o conflictiva |

`status`:

| Status | Significado |
|---|---|
| `topological_candidate` | ciclo cerrado, todas las aristas y signos presentes; **no demostrado** |
| `incomplete` | falta un signo, hay conflicto o falta un enlace |

Un `claim_level=documented` con `status=topological_candidate` significa
"aristas documentadas, lazo no demostrado". No significa validación
experimental del ciclo en este organismo.

## Benchmark

- **`no_gold`**: sin `effector_consensus` no hay cierre metabolito→TF; solo se
  evalúan topología, autoregulación y faltantes. No se reporta F1.
- **`partial`**: con `effector_consensus` hay evidencia externa, pero no hay
  gold universal de ciclos. Se reportan conteos, claims y faltantes; no F1.

`benchmark_gt=true` compara TF→operón con RegulonDB GT únicamente como
benchmark. GT no entra al grafo, no crea ciclos y no modifica `cycles.tsv`.

## Relación con `control_loops`

`control_loops` narra casos K-12 curados y tiene su propio esquema
([`CONTROL_LOOPS_SCHEMA.md`](CONTROL_LOOPS_SCHEMA.md)). Este módulo no lo
modifica ni lo reemplaza:

- `control_loops` responde "¿qué se sabe de lac/trp/SOS/Fur?";
- `regulatory_cycles` responde "¿qué ciclos cierra el grafo de este genoma?".

Ambos comparten la regla: una arista documentada no demuestra el lazo.

## Límites

- La coincidencia de nombres (gen↔TF, EC↔target) es una regla del proyecto,
  no una validación de identidad.
- Las aristas `motif` son heurísticas.
- El operón es una hipótesis de transcripción.
- La reacción→metabolito solo existe si una ruta/target la declara; la red
  metabólica JSON no se usa para esa arista.
- No se infiere dirección de un efector si la fuente no la declara.
- La búsqueda de ciclos está acotada; los truncamientos se declaran.
- No hay gold universal de ciclos regulatorios.
- No se modificaron `control_loops`, `regulon`, `sigma`, `effector_consensus`,
  `curated_pathways`, la webapp, los datos ni los créditos existentes.

## Herramientas y bases de datos

Se usan los artefactos del proyecto y sus fuentes ya declaradas: RegulonDB,
PWM de sigma, PRODORIC/RegulonDB para efectores, ortología/contexto,
curated pathways y target tables. No se agregó una fuente nueva. Ver
[`CREDITOS.md`](../CREDITOS.md).

## Reproducir

```bash
python -m modules --describe regulatory_cycles
python -m modules --selftest regulatory_cycles
python -m pytest tests/test_regulatory_cycles.py -q
```

La autoprueba y las pruebas construyen genomas sintéticos en un directorio
temporal; no usan red ni `data/` real.
