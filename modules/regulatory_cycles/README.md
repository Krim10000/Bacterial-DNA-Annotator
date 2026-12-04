# regulatory_cycles

> **Última modificación:** 2026-11-29
> **Tipo:** módulo GUI · **Orden:** 49 · **Categoría:** regulación
> **Alcance:** `catalog_species` · **Modos:** `species`
> **Fuente de verdad del comportamiento:** [`module.py`](module.py) y
> [`graph.py`](graph.py).

## Qué hace

Detecta **ciclos regulatorios genéricos** a partir de artefactos ya producidos
por el proyecto. No hay `CASES`, no hay genomas cableados y **no se usa
RegulonDB GT como entrada**. Un ciclo topológico se publica como
`topological_candidate`, nunca como lazo demostrado.

La fuente preferida es el **grafo canónico** que publica `regulatory_network`:

```text
out/regulatory_network/<genoma>/edges.tsv
out/regulatory_network/<genoma>/nodes.tsv
```

Si ambas tablas existen, este módulo **solo enumera** ciclos simples,
feed-forward e incompletos sobre esas aristas. No reconstruye TF→operón,
operón→gen, gen→reacción, reacción→metabolito, efector→TF ni transporte, y
tampoco vuelve a leer regulon, sigma, genes, effector_consensus, Rhea ni las
tablas de transporte. `summary.json` lo declara con
`inputs.regulatory_network_source = reused`.

Si el conector **no existe**, se usa el respaldo interno exacto: el grafo se
construye desde regulon/operon_genes/genes/effector_consensus/Rhea y las tablas
metabólicas/transporte, con `inputs.regulatory_network_source = computed`. Si
existen `out/metabolic_edges/<genoma>/reaction_metabolite.tsv` y
`out/transport_edges/<genoma>/transport_edges.tsv`, el respaldo también las
reutiliza y no vuelve a leer Rhea crudo.

La revisión de los cinco ciclos incompletos de K-12 añadió tres fuentes que ya
estaban en el proyecto:

* **Rhea participants** para saber qué productos y sustratos tiene una
  reacción, con rol y dirección;
* **fuente global de metabolito**: cualquier gen del genoma con EC o accesión
  UniProt/Rhea, no solo los genes del operón diana;
* **transporte/importe** desde tablas `transport*` o aristas
  `effector_type=condition/import`, sin inventar transportadores.

```text
out/regulatory_network/<genoma>/edges.tsv           grafo canónico (PREFERIDO)
out/regulatory_network/<genoma>/nodes.tsv           nodos canónicos (PREFERIDO)
        │  solo si el conector no existe:
        ▼
data/regulation/<genoma>/regulon.json              TF → operón (signo)
data/regulation/<genoma>/operon_genes.tsv          operón → gen
data/regulation/<genoma>/genes.tsv                 gen → EC / accesión
data/regulation/<genoma>/sigma_promoters.tsv       apoyo de promotor
data/sigma/<genoma>/sigma_promoters.tsv            (ubicación alternativa)
out/effector_consensus/<genoma>/tf_effector_edges.tsv
                                                   metabolito/condición → TF
data/metabolism/tsv/rhea_participants.tsv          Rhea → sustratos/productos
data/metabolism/tsv/rhea2ec.tsv                    Rhea ↔ EC
data/metabolism/tsv/rhea2uniprot_sprot.tsv         Rhea ↔ accesión UniProt
data/metabolism/tsv/chebiId_name.tsv               ChEBI → nombre
data/metabolism/curated_pathways/<genoma>/...      EC → metabolito (opcional)
data/metabolism/targets*/targets.tsv               EC → metabolito (opcional)
data/metabolism/transport*.tsv                     transporte/importe (opcional)
data/metabolism/transport_t1/ref/chebi_transport_rhea.tsv
                                                   ChEBI → Rhea de transporte
out/metabolic_edges/<genoma>/reaction_metabolite.tsv
                                                   reacción→metabolito ya calculada
out/transport_edges/<genoma>/transport_edges.tsv   transporte/importe ya calculado
        │
        ▼
grafo tipado → ciclos simples → feed-forward → incompletos/sensado
        │
        ▼
out/regulatory_cycles/<genoma>/{cycles.tsv,cycle_edges.tsv,
                               cycle_missing.tsv,summary.json}
```

## Modelo

Nodos: `tf`, `operon`, `gene`, `reaction` (enzima/reacción), `metabolite`,
`condition`, `environment`.

| Arista | Tipo | Signo | Uso |
|---|---|---|---|
| TF → operón | `tf_operon` | `+`/`-`/`unknown` | regulón documentado o motivo |
| operón → gen | `operon_gene` | `+` | pertenencia |
| gen → reacción | `gene_reaction` | `+` | EC anotada o Rhea derivada de accesión |
| reacción → metabolito | `reaction_metabolite` | `+` | `role=product/status=edge` reutilizado, Rhea, rutas y targets |
| metabolito → TF | `metabolite_tf` | `+`/`-`/`unknown` | efector curado/consenso |
| condición → TF | `condition_tf` | `+`/`-`/`unknown` | condición declarada |
| ambiente → metabolito | `transport_metabolite` | `+` | `transport_reviewed`+`import` reutilizado, o transporte interno con evidencia |
| gen → TF | `gene_tf` | `+` | **codificación**, no regulación |

`gene → tf` solo se crea cuando el gen codifica un TF ya presente. Es la
arista que permite representar la autoregulación; se marca como
`mechanism=encoding` y nunca se presenta como modulación regulatoria.

Sigma se lee como **apoyo de promotor** del operón. No se inventa un nodo
`sigma` ni una arista sigma→operón en este contrato, porque el modelo pedido no
incluye sigma y un promotor no demuestra regulación. En modo de reuso, los
nodos `sigma` y las aristas `sigma_operon` del conector se **omiten** y se
cuentan en `inputs.regulatory_network.n_nodes_skipped` y
`inputs.regulatory_network.n_sigma_edges_skipped`.

### Reuso del grafo canónico (`regulatory_network`)

Esta es la ruta preferida. Reglas:

1. Si existen
   `out/regulatory_network/<genoma>/edges.tsv` **y**
   `nodes.tsv`, se cargan solo esas tablas.
   `inputs.regulatory_network_source = reused`.
2. **No se reconstruye ninguna arista** y no se leen `regulon.json`, sigma,
   `genes.tsv`, `effector_consensus`, Rhea ni tablas de transporte. Por eso
   `inputs.metabolic_edges_source` y `inputs.transport_edges_source` pasan a
   `reused_via_regulatory_network`, y `inputs.rhea.source` también. El módulo
   no relee lo que el conector ya consumió.
3. El único trabajo local es canónizar identidades de nodo y enumerar
   ciclos/feed-forward/incompletos:
   - los TF se fusionan por `normalize_name`; así `tf:TrpR` y `tf:trpR` (o
     `tf:CRP`/`tf:crp`) son el mismo nodo y el lazo puede cerrar;
   - metabolitos y condiciones se fusionan por clave normalizada; una etiqueta
     compuesta como `cAMP;cyclic-AMP` se unifica con `3',5'-cyclic AMP` cuando
     todas sus partes normalizan igual;
   - operón, gen y reacción conservan el `node_id` del conector;
   - `environment_metabolite` se publica como `transport_metabolite`, el tipo
     del contrato de ciclos;
   - `sigma`/`sigma_operon` se omiten porque no forman parte del modelo.
4. No se inventan aristas ausentes del conector. En particular, el conector no
   publica `gene→tf`: en modo de reuso **no se enumeran autoregulación ni
   feed-forward**. Es una limitación declarada, no un fallo silencioso.
5. El conector publica solo productos en `reaction→metabolite`; no publica
   sustratos. Los faltantes dicen `sustratos=sin datos Rhea` y no se reconstruye
   el consumo desde Rhea.
6. Si solo existe una de las dos tablas, se avisa y se usa el grafo interno como
   respaldo (`computed`).

`summary.json` declara el reuso en:

- `inputs.regulatory_network.source`: `reused` o `computed`.
- `inputs.regulatory_network.{n_rows_nodes,n_rows_edges,n_nodes,n_edges,
  n_edges_applied,n_edges_merged,n_edges_skipped,n_nodes_skipped,
  n_sigma_edges_skipped}`.
- `inputs.regulatory_network.by_edge_type`: tipos efectivamente añadidos.
- `inputs.regulatory_network_source`: atajo de `source`.

### Respaldo: `metabolic_edges`, `transport_edges` y cálculo interno

Este camino se usa **solo si no existe el conector canónico**. Orden de
preferencia, sin recalcular lo ya hecho:

1. **Metabolismo**: si existe
   `out/metabolic_edges/<genoma>/reaction_metabolite.tsv`, se construyen
   `gene → reaction → metabolite` desde esa tabla. Solo las filas
   `role=product` + `status=edge` generan `reaction → metabolite`.
   `role=consume` alimenta el diagnóstico de sustratos (no producción) y
   `status=transport_reaction` se registra como transporte, nunca como
   biosíntesis.
2. **Transporte**: si existe
   `out/transport_edges/<genoma>/transport_edges.tsv`, se usa esa tabla y
   **solo** una fila `status=transport_reviewed` + `direction=import` crea
   `environment → metabolite`. Los demás estados se conservan como
   diagnóstico y no inventan un importe ni un nodo `environment`.
3. Si la tabla correspondiente **falta**, se ejecuta el cálculo interno con
   Rhea crudo (metabolismo) y las tablas `transport*` del proyecto
   (transporte). Ese es el camino de respaldo, no el preferido.

`summary.json` lo declara en
`inputs.metabolic_edges_source` (`reused`|`computed`|
`reused_via_regulatory_network`) y
`inputs.transport_edges_source` (`reused`|`computed`|
`reused_via_regulatory_network`|`not_checked`).
`reused` significa que se leyó la salida ya calculada; `computed` que se usó
la lógica interna; `reused_via_regulatory_network` que la tabla la consumió el
conector y este módulo no la releyó; `not_checked` que `include_transport=false`.

En K-12 con el conector presente se conservan los cuatro `cycle_id`:
TrpR `topological_candidate` (`rc:TrpR:16eb12176a`), FNR
`redox_sensing`/`incomplete` (`inc:FNR:3733133231`), AraC
`incomplete` (`inc:AraC:1e8185e089`) y CRP `incomplete`
(`inc:CRP:555634ba85`). El grafo canónico tiene 9400 nodos y 9483 aristas;
el respaldo interno reproduce 9691/10554 y los mismos `cycle_id`. AraC cambia
de `sensing_transport` a `incomplete` en modo canónico porque el conector no
publicó un importe revisado de arabinosa; su `status` sigue siendo `incomplete`.
La tabla de transporte de K-12 solo trae estados no import, así que no agrega
`environment → metabolite` en ninguno de los dos modos.

### Rhea participants (respaldo)

`rhea_participants.tsv` trae variantes UN/LR/RL/BI por reacción maestra. Se
consulta **solo si falta** `reaction_metabolite.tsv`. El módulo elige una sola
dirección por maestro (UN > LR > RL > BI) y usa:

* **productos** para crear `reaction → metabolite`;
* **sustratos** para demostrar que una reacción **consume** el efector y no lo
  produce. Los sustratos no se publican como producción.
* `TRANSPORT=true` para reacciones de transporte: no se crea
  `reaction → metabolite` de biosíntesis; se registra el transporte local y,
  si el metabolito es un efector, se crea `environment → metabolite`.

La accesión UniProt de `genes.tsv` se cruza con `rhea2uniprot_sprot.tsv` y
`rhea2ec.tsv`. Así `trpA`/`trpB`, anotadas como 4.1.2.8/4.2.1.122, llegan a
**4.2.1.20** (triptófano sintasa) sin tocar `genes.tsv`.

### Fuente global

La fuente de metabolito no se limita al operón diana: se indexan todos los
genes del genoma con EC/Rhea. `graph.metabolite_producers` guarda, por
metabolito, qué gen y reacción lo produce y si es transporte o metabolismo.
Ese índice se usa para explicar los faltantes y para no confundir "este gen no
lo produce" con "nadie en el genoma lo produce".

### Transporte/importe (respaldo)

Si falta `out/transport_edges/<genoma>/transport_edges.tsv`, se leen, si
existen:

* `data/metabolism/transport_rhea.tsv` y `data/metabolism/transport*.tsv`;
* `data/metabolism/transport_t1/ref/chebi_transport_rhea.tsv`;
* `data/metabolism/transport_t1/ref/rhea2acc_transport.tsv`;
* `tf_effector_edges.tsv` con `effector_type=condition/import`.

Reglas conservadoras:

* una tabla con columna `genome` solo se aplica a ese genoma;
* una tabla sin `genome` (p. ej. `chebi_transport_rhea.tsv`) es global y se
  marca `transport_reaction_only`;
* `no_transport`/`not_found` se conserva como estado negativo;
* si no hay tabla, el estado es `not_checked` y **no** se agrega
  `environment → metabolite`.

## Tipos de ciclo

| `cycle_type` | Regla |
|---|---|
| `autoregulation` | un solo TF; regula un operón que codifica ese TF; sin paso metabólico |
| `feedback_metabolic` | ciclo cerrado con `reaction_metabolite`; el efector se produce en el lazo |
| `feedback_regulatory` | ciclo cerrado solo regulatorio (sin reacción/condición), p. ej. dos TF que se regulan |
| `sensing_transport` | el efector entra por transporte/importe; no se biosintetiza en el operón |
| `sensing_environment` | el TF sense una condición declarada (`condition_tf`) |
| `redox_sensing` | la condición/efector es redox (oxígeno, ROS, NADH, etc.) |
| `feed_forward` | motivo de dos brazos TF→operón1→TF2 y TF→operón2/TF2→operón2; **no** es un ciclo simple |
| `incomplete` | lazo abierto o cierre sin mecanismo identificable |

`feedback_negative`/`feedback_positive` ya **no** se usan como tipo: el signo
queda en `sign_product` y los contadores `n_feedback_negative`/
`n_feedback_positive` se derivan de `feedback_metabolic` y
`feedback_regulatory`.

Un ciclo con `sign_product=unknown` no se fuerza a positivo/negativo. Si falta
un enlace estructural, se emite el tipo de mecanismo que corresponda y
`status=incomplete` con el faltante explícito.

## Salidas y contrato

`cycles.tsv` usa exactamente estas columnas:

```text
genome, cycle_id, cycle_type, nodes, edges, sign_product, tf, operon,
enzyme, metabolite, condition, n_edges, n_missing, missing, claim_level,
status
```

- `nodes`: identificadores tipados (`tf:A → operon:O1 → gene:gA → ...`); en
  incompletos se marca el hueco con `⇢ ? ⇢`.
- `edges`: cadena `origen→destino(tipo,signo)` separada por ` | `.
- `sign_product`: `+`, `-` o `unknown`; las aristas estructurales son `+`.
- `missing`: faltantes separados por `;` (`signo:...`, `conflicto:...`,
  `gene->reaction:...`, `reaction->metabolite:...`,
  `global_source:...`, `transporte:...`, `environment->condition:...`,
  `operon->gene:...`, `otros_genes_operon:...`).
- `claim_level`: `documented`, `mixed`, `motif`, `ortholog_candidate`,
  `candidate` o `structural`.
- `status`: `topological_candidate` (ciclo cerrado, no demostrado) o
  `incomplete`.

`cycle_edges.tsv` detalla cada arista con posición, tipos de nodo, estado,
claim, fuente y evidencia. `cycle_missing.tsv` conserva un registro por
faltante. `summary.json` declara entradas, conteos, coherencia feed-forward,
truncamientos, benchmark, cobertura Rhea/transporte y límites. En particular:

- `inputs.regulatory_network_source`: `reused` o `computed`.
- `inputs.regulatory_network.{source,n_rows_nodes,n_rows_edges,n_nodes,n_edges,
  n_edges_applied,n_edges_merged,n_edges_skipped,n_nodes_skipped,
  n_sigma_edges_skipped}`.
- `inputs.regulatory_network.by_edge_type`: tipos añadidos desde el conector.
- `inputs.metabolic_edges_source`: `reused`, `computed` o
  `reused_via_regulatory_network`.
- `inputs.transport_edges_source`: `reused`, `computed`,
  `reused_via_regulatory_network` o `not_checked`.
- `inputs.rhea.source`: `reused_via_regulatory_network`,
  `reused_via_metabolic_edges` o `computed`.
- `inputs.metabolic_edges.{n_rows,n_used,n_products,n_consumes,n_reactions}`.
- `inputs.transport_edges.{n_rows,n_edges,n_reviewed_import}`.

## K-12 antes/después

Antes (salida histórica `out/regulatory_cycles/ecoli_k12/summary.json`) y los
dos modos actuales:

| Métrica | Antes | Respaldo interno | Red canónica (ahora) |
|---|---:|---:|---:|
| `n_rows` | 5 | 4 | 4 |
| `n_incomplete` | **5** | **1** | **2** |
| `n_feedback_metabolic` | 0 | 1 | 1 |
| `n_sensing_transport` | 0 | 1 | 0 |
| `n_sensing_environment` | 0 | 0 | 0 |
| `n_redox_sensing` | 0 | 1 | 1 |
| `n_feedback_negative` / `positive` | 0 / 0 | 0 / 0 | 0 / 0 |
| `n_missing` | 5 | 9 | 10 |
| nodos / aristas del grafo | 8099 / 6126 | 9691 / 10554 | 9400 / 9483 |
| nodos `reaction` | 980 | 1605 | 1317 |
| aristas `gene_reaction` | 1455 | 2593 | 1931 |
| aristas `reaction_metabolite` | 44 | 3340 | 3019 |
| aristas `transport_metabolite` | 0 | 0 | 0 |
| metabolitos con productor global | no calculado | 918 | 849 |

Los cuatro `cycle_id` se conservan en ambos modos: `rc:TrpR:16eb12176a`,
`inc:AraC:1e8185e089`, `inc:FNR:3733133231` e `inc:CRP:555634ba85`. En la red
canónica los cuatro TF son TrpR/FNR/AraC/CRP; AraC cambia de
`sensing_transport` a `incomplete` porque el conector no publicó un importe
revisado de arabinosa, pero su `status` sigue siendo `incomplete`.

Los casos originales:

1. **AraC → 2.7.1.16**: la ribulokinasa **no produce arabinosa**. Rhea
   17601/22072 dan productos `H(+)`, `ADP`, `L-ribulose 5-phosphate` y
   sustratos `D-ribulose`, `ATP`. En el respaldo interno, la arabinosa entra por
   transporte (`araFGH` 7.5.2.12, `araE` RHEA:28951; tabla ChEBI→Rhea) y el
   ciclo pasa a `sensing_transport`. En la red canónica no hay arista
   `environment_metabolite` revisada, así que queda `incomplete` con
   `reaction->metabolite` y `global_source` de productores alternativos
   (`dkgB`, `yeaE`, `gpr`, `dkgA`); `status=incomplete` en ambos modos.
2. **CRP → 2.4.2.8** (las dos filas `cAMP`/`cyclic-AMP` se fusionan por
   normalización): la HPRT produce `hypoxanthine` y
   `5-phospho-alpha-D-ribose 1-diphosphate` (Rhea 17973/25424), no cAMP. El
   productor global es `cyaA` (4.6.1.1, Rhea 15389), **fuera del operón
   `hpt`**. El ciclo queda `incomplete` con `global_source:cyaA (4.6.1.1)`.
3. **TrpR → 4.1.3.27** (las dos filas de triptófano se fusionan): la
   antranilato sintasa produce `anthranilate`, `pyruvate`, `L-glutamate`,
   `H(+)`, no triptófano. `trpA`/`trpB` llegan por accesión UniProt a Rhea
   10532 → **4.2.1.20**, cuyos productos incluyen `L-tryptophan`. El ciclo
   cierra como `feedback_metabolic` por 4.2.1.20 y queda
   `status=topological_candidate`; el consenso de efectores sigue en conflicto
   de signo (`L-tryptophan -` vs `Tryptophan +`), así que `cycle_missing`
   declara `conflicto:metabolite_tf:...` y el signo no se fuerza. El conector
   fusiona ambas filas en una arista `conflict=yes`.
4. **FNR/oxígeno** (no era uno de los 5): se publica como `redox_sensing`
   con `environment->condition` faltante. La condición se declara sensed; no
   se inventa un transportador.

Los conteos se obtuvieron con `build(...)` sobre `data/` y `out/` sin
sobrescribir `out/regulatory_cycles/` (no se modificaron resultados
existentes en este cambio). El respaldo interno se calculó con las mismas
rutas pero sin las tablas de `regulatory_network`.

## Opciones

| Opción | Default | Qué hace |
|---|---|---|
| `max_cycles` | `500` | cota de ciclos simples enumerados |
| `max_depth` | `8` | máximo de aristas por ciclo simple |
| `include_feed_forward` | `true` | añade motivos de dos brazos |
| `max_feed_forward` | `100` | cota de motivos feed-forward |
| `include_incomplete` | `true` | emite lazos abiertos por enlace faltante |
| `max_incomplete` | `200` | cota de incompletos/sensado |
| `max_metabolites_per_reaction` | `25` | cota de productos Rhea/EC por reacción |
| `use_rhea_participants` | `true` | solo afecta al respaldo: permite reusar `metabolic_edges` o derivar Rhea; con `regulatory_network` presente no se usa |
| `include_transport` | `true` | añade `environment → metabolito` solo con evidencia; en modo red filtra las aristas `environment_metabolite` del conector |
| `max_transport_edges` | `2000` | cota de aristas de transporte |
| `include_condition_sensing` | `true` | emite rutas abiertas `condition → TF → operón` |
| `benchmark_gt` | `false` | compara TF→operón con RegulonDB GT **solo como benchmark** |

## Cómo se ejecuta

Si ya existe `out/regulatory_network/<genoma>/{edges,nodes}.tsv`, este módulo
lo usa automáticamente; no hay opción que lo desactive. Para generarlo, ejecuta
antes el módulo `regulatory_network` para el mismo genoma (GUI o `run_fn`). Si
no existe, el módulo usa el respaldo interno.

Desde Python:

```python
from pathlib import Path
from modules import get
from modules.base import RunContext

mod = get("regulatory_cycles")
ctx = RunContext(Path("data"), Path("out"), mod.defaults())
res = mod.run(ctx, "ecoli_k12")
print(res.ok, res.error, res.metrics)
```

Autoprueba sintética, sin red ni datos del proyecto:

```bash
python -m modules --describe regulatory_cycles
python -m modules --selftest regulatory_cycles
python -m pytest tests/test_regulatory_cycles.py -q
```

## Benchmarks

- **`no_gold`**: sin efector (`effector_consensus` ni aristas del conector) no
  hay cierre metabolito→TF; solo se evalúan topología, autoregulación y
  faltantes. No se reporta F1.
- **`partial`**: con efector (consenso o red canónica) hay evidencia externa,
  pero no existe un gold universal de ciclos regulatorios. Tampoco se reporta
  F1; se reportan conteos, claims y faltantes.

`benchmark_gt` es opcional y está apagado por defecto. Cuando se activa,
compara las aristas TF→operón del grafo con `gt_tus.tsv` de K-12 y escribe el
resultado en `summary.json`; **no** agrega aristas GT ni cambia los ciclos.

## Herramientas y bases de datos

| Recurso | Uso en este módulo | Crédito |
|---|---|---|
| `out/regulatory_network/<genoma>/{edges,nodes}.tsv` | grafo canónico ya calculado (preferido) | módulo `regulatory_network` |
| `regulon.json` | aristas TF→operón y signo (solo respaldo) | módulo `regulon` / RegulonDB |
| `sigma_promoters.tsv` | apoyo de promotor por operón (solo respaldo) | módulo `sigma` / PWM |
| `genes.tsv`, `operon_genes.tsv` | pertenencia, EC y accesión (solo respaldo) | anotación del proyecto |
| `effector_consensus` | metabolito/condición→TF (solo respaldo) | PRODORIC, RegulonDB, ortología, contexto |
| `rhea_participants.tsv`, `rhea2ec.tsv`, `rhea2uniprot_sprot.tsv` | productos/sustratos y EC/Rhea por gen (solo respaldo) | Rhea / UniProt |
| `chebiId_name.tsv` | nombre de participantes (solo respaldo) | ChEBI |
| `curated_pathways`, `targets.tsv` | EC→metabolito de respaldo | rutas curadas y targets del proyecto |
| `transport*.tsv`, `chebi_transport_rhea.tsv` | transporte/importe (solo respaldo) | capa de transporte del proyecto |
| `metabolic_edges` | reacción→metabolito ya calculado (solo respaldo) | módulo `metabolic_edges` |
| `transport_edges` | transporte/importe ya calculado (solo respaldo) | módulo `transport_edges` |
| RegulonDB GT | benchmark opcional, nunca entrada | RegulonDB |

Rhea, ChEBI y UniProt ya estaban en los datos del proyecto; este módulo no
descarga fuentes nuevas. Ver [`CREDITOS.md`](../../CREDITOS.md) para las fichas
y licencias. La fila de crédito de este módulo debe incorporarse a
`CREDITOS.md` en la integración; este cambio no se hizo aquí para no modificar
créditos existentes.

## Límites

- Un ciclo topológico **no** es un lazo demostrado; `topological_candidate`
  solo dice que el grafo cierra.
- En modo `regulatory_network` **no** se enumeran autoregulación ni
  feed-forward: el conector no publica `gene → tf` y no se inventan aristas
  ausentes. Tampoco se publican sustratos, así que el consumo no se demuestra
  desde el conector; los faltantes lo declaran.
- La fusión de nodos TF por nombre normalizado (`TrpR`/`trpR`) y de metabolitos
  por clave (`cAMP`/`cyclic-AMP`) es una regla de identidad del proyecto, no
  una validación experimental.
- `sigma`/`sigma_operon` quedan fuera del modelo de ciclos; se omiten y se
  cuentan, no se convierten en nodos ni aristas.
- Si solo existe una de las dos tablas del conector, se avisa y se cae al
  respaldo interno; no se mezclan a medias.
- Las aristas `motif` son heurísticas; las `documented` son evidencia externa,
  no validación experimental en este organismo.
- Sin `effector_consensus` ni red canónica no hay cierre metabolito→TF y no se
  inventa un efector.
- `reaction → metabolite` usa productos Rhea/rutas/targets. Un sustrato prueba
  consumo, no producción.
- La normalización descarta prefijos `L-`/`D-`/`alpha-`/`beta-` para que
  `Tryptophan` y `L-tryptophan` cierren el mismo lazo; la estereoquímica queda
  en etiqueta/evidencia y no crea nodos distintos.
- Las tablas de transporte globales (`chebi_transport_rhea.tsv`) no son
  específicas del organismo; se marcan `transport_reaction_only` y no
  reemplazan una validación de importe en K-12.
- Un productor global fuera del operón diana **no** cierra el lazo: se reporta
  `incomplete` con `global_source`.
- `feedback_regulatory` describe un ciclo solo regulatorio; no implica
  metabolito.
- `feed_forward` es un motivo, no un ciclo simple.
- La asignación de sigma no prueba transcripción ni regulación.
- Reutilizar una tabla no valida su contenido: se confía en el contrato
  `role`/`status`/`direction` del artefacto ya calculado.
- El reuso de transporte es estricto: `transport_reaction_only` o
  `transport_reviewed` sin `direction=import` no crean
  `environment → metabolite`; quedan como diagnóstico.
- La coincidencia por nombre de gen/TF es una regla del proyecto, no una
  validación de identidad.
- El benchmark es `no_gold`/`partial`; no hay F1 de ciclos.

<!-- auto:contract:start -->

## Contrato del módulo (generado)

> Generado por `tools/modules/docgen.py` a partir de `module.py`, `modules/artifacts.py`, `provenance/sources.tsv` y `benchmarks/registry.tsv`.
> No editar a mano: edita el contrato y ejecuta `python3 tools/modules/docgen.py --write`.

| Campo | Valor |
|---|---|
| `id` | `regulatory_cycles` |
| `name` | Ciclos regulatorios |
| `version` | `0.4.0` |
| `scope` | `catalog_species` — especie activa + catálogo del proyecto. |
| `modes` | `species` (Especie) |
| `input_kind` | `genome` — id del genoma activo (lo elige la GUI). |
| `deliverable` | `regulatory_cycles` |
| `experimental` | no |
| `gpu` | no |

### Entradas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `regulatory_network` | `out/regulatory_network/<genoma>/edges.tsv` | salida lógica bajo `out_root` (sin `ArtifactSpec`). |
| `regulon` | `data/regulation/{genome}/regulon.json` | Regulón TF–operón con aristas y evidencia; lo produce ``regulon``. |
| `operons` | `data/regulation/{genome}/operons.tsv` | Operones por reglas deterministas. |
| `genes` | `data/regulation/{genome}/genes.tsv` | Genes normalizados con coordenadas, hebra y producto. |
| `sigma` | `?` | **falta registrar o declarar la deuda**. |
| `effector_consensus` | `out/effector_consensus/<genoma>/tf_effector_edges.tsv` | salida lógica bajo `out_root` (sin `ArtifactSpec`). |
| `curated_pathways` | `data/metabolism/curated_pathways/{genome}/curated_pathway_steps.tsv` | Pasos de rutas curadas P1/P2/P3 evaluados por genoma. |
| `rhea` | `?` | **falta registrar o declarar la deuda**. |
| `transport` | `out/<módulo>/<genoma>/ (id lógico)` | entrada lógica sin `ArtifactSpec` (deuda declarada). |
| `metabolic_edges` | `out/metabolic_edges/<genoma>/reaction_metabolite.tsv` | salida lógica bajo `out_root` (sin `ArtifactSpec`). |
| `transport_edges` | `out/transport_edges/<genoma>/transport_edges.tsv` | salida lógica bajo `out_root` (sin `ArtifactSpec`). |

### Salidas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `regulatory_cycles` | `out/regulatory_cycles/<genoma>/cycles.tsv` | salida lógica bajo `out_root` (sin `ArtifactSpec`). |
| `cycle_edges` | `out/<módulo>/<genoma>/ (id lógico)` | artefacto lógico sin `ArtifactSpec`; deuda declarada en `modules/artifacts.py`. |

- **Principal** (`deliverable`): `regulatory_cycles`.
- **Carpeta de ejecución**: `out/regulatory_cycles/<genoma>/` (o `out/regulatory_cycles/` si la salida no es por genoma).
- **Manifiesto**: cada ejecución deja `run_manifest.json` con el contrato, las opciones, las entradas, las salidas, las métricas y los créditos (ver `modules/store.py`).
- **Deuda de registro**: `cycle_edges` son ids lógicos fuera de `data_root`; ver `docs/MODULE_CONTRACT.md`.

### Créditos

Sin fuentes externas verificables para este módulo. No se inventan créditos: la deuda está documentada en `docs/CREDITS_MODULES.md`.

### Benchmark

| Estado | Dataset | Métrica | Valor | Fuente |
|---|---|---|---|---|
| no_gold | regulón/operón/efectores | ciclos genéricos | no CASES; sin gold de ciclos | `docs/REGULATORY_CYCLES.md` |

### GUI

- Autodescubierto en la página **Módulos** (`modules/registry.py`); no hay registro central que editar.
- **12 opciones**: `max_cycles`, `max_depth`, `include_feed_forward`, `max_feed_forward`, `include_incomplete`, `max_incomplete`, `max_metabolites_per_reaction`, `use_rhea_participants`, `include_transport`, `max_transport_edges`, `include_condition_sensing`, `benchmark_gt`.
- Botón de ejecución: «Detectar ciclos regulatorios»; `input_kind=genome`.

### Enlaces

- [`module.py`](module.py) — contrato y ejecución.
- [`docs/MODULE_CONTRACT.md`](../../docs/MODULE_CONTRACT.md) — plantilla y ciclo de vida de un módulo.
- [`docs/MODULE_REGISTRY.md`](../../docs/MODULE_REGISTRY.md) — registro generado (contrato + DAG).
- [`docs/CREDITS_MODULES.md`](../../docs/CREDITS_MODULES.md) — créditos por módulo y cobertura.
- [`provenance/sources.tsv`](../../provenance/sources.tsv) — registro de fuentes.

<!-- auto:contract:end -->
