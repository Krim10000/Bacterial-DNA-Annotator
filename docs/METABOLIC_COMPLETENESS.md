# Completitud metabólica, paso a paso

> **Última modificación:** 2026-12-01
> **Qué es:** ficha técnica del módulo
> [`metabolic_completeness_audit`](../modules/metabolic_completeness_audit/module.py).
> **Qué no es:** un test de crecimiento, un FBA ni una prueba de que una ruta
> funcione.
> **Documentos relacionados:** [`AUTOPOIESIS_AUDIT.md`](AUTOPOIESIS_AUDIT.md),
> [`AUTOPOIESIS.md`](AUTOPOIESIS.md),
> [`PROJECT_STATE_AND_EXPECTATIONS.md`](PROJECT_STATE_AND_EXPECTATIONS.md),
> [`GLOBAL_STATE_AND_MODULE_AUDIT.md`](GLOBAL_STATE_AND_MODULE_AUDIT.md) §5.2.

## 1. Idea

La completitud de una ruta no se fuerza. El módulo hace **dos pasadas**:

```text
primera pasada:
  pasos de ruta -> enzima presente / tipo de hueco / evidencia

segunda pasada:
  hueco de enzima -> proteínas no descritas que PODRÍAN cumplir la función
                     (nunca "enzima encontrada")
```

La primera pasada responde **qué falta y de qué tipo es la falta**. La segunda
responde **qué proteínas del genoma merecen revisarse para ese hueco**, con
canales de evidencia declarados. No se inventa una enzima y no se cierra una
ruta.

La distinción central del módulo:

```text
ruta incompleta          != anotación incompleta
enzima no detectada      != enzima ausente
candidato con evidencia  != función demostrada
```

## 2. Primera pasada: pasos y clases de hueco

El universo de pasos sale de `data/kegg/pathway_reactions.tsv`
(`pathway_id`, `pathway_name`, `rhea`), cruzado con
`data/metabolism/tsv/rhea2ec.tsv` (Rhea→EC) y con la red del genoma
(`out/metabolic_edges/<genoma>/reaction_metabolite.tsv`). Cada fila publicada
es un paso de una ruta.

Clases de hueco (`gap_type`):

| `gap_type` | Cuándo | `status` |
|---|---|---|
| `enzyme_present` | la reacción del paso tiene gen/proteína en la red del genoma | `present` |
| `missing_annotation` | la Rhea no está mapeada, pero la EC del paso sí está anotada en el genoma; es un hueco de enlace/anotación, no de enzima | `incomplete` |
| `missing_transport` | el paso ausente es de transporte o su sustrato/producto tiene evidencia de transporte | `supplied` |
| `environment_supplied` | el producto del paso es importable desde el medio (`transport_inference`, transporte curado o `boundaries.json`) | `supplied` |
| `auxotrophy_candidate` | ruta sin ningún paso enzimático detectado y su producto final es suministrable desde el entorno | `supplied` |
| `missing_enzyme` | paso ausente, con datos comprobados y sin evidencia de anotación, transporte ni medio | `incomplete` |
| `unknown` | no se pudo comprobar (falta el mapa Rhea→EC, la tabla de reacciones, el transporte, etc.) | `unknown` |

Orden de decisión implementado en la primera pasada:

```text
1. ¿reacción con gen/proteína?                 -> enzyme_present
2. ¿EC del paso anotada en el genoma?          -> missing_annotation
3. ¿ruta sin ningún paso presente y producto
   final suministrable?                        -> auxotrophy_candidate
4. ¿paso de transporte (EC 7.* o
   TRANSPORT=true)?                            -> missing_transport
5. ¿producto importable/suministrado?          -> environment_supplied
6. ¿participantes con evidencia de transporte? -> missing_transport
7. ¿faltan datos para decidir?                 -> unknown
8. en otro caso                                -> missing_enzyme
```

La hipótesis de auxotrofía se comprueba antes que el transporte para no
etiquetar como `missing_transport` una ruta entera que probablemente se cubre
importando su producto final; aun así, el estado sigue siendo una hipótesis
(`supplied`), no un cierre.

Una ruta con un `missing_enzyme` sigue incompleta: el módulo **no** rellena el
paso con un candidato. La primera pasada no lee la segunda.

`evidence` guarda la traza: reacción, EC, gen/proteína, fuente, evidencia de
transporte/medio y, si existe, el cruce con GenomeIR (`ir=gene_reaction`). El
cruce con `out/genome_ir/<genoma>/ir_nodes.tsv` e `ir_edges.tsv` es **solo
lectura**; GenomeIR no se modifica.

## 3. Segunda pasada: proteínas no descritas como candidatas

Solo se buscan candidatos para pasos `missing_enzyme`. El punto de partida es
el conjunto de **proteínas no descritas** del genoma:

- sin EC anotada (ni en `genes.tsv` ni en `metabolic_edges`),
- que no aparecen ya como enzima en la red metabólica,
- con producto vacío o de tipo `hypothetical` / `uncharacterized` / `putative`
  / `DUF` / `unknown` / `domain-containing`,
- en genomas sin `product` (B. subtilis), además nombre de gen tipo `y-ORF`
  (`^y[a-z]{2}[A-Z]?$`), la convención de ORF sin función caracterizada.

Ninguna de esas señales prueba que la proteína haga la reacción. Por eso el
candidato se decide por **canales de evidencia independientes**, no por nombre.
Como semilla adicional declarada se incluyen **proteínas parcialmente
descritas** cuya EC anotada pertenece a la misma clase que la del paso (p. ej.
`1.1.1.2` para `1.1.1.3`); cada fila etiqueta su pool
(`pool=no_descrita` / `pool=parcialmente_descrita(EC=anotada)`) y la semilla que
la generó (`seed=…`).

### Canales y grupos de independencia

| Canal | Qué aporta | Grupo (`channel_group`) |
|---|---|---|
| `sequence_length` | longitud compatible con las enzimas presentes de la ruta | `sequence` |
| `composition` | composición aminoacídica compatible con las enzimas de la ruta | `sequence` |
| `domains` | dominios HMM precalculados (`out/channel_evidence/<genoma>/domains.tsv`): si hay dominio esperado para la Rhea/EC (targets curados o mapa global `expected_domains.tsv`), exige coincidencia; sin mapa, presencia genérica declarada (fallback) | `family` |
| `homology` | DIAMOND vs Swiss-Prot (`out/channel_evidence/<genoma>/diamond_swissprot.tsv`): nivel `reaccion` (accesión ligada a la Rhea del paso), `clase3` (misma terna EC) o `clase2`; guarda `pident`/`qcov` | `family` |
| `synteny` | vecindad génica de una enzima ancla de la misma ruta | `genomic_context` |
| `operon_context` | comparte operón con una enzima ancla de la ruta | `genomic_context` |
| `ligand` | el operón del candidato usa metabolitos de la reacción ausente | `genomic_context` |
| `pocket` | bolsillo P2Rank (`out/channel_evidence/<genoma>/pockets.tsv` o `out/pocket_catalog/`); **débil por sí solo**, un bolsillo no asigna reacción | `structure` |
| `structural_match` | identidad estructural declarada en el catálogo de bolsillos | `structure` |
| `partial_ec` | EC anotada de la misma clase (p. ej. `1.1.x.x`): se compara con la reacción del paso vía sus Rhea/participantes y se etiqueta `nivel=reaccion` (comparte sustrato/producto), `clase3` (misma terna EC) o `clase2` (solo 2 componentes). Solo `reaccion` y `clase3` cuentan como canal fuerte | `reaction` |

Regla de decisión (`claim_rule`, por defecto **`strict`**):

```text
strict:
  >=2 grupos independientes + >=1 canal fuerte que no sea el canal-semilla,
  y sin conflicto                     -> candidate
  algún grupo pero no lo anterior     -> weak_candidate
  0 grupos                            -> no_candidate
two_groups (compatibilidad):
  >=2 grupos                          -> candidate
  1 grupo                             -> weak_candidate
  0 grupos                            -> no_candidate
```

Canales **fuertes**: `domains` (coincidencia con dominio esperado),
`homology` con `nivel=reaccion` y umbrales de identidad/cobertura,
`structural_match` (foldseek/features informativos) y `partial_ec` con
`nivel=reaccion|clase3`. Canales **débiles**: secuencia, contexto genómico,
`pocket`, `partial_ec`/`homology` con `nivel=clase2` y dominios genéricos sin
mapa esperado (fallback).

El grupo de independencia evita contar como «dos canales» a
`sequence_length` + `composition` (ambos derivan de la secuencia) o a
`synteny` + `operon_context` (ambos derivan de la posición).

**Sesgo de selección:** las candidatas se generan sembrando canales
(vecindad, operón, ligando, EC parcial, homología, bolsillo); ese canal
podría contarse como evidencia. La regla `strict` exige que al menos un canal
fuerte sea distinto del canal-semilla, de modo que `candidate` significa
«evidencia funcional específica + al menos otro grupo», no «semilla +
longitud». Aun así, `candidate` no es confirmación independiente: el `score`
solo ordena la revisión y la semilla se declara (`seed=…`).

Las candidatas se publican en `review_priority.tsv` ordenadas por claim,
número de canales fuertes, pool (`no_descrita` > `parcialmente_descrita`) y
`score`; esa es la lista corta para revisar. `two_groups` reproduce la regla
anterior para comparar y no debe usarse como resultado principal.

Conflictos que rebajan el claim (nunca lo suben):

- el producto del candidato delata otra función no enzimática
  (transportador, regulador, chaperona, toxina, pilina, flagelo, ribosomal);
- la homología apunta a una EC de clase distinta a la del paso ausente.

Cada fila de candidato declara:

- `evidence_channels`: los canales que apoyan, con su detalle;
- `missing`: canales no comprobados y validaciones pendientes
  (`funcion_no_demostrada`, `sin_validacion_experimental`, etc.);
- `claim_level` y `status` ∈ {`candidate`, `weak_candidate`, `no_candidate`}.

No existe ningún estado `confirmed`: aunque todos los canales coincidan, el
máximo es `candidate`. La función se demuestra con bioquímica, genética o
complementación, no con este módulo.

## 4. Entradas

| Entrada | Obligatoria | Uso |
|---|---|---|
| `data/kegg/pathway_reactions.tsv` | sí | rutas y reacciones (pasos) |
| `out/metabolic_edges/<genoma>/reaction_metabolite.tsv` | sí | enzimas/reacciones detectadas en el genoma |
| `data/metabolism/tsv/rhea2ec.tsv` | no | Rhea→EC; sin él los pasos sin EC quedan `unknown` |
| `data/metabolism/tsv/rhea_participants.tsv` | no | sustratos/productos; transporte y ligandos |
| `data/regulation/<genoma>/genes.tsv` | no | EC anotada, producto, familia, genoma→proteína |
| `data/regulation/<genoma>/proteins.faa` | no | longitud y composición de candidatos |
| `data/regulation/<genoma>/operon_genes.tsv`, `operons.tsv` | no | operón y vecindad |
| `data/labels/gene_evidence/<genoma>.tsv` | no | GO funcional/proceso (F/P); en genomas sin `product` decide qué genes están descritos para el pool |
| `out/operon_regulator_candidates/<genoma>/operon_metabolites.tsv` | no | canal de metabolito/operón |
| `data/regulation/<genoma>/diamond_swissprot.tsv` | no | canal de homología local (si existe) |
| `data/metabolism/tsv/rhea2uniprot_sprot.tsv` | no | Rhea→accesión para el canal de homología |
| `data/regulation/<genoma>/domains.tsv` | no | canal de dominios precalculados (si existe) |
| `out/pocket_catalog/<genoma>/pockets.tsv` | no | canales de bolsillo/estructura (si existe) |
| `out/holo_ligand_evidence/<genoma>/holo_ligand_evidence.tsv` | no | diagnóstico (ligandos de TF; **no puntúa** como canal de enzima) |
| `out/transport_inference/<genoma>/transport_inference.tsv` | no | suministro desde el entorno |
| `data/metabolism/transport_curated.tsv`, `boundaries.json` | no | medio declarado |
| `out/genome_ir/<genoma>/ir_nodes.tsv`, `ir_edges.tsv` | no | cruce de lectura; evidencia adicional |

## 5. Salidas

```text
out/metabolic_completeness_audit/<genoma>/pathway_completeness.tsv
out/metabolic_completeness_audit/<genoma>/missing_enzyme_candidates.tsv
out/metabolic_completeness_audit/<genoma>/review_priority.tsv
out/metabolic_completeness_audit/<genoma>/summary.json
```

`pathway_completeness.tsv`:

```text
genome, pathway_id, pathway_name, step, reaction_id, ec, gene, protein_id,
status, gap_type, missing, evidence
```

`missing_enzyme_candidates.tsv`:

```text
genome, pathway_id, step, ec, candidate_gene, candidate_protein,
candidate_family, sequence_length, composition, domains, synteny,
operon_context, pocket, ligand, structural_match, evidence_channels, score,
claim_level, status, missing
```

`review_priority.tsv` es auxiliar (no sustituye a la tabla canónica):

```text
genome, pathway_id, step, ec, candidate_gene, candidate_protein,
candidate_kind, claim_level, priority, strong_channels, weak_channels,
seed, pool, missing, recommendation
```

`candidate_kind` ∈ {`no_descrita`, `parcialmente_descrita`}; `priority` combina
claim, número de canales fuertes, pool y `score` (no es probabilidad);
`recommendation` sugiere el siguiente paso de revisión/validación.

`summary.json` agrega conteos por clase de hueco, por `claim_level`, por
`candidate_kind`, canales fuertes/débiles, las fuentes leídas, las opciones y
los truncamientos. Todos los TSV son deterministas para la misma entrada.

## 6. Cómo ejecutarlo

```bash
cd dna_poc
python - <<'PY'
from pathlib import Path
from modules import get
from modules.base import RunContext

m = get("metabolic_completeness_audit")
ctx = RunContext(Path("data"), Path("out"), m.config({}))
res = m.run(ctx, "ecoli_k12")
print(res.ok, res.metrics)
PY
```

La GUI lo autodescubre (`modules/registry.py`). Cada ejecución escribe además
`run_manifest.json` con contrato, opciones, entradas, salidas y créditos.

## 7. Resultados de referencia

Primera implementación sobre los datos locales del proyecto (salida en
`out_root` temporal; tiempos orientativos, ~10 s por genoma en esta máquina):

| Métrica | K-12 (`ecoli_k12`) | B. subtilis (`subtilis`) |
|---|---:|---:|
| pasos de ruta auditados | 5 361 | 5 361 |
| `enzyme_present` | 1 255 | 973 |
| `missing_annotation` | 25 | 1 |
| `auxotrophy_candidate` | 90 | 115 |
| `missing_transport` | 926 | 369 |
| `environment_supplied` | 853 | 333 |
| `missing_enzyme` | 1 733 | 2 842 |
| `unknown` | 479 | 728 |
| pasos `missing_enzyme` seleccionados para 2ª pasada | 300 de 1 733 | 300 de 2 842 |
| candidatos publicados (cap 10/paso) | 3 000 | 3 000 |
| `candidate` / `weak_candidate` / `no_candidate` (**strict**, canales prioridad 2) | 49 / 2 951 / 0 | 127 / 2 873 / 0 |
| pool `no_descrita` / `parcialmente_descrita` | 101 / 2 899 | 155 / 2 845 |
| candidatas con canal `domains` / `homology` / `pocket` | 1 799 / 2 881 / 22 | 1 584 / 2 845 / 34 |
| con `claim_rule=two_groups` (referencia) | 2 722 / 278 / 0 | 2 909 / 91 / 0 |
| candidatos evaluados antes del cap | 32 941 | 42 835 |
| descartados por el tope de 10/paso | 29 941 | 39 835 |

Lectura honesta de estos números:

- **No son un benchmark biológico.** Dependen del estado de `data/kegg`,
  `out/metabolic_edges`, `out/transport_inference` y de los caps por defecto.
- El número de `missing_enzyme` es alto porque la red local mapea 1 738
  (K-12) y 940 (B. subtilis) Rhea frente a las 4 258 del catálogo KEGG: «no
  detectado» incluye reacciones que simplemente no están en la red anotada.
  Por eso `missing` es una lista de comprobaciones, no una lista de ausencias.
- Con la regla `strict` y los canales precalculados, `candidate` sigue siendo
  escaso pero ya existe en ambos genomas (49 en K-12, 136 en B. subtilis):
  exige un canal fuerte ajeno a la semilla. Las candidatas publicadas combinan
  con frecuencia `partial_ec` (con nivel reacción), dominios esperados o
  homología de familia; `weak_candidate` sigue dominando y
  `review_priority.tsv` ordena la revisión. Sin el productor de canales el
  resultado anterior era 22/0: la diferencia es evidencia precalculada, no un
  cambio de regla.
- El canal `domains` solo es fuerte cuando hay dominio esperado; para 475 de
  4 258 Rhea existe mapa global, y el resto queda en presencia genérica débil.
  El canal `homology` es fuerte solo a nivel reacción (no `clase3`/`clase2`).
  `pocket` es débil: un bolsillo P2Rank no demuestra catálisis. Por eso
  `candidate` no es «cualquier homólogo», sino una confluencia de evidencia.
- La segunda pasada tiene dos topes: `max_missing_steps` (300 pasos) y
  `max_candidates_per_step` (10). Los descartes por el segundo tope se
  declaran en warning y en `summary.json` (`n_candidates_capped`).
- En esta ficha, `n_missing` de la primera pasada = `n_steps - n_present`;
  incluye `supplied` y `unknown`, no solo huecos de enzima.
- Los `unknown` no son ausencias: son pasos para los que falta una tabla de
  comprobación (p. ej. Rhea sin EC, participantes sin nombre ChEBI).
- Los tests sintéticos (39) cubren las clases de hueco, la regla `strict` vs
  `two_groups`, `review_priority.tsv`, los niveles de `partial_ec`, los canales
  de dominios esperados/homología graduada/bolsillo débil, la separación
  ruta/anotación, `no_candidate` y la no-modificación de la primera pasada por
  la segunda.

### Evidencia precalculada de canales (prioridad 2)

El módulo lee primero `out/channel_evidence/<genoma>/` y, si no existe, cae a
las rutas históricas. Productor:
[`tools/metabolism/precompute_channel_evidence.py`](../tools/metabolism/precompute_channel_evidence.py).

```bash
cd dna_poc
python -m tools.metabolism.precompute_channel_evidence \
    --genomes ecoli_k12 subtilis --threads 8
```

Genera por genoma `domains.tsv` (hmmsearch sobre los paneles locales de
targets, cierre de dominios, foco y membrana), `diamond_swissprot.tsv` (DIAMOND
vs Swiss-Prot), `pockets.tsv` (P2Rank sobre estructuras AFDB disponibles) y, a
nivel proyecto, `out/channel_evidence/expected_domains.tsv` (dominios HMM de
enzimas Swiss-Prot de referencia por Rhea; `n_support≥2`, `support≥0.5`).
Pfam-A completo no está en el repositorio; el productor usa los paneles
locales (4 paneles, 432 modelos) y puede extenderse añadiendo HMMs.

Cobertura real de la primera corrida (K-12, B. subtilis):

| canal | K-12 | B. subtilis |
|---|---:|---:|
| dominios HMM (filas) | 1 114 | 1 033 |
| homología DIAMOND (filas) | 17 331 | 13 854 |
| bolsillos P2Rank (filas / estructuras) | 57 / 17 | 220 / 153 de 154 (1 sin mapping) |
| tiempo del productor | ~254 s | ~326 s |

Mapa global `expected_domains.tsv`: **595 filas / 475 Rhea** de las 4 258 del
catálogo KEGG (3 605 Rhea tienen referencias Swiss-Prot con secuencia). Los
dominios vienen de referencias Swiss-Prot, no de la especie: es un mapa de
familia, no una prueba de que la enzima exista. P2Rank es el canal caro: en B. subtilis ya se corrieron
**153/154 estructuras** AFDB (1 sin mapping accesión→proteína); los canales de
dominios y homología quedaron completos.

### Benchmark leave-one-out

Herramienta: [`tools/metabolism/benchmark_candidate_recovery.py`](../tools/metabolism/benchmark_candidate_recovery.py)
(no es un módulo de la GUI). Responde una pregunta acotada: **si se oculta la
anotación de una enzima que la red ya tenía, ¿el módulo propone la proteína
correcta y en qué posición?**

```bash
cd dna_poc
python -m tools.metabolism.benchmark_candidate_recovery \
    --genomes ecoli_k12 subtilis --max-holdouts 10 --out /tmp/bench_metabolic
```

Por holdout: elige una reacción presente con un único gen; enmascara su
anotación (`ec`/`product`/`fam` en una copia temporal de `genes.tsv`) y quita su
Rhea de la red; corre el módulo con `data_root/out_root` temporales; comprueba
que el paso queda `missing_enzyme` (si no, lo cuenta como `no_evaluable` y lo
excluye del recall) y calcula el rank/recall del gen enmascarado entre
`missing_enzyme_candidates.tsv` del paso.

Resultados de referencia (`max-holdouts=10`, `seed=0`, módulo v0.1.0 con
`claim_rule=strict`):

| genoma | holdouts | evaluables | hit_rate | recall@1/5/10 | rank mediano | tiempo |
|---|---:|---:|---:|---:|---:|---:|
| K-12 | 10 | 3 (30 %) | 1,000 | 1,000 | 1 | ~155 s |
| B. subtilis | 10 | 10 (100 %) | 0,100 | 0,100 | 1 | ~172 s |
| global | 20 | 13 (65 %) | 0,308 | 0,308 | 1 | ~327 s |

**Variante con entorno enmascarado** (`--mask-environment`: transporte y medio
vacíos, para que la ausencia solo pueda explicarse por la enzima;
`max-holdouts=6`, `seed=0`):

| genoma | holdouts | evaluables | hit_rate | recall@1/5/10 | rank mediano | tiempo |
|---|---:|---:|---:|---:|---:|---:|
| K-12 | 6 | 6 (100 %) | 1,000 | 1,000 | 1 | ~178 s |
| B. subtilis (pool GO) | 6 | 6 (100 %) | 1,000 | 1,000 | 1 | ~161 s |
| global | 12 | 12 (100 %) | 1,000 | 1,000 | 1 | ~353 s |

La variante enmascarada convierte todos los holdouts en evaluables y mide el
canal de candidatas, no el medio. Tras el **reordenamiento por prioridad** de
la tabla de candidatas (claim > pool no descrito > canales fuertes ajenos a la
semilla > score), el gen oculto cae en **rank 1 en 12/12 holdouts** (K-12 y
B. subtilis 6/6, recall@1 = 1,0). Antes del cambio de orden: K-12 2/6 en rank 1
y B. subtilis 2/6 en rank 9-10. El benchmark elige genes recuperables por
diseño (sesgo optimista): mide si la evidencia de canal y el orden los ponen
primero, no precisión contra un gold. Es una cota in silico, no un medio real.

Lectura honesta: cuando el módulo propone el gen oculto, cae en **rank 1**
(semilla `vecindad`, claim `candidate`/`weak_candidate`), pero la cobertura es
baja. En K-12 el 70 % de los holdouts quedó fuera del alcance porque el paso se
clasifica `environment_supplied`/`missing_transport` (transporte/medio local
puede explicar la ausencia). En B. subtilis el límite es el pool: su `genes.tsv`
no trae `product` y el módulo solo admite no descritas con nombre `y-ORF`; un
gen con nombre conocido enmascarado no es proponible por diseño (9/10 fallos).
El benchmark lo declara en `notes`/`benchmark_summary.json`; no es un fallo de
la primera pasada. Con el cap de 10 candidatas/paso, `recall@25/50` no añade
información salvo que se suba `max_candidates_per_step`.

## 8. Límites

- `missing_enzyme` significa «no hay evidencia en la red anotada del genoma»,
  no «la enzima no existe». Puede ser anotación incompleta, homología remota,
  ruta alternativa no modelada o pérdida real.
- La segunda pasada es una **lista de revisión**, no un cierre: el candidato no
  demuestra actividad, dirección, termodinámica ni flujo.
- Los canales solo existen si la tabla local existe; si falta, se declara como
  no comprobado (`missing`), no como evidencia negativa.
- KEGG/Rhea locales no cubren todo el metabolismo secundario; una ruta ausente
  del catálogo no se audita.
- No hay FBA, ni cinética, ni ΔG, ni datos de expresión.
- El `score` es una heurística de ordenación, no una probabilidad.
- Con `claim_rule=strict` puede haber **cero** `candidate` en un genoma sin
  tablas de dominios/homología/bolsillo; las `weak_candidate` siguen siendo
  resultados válidos y se ordenan en `review_priority.tsv`.
- `review_priority.tsv` es una salida auxiliar; no está registrada como
  artefacto en `modules/artifacts.py` (deuda declarada).
- El mapa global de dominios esperados cubre **475 Rhea de 4 258** y se deriva
  de referencias Swiss-Prot, no de la especie: es un mapa de familia, no una
  prueba de presencia. El resto de pasos usa dominios genéricos (débiles) o
  queda sin canal.
- P2Rank cubre solo las estructuras AFDB locales (17/17 en K-12; 153/154 en
  B. subtilis, 1 sin mapping): `pocket` es débil y `structural_match` casi
  nunca está disponible. La estructura no se inventa.
- El benchmark sin enmascarar transporte/medio tiene tasa de evaluables baja
  (30-65 %): los pasos `environment_supplied`/`missing_transport` no entran en
  el recall. Medir el efecto de los canales nuevos requiere un benchmark con
  el entorno enmascarado (siguiente paso).
- Los tests de aceptación (completitud de ruta, tipo de hueco, candidato con
  canales) son sintéticos; los números reales dependen del estado de `data/` y
  `out/` y pueden cambiar al regenerarlos.

## 9. Créditos y herramientas

El módulo lee tablas locales y no ejecuta herramientas externas. Las fuentes de
las que proceden los datos que consume se acreditan en
[`CREDITOS.md`](../CREDITOS.md): **KEGG** (rutas), **Rhea** (reacciones y
transporte), **UniProt/Swiss-Prot** (homología y anotación), **Pfam/HMMER**
(dominios si existen tablas locales), **DIAMOND** (homología si existe la
tabla), **P2Rank/Foldseek** (bolsillos/estructura si existe `pocket_catalog`) y
**CheBI** (identificadores de metabolitos). El proyecto no redistribuye KEGG ni
bases comerciales; ver [`DATA_NOTICE.md`](../DATA_NOTICE.md).

## 10. Integración pendiente (para el lead)

Estado verificado en el árbol de trabajo:

- los ids de artefacto `pathway_completeness` y `missing_enzyme_candidates` ya
  están declarados en `modules/artifacts.py::UNREGISTERED_ARTIFACTS` y la fila
  del módulo ya aparece en `CREDITOS.md` (integración hecha fuera de este
  encargo);
- `docs/MODULE_REGISTRY.*` y `docs/CREDITS_MODULES.*` están regenerados;
- queda pendiente lo que depende del lead: registrar las dos salidas en
  `modules/planner.py::OUT_ARTIFACTS` para que el DAG las resuelva, actualizar
  `modules/graph.py::FASTA_POLICY` si el planificador lo exige y revisar los
  créditos de los canales opcionales (P2Rank/Foldseek solo si se usan tablas
  locales).
- Los tests sintéticos del módulo no dependen de esta integración.
