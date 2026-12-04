# Evidencia funcional UniProt/GO de TF→efector/condición

> **Última modificación:** 2026-11-30
> **Módulo:** `effector_uniprot` (orden 41)
> **Alcance:** `reference_species` · **Modo:** `species`
> **Contrato base:** [`modules/base.py`](../modules/base.py)
> **Código:** [`modules/effector_uniprot/module.py`](../modules/effector_uniprot/module.py)
> **Pruebas:** [`tests/test_effector_uniprot.py`](../tests/test_effector_uniprot.py)
> **README:** [`modules/effector_uniprot/README.md`](../modules/effector_uniprot/README.md)

Este documento describe la capa de **evidencia funcional textual** de la
cadena de efectores. No reemplaza la curación, la ortología, el contexto ni el
consenso; agrega una fuente distinta y declara explícitamente su límite. No se
modificaron la webapp, los módulos existentes, los créditos ni los datos.

## 1. Problema y decisión de diseño

La cadena de efectores ya distingue:

```text
efector curado       ≠ efector local
ortólogo             ≠ función idéntica
contexto de ruta     ≠ efector
consenso             ≠ demostración experimental
```

Esta capa agrega:

```text
anotación funcional UniProt ≠ unión demostrada
término GO de proceso       ≠ ligando físico
mención de una abreviatura  ≠ mención del efector
```

La decisión central es **no inferir**: una fila se publica solo cuando el
texto de la anotación menciona literalmente el efector o la condición. El
módulo no completa sinónimos, no traduce abreviaturas, no ejecuta minería de
texto externa y no usa CASES.

## 2. Entradas y precedencia

```text
data/allostery/work/uniprot_effectors.tsv
    taxid, organismo, tf, efector, confianza, accesion, snippet, fuente
    (columna condicion opcional)

data/tf_candidates/<genoma>/tf_candidates.tsv
    gene, protein_id, tf_candidate, status, diamond_target,
    component_evidence, diamond_tf, …

data/annotations_ab_initio/<genoma>/functional.tsv   (opcional)
    DIAMOND/Swiss-Prot, con o sin cabecera

data/labels/go_*/<genoma>/*.tsv                      (opcional)
    gene_id, gene_name, bp_go_id/bp_go_name o go_id/go_name/aspect
```

La tabla UniProt es global: sus filas declaran el organismo y el `taxid` de la
anotación, no del genoma consultado. Por eso `organism` y `source_taxon`
describen la **fuente**, mientras `genome` y `tf` describen el genoma local.
El `taxid` se conserva en `evidence`.

`functional.tsv` se busca solo en `data/annotations_ab_initio/<genoma>/`, como
pide el contrato del módulo. Si no existe, el mapeo por descripción puede usar
la descripción Swiss-Prot ya guardada en `tf_candidates.tsv`:

| Orden | Campo | `description_from=` | Uso |
|---:|---|---|---|
| 1 | `functional.tsv` | `functional.tsv` | descripción del gen local |
| 2 | `diamond_target` | `diamond_target` | descripción Swiss-Prot del candidato |
| 3 | `component_evidence` | `component_evidence` | descripción Swiss-Prot de la anotación base, solo si tiene forma de entrada UniProt (`sp`/`tr`) o ` GN=` |

Los niveles 2 y 3 son la misma clase de evidencia débil: una descripción de
Swiss-Prot ya calculada. Se ordenan por cercanía al gen local, no por fuerza.

## 3. Regla de mención literal

```text
publicar  ⇔  el snippet menciona el efector (o la condición) como palabra completa
```

La comparación normaliza mayúsculas y espacios, pero **no** hace ninguna de
estas operaciones:

- expandir una abreviatura (`Arg` → `arginine`, `GABA` → `gamma-aminobutyric
  acid`);
- traducir (`arginina` → `arginine`);
- buscar sinónimos, nombres comerciales o fórmulas;
- recortar sufijos (`arginine` ≠ `arginine biosynthesis`);
- aceptar una subcadena dentro de otra palabra (`arg` dentro de `arginine`).

Ejemplos ejecutados por las pruebas:

| Texto | Término | Resultado |
|---|---|---|
| `Regulates arginine biosynthesis genes.` | `arginine` | ✅ |
| `FUNCTION: Regulates L-arginine biosynthesis.` | `arginine` | ✅ (misma palabra) |
| `Regulates Arg biosynthesis.` | `arginine` | ❌ |
| `Regulates arginine biosynthesis.` | `Arg` | ❌ |
| `Regulates ornithine biosynthesis.` | `arginine` | ❌ |

El prefijo estereoquímico `L-`/`D-` separado por guion no se interpreta: deja
ver la palabra `arginine`, pero el módulo no recorta ese prefijo del término
de la tabla ni decide la estereoquímica. Es una concesión mínima y explícita,
no una expansión de abreviaturas.

Si el snippet menciona solo la **condición** (`mention=condition`), la fila
se publica con el efector que declara la tabla; si menciona solo el
**efector** (`mention=effector`), la condición de la tabla se conserva como
contexto. La mención es **necesaria pero no suficiente**. Un fragmento como
`Arginine repressor` menciona la palabra, pero puede estar nombrando la
proteína y no el ligando. Por eso todas las filas quedan en
`claim_level=functional_prior` y `status=candidate`; la revisión humana sigue
siendo necesaria.

## 4. Mapeo del TF local

Se usa el mejor nivel disponible, sin sumar coincidencias:

| Nivel | Regla | Fuerza | Evidencia |
|---|---|---|---|
| `name` | gen local normalizado == `tf` de UniProt | fuerte | `match=name` |
| `alias` | `protein_id`, `gene_id` o `locus_tag` == `tf` de UniProt | fuerte | `match=alias` + `matched_alias=` |
| `description` | el nombre del TF aparece en una descripción Swiss-Prot local | débil | `match=description` + `description_from=` + `description_hit=` |

Para `description` se aceptan dos formas:

1. `GN=<tf>` en la entrada Swiss-Prot (`description_hit=GN=argR`);
2. el nombre como token libre (`description_hit=token=…`).

Se rechazan contextos de familia u homología: `AraC-type`, `LysR family`,
`Fnr-like`, `homolog of ZraR`, `similar to …`, `related to …`. El módulo no
recorta sufijos para “hacer coincidir” un nombre.

El mapeo por descripción no es una identidad de ortología. Puede conectar un
homólogo con el mismo nombre; se marca como débil y el resumen lo advierte.

## 5. GO: condición/proceso, nunca ligando

La regla se implementa en dos capas:

1. **Carga:** `load_go` conserva solo términos del aspecto biológico (`P`).
   Los términos MF/CC se cuentan como descartados y nunca llegan al índice.
2. **Uso:** un término GO se agrega a una fila solo si su nombre menciona el
   efector o la condición del snippet. Se copia a `condition`; `effector`
   sigue viniendo de UniProt.

Así, para `argR`/`arginine` en Bsub:

```text
GO:0006526  L-arginine biosynthetic process          → condition ✅
GO:0006525  arginine metabolic process               → condition ✅
GO:1900079  regulation of arginine biosynthetic process → condition ✅
GO:0006355  regulation of DNA-templated transcription → no se usa
GO:0005515  arginine binding (MF)                    → descartado
```

La fila GO conserva el efector `arginine` y agrega:

```text
go_condition=GO:0006526
go_name=L-arginine biosynthetic process
go_aspect=BP
go_used_as=condition_not_ligand
go_source=go_bp
go_file=gene_bp.tsv
go_evidence=IEA
go_origin=direct_gaf
go_database=BACSU-uniprot.gaf.gz
```

Un término GO nunca se copia a `effector` ni se interpreta como unión. GO
tampoco se usa para crear un efector que UniProt no declare.

## 6. Contrato canónico (22 columnas)

```text
genome, tf, reference_tf, organism, source_taxon,
effector, effector_type, ion, condition, sign, mechanism,
source, pmid, identity, coverage, evalue,
evidence, claim_level, status, n_sources, sources, conflict
```

| Columna | Regla del módulo |
|---|---|
| `genome` | genoma consultado |
| `tf` | gen local (`gene`) |
| `reference_tf` | `tf` de la anotación UniProt |
| `organism` | organismo de la anotación |
| `source_taxon` | igual a `organism`; el `taxid` va en `evidence` |
| `effector` | valor de la tabla UniProt, solo si el snippet lo menciona |
| `effector_type` | `ion` si el efector completo es un ion literal; si no, vacío |
| `ion` | solo si `effector`/`condition` es una especie iónica literal |
| `condition` | condición de la tabla o nombre de un término GO BP |
| `sign` | `+`/`-` solo si el snippet declara activación/represión explícita |
| `mechanism` | vacío: la fuente no lo declara |
| `source` | fuente representante (`uniprot_text`) |
| `pmid` | solo PMIDs con forma verificable |
| `identity` | solo si `tf_candidates.tsv` ya trae `diamond_pident` y `diamond_tf≠no` |
| `coverage`, `evalue` | solo si `tf_candidates.tsv` ya los trae |
| `evidence` | mapeo, gen, TF, taxón, acceso, confianza, mención, snippet y GO |
| `claim_level` | `functional_prior` |
| `status` | `candidate` |
| `n_sources` | fuentes distintas: 1 (UniProt) o 2 (UniProt + GO) |
| `sources` | todas las fuentes separadas por `;` |
| `conflict` | `sign:+|-` si dos filas del mismo TF/efector/condición discrepan |

### Estados y descartes

El contrato exige un `status`. Este módulo **solo emite** `candidate`; no
inventa `no_data` ni `not_checked` para los descartes. Los descartes quedan en
`summary.json`:

| Situación | Dónde se ve | ¿Fila? |
|---|---|---|
| snippet no menciona el efector/condición | `metrics.n_skipped_not_mentioned` | no |
| confianza menor que `min_confidence` | `metrics.n_skipped_confidence` | no |
| TF de referencia sin candidato local | `metrics.n_unmapped_reference_tfs`, `unmapped_reference_tfs` | no |
| GO sin término que mencione el efector | no se usa | no |
| fila válida | `status=candidate` | sí |

Una tabla vacía **no es prueba de ausencia**: puede faltar mapeo, mención o
cobertura de la fuente.

## 7. Salidas y resumen

```text
out/effector_uniprot/<genoma>/effector_uniprot.tsv
out/effector_uniprot/<genoma>/summary.json
```

`summary.json` incluye:

- `claim_level`, `status`, `statuses`, `benchmark` (`partial`/`no_gold`);
- `uses_cases`, `is_local_curation`, `experimental_validation` (siempre
  `false`);
- rutas y presencia de cada entrada;
- parámetros efectivos (`use_go`, `match_description`, `min_confidence`,
  `include_non_candidates`);
- métricas de referencia, locales, descartes, GO, mapeos y cobertura de
  columnas;
- `mapped_reference_tfs` y `unmapped_reference_tfs`;
- advertencias, reglas y limitaciones.

## 8. API

```python
from modules.effector_uniprot.module import (
    MODULE, build_for_genome, load_uniprot, load_local_tfs,
    load_functional_descriptions, load_go, mentions, match_reference,
)

MODULE.status_fn(data_root)
MODULE.run_fn(ctx, "ecoli_k12")
MODULE.selftest_fn()

result = build_for_genome(data_root, "subtilis", out_dir)
```

Funciones principales:

| Función | Devuelve |
|---|---|
| `load_uniprot(path)` | `UniprotReference` con filas válidas y estadísticas |
| `load_functional_descriptions(path)` | `dict[qseqid, Description]` y estadísticas |
| `load_local_tfs(data_root, genome, …)` | candidatos `LocalTF` y estadísticas |
| `local_index(locals)` | índice alias normalizado → TF locales |
| `match_reference(ev, locals, index, …)` | `list[Match]` (`name`/`alias`/`description`) |
| `load_go(data_root, genome)` | índice GO BP y estadísticas |
| `go_terms_for(local, index)` | términos GO asociados |
| `mentions(text, term)` | mención literal, sin abreviaturas |
| `build_for_genome(…)` | filas, resumen, métricas y rutas |

## 9. Opciones

| Opción | Default | Qué controla |
|---|---:|---|
| `use_go` | `true` | agrega condiciones GO BP; nunca las usa como efector |
| `match_description` | `true` | permite mapeo débil por descripción Swiss-Prot |
| `min_confidence` | `all` | filtra por confianza (`all`, `baja`, `media`, `alta`); una confianza desconocida no pasa un umbral |
| `include_non_candidates` | `false` | permite mapear proteínas con `tf_candidate=no` |

Los umbrales no crean datos: solo excluyen filas y lo reportan.

## 10. Herramientas, bases de datos y créditos

| Recurso | Uso | Licencia | Crédito |
|---|---|---|---|
| **UniProt** | anotaciones funcionales textuales | CC BY 4.0 | [UniProt Consortium 2025](https://doi.org/10.1093/nar/gkae1010) · [uniprot.org](https://www.uniprot.org/) |
| **Gene Ontology / GAF** | condiciones y procesos locales | GO: CC BY 4.0; GAF de UniProt: CC BY 4.0 | [GO Consortium 2023](https://doi.org/10.1093/nar/gkac1052) · [geneontology.org](https://geneontology.org/) |
| **Swiss-Prot vía `tf_candidates`** | descripciones locales (`diamond_target`, `component_evidence`) | UniProt CC BY 4.0 | [UniProt](https://www.uniprot.org/) |
| **DIAMOND** | alineamiento ya calculado; el módulo **no lo ejecuta** | GPL-3.0 | [Buchfink et al. 2021](https://doi.org/10.1038/s41592-021-01101-x) |
| **Python estándar** | lectura, mapeo, deduplicación y escritura | PSF | — |

Créditos completos del proyecto: [`CREDITOS.md`](../CREDITOS.md).

El módulo no ejecuta DIAMOND, HMMER, docking, P2Rank, AlphaFold, CASES ni
consultas de red. Solo cruza tablas ya presentes.

## 11. Benchmark

**Estado:** `partial` · **Gold:** `no_gold`.

No hay un gold universal de TF→efector/condición. UniProt y GO son
anotaciones, no mediciones locales. El módulo no calcula precisión ni recall
contra un gold: reporta cobertura, descartes, mapeos y trazabilidad. Un
`candidate` no demuestra el lazo, la unión ni el fenotipo.

## 12. Corrida de referencia (2026-11-30)

Entrada real: `uniprot_effectors.tsv` con **1 fila**
(`argR`, `arginine`, *Chlamydia pneumoniae* TW-183, taxid 83558,
`Q9Z8Z1`, confianza `media`).

| Genoma | Filas | Mapeo | Términos GO usados | Detalle |
|---|---:|---|---:|---|
| K-12 (`ecoli_k12`) | 1 | `name` `argR`→`argR` | 0 | sin términos GO de `argR` en `labels/go_bp/ecoli_k12` |
| Bsub (`subtilis`) | 4 | `description` `ahrC`→`argR` | 3 | `component_evidence` contiene la entrada Swiss-Prot `ARGR_BACSU` y `GN=argR` |

Filas de Bsub:

```text
ahrC → argR  effector=arginine  condition=""                                sources=uniprot_text
ahrC → argR  effector=arginine  condition=arginine metabolic process         sources=uniprot_text;go_bp
ahrC → argR  effector=arginine  condition=L-arginine biosynthetic process    sources=uniprot_text;go_bp
ahrC → argR  effector=arginine  condition=regulation of arginine biosynthetic process
                                                                             sources=uniprot_text;go_bp
```

En K-12 y Bsub no existe
`data/annotations_ab_initio/<genoma>/functional.tsv`; por eso Bsub se mapea
con `component_evidence` y se marca `match=description`. El mapeo de K-12 es
por nombre y no usa descripción.

Estos números son una foto de la tabla actual de 1 fila. No se generalizan.

## 13. Límites y relación con la cadena

- **No es curación local**: es una anotación funcional textual.
- **No demuestra regulación**: una mención en el snippet no prueba que el
  efector regule al TF en el genoma consultado.
- **No decodifica abreviaturas** ni sinónimos.
- **GO no es ligando**: solo condición/proceso BP.
- **El mapeo por descripción es débil** y puede confundir homólogos.
- **No hay gold universal**: benchmark `partial`/`no_gold`.
- **No se modificó `effector_consensus`**: esa capa todavía no consume
  `functional_prior`. Este módulo no se inscribe en el consenso ni en
  `benchmarks/registry.tsv` en esta entrega.
- **No se modificaron** la webapp, los módulos existentes, los créditos ni los
  datos.

El módulo es deliberadamente conservador: prefiere una tabla vacía o corta a
una fila sin mención literal. Esa decisión es el contrato.
