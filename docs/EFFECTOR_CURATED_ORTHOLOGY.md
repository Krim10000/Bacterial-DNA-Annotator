# Efectores curados y por ortología

> **Última modificación:** 2026-11-29
> **Fase:** 1 de la cadena de efectores
> **Módulos:** `effector_curated` (orden 37) y `effector_orthology` (orden 38)
> **Contrato de módulos:** [`modules/base.py`](../modules/base.py)
> **Código:** [`modules/effector_curated/module.py`](../modules/effector_curated/module.py),
> [`modules/effector_orthology/module.py`](../modules/effector_orthology/module.py)
> **Pruebas:** [`tests/test_effector_curated.py`](../tests/test_effector_curated.py),
> [`tests/test_effector_orthology.py`](../tests/test_effector_orthology.py)

Este documento describe los dos módulos de la Fase 1 que publican **efectores
curados** y **efectores transferidos por ortología**. No modifica la webapp,
los módulos existentes, los créditos ni los datos del proyecto. La cadena
puede completarse con `effector_context` y `effector_consensus`; sus contratos
no se redefinen aquí.

## 1. Qué problema separa esta fase

```text
efector curado en otra especie ≠ efector local
ortólogo                     ≠ función idéntica
contexto de ruta             ≠ efector
consenso                     ≠ demostración experimental
```

La fase no intenta “predecir el efector de un genoma”. Separa cuatro niveles
de evidencia y conserva la procedencia en cada fila:

| Nivel | `claim_level` | Módulo de la fase |
|---|---|---|
| Referencia curada | `curated_reference` | `effector_curated` |
| Ortología | `ortholog_candidate` | `effector_orthology` |
| Contexto | `context_candidate` | `effector_context` |
| Estructura | `structural_candidate` | no implementado en esta entrega |
| Consenso | `consensus` | `effector_consensus` |

Prioridad de consenso (mayor gana):

```text
curated_reference > ortholog_candidate > context_candidate > structural_candidate
```

## 2. Contrato canónico común (22 columnas)

Ambos módulos escriben exactamente estas columnas, en este orden:

```text
genome, tf, reference_tf, organism, source_taxon,
effector, effector_type, ion, condition, sign, mechanism,
source, pmid, identity, coverage, evalue,
evidence, claim_level, status, n_sources, sources, conflict
```

| Columna | Significado | `effector_curated` | `effector_orthology` |
|---|---|---|---|
| `genome` | genoma al que aplica la fila | `__catalog__` o `all` | genoma consultado |
| `tf` | TF de la fila | TF de la referencia | TF local |
| `reference_tf` | TF de la referencia curada | igual a `tf` | TF de PRODORIC mapeado; vacío si no hay mapeo |
| `organism` | organismo de la fuente curada | organismo de la fuente | organismo de la fila de PRODORIC |
| `source_taxon` | taxón de procedencia | igual a `organism`; no se inventa taxonomía | igual a `organism` |
| `effector` | metabolito, condición o proteína | valor curado | valor curado transferido |
| `effector_type` | `metabolite`/`condition`/`protein`/`ion` | tipo declarado; `ion` si es ion literal | tipo declarado; `ion` si es ion literal |
| `ion` | especie iónica | solo si el efector completo es un ion | copiado de la referencia |
| `condition` | condición de la fuente | valor declarado | copiado de la referencia |
| `sign` | `+`, `-` o vacío | desde `regulation`/`active_conformation` | copiado; vacío si hay conflicto |
| `mechanism` | mecanismo declarado | vacío: la fuente no lo declara | vacío: la fuente no lo declara |
| `source` | fuente representante | `PRODORIC` o `RegulonDB` | `PRODORIC` |
| `pmid` | PMID verificable | solo referencias con forma de PMID | solo referencias con forma de PMID |
| `identity` | identidad de alineamiento | vacío: no hay alineamiento | solo si `tf_candidates.tsv` ya la trae |
| `coverage` | cobertura de alineamiento | vacío | solo si `tf_candidates.tsv` ya la trae |
| `evalue` | E-value | vacío | solo si `tf_candidates.tsv` ya lo trae |
| `evidence` | método y procedencia | fuente, matriz/GT, regulación, proteína y referencias | nivel de mapeo, gen local, TF, matriz y origen de identidad |
| `claim_level` | nivel de evidencia | `curated_reference` | `ortholog_candidate` |
| `status` | estado de la fila | `curated_reference` | `transferred`/`not_checked`/`no_data` |
| `n_sources` | número de fuentes distintas | 1 o 2 | 1, o 0 si no hay mapeo |
| `sources` | todas las fuentes, separadas por `;` | `PRODORIC`, `RegulonDB` o ambas | `PRODORIC` o vacío |
| `conflict` | discrepancia conservada | `sign:+|-`, `effector_type:...` | `sign:+|-` |

Reglas del contrato:

- `claim_level` no es `status`. En `effector_curated` coinciden porque el
  estado *es* “fila curada”; en `effector_orthology` el nivel es
  `ortholog_candidate` y el estado dice si se transfirió o no.
- `identity`, `coverage` y `evalue` vacíos significan **sin dato**, no cero.
- `n_sources` cuenta fuentes (bases de datos), no filas.
- `conflict` no borra la discrepancia ni elige un bando.
- `genome` nunca se inventa: un catálogo no se copia a un genoma local.

## 3. `effector_curated`

**Alcance:** `catalog` · **Modos:** `catalog` · **Orden:** 37
**Entrada obligatoria:** `data/metabolism/effectors_prodoric.tsv`
**Entrada opcional:** `data/regulondb/gt/gt_tfs.tsv`

### 3.1 Qué publica

Una fila por efector curado, deduplicada por
`(organism, tf, effector, condition)`. No ejecuta homología y no asigna un
genoma local.

- PRODORIC aporta `organism`, `tf`, `mx`, `effector_type`, `effector`,
  `condition`, `regulation`, `protein` y `references`.
- RegulonDB GT aporta `tf_id`, `name`, `gene`, `bnumber`,
  `active_conformation` y `effector`. Es *E. coli* K-12; se publica a nivel de
  especie (`Escherichia coli`) para poder deduplicar contra PRODORIC.
- Los efectores de GT separados por `|` se expanden
  (`L-tyrosine|L-phenylalanine` → dos filas). Las descripciones
  (`ZntR-Zn2+ transcriptional activator`) se descartan.

### 3.2 Normalización

| Valor | Regla |
|---|---|
| HTML | se eliminan etiquetas y entidades (`Zn<SUP>2+</SUP>` → `Zn2+`) |
| TF | clave sin puntuación y en minúsculas; se conserva la grafía de la fuente |
| `sign` | `activated` → `+`; `repressed` → `-`; otro → vacío; `dual regulator` → vacío |
| `ion` | solo si el efector completo es `Na+`, `Zn2+`, `Fe2+`, `Cu+`, etc. |
| `pmid` | solo 6–9 dígitos o `PMID:...`; `1;2;3` queda en `evidence` |
| `mechanism` | vacío; el campo `protein` se conserva en `evidence` |

### 3.3 Deduplicación y conflicto

```text
clave = (organism, tf, effector, condition)   # sin distinguir mayúsculas
```

- Representante: PRODORIC antes que RegulonDB.
- `n_sources` y `sources` conservan todas las fuentes.
- Si hay `+` y `-` para la misma clave: `sign=""` y
  `conflict="sign:+|-"`.
- Si hay tipos distintos: se registra en `conflict`, sin reclasificar.
- `evidence` agrega la procedencia de cada fuente entre corchetes.

Deduplicar no es borrar: una fila multi-fuente sigue siendo una sola fila con
`n_sources=2` y `sources=PRODORIC;RegulonDB`.

### 3.4 Salida

```text
out/effector_curated/effector_curated.tsv
out/effector_curated/summary.json
```

`summary.json` incluye `n_rows`, `n_duplicates_removed`, `n_multi_source`,
`n_conflict`, `n_ion`, `n_pmid`, distribución por fuente/tipo/signo, reglas,
advertencias y limitaciones. `is_local_curation` es siempre `false`.

## 4. `effector_orthology`

**Alcance:** `reference_species` · **Modos:** `species` · **Orden:** 38
**Entradas:** `data/tf_candidates/<genoma>/tf_candidates.tsv`,
`data/metabolism/effectors_prodoric.tsv` y, si existe,
`data/regulation/<genoma>/genes.tsv`.

### 4.1 Qué hace y qué no hace

- Mapea TF locales a TF de PRODORIC por nombre normalizado, alias, familia o
  descripción.
- Transfiere los efectores de la referencia como `ortholog_candidate`.
- **No ejecuta DIAMOND** ni otra herramienta de alineamiento.
- **No inventa identidad** “por nombre”.
- **No usa `diamond_target`** como nombre: su mnemónico es el mejor homólogo
  de Swiss-Prot y usarlo sería una transferencia por homología no ejecutada.
- **No es curación local.**

### 4.2 Niveles de mapeo

Se usa el mejor nivel disponible; no se suman niveles.

| Nivel | Fuente | Fuerza |
|---|---|---|
| `name` | `gene` normalizado == `tf` de PRODORIC | fuerte |
| `alias` | `gene_id`/`locus_tag`/`gene_name`/`protein_id`/alias de `genes.tsv` | fuerte, depende de `genes.tsv` |
| `family` | `tf_family` no genérica == un TF de PRODORIC o lo contiene | débil, marcada |
| `description` | nombre del TF en el producto de `genes.tsv` o en `external_tf` | débil, marcada |

Para `description` se descartan `AraC-type`, `LysR family`, `Fnr-like`,
`homolog of ZraR` y similares: son familia u homología, no el mismo TF. Solo se
mapea si el nombre aparece como token independiente.

### 4.3 Identidad, cobertura y E-value

| Campo | Columnas aceptadas |
|---|---|
| `identity` | `orthology_identity`, `diamond_pident`, `identity`, `pident`, `percent_identity` |
| `coverage` | `orthology_coverage`, `diamond_coverage`, `coverage`, `qcov`, `qcovhsp`, `alignment_coverage` |
| `evalue` | `orthology_evalue`, `diamond_evalue`, `evalue`, `bits_evalue` |

- Si `diamond_tf=no`, no se usa `diamond_pident`.
- Si no hay dato, queda vacío; no se deriva de longitudes.
- La identidad es la homología local ya calculada por `tf_candidates` contra
  Swiss-Prot, **no** un alineamiento contra PRODORIC. La evidencia lo declara
  (`identity_from=diamond_pident`).
- En un TF sin mapeo no se publica identidad: no hay referencia contra la cual
  interpretarla.
- Si `min_identity`/`min_coverage` > 0 y el valor disponible queda por debajo,
  la fila es `not_checked` y conserva el valor y el motivo.

### 4.4 Estados

| `status` | Condición | `effector` |
|---|---|---|
| `transferred` | mapeo a TF con efectores y umbrales superados | efector(es) |
| `not_checked` | sin mapeo, o identidad/cobertura bajo el umbral | vacío o el de referencia con el motivo |
| `no_data` | TF de referencia sin efectores en la tabla | vacío |

`not_checked` no es ausencia; `no_data` no es un negativo biológico.

### 4.5 Varios organismos

PRODORIC contiene el mismo nombre de TF en varios organismos. Como el genoma
no declara su organismo en `tf_candidates.tsv`, el módulo no adivina: publica
una fila por organismo y avisa en `summary.json`. `source_organism` permite
restringir la referencia por subcadena (`Escherichia`, `Bacillus`, …).

### 4.6 Salida

```text
out/effector_orthology/<genoma>/tf_effector_orthology.tsv
out/effector_orthology/<genoma>/summary.json
```

`summary.json` incluye `n_candidates`, `n_local_tfs`, `n_mapped_tfs`,
`n_unmapped_tfs`, `n_transferred`, `n_not_checked`, `n_no_data`,
`n_with_identity`, `n_with_coverage`, `n_with_evalue`, distribución por nivel
de mapeo y organismo, reglas, advertencias y limitaciones. `diamond_used` e
`is_local_curation` son siempre `false`.

## 5. Diferencias que no se deben perder

| Pregunta | `effector_curated` | `effector_orthology` |
|---|---|---|
| ¿Hay genoma local? | no; `__catalog__`/`all` | sí; genoma consultado |
| ¿Quién es `tf`? | TF de la referencia | TF local |
| ¿De dónde sale el efector? | fuente curada | fila curada de PRODORIC transferida |
| ¿Hay alineamiento? | no | solo si ya existía en `tf_candidates.tsv` |
| ¿Qué prueba? | que la fila estaba curada | una hipótesis de ortología |
| `claim_level` | `curated_reference` | `ortholog_candidate` |
| `status` | `curated_reference` | `transferred`/`not_checked`/`no_data` |

## 6. Ejecución y API

```python
from modules.effector_curated.module import MODULE as CURATED
from modules.effector_orthology.module import MODULE as ORTHOLOGY

CURATED.status_fn(data_root)
CURATED.run_fn(ctx, None)

ORTHOLOGY.status_fn(data_root)
ORTHOLOGY.run_fn(ctx, "GCF_000006685.1_ASM668v1")
```

```bash
python -m modules --list
python -m modules --describe effector_curated
python -m modules --selftest effector_curated
python -m modules --selftest effector_orthology
```

Ambos módulos se descubren solos por `modules.registry.discover()`; no hay
lista central que editar. No escriben en `data/` ni en la webapp.

## 7. Pruebas

Las pruebas son **sintéticas**: no usan red, no leen `data/` del proyecto y no
ejecutan DIAMOND. Construyen su propio `data_root` temporal.

```bash
python -m pytest tests/test_effector_curated.py \
                 tests/test_effector_orthology.py -q
```

Cobertura de las 30 pruebas:

- registro, alcance, modos, opciones y autoprueba de cada módulo;
- contrato canónico de 22 columnas y estados permitidos;
- deduplicación de PRODORIC/GT, multi-fuente y conflicto de signo;
- iones literales, `pmid` verificable, filas de catálogo `__catalog__`/`all`;
- mapeo por nombre, alias, familia y descripción;
- rechazo de `AraC-type`/`homolog of` en descripciones;
- `not_checked`, `no_data`, umbrales de identidad/cobertura;
- identidad/cobertura/E-value solo si ya existen;
- varios organismos, filtro `source_organism`, no candidatos;
- selección de genoma, rutas seguras y errores de entrada.

## 8. Estado observado de los datos actuales

Diagnóstico, **no** benchmark: con las tablas del proyecto al 2026-11-29,

- `effectors_prodoric.tsv`: 208 filas de efectores, 26 organismos;
- `gt_tfs.tsv`: 243 TF, 53 con efector; 55 efectores tras expandir y filtrar;
- `effector_curated` publica 252 filas deduplicadas, 4 con más de una fuente y
  3 con conflicto de signo;
- `effector_orthology` sobre `ecoli_k12` mapea 64 de 298 candidatos; construye
  113 filas (112 por nombre, 1 por descripción), publica 110 `transferred` tras
  deduplicar y deja 234 `not_checked`; no hay cobertura ni E-value en
  `tf_candidates.tsv`.

Estos números dependen de las tablas y no son una medida de precisión.

## 9. Benchmark

**Estado:** `partial` · **Gold:** `no_gold`.

No existe un gold universal de TF→efector. PRODORIC y RegulonDB GT son
referencias curadas por especie, no una verdad independiente para un genoma
nuevo. La fase reporta:

- cobertura de la tabla curada y deduplicación;
- filas multi-fuente y conflictos de signo;
- proporción de TF mapeados por nivel (`name`/`alias`/`family`/`description`);
- estados `transferred`/`not_checked`/`no_data`;
- disponibilidad de identidad/cobertura/E-value.

No reporta precisión, sensibilidad ni especificidad porque no hay gold
independiente. Los módulos no están inscritos en
[`benchmarks/registry.tsv`](../benchmarks/registry.tsv) en esta entrega: no se
modifican archivos existentes. Ver también
[`docs/EFFECTOR_PHASE1.md`](EFFECTOR_PHASE1.md).

## 10. Herramientas y bases de datos

| Recurso | Uso | Licencia | Crédito |
|---|---|---|---|
| **PRODORIC** | efectores TF curados | CC BY-NC 4.0; académico, no comercial | [PRODORIC](https://www.prodoric.de/) · [Münch et al. 2003](https://doi.org/10.1093/nar/gkg037) |
| **RegulonDB GT** | efectores de TF de *E. coli* K-12 | académico, no comercial | [Tierrafría et al. 2022](https://doi.org/10.1093/nar/gkab1050) |
| **`tf_candidates`** | candidatos locales a TF | artefacto interno | [`modules/tf_candidates`](../modules/tf_candidates/README.md) |
| **HMMER + Pfam** | dominios usados por `tf_candidates` | HMMER BSD-3; Pfam CC0 | [HMMER](http://hmmer.org/) · [Pfam](https://www.ebi.ac.uk/interpro/) |
| **DIAMOND + Swiss-Prot** | homología precalculada (puede aportar `diamond_pident`) | DIAMOND GPL-3.0; UniProt CC BY 4.0 | [Buchfink et al. 2021](https://doi.org/10.1038/s41592-021-01101-x) · [UniProt 2025](https://doi.org/10.1093/nar/gkae1010) |

El proyecto **no redistribuye** PRODORIC ni RegulonDB. Créditos completos y
licencias: [`CREDITOS.md`](../CREDITOS.md); limitaciones de datos:
[`DATA_NOTICE.md`](../DATA_NOTICE.md).

## 11. Límites y deuda

- **No hay gold universal** de TF→efector; el benchmark es `partial`/`no_gold`.
- **`effector_curated` no asigna genoma**: el enlace catálogo→genoma lo hace
  un módulo posterior (ortología/consenso).
- **`effector_orthology` no ejecuta DIAMOND**: sin `diamond_pident` en
  `tf_candidates.tsv` no hay identidad nueva; `coverage` y `evalue` suelen
  quedar vacíos.
- **Mapeo por familia/descripción** es débil y puede producir falsos positivos;
  se marca en `evidence`, pero no sustituye una revisión.
- **Varios organismos**: el módulo no conoce el organismo del genoma; publica
  todas las referencias y avisa. Usar `source_organism` para restringir.
- **`diamond_target` no se usa** para mapear por nombre: es el mejor homólogo
  de Swiss-Prot, no una identidad de TF.
- **`condition` no es metabolito**; `protein` no se convierte en mecanismo;
  `mechanism` queda vacío.
- **`pmid`**: las referencias cortas de PRODORIC no se promueven a PMID.
- **RegulonDB GT es *E. coli* K-12**; se publica a nivel de especie para
  deduplicar, no como prueba para otra cepa.
- **Contexto y consenso** están fuera de esta entrega; no se redefinen aquí.
- La documentación general de módulos (`docs/MODULES.md`, `modules/README.md`)
  todavía lista 42 módulos; esta entrega añade dos sin editar esos archivos.

## 12. Documentación relacionada

- [Fase 1 de efectores](EFFECTOR_PHASE1.md)
- [Efectores PRODORIC](PRODORIC_EFFECTORS.md)
- [Control loops](CONTROL_LOOPS_SCHEMA.md)
- [Módulo `effector_curated`](../modules/effector_curated/README.md)
- [Módulo `effector_orthology`](../modules/effector_orthology/README.md)
- [Módulos](../modules/README.md)
- [Créditos](../CREDITOS.md)
