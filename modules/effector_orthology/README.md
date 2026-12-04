# Efectores TF por ortología (`effector_orthology`)

> **Última modificación:** 2026-11-29
> **Tipo:** módulo GUI · **Orden:** 38 · **Categoría:** regulación
> **Alcance:** `reference_species` · **Modos:** `species`
> **Fuente de verdad del comportamiento:** [`module.py`](module.py),
> [`tests/test_effector_orthology.py`](../../tests/test_effector_orthology.py) y
> [`docs/EFFECTOR_CURATED_ORTHOLOGY.md`](../../docs/EFFECTOR_CURATED_ORTHOLOGY.md).

## Qué hace

Toma los **candidatos a TF** de un genoma y los mapea a los TF de la tabla
curada de PRODORIC. Para cada TF mapeado transfiere los efectores curados como
**hipótesis de ortología**:

```text
data/tf_candidates/<genoma>/tf_candidates.tsv ─┐
                                               ├─ mapear TF ─► efectores PRODORIC
data/metabolism/effectors_prodoric.tsv ────────┤                │
                                               │                ▼
data/regulation/<genoma>/genes.tsv (opcional) ─┘     tf_effector_orthology.tsv
                                                        + summary.json
```

No es curación local. Cada fila declara:

```text
claim_level = ortholog_candidate
status      = transferred | not_checked | no_data
```

**No se ejecuta DIAMOND** ni ninguna otra herramienta de alineamiento. Si
`tf_candidates.tsv` ya trae identidad, cobertura o E-value, se usan; si no,
quedan vacíos. No se inventa una identidad “por nombre”.

## Entradas

| Entrada | Obligatoria | Formato real | Uso |
|---|---|---|---|
| `data/tf_candidates/<genoma>/tf_candidates.tsv` | sí | TSV con `gene`, `protein_id`, `tf_candidate`, `status`, `diamond_tf`, `diamond_pident`, `tf_family`, `external_tf`, `diamond_target` | candidatos locales a TF |
| `data/metabolism/effectors_prodoric.tsv` | sí | TSV `source, organism, tf, mx, effector_type, effector, condition, regulation, protein, references` | referencia curada de efectores |
| `data/regulation/<genoma>/genes.tsv` | no | TSV con `gene_id`, `locus_tag`, `gene_name`, `product` (columnas toleradas) | alias y descripción de producto |

Solo se mapean filas con `tf_candidate=yes` o `status=candidate`, salvo que se
active `include_non_candidates`. El módulo no decide si una proteína es TF: eso
lo hizo el módulo `tf_candidates` que produjo la tabla.

## Mapeo

Se usa el **mejor** nivel disponible, en este orden. No se suman niveles para
no acumular coincidencias débiles.

| Nivel | Cómo se obtiene | Fuerza |
|---|---|---|
| `name` | nombre del gen normalizado == `tf` de PRODORIC | la más fuerte |
| `alias` | `gene_id`, `locus_tag`, `gene_name`, `protein_id` o alias de `genes.tsv` coincide con el TF de PRODORIC | fuerte, depende de `genes.tsv` |
| `family` | `tf_family` no genérica coincide con un TF de PRODORIC, o lo contiene como token | débil; se marca en `evidence` |
| `description` | el nombre del TF aparece como token en el producto de `genes.tsv` o en `external_tf` | la más débil; se marca en `evidence` |

Reglas del nivel `description`:

- **No** se usa `diamond_target`: su mnemónico es el mejor homólogo de
  Swiss-Prot y usarlo como nombre sería una transferencia por homología que
  este módulo no hace.
- Se descartan `AraC-type`, `LysR family`, `Fnr-like`, `homolog of ZraR` y
  similares: son familia u homología, no el mismo TF.
- Solo se busca en el producto de `genes.tsv` y en `external_tf` cuando trae
  una descripción; no en campos booleanos (`yes`/`no`).

El nombre normalizado conserva letras y dígitos y pasa a minúsculas:
`NhaR`, `nhaR` y `NHAR` coinciden. No se recortan sufijos: hacerlo inventaría
identidad.

### Varios organismos

La tabla de PRODORIC contiene el mismo nombre de TF en varios organismos
(`Fnr` de *E. coli* y de *B. subtilis*, por ejemplo). El genoma consultado no
declara su organismo en `tf_candidates.tsv`, así que el módulo **no adivina**:
publica una fila por organismo de referencia y avisa en `summary.json`. La
opción `source_organism` permite restringir la referencia (por subcadena, p.
ej. `Escherichia`).

## Identidad, cobertura y E-value

Se leen si ya existen en `tf_candidates.tsv`:

| Campo canónico | Columnas aceptadas (en orden) |
|---|---|
| `identity` | `orthology_identity`, `diamond_pident`, `identity`, `pident`, `percent_identity` |
| `coverage` | `orthology_coverage`, `diamond_coverage`, `coverage`, `qcov`, `qcovhsp`, `alignment_coverage` |
| `evalue` | `orthology_evalue`, `diamond_evalue`, `evalue`, `bits_evalue` |

- Si `diamond_tf=no`, **no** se usa `diamond_pident` como identidad de
  ortología.
- No se deriva cobertura de longitudes ni se inventa E-value.
- En la versión actual de `tf_candidates.tsv` no hay columna de cobertura ni de
  E-value, así que esas columnas salen vacías; `identity` solo aparece cuando
  el candidato trae `diamond_pident` y `diamond_tf=yes`.
- La identidad es la homología local que ya calculó `tf_candidates` contra
  Swiss-Prot, **no** un alineamiento contra la fila de PRODORIC. Por eso la
  evidencia dice `identity_from=diamond_pident`.
- Si `min_identity`/`min_coverage` son mayores que 0 y el valor disponible
  queda por debajo, la fila se publica como `not_checked` y conserva el valor
  y el motivo (`identity_below_min=...`).
- En un TF sin mapeo no se publica `diamond_pident`: sin TF de referencia no
  hay una identidad de ortología que mostrar.

## Estados

| `status` | Cuándo | `effector` |
|---|---|---|
| `transferred` | el TF local mapeó a un TF de PRODORIC con efectores y superó los umbrales | efector(es) curados |
| `not_checked` | no hubo mapeo, o la identidad/cobertura disponible no superó el umbral | vacío (sin mapeo) o el efector de referencia con el motivo |
| `no_data` | el TF de referencia existe pero no tiene efectores en la tabla | vacío |

`not_checked` **no es ausencia**: puede faltar el mapeo, el alias, la
descripción o el dato de identidad. `no_data` tampoco es un negativo
biológico: es una carencia de la referencia.

## Salidas

```text
out/effector_orthology/<genoma>/tf_effector_orthology.tsv
out/effector_orthology/<genoma>/summary.json
```

Columnas exactas (contrato canónico, 22):

```text
genome, tf, reference_tf, organism, source_taxon,
effector, effector_type, ion, condition, sign, mechanism,
source, pmid, identity, coverage, evalue,
evidence, claim_level, status, n_sources, sources, conflict
```

| Columna | En este módulo |
|---|---|
| `genome` | genoma consultado |
| `tf` | TF local (gen o proteína) |
| `reference_tf` | TF de PRODORIC mapeado; vacío si no hubo mapeo |
| `organism` | organismo de la fila de PRODORIC; vacío si no hubo mapeo |
| `source_taxon` | igual a `organism`; no se inventa taxonomía |
| `effector`, `effector_type`, `ion`, `condition`, `sign` | copiados de la fila curada |
| `mechanism` | vacío: PRODORIC no lo declara |
| `source` | `PRODORIC` (fuente de la referencia) |
| `pmid` | solo PMID con forma verificable; normalmente vacío |
| `identity`, `coverage`, `evalue` | solo si `tf_candidates.tsv` ya los trae |
| `evidence` | nivel de mapeo, gen local, TF de referencia, matriz, regulación, referencias y origen de la identidad |
| `claim_level` | `ortholog_candidate` |
| `status` | `transferred`, `not_checked` o `no_data` |
| `n_sources` | fuentes distintas (1 para PRODORIC; 0 si no hubo mapeo) |
| `sources` | `PRODORIC` o vacío |
| `conflict` | discrepancia de signo entre filas de referencia (`sign:+|-`) |

`summary.json` registra rutas, parámetros, conteos (`n_candidates`,
`n_local_tfs`, `n_mapped_tfs`, `n_unmapped_tfs`, `n_transferred`,
`n_not_checked`, `n_no_data`, `n_with_identity`, `n_with_coverage`,
`n_with_evalue`), distribución por nivel de mapeo, organismos, reglas,
advertencias y limitaciones. `diamond_used` e `is_local_curation` son siempre
`false`.

## API

```python
from modules.effector_orthology.module import MODULE

MODULE.status_fn(data_root)                 # ModuleStatus
MODULE.run_fn(ctx, "GCF_000006685.1_ASM668v1")  # ModuleResult
MODULE.selftest_fn()                        # str, rápido, sin red
```

- `status_fn(data_root)` exige PRODORIC y al menos un
  `tf_candidates/<genoma>/tf_candidates.tsv`.
- `run_fn(ctx, genome)` acepta `genome=None` solo si hay un único genoma con
  candidatos. Escribe las dos salidas.
- `selftest_fn()` construye referencia y candidatos temporales, prueba el
  mapeo por nombre, la identidad disponible y `not_checked`, sin leer `data/`
  ni ejecutar DIAMOND.

## Opciones

| Opción | Default | Rango | Qué controla |
|---|---:|---|---|
| `include_non_candidates` | `false` | bool | incluye filas con `tf_candidate=no` |
| `match_description` | `true` | bool | permite el nivel `description`; si se desactiva, solo nombre/alias/familia |
| `source_organism` | `""` | texto | filtra PRODORIC por subcadena de organismo; vacío = todos |
| `min_identity` | `0.0` | 0–100 % | si hay identidad y queda por debajo, `not_checked` |
| `min_coverage` | `0.0` | 0–1 | si hay cobertura y queda por debajo, `not_checked` |
| `emit_unmapped` | `true` | bool | publica una fila `not_checked` por TF sin mapeo |

Los umbrales en `0` no filtran: no se descarta una fila por un dato que falta.

## Herramientas y bases de datos

| Recurso | Uso | Licencia | Crédito |
|---|---|---|---|
| **PRODORIC** | efectores TF curados de referencia | CC BY-NC 4.0; uso académico, no comercial | [PRODORIC](https://www.prodoric.de/) · [Münch et al. 2003](https://doi.org/10.1093/nar/gkg037) |
| **`tf_candidates` del proyecto** | candidatos locales a TF (HMMER/Pfam, DIAMOND/Swiss-Prot, DeepTFactor/PredicTF) | artefacto interno | [`modules/tf_candidates`](../tf_candidates/README.md) |
| **HMMER + Pfam** | dominios DBD usados por `tf_candidates` | HMMER BSD-3; Pfam CC0 | [HMMER](http://hmmer.org/) · [Pfam](https://www.ebi.ac.uk/interpro/) |
| **DIAMOND + Swiss-Prot** | homología precalculada que puede aportar `diamond_pident` | DIAMOND GPL-3.0; UniProt CC BY 4.0 | [Buchfink et al. 2021](https://doi.org/10.1038/s41592-021-01101-x) · [UniProt 2025](https://doi.org/10.1093/nar/gkae1010) |
| **Python estándar** | lectura, mapeo y escritura | PSF | — |

`effector_orthology` **no ejecuta** HMMER, DIAMOND ni DeepTFactor/PredicTF:
solo lee el artefacto `tf_candidates` ya producido. Créditos completos:
[`CREDITOS.md`](../../CREDITOS.md).

## Benchmark

**Estado:** `partial` · **Gold:** `no_gold`.

No existe un gold universal de TF→efector. PRODORIC es una referencia curada
por especie, no una verdad independiente para el genoma consultado. Por eso el
módulo no reporta precisión: reporta cobertura de mapeo, estados y
trazabilidad. Un `transferred` no demuestra el lazo ni la función.

El módulo **no** está inscrito en `benchmarks/registry.tsv` en esta entrega
(no se modifican archivos existentes). Ver
[`docs/EFFECTOR_CURATED_ORTHOLOGY.md`](../../docs/EFFECTOR_CURATED_ORTHOLOGY.md).

## Límites

- **No es curación local**: es una transferencia por ortología.
- **Ortólogo ≠ función idéntica.** El efector puede divergir tras la
  especiación; no se demuestra regulación, unión ni fenotipo.
- **El nombre no es identidad.** Un TF con el mismo nombre en otra especie
  puede tener otro efector. El módulo lo declara como candidato, no como
  hecho.
- **Familias y descripciones son evidencia débil.** Se marcan en `evidence` y
  el resumen avisa; no equivalen a un alineamiento.
- **Varios organismos de referencia.** Sin organismo local declarado, el mismo
  nombre puede producir varias filas; revisar con `source_organism`.
- **Sin DIAMOND no hay identidad nueva.** `identity` solo aparece si
  `tf_candidates.tsv` la trae; `coverage` y `evalue` suelen quedar vacíos.
- **`not_checked` no es ausencia.** Puede faltar el alias, la descripción o el
  umbral; no se convierte en un negativo.
- **`no_data` es una carencia de la referencia**, no una prueba de que el TF no
  tenga efector.
- **Sin gold universal**: benchmark `partial`/`no_gold`.

## Cómo se ejecuta

```bash
# Autoprueba rápida, sin red, sin DIAMOND y sin datos del proyecto
python -m modules --selftest effector_orthology

# Desde la GUI: Módulos → Efectores TF por ortología → Transferir
```

Requiere un genoma con `data/tf_candidates/<genoma>/tf_candidates.tsv`.
Escribe en `out/effector_orthology/<genoma>/`.

## Documentación relacionada

- [Fase 1 de efectores](../../docs/EFFECTOR_PHASE1.md)
- [Método y contrato de los dos módulos](../../docs/EFFECTOR_CURATED_ORTHOLOGY.md)
- [Efectores PRODORIC](../../docs/PRODORIC_EFFECTORS.md)
- [Candidatos TF](../tf_candidates/README.md)
- [Módulos](../README.md)
- [Créditos](../../CREDITOS.md)

<!-- auto:contract:start -->

## Contrato del módulo (generado)

> Generado por `tools/modules/docgen.py` a partir de `module.py`, `modules/artifacts.py`, `provenance/sources.tsv` y `benchmarks/registry.tsv`.
> No editar a mano: edita el contrato y ejecuta `python3 tools/modules/docgen.py --write`.

| Campo | Valor |
|---|---|
| `id` | `effector_orthology` |
| `name` | Efectores TF por ortología |
| `version` | `0.1.0` |
| `scope` | `reference_species` — especie activa + referencia/modelo externo. |
| `modes` | `species` (Especie) |
| `input_kind` | `genome` — id del genoma activo (lo elige la GUI). |
| `deliverable` | `tf_effector_orthology` |
| `experimental` | no |
| `gpu` | no |

### Entradas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `tf_candidates` | `data/tf_candidates/{genome}/tf_candidates.tsv` | Candidatos de factor de transcripción. |
| `prodoric_effectors` | `out/<módulo>/<genoma>/ (id lógico)` | entrada lógica sin `ArtifactSpec` (deuda declarada). |

### Salidas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `tf_effector_orthology` | `out/<módulo>/<genoma>/ (id lógico)` | artefacto lógico sin `ArtifactSpec`; deuda declarada en `modules/artifacts.py`. |

- **Principal** (`deliverable`): `tf_effector_orthology`.
- **Carpeta de ejecución**: `out/effector_orthology/<genoma>/` (o `out/effector_orthology/` si la salida no es por genoma).
- **Manifiesto**: cada ejecución deja `run_manifest.json` con el contrato, las opciones, las entradas, las salidas, las métricas y los créditos (ver `modules/store.py`).
- **Deuda de registro**: `tf_effector_orthology` son ids lógicos fuera de `data_root`; ver `docs/MODULE_CONTRACT.md`.

### Créditos

- **DIAMOND** (`SRC:diamond`) — dominios y homología (decorador `@credit`) · [https://github.com/bbuchfink/diamond](https://github.com/bbuchfink/diamond)
- **HMMER** (`SRC:hmmer`) — dominios y homología (decorador `@credit`) · [http://hmmer.org/](http://hmmer.org/)
- **Pfam / InterPro** (`SRC:pfam`) — dominios y homología (decorador `@credit`) · [https://www.ebi.ac.uk/interpro/](https://www.ebi.ac.uk/interpro/)
- **PRODORIC** (`SRC:prodoric`) — efectores curados (decorador `@credit`) · [https://www.prodoric.de/](https://www.prodoric.de/)
- **UniProt / Swiss-Prot** (`SRC:uniprot`) — dominios y homología (decorador `@credit`) · [https://www.uniprot.org/](https://www.uniprot.org/)

### Benchmark

| Estado | Dataset | Métrica | Valor | Fuente |
|---|---|---|---|---|
| partial | TF candidates + PRODORIC | ortología TF→efector | K-12 64/298 TF mapeados; 110 transferred | `docs/EFFECTOR_PHASE1_RESULTS.md` |

### GUI

- Autodescubierto en la página **Módulos** (`modules/registry.py`); no hay registro central que editar.
- **6 opciones**: `include_non_candidates`, `match_description`, `source_organism`, `min_identity`, `min_coverage`, `emit_unmapped`.
- Botón de ejecución: «Transferir efectores por ortología»; `input_kind=genome`.

### Enlaces

- [`module.py`](module.py) — contrato y ejecución.
- [`docs/MODULE_CONTRACT.md`](../../docs/MODULE_CONTRACT.md) — plantilla y ciclo de vida de un módulo.
- [`docs/MODULE_REGISTRY.md`](../../docs/MODULE_REGISTRY.md) — registro generado (contrato + DAG).
- [`docs/CREDITS_MODULES.md`](../../docs/CREDITS_MODULES.md) — créditos por módulo y cobertura.
- [`provenance/sources.tsv`](../../provenance/sources.tsv) — registro de fuentes.

<!-- auto:contract:end -->
