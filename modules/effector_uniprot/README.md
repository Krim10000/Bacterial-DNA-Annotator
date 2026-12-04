# Evidencia UniProt/GO de efectores (`effector_uniprot`)

> **Última modificación:** 2026-11-30
> **Tipo:** módulo GUI · **Orden:** 41 · **Categoría:** regulación
> **Alcance:** `reference_species` · **Modos:** `species`
> **Fuente de verdad del comportamiento:** [`module.py`](module.py),
> [`tests/test_effector_uniprot.py`](../../tests/test_effector_uniprot.py) y
> [`docs/EFFECTOR_UNIPROT.md`](../../docs/EFFECTOR_UNIPROT.md).

## Qué hace

Publica **priors funcionales** TF→efector/condición a partir de anotaciones
textuales de UniProt y de etiquetas GO locales. No es curación local, no
demuestra unión ni fenotipo y **no usa CASES**.

```text
data/allostery/work/uniprot_effectors.tsv ──┐
                                             ├─ mención literal ─ mapear TF
data/tf_candidates/<genoma>/tf_candidates.tsv┤        │
data/annotations_ab_initio/<genoma>/         │        ▼
    functional.tsv (opcional) ───────────────┤  effector_uniprot.tsv
data/labels/go_*/<genoma>/*.tsv (opcional) ──┘  + summary.json
```

Cada fila declara:

```text
claim_level = functional_prior
status      = candidate
```

`functional_prior` significa “esta anotación funcional menciona el efector o
la condición para este TF”. **No** significa que el efector regule al TF en el
genoma consultado ni que se haya medido la unión.

## Entradas

| Entrada | Obligatoria | Formato real | Uso |
|---|---|---|---|
| `data/allostery/work/uniprot_effectors.tsv` | sí | TSV `taxid, organismo, tf, efector, confianza, accesion, snippet, fuente` (columna `condicion` opcional) | evidencia textual de UniProt |
| `data/tf_candidates/<genoma>/tf_candidates.tsv` | sí | TSV con `gene`, `protein_id`, `tf_candidate`, `status`, `diamond_target`, `component_evidence` (columnas toleradas) | candidatos locales y nombres/alias |
| `data/annotations_ab_initio/<genoma>/functional.tsv` | no | DIAMOND/Swiss-Prot con o sin cabecera (`qseqid`, `stitle`, …) | descripción del gen local |
| `data/labels/go_*/<genoma>/*.tsv` | no | `gene_bp.tsv`, `gene_go.tsv`, etc. con `gene_id`/`gene_name`, `bp_go_id`/`go_id`, `go_name`, `aspect` | condición/proceso GO |

El módulo **no escribe en `data/`**, no consulta la red y no ejecuta
alineamientos ni docking. Solo lee artefactos ya calculados.

## Regla de mención literal

Una fila de UniProt solo se publica si el `snippet` menciona el **efector** o
la **condición** como palabra completa. La comparación ignora mayúsculas y
espacios repetidos, pero **no expande abreviaturas**:

| Snippet | Efector de la tabla | ¿Se publica? |
|---|---|---|
| `Regulates arginine biosynthesis genes.` | `arginine` | sí |
| `Regulates L-arginine biosynthesis.` | `arginine` | sí (misma palabra) |
| `Regulates Arg biosynthesis.` | `arginine` | **no**: `Arg` no se decodifica |
| `Regulates arginine biosynthesis.` | `Arg` | **no**: no se expande la tabla |
| `Regulates ornithine biosynthesis.` | `arginine` | **no**: no es una mención |

Si el snippet menciona solo la condición (`mention=condition`), la fila se
publica con el efector que declara la tabla; si menciona solo el efector
(`mention=effector`), la condición de la tabla queda como contexto. La
mención es **necesaria, no suficiente**: el snippet puede nombrar la
molécula dentro de otro contexto. Por eso el nivel de evidencia es
`functional_prior` y el estado `candidate`.

## Mapeo del TF

Se usa el **mejor** nivel disponible; no se suman niveles.

| Nivel | Cómo se obtiene | Fuerza |
|---|---|---|
| `name` | gen local normalizado == `tf` de UniProt | fuerte |
| `alias` | `protein_id`, `gene_id` o `locus_tag` local == `tf` de UniProt | fuerte |
| `description` | el nombre del TF aparece en una descripción Swiss-Prot local (`GN=<tf>` o token libre), sin contexto de familia/homólogo | débil; se marca en `evidence` |

Descripciones aceptadas, en orden:

1. `data/annotations_ab_initio/<genoma>/functional.tsv`
   (`description_from=functional.tsv`).
2. `diamond_target` de `tf_candidates.tsv`
   (`description_from=diamond_target`).
3. `component_evidence` de `tf_candidates.tsv`, solo si tiene forma de
   entrada UniProt (`sp|…`/`tr|…` o ` GN=`), porque en algunos genomas la
   anotación base guarda ahí la descripción
   (`description_from=component_evidence`).

Se descartan `AraC-type`, `LysR family`, `Fnr-like`, `homolog of ZraR`,
`similar to …` y contextos equivalentes: son familia u homología, no el
mismo gen. El nivel `description` no demuestra identidad; puede confundir
homólogos con el mismo nombre.

## GO: solo condición/proceso

- Se aceptan **solo términos del aspecto biológico (BP)**.
- Un término GO se copia a `condition`, **nunca** a `effector`.
- Solo se agrega un término GO si su nombre menciona el efector o la
  condición del snippet. Así `L-arginine biosynthetic process` acompaña a
  `arginine`, pero `regulation of DNA-templated transcription` no.
- Términos MF/CC (por ejemplo `arginine binding`) se descartan antes de
  usarse: GO no es un ligando físico.
- Cada fila GO conserva el efector de UniProt y agrega procedencia:
  `go_condition`, `go_name`, `go_aspect=BP`,
  `go_used_as=condition_not_ligand`, `go_source` y el archivo GO.

## Salidas

```text
out/effector_uniprot/<genoma>/effector_uniprot.tsv
out/effector_uniprot/<genoma>/summary.json
```

Columnas exactas (contrato canónico de la cadena de efectores, 22):

```text
genome, tf, reference_tf, organism, source_taxon,
effector, effector_type, ion, condition, sign, mechanism,
source, pmid, identity, coverage, evalue,
evidence, claim_level, status, n_sources, sources, conflict
```

| Columna | En este módulo |
|---|---|
| `genome` | genoma consultado |
| `tf` | gen local mapeado |
| `reference_tf` | `tf` de la anotación UniProt |
| `organism` | organismo de la anotación UniProt |
| `source_taxon` | igual a `organism`; el `taxid` queda en `evidence` |
| `effector` | efector de la anotación, solo si el snippet lo menciona |
| `effector_type` | `ion` solo si `effector` es una especie iónica literal; si no, vacío (la fuente no declara tipo) |
| `ion` | solo si `effector`/`condition` es una especie iónica literal |
| `condition` | condición de la tabla o nombre del término GO BP |
| `sign` | `+`/`-` solo si el snippet declara activación/represión explícita |
| `mechanism` | vacío: la fuente no lo declara |
| `source` | fuente representante (`uniprot_text`) |
| `pmid` | solo PMIDs con forma verificable |
| `identity`, `coverage`, `evalue` | solo si `tf_candidates.tsv` ya los trae; el módulo no ejecuta DIAMOND |
| `evidence` | nivel de mapeo, gen local, TF, taxón, acceso UniProt, confianza, mención, snippet y procedencia GO |
| `claim_level` | `functional_prior` |
| `status` | `candidate` |
| `n_sources` | fuentes distintas (UniProt y, si aplica, `go_bp`) |
| `sources` | todas las fuentes, separadas por `;` |
| `conflict` | discrepancia de signo entre filas (`sign:+|-`) |

`summary.json` guarda rutas, parámetros, conteos (`n_reference_rows`,
`n_skipped_not_mentioned`, `n_mapped_reference_tfs`,
`n_unmapped_reference_tfs`, `n_rows`, `n_by_match_tier`,
`n_with_go_condition`, `n_go_terms_used`, …), el mapa de TF mapeados, reglas,
advertencias y limitaciones. `uses_cases`, `is_local_curation` y
`experimental_validation` son siempre `false`.

## API

```python
from modules.effector_uniprot.module import MODULE

MODULE.status_fn(data_root)                       # ModuleStatus
MODULE.run_fn(ctx, "ecoli_k12")                   # ModuleResult
MODULE.selftest_fn()                              # str, rápido, sin red
```

- `status_fn(data_root)` exige `uniprot_effectors.tsv` y al menos un
  `tf_candidates/<genoma>/tf_candidates.tsv`.
- `run_fn(ctx, genome)` acepta `genome=None` solo si hay un único genoma con
  candidatos. Escribe el TSV y el resumen.
- `selftest_fn()` construye datos temporales y prueba mención literal, mapeo
  por nombre, GO como condición y el contrato, sin leer `data/`.

Funciones útiles: `load_uniprot`, `load_local_tfs`,
`load_functional_descriptions`, `load_go`, `mentions`, `match_reference`,
`build_for_genome`, `available_genomes`.

## Opciones

| Opción | Default | Rango | Qué controla |
|---|---:|---|---|
| `use_go` | `true` | bool | agrega condiciones/procesos GO BP; nunca usa GO como efector |
| `match_description` | `true` | bool | permite el mapeo débil por descripción Swiss-Prot |
| `min_confidence` | `all` | `all`, `baja`, `media`, `alta` | filtra filas de UniProt por confianza declarada; `all` no filtra |
| `include_non_candidates` | `false` | bool | permite mapear proteínas con `tf_candidate=no` |

Con `min_confidence` distinto de `all`, una confianza desconocida no pasa el
umbral: no se asume una confianza que la tabla no declara.

## Herramientas y bases de datos

| Recurso | Uso | Licencia | Crédito |
|---|---|---|---|
| **UniProt** | anotaciones funcionales textuales (entrada `uniprot_effectors.tsv`) | CC BY 4.0 | [UniProt Consortium 2025](https://doi.org/10.1093/nar/gkae1010) · [uniprot.org](https://www.uniprot.org/) |
| **Gene Ontology / GAF** | condiciones y procesos GO locales | GO: CC BY 4.0; GAF de UniProt: CC BY 4.0 | [GO Consortium 2023](https://doi.org/10.1093/nar/gkac1052) · [geneontology.org](https://geneontology.org/) |
| **Swiss-Prot vía `tf_candidates`** | descripción del gen local (`diamond_target`, `component_evidence`) | UniProt CC BY 4.0 | [UniProt](https://www.uniprot.org/) |
| **DIAMOND** | alineamiento ya calculado que puede aparecer en `tf_candidates`; este módulo **no lo ejecuta** | GPL-3.0 | [Buchfink et al. 2021](https://doi.org/10.1038/s41592-021-01101-x) |
| **Python estándar** | lectura, mapeo, deduplicación y escritura | PSF | — |

El módulo **no ejecuta** DIAMOND, HMMER, docking, P2Rank, AlphaFold ni
minería de texto externa. Créditos completos:
[`CREDITOS.md`](../../CREDITOS.md).

## Benchmark

**Estado:** `partial` · **Gold:** `no_gold`.

No existe un gold universal de TF→efector/condición. UniProt es una anotación
funcional, no una verdad local, y una mención textual no demuestra regulación.
El módulo no reporta precisión: reporta cobertura, descartes, estados y
trazabilidad. Un `candidate` no demuestra el lazo ni el fenotipo.

## Corrida de referencia (2026-11-30)

Con la tabla actual (`uniprot_effectors.tsv`, 1 fila: `argR`/`arginine` de
*Chlamydia pneumoniae* TW-183):

| Genoma | Filas | Mapeo | GO | Resultado |
|---|---:|---|---:|---|
| K-12 (`ecoli_k12`) | 1 | `name`: `argR`→`argR` | 0 | fila base `functional_prior` |
| Bsub (`subtilis`) | 4 | `description`: `ahrC`→`argR` (`GN=argR` en `component_evidence`) | 3 | fila base + 3 condiciones GO BP |

En Bsub las condiciones GO son `arginine metabolic process`
(`GO:0006525`), `L-arginine biosynthetic process` (`GO:0006526`) y
`regulation of arginine biosynthetic process` (`GO:1900079`). El efector sigue
siendo `arginine` (UniProt), no el término GO. En K-12 no hay términos GO de
`argR` en las etiquetas locales.

## Límites

- **No es curación local**: es un prior funcional textual.
- **Una mención no demuestra regulación.** El snippet puede describir la
  función del TF sin que el efector lo regule en el genoma consultado.
- **No se decodifican abreviaturas.** `Arg`, `GABA` u otras formas cortas no
  se expanden; si el snippet no contiene la palabra de la tabla, no hay fila.
- **GO no es ligando.** Solo se usa como condición/proceso BP; MF/CC se
  descartan.
- **El mapeo por descripción es débil.** Un homólogo con el mismo nombre puede
  producir una fila; se marca `match=description`.
- **Varios organismos de referencia.** La fila declara el organismo de la
  anotación; no se infiere el organismo local.
- **Sin gold universal**: benchmark `partial`/`no_gold`.
- **No integra el consenso actual.** `effector_consensus` no conoce
  `functional_prior` en esta entrega; no se modificó ese módulo.

## Cómo se ejecuta

```bash
# Autoprueba rápida, sin red y sin datos del proyecto
python -m modules --selftest effector_uniprot

# Pruebas sintéticas
python -m pytest tests/test_effector_uniprot.py -q

# Desde la GUI: Módulos → Evidencia UniProt/GO de efectores → Publicar
```

Requiere un genoma con `data/tf_candidates/<genoma>/tf_candidates.tsv`.
Escribe en `out/effector_uniprot/<genoma>/`.

## Documentación relacionada

- [Método y límites de esta capa](../../docs/EFFECTOR_UNIPROT.md)
- [Fase 1 de efectores](../../docs/EFFECTOR_PHASE1.md)
- [Contrato canónico de efectores](../../docs/EFFECTOR_CURATED_ORTHOLOGY.md)
- [Candidatos TF](../tf_candidates/README.md)
- [Módulos](../README.md)
- [Créditos](../../CREDITOS.md)

<!-- auto:contract:start -->

## Contrato del módulo (generado)

> Generado por `tools/modules/docgen.py` a partir de `module.py`, `modules/artifacts.py`, `provenance/sources.tsv` y `benchmarks/registry.tsv`.
> No editar a mano: edita el contrato y ejecuta `python3 tools/modules/docgen.py --write`.

| Campo | Valor |
|---|---|
| `id` | `effector_uniprot` |
| `name` | Evidencia UniProt/GO de efectores |
| `version` | `0.1.0` |
| `scope` | `reference_species` — especie activa + referencia/modelo externo. |
| `modes` | `species` (Especie) |
| `input_kind` | `genome` — id del genoma activo (lo elige la GUI). |
| `deliverable` | `effector_uniprot` |
| `experimental` | no |
| `gpu` | no |

### Entradas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `tf_candidates` | `data/tf_candidates/{genome}/tf_candidates.tsv` | Candidatos de factor de transcripción. |
| `uniprot_effectors` | `out/<módulo>/<genoma>/ (id lógico)` | entrada lógica sin `ArtifactSpec` (deuda declarada). |

### Salidas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `effector_uniprot` | `out/<módulo>/<genoma>/ (id lógico)` | artefacto lógico sin `ArtifactSpec`; deuda declarada en `modules/artifacts.py`. |

- **Principal** (`deliverable`): `effector_uniprot`.
- **Carpeta de ejecución**: `out/effector_uniprot/<genoma>/` (o `out/effector_uniprot/` si la salida no es por genoma).
- **Manifiesto**: cada ejecución deja `run_manifest.json` con el contrato, las opciones, las entradas, las salidas, las métricas y los créditos (ver `modules/store.py`).
- **Deuda de registro**: `effector_uniprot` son ids lógicos fuera de `data_root`; ver `docs/MODULE_CONTRACT.md`.

### Créditos

- **DIAMOND** (`SRC:diamond`) — homología (decorador `@credit`) · [https://github.com/bbuchfink/diamond](https://github.com/bbuchfink/diamond)
- **Gene Ontology** (`SRC:go`) — efectores y ontología (decorador `@credit`) · [https://geneontology.org/](https://geneontology.org/)
- **UniProt / Swiss-Prot** (`SRC:uniprot`) — efectores y ontología (decorador `@credit`) · [https://www.uniprot.org/](https://www.uniprot.org/)

### Benchmark

| Estado | Dataset | Métrica | Valor | Fuente |
|---|---|---|---|---|
| partial | UniProt/GO | efectores funcionales | K-12 1/Bsub 4 filas; cobertura mínima | `docs/EFFECTOR_UNIPROT.md` |

### GUI

- Autodescubierto en la página **Módulos** (`modules/registry.py`); no hay registro central que editar.
- **4 opciones**: `use_go`, `match_description`, `min_confidence`, `include_non_candidates`.
- Botón de ejecución: «Publicar evidencia UniProt/GO»; `input_kind=genome`.

### Enlaces

- [`module.py`](module.py) — contrato y ejecución.
- [`docs/MODULE_CONTRACT.md`](../../docs/MODULE_CONTRACT.md) — plantilla y ciclo de vida de un módulo.
- [`docs/MODULE_REGISTRY.md`](../../docs/MODULE_REGISTRY.md) — registro generado (contrato + DAG).
- [`docs/CREDITS_MODULES.md`](../../docs/CREDITS_MODULES.md) — créditos por módulo y cobertura.
- [`provenance/sources.tsv`](../../provenance/sources.tsv) — registro de fuentes.

<!-- auto:contract:end -->
