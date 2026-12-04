# Consenso de efectores (`effector_consensus`)

> **Última modificación:** 2026-11-29
> **Tipo:** módulo GUI · **Orden:** 40 · **Categoría:** regulación
> **Fuente de verdad del comportamiento:** [`module.py`](module.py) y
> [`docs/EFFECTOR_CONTEXT_CONSENSUS.md`](../../docs/EFFECTOR_CONTEXT_CONSENSUS.md).

## Qué hace

Cruza las salidas de la Fase 1 para un genoma:

```text
out/effector_curated/effector_curated.tsv          (curated_reference)
out/effector_orthology/<genoma>/tf_effector_orthology.tsv
                                                   (ortholog_candidate)
out/effector_context/<genoma>/tf_effector_context.tsv
                                                   (context_candidate)
out/effector_structure/<genoma>/...                (structural_candidate, no implementado)
        │
        ▼
agrupar por TF → deduplicar → prioridad → conflicto → TSV + conflictos + summary
```

No calcula homología, no lee PRODORIC directamente y no crea filas de efector.
Solo agrega evidencia ya publicada por los otros módulos.

## Prioridad

```text
curated_reference   (4)
> ortholog_candidate (3)
> context_candidate  (2)
> structural_candidate (1)
```

La prioridad decide qué fila se presenta cuando hay un único efector en el
mejor nivel. **No borra** las demás: se conservan en `sources`,
`source_labels`, `evidence` y `tf_effector_conflicts.tsv`.

Si el mejor nivel tiene **más de un efector distinto**, no se elige uno al azar:
se emiten las alternativas con `status=conflict` y se registra el empate.

## Deduplicación y conflicto

- La deduplicación es por módulo, TF normalizado, efector normalizado,
  organismo, etiqueta de fuente, signo, tipo, condición e ion. Un duplicado
  exacto no infla `n_sources`.
- `conflict=yes` cuando:
  - hay efectores distintos entre fuentes;
  - el mismo efector tiene signo, tipo, ion o condición distintos
    (`strict_attributes=true`);
  - la fuente de entrada ya trae `conflict`;
  - hay empate en el mejor nivel.
- `status=consensus|conflict|no_data|not_checked`.
- `claim_level` es el nivel de la **mejor fuente** que apoya el efector
  presentado; en `no_data`/`not_checked` queda vacío porque no hay efector.
- `sources` enumera los módulos que aportaron; `source_labels` conserva las
  etiquetas originales (PRODORIC, RegulonDB, rutas, etc.).
- `n_sources` cuenta módulos distintos. Si una fila curada declara más de una
  fuente bibliográfica (`n_sources=2`), se conserva ese valor; no se suman las
  tablas de contexto como si fueran fuentes independientes.
- Una fila de catálogo (`genome=__catalog__` o `all`) solo se enlaza al genoma
  por **nombre de TF** con la lista local (ortología/contexto/regulón). No se
  copia el catálogo completo a todos los genomas.

## Entradas

| Entrada | Ruta real | Obligatoria | Uso |
|---|---|---|---|
| Curados | `out/effector_curated/effector_curated.tsv` | una de las tres | filas `curated_reference`; pueden ser de catálogo |
| Ortología | `out/effector_orthology/<genoma>/tf_effector_orthology.tsv` | una de las tres | filas `ortholog_candidate` |
| Contexto | `out/effector_context/<genoma>/tf_effector_context.tsv` | una de las tres | filas `context_candidate` |
| Estructura | `out/effector_structure/<genoma>/tf_effector_structure.tsv` | no | **no implementado** en Fase 1; si existe se declara y se ignora |
| Regulón local | `data/regulation/<genoma>/regulon.json` | no | lista local de TF para enlazar filas de catálogo |

Las tres primeras usan el contrato canónico de 22 columnas. Si falta una, el
consenso se construye con las disponibles y lo declara en `summary.json`. Si no
hay ninguna, `run()` falla con un error explícito; no devuelve una tabla vacía
como si hubiera comprobado algo.

## Salidas

```text
out/effector_consensus/<genoma>/tf_effector_edges.tsv
out/effector_consensus/<genoma>/tf_effector_conflicts.tsv
out/effector_consensus/<genoma>/summary.json
```

`tf_effector_edges.tsv` usa las 22 columnas canónicas y añade `source_labels`:

```text
genome, tf, reference_tf, organism, source_taxon, effector, effector_type,
ion, condition, sign, mechanism, source, pmid, identity, coverage, evalue,
evidence, claim_level, status, n_sources, sources, conflict, source_labels
```

`tf_effector_conflicts.tsv` conserva la discrepancia:

```text
genome, tf, chosen_effector, chosen_claim_level,
alternative_effector, alternative_claim_level, conflict_type,
source, sources, source_labels, n_sources, details, evidence
```

`conflict_type` puede ser `different_effector`, `different_sign`,
`different_effector_type`, `different_ion`, `different_condition`,
`input_conflict` o `tie_at_best_level`.

`summary.json` declara `n_tfs`, `n_rows`, `n_consensus`, `n_conflict`,
`n_no_data`, `n_not_checked`, `n_conflict_records`, conteos por nivel/fuente y
tipo de conflicto, disponibilidad de cada entrada y advertencias.

## Opciones

| Opción | Default | Qué hace |
|---|---|---|
| `include_no_data` | `true` | emite `no_data`/`not_checked` por TF sin efector |
| `strict_attributes` | `true` | marca conflicto si signo/tipo/ion/condición difieren para el mismo efector |

## Cómo se ejecuta

Desde la GUI, sobre un genoma con las salidas de la Fase 1. Desde Python:

```python
from pathlib import Path
from modules import get
from modules.base import RunContext

mod = get("effector_consensus")
ctx = RunContext(Path("data"), Path("out"), mod.defaults())
res = mod.run(ctx, "GCF_000010305.1_ASM1030v1")
print(res.ok, res.error, res.metrics)
```

Autoprueba sin red ni datos reales:

```bash
python -m modules --describe effector_consensus
python -m modules --selftest effector_consensus
```

## Límites

- **Consenso no es efector demostrado.** Es una agregación reproducible de
  fuentes, con prioridad y conflictos visibles.
- Un efector curado en otra especie no demuestra el mismo efector local.
- Un ortólogo no garantiza la misma función ni el mismo efector.
- El contexto de ruta no demuestra unión ni mecanismo.
- `structural_candidate` no está implementado: la Fase 1 no lee estructuras.
- La prioridad es una regla del proyecto, no una probabilidad calibrada.
- No hay gold universal TF→efector: el benchmark es `partial`/`no_gold` y no se
  reporta F1.
- Si una fuente de entrada omite un TF, el consenso no puede saber si el TF no
  existe o si esa fuente no lo cubrió.

## Herramientas y bases de datos

| Recurso | Uso en este módulo | Licencia / crédito |
|---|---|---|
| `effector_curated` | publica filas curadas de PRODORIC y RegulonDB GT | ver ficha y [`CREDITOS.md`](../../CREDITOS.md) |
| `effector_orthology` | transferencia por ortología desde PRODORIC | ver ficha y créditos |
| `effector_context` | contexto de operón/ruta | ver ficha y créditos |
| **PRODORIC** | origen de los efectores curados/ortólogos | CC BY-NC 4.0; uso académico; [PRODORIC](https://www.prodoric.de/) |
| **RegulonDB** | GT opcional de *E. coli* K-12 | ver [`DATA_NOTICE.md`](../../DATA_NOTICE.md) |
| **KEGG / Rhea / UniProt** | rutas, reacciones y accesiones del contexto | KEGG: suscripción; Rhea: CC BY 4.0; UniProt: CC BY 4.0 |

El módulo no descarga ni redistribuye ninguna base. Créditos completos:
[`CREDITOS.md`](../../CREDITOS.md).

## Benchmark

**Estado:** `partial` · **Gold:** `no_gold` · **Métrica:** cobertura y número de
conflictos, no F1.

No hay una verdad de referencia universal TF→efector. El módulo informa cuántos
TF tienen consenso, cuántos están en conflicto y cuántos quedan sin datos. Las
pruebas [`tests/test_effector_consensus.py`](../../tests/test_effector_consensus.py)
son sintéticas, sin red y sin datos reales.

## Documentación relacionada

- [Contexto y consenso de efectores](../../docs/EFFECTOR_CONTEXT_CONSENSUS.md)
- [Fase 1 de efectores](../../docs/EFFECTOR_PHASE1.md)
- [Contrato canónico](../../docs/EFFECTOR_CONTEXT_CONSENSUS.md#3-contrato-canónico)
- [Efectores curados](../effector_curated/README.md)
- [Efectores por ortología](../effector_orthology/README.md)
- [Módulos](../README.md)
- [Créditos](../../CREDITOS.md)

<!-- auto:contract:start -->

## Contrato del módulo (generado)

> Generado por `tools/modules/docgen.py` a partir de `module.py`, `modules/artifacts.py`, `provenance/sources.tsv` y `benchmarks/registry.tsv`.
> No editar a mano: edita el contrato y ejecuta `python3 tools/modules/docgen.py --write`.

| Campo | Valor |
|---|---|
| `id` | `effector_consensus` |
| `name` | Consenso de efectores |
| `version` | `0.1.0` |
| `scope` | `catalog_species` — especie activa + catálogo del proyecto. |
| `modes` | `species` (Especie) |
| `input_kind` | `genome` — id del genoma activo (lo elige la GUI). |
| `deliverable` | `effector_consensus` |
| `experimental` | no |
| `gpu` | no |

### Entradas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `effector_curated` | `out/<módulo>/<genoma>/ (id lógico)` | entrada lógica sin `ArtifactSpec` (deuda declarada). |
| `tf_effector_orthology` | `out/<módulo>/<genoma>/ (id lógico)` | entrada lógica sin `ArtifactSpec` (deuda declarada). |
| `tf_effector_context` | `out/<módulo>/<genoma>/ (id lógico)` | entrada lógica sin `ArtifactSpec` (deuda declarada). |
| `tf_effector_structure` | `out/<módulo>/<genoma>/ (id lógico)` | entrada lógica sin `ArtifactSpec` (deuda declarada). |
| `regulon` | `data/regulation/{genome}/regulon.json` | Regulón TF–operón con aristas y evidencia; lo produce ``regulon``. |

### Salidas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `effector_consensus` | `out/effector_consensus/<genoma>/tf_effector_edges.tsv` | salida lógica bajo `out_root` (sin `ArtifactSpec`). |

- **Principal** (`deliverable`): `effector_consensus`.
- **Carpeta de ejecución**: `out/effector_consensus/<genoma>/` (o `out/effector_consensus/` si la salida no es por genoma).
- **Manifiesto**: cada ejecución deja `run_manifest.json` con el contrato, las opciones, las entradas, las salidas, las métricas y los créditos (ver `modules/store.py`).

### Créditos

- **KEGG** (`SRC:kegg`) — efectores curados y rutas (decorador `@credit`) · [https://www.kegg.jp/](https://www.kegg.jp/)
- **PRODORIC** (`SRC:prodoric`) — efectores curados y rutas (decorador `@credit`) · [https://www.prodoric.de/](https://www.prodoric.de/)
- **RegulonDB** (`SRC:regulondb`) — efectores curados y rutas (decorador `@credit`) · [https://regulondb.ccg.unam.mx/](https://regulondb.ccg.unam.mx/)
- **Rhea** (`SRC:rhea`) — reacciones y anotación (decorador `@credit`) · [https://www.rhea-db.org/](https://www.rhea-db.org/)
- **UniProt / Swiss-Prot** (`SRC:uniprot`) — reacciones y anotación (decorador `@credit`) · [https://www.uniprot.org/](https://www.uniprot.org/)

### Benchmark

| Estado | Dataset | Métrica | Valor | Fuente |
|---|---|---|---|---|
| partial | curado+ortología+contexto | consenso/conflicto | K-12 63 consensus/73 conflict; no gold | `docs/EFFECTOR_PHASE1_RESULTS.md` |

### GUI

- Autodescubierto en la página **Módulos** (`modules/registry.py`); no hay registro central que editar.
- **2 opciones**: `include_no_data`, `strict_attributes`.
- Botón de ejecución: «Construir consenso de efectores»; `input_kind=genome`.

### Enlaces

- [`module.py`](module.py) — contrato y ejecución.
- [`docs/MODULE_CONTRACT.md`](../../docs/MODULE_CONTRACT.md) — plantilla y ciclo de vida de un módulo.
- [`docs/MODULE_REGISTRY.md`](../../docs/MODULE_REGISTRY.md) — registro generado (contrato + DAG).
- [`docs/CREDITS_MODULES.md`](../../docs/CREDITS_MODULES.md) — créditos por módulo y cobertura.
- [`provenance/sources.tsv`](../../provenance/sources.tsv) — registro de fuentes.

<!-- auto:contract:end -->
