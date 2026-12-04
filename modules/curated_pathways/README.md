# Rutas curadas por especie (`curated_pathways`)

> **Última modificación:** 2026-11-29
> **Tipo:** módulo GUI · **Orden:** 92 · **Categoría:** metabolismo
> **Fuente de verdad del comportamiento:** [`module.py`](module.py) y
> [`docs/CURATED_PATHWAYS_METHOD.md`](../../docs/CURATED_PATHWAYS_METHOD.md).

## Qué hace

Reconstruye, para **un genoma**, los pasos de rutas P1/P2/P3 que están en la
plantilla curada del proyecto:

```text
data/metabolism/targets/targets.tsv
  target_id, map_id, pathway, target, tier, priority, rhea, ec
        │
        ▼
proteoma del genoma + genes.tsv (si existe)
        │
        ├─ EC anotada directamente
        ├─ accesión UniProt → Rhea
        └─ DIAMOND opcional → Swiss-Prot → Rhea
        │
        ▼
un candidato por paso, o un estado explícito de falta de evidencia
```

No copia el genoma de K-12 ni de otra referencia universal. La plantilla define
**qué pasos mirar**; el proteoma del genoma define **qué evidencia hay**. Si no
hay evidencia, el paso queda vacío y declarado.

## Regla de autopoiesis

Estas reglas son parte del contrato, no notas opcionales:

- **`no_homolog` ≠ ausencia.** Significa “no hubo hit con la referencia
  disponible”, no que el gen no exista. Puede estar sin anotar, ser divergente,
  estar en un plásmido no incluido o faltar en Swiss-Prot.
- **`partial` ≠ ruta funcional.** Un hit débil o un paso aislado no demuestra
  que la ruta funcione. Tampoco lo demuestra una ruta `complete`: faltan flujo,
  regulación, termodinámica y validación experimental.
- **No hay gap filling.** No se rellena una brecha con una enzima de otra
  especie, con una reacción parecida ni con una regla universal.
- **No hay K-12 universal.** El módulo no lee un genoma de referencia para
  completar el genoma consultado. K-12 solo podría aparecer como un genoma
  consultado más, nunca como plantilla implícita.
- **`not_checked` es distinto de `no_homolog`.** Si falta DIAMOND, la base o el
  mapa Rhea, el paso no se comprobó; no se convierte en ausencia.

Una ruta completa es una **hipótesis de presencia de enzimas**, no una prueba de
metabolismo activo.

## Entradas

| Entrada | Obligatoria | Formato real | Uso |
|---|---|---|---|
| `data/metabolism/targets/targets.tsv` | sí | TSV con `target_id`, `map_id`, `pathway`, `target`, `tier`, `priority`, `rhea`, `ec` | plantillas P1/P2/P3; `rhea` y `ec` pueden ser listas separadas por `;` |
| `data/annotations_ab_initio/<genoma>/proteins.faa` | sí | FASTA de proteínas | proteoma consultado; EC en la cabecera si existe |
| `data/regulation/<genoma>/genes.tsv` | no | TSV; se usan `gene_id`, `locus_tag`, `protein_id` (si existe), `ec`, `acc` | EC directa y accesión UniProt |
| `data/metabolism/rhea2uniprot_sprot.tsv` | no | `RHEA_ID`, `DIRECTION`, `MASTER_ID`, `ID` | Rhea → accesión Swiss-Prot |
| `data/db/swissprot.dmnd` | no | base DIAMOND | homología opcional |
| DIAMOND en `PATH` | no | binario `diamond` | solo se ejecuta si existe |

`targets.tsv` no declara taxón de plantilla en la versión actual. El campo
`template_taxon` sale como `taxon_not_annotated`; si una plantilla futura añade
`template_taxon` o `taxon`, se propaga sin inventar procedencia. Esto evita
presentar una plantilla curada como si fuera un genoma de referencia.

## Cómo se mapea un paso

El orden es deliberado y **no se salta a homología** si ya hay anotación
directa:

1. **EC directa.** Se busca la EC del paso en la columna `ec` de `genes.tsv` y
   en la cabecera FASTA (`[EC:...]`, `EC=...`). El enlace gen–proteína es por
   identificador exacto (`gene_id` o `locus_tag`); no se inventa por posición.
2. **Rhea directa por accesión.** Si `genes.tsv` trae `acc`, se consulta el mapa
   `rhea2uniprot_sprot.tsv`. Solo cuenta una accesión que aparezca para una Rhea
   del paso.
3. **DIAMOND opcional.** Si hay binario, `swissprot.dmnd` y mapa Rhea, se busca
   el proteoma contra Swiss-Prot. Un hit se transfiere a una Rhea del paso solo
   por la accesión del sujeto. Se exige `identity >= min_identity` y
   `coverage >= min_coverage` para `complete`; por debajo queda `partial`.
4. **Sin comprobación.** Si no hay DIAMOND, base o mapa, el paso queda
   `not_checked`. Si hay referencias para todas las Rhea del paso y no hay hit,
   queda `no_homolog`. Si alguna Rhea del paso no tiene referencias, se marca
   `not_checked` con `reference_gap`, no `no_homolog`.

La EC **no se transfiere por homología**: DIAMOND se usa para llegar a una
accesión y el mapa Rhea decide si esa accesión corresponde al paso. Así se evita
una cadena de inferencias sin control.

## Salidas

```text
out/curated_pathways/<genoma>/curated_pathways.tsv
out/curated_pathways/<genoma>/pathway_summary.tsv
out/curated_pathways/<genoma>/run.json
```

`curated_pathways.tsv` tiene exactamente estas columnas:

```text
genome, pathway_id, pathway, target_id, target, priority,
step_ec, step_rhea, candidate_gene, candidate_protein,
identity, coverage, template_taxon, status, evidence, source
```

- `step_ec` y `step_rhea` conservan la lista curada, separada por `;`.
- `candidate_gene` queda vacío si no hay enlace exacto con `genes.tsv`.
- `identity` y `coverage` son `-` en evidencia directa y numéricos en DIAMOND.
- `status` es `complete`, `partial`, `no_homolog` o `not_checked`.
- `evidence` declara el método y los identificadores usados; `source` declara
  las tablas/binarios de procedencia.

`pathway_summary.tsv` agrega por ruta:

```text
genome, pathway_id, pathway, n_steps, n_complete, n_partial,
n_missing, coverage_fraction, status, n_no_homolog, n_not_checked
```

Definiciones:

```text
n_missing          = n_steps - n_complete - n_partial
                   = n_no_homolog + n_not_checked
coverage_fraction  = n_complete / n_steps      (estricto)
```

`coverage_fraction` **no** suma los `partial`: un hit débil no cubre la ruta.
Estados de ruta:

| Estado | Condición |
|---|---|
| `complete` | todos los pasos `complete` |
| `partial` | al menos un `complete` o `partial`, pero no todos completos |
| `no_homolog` | ningún `complete`/`partial`, todos `no_homolog` |
| `not_checked` | no se comprobó ningún paso, o hay pasos sin comprobar |

`run.json` guarda genoma, rutas de entrada, parámetros, estado de DIAMOND,
conteos y las reglas aplicadas. No guarda secuencias.

## API

```python
from modules.curated_pathways.module import MODULE

MODULE.status_fn(data_root)          # ModuleStatus
MODULE.run_fn(ctx, genome)           # ModuleResult
MODULE.selftest_fn()                 # str, rápido y sin datos del proyecto
```

- `status_fn(data_root)` comprueba que existan `targets.tsv` y al menos un
  proteoma. DIAMOND, `swissprot.dmnd` y el mapa Rhea se informan en `detail`
  pero **no bloquean** el módulo.
- `run_fn(ctx, genome)` acepta `genome=None` si hay un único proteoma. Escribe
  las tres salidas y devuelve `outputs` con `steps`/`pathways`/`run` y los
  alias `tsv`/`summary`/`curated_pathways`.
- `selftest_fn()` usa un TSV/FASTA temporal mínimo, sin red y sin DIAMOND.

## Opciones

| Opción | Default | Rango | Qué controla |
|---|---:|---|---|
| `min_identity` | `30.0` | 0–100 % | identidad mínima para aceptar un hit DIAMOND |
| `min_coverage` | `0.70` | 0–1 | fracción de la proteína consultada cubierta por el alineamiento |
| `require_template` | `true` | bool | sin plantillas P1/P2/P3 no se inventan pasos; con `false` escribe salida vacía |
| `max_steps` | `0` | 0–10000 | limita pasos; `0` = todos; el resumen refleja el subconjunto |
| `threads` | `4` | 1–64 | hilos de DIAMOND; se ignoran si no hay binario |

Los pasos se ordenan por prioridad (P1, P2, P3), `map_id` y orden de la
plantilla. `max_steps` se aplica después de ordenar.

## Herramientas y bases de datos

| Recurso | Uso | Licencia | Crédito |
|---|---|---|---|
| **KEGG** (identificadores `map#####` y nombres de ruta en la plantilla) | referencia de rutas en la curaduría del proyecto | uso académico; no se redistribuye | [Kanehisa et al. 2023](https://doi.org/10.1093/nar/gkac963) |
| **Rhea** | reacciones y mapeo Rhea → UniProt | CC BY 4.0 | [Bansal et al. 2022](https://doi.org/10.1093/nar/gkab1016) |
| **UniProt / Swiss-Prot** | accesiones y proteínas curadas | CC BY 4.0 | [UniProt 2025](https://doi.org/10.1093/nar/gkae1010) |
| **DIAMOND** | homología opcional | GPL-3.0 | [Buchfink et al. 2021](https://doi.org/10.1038/s41592-021-01101-x) |
| **NCBI RefSeq / GenBank** | proteomas y metadatos de los genomas consultados | dominio público (NCBI) | [RefSeq](https://www.ncbi.nlm.nih.gov/refseq/) |

El proyecto **no redistribuye** KEGG, MetaCyc ni BRENDA. Los créditos completos,
la procedencia y las licencias de datos están en
[`CREDITOS.md`](../../CREDITOS.md); las limitaciones de uso, en
[`DATA_NOTICE.md`](../../DATA_NOTICE.md).

## Cómo se ejecuta

```bash
# Autoprueba rápida, sin red y sin DIAMOND
python -m modules --selftest curated_pathways

# Desde la GUI: Módulos → Rutas curadas por especie → Reconstruir
```

Para un genoma concreto, el pipeline usa el proteoma ya anotado. Si no hay
`genes.tsv`, el módulo sigue: sólo pierde EC de genes y accesiones UniProt.

## Benchmark

**Estado:** `partial` · **Dataset:** plantillas P1/P2/P3 + proteomas del
proyecto · **Métrica:** pasos completos / pasos curados · **Gold:**
`no_gold` por especie.

No existe un gold universal de rutas funcionales para bacterias. La métrica de
cobertura es de **evidencia de enzimas**, no de metabolismo medido. K-12 no se
usa como gold ni como plantilla universal; comparar contra K-12 solo sería
válido para K-12. Ver
[`docs/CURATED_PATHWAYS_METHOD.md`](../../docs/CURATED_PATHWAYS_METHOD.md) y el
registro [`benchmarks/registry.tsv`](../../benchmarks/registry.tsv).

## Límites

- La plantilla actual tiene 17 pasos P1/P2; el código acepta P3, pero no hay
  filas P3 en `targets.tsv`.
- `complete` no implica flujo metabólico, regulación ni dirección
  termodinámica.
- La anotación EC de `genes.tsv` puede ser predictiva; el módulo la conserva
  como evidencia directa, no como medición.
- El enlace gen–proteína exige identificadores exactos. Si una tabla usa
  identificadores incompatibles, se pierde la vía directa; no se empareja por
  posición.
- DIAMOND contra Swiss-Prot hereda sus sesgos: sobrerrepresentación de
  proteínas modelo y cobertura desigual de linajes.
- Un `not_checked` es una deuda de datos, no un resultado negativo.
- El campo `template_taxon` está sin anotar en la plantilla actual; la
  procedencia taxonómica no se inventa.
- No se ejecuta DIAMOND si falta el binario, la base o el mapa Rhea.
- El artefacto lógico `curated_pathways` está registrado en
  `modules/artifacts.py` como
  `metabolism/curated_pathways/{genome}/curated_pathway_steps.tsv`. La
  ejecución de la GUI escribe las tablas en `out/curated_pathways/<genoma>/`,
  igual que el resto de módulos; la ruta del artefacto es el contrato del DAG.

## Documentación relacionada

- [Método detallado](../../docs/CURATED_PATHWAYS_METHOD.md)
- [Modelo de estado de ruta](../../docs/PATHWAY_STATE_MODEL.md)
- [Autopoiesis](../../docs/AUTOPOIESIS.md)
- [Módulos](../README.md)
- [Créditos](../../CREDITOS.md)

<!-- auto:contract:start -->

## Contrato del módulo (generado)

> Generado por `tools/modules/docgen.py` a partir de `module.py`, `modules/artifacts.py`, `provenance/sources.tsv` y `benchmarks/registry.tsv`.
> No editar a mano: edita el contrato y ejecuta `python3 tools/modules/docgen.py --write`.

| Campo | Valor |
|---|---|
| `id` | `curated_pathways` |
| `name` | Rutas curadas por especie |
| `version` | `0.1.0` |
| `scope` | `catalog_species` — especie activa + catálogo del proyecto. |
| `modes` | `species` (Especie) |
| `input_kind` | `genome` — id del genoma activo (lo elige la GUI). |
| `deliverable` | `curated_pathways` |
| `experimental` | no |
| `gpu` | no |

### Entradas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `proteins` | `data/annotations_ab_initio/{genome}/proteins.faa` | Proteoma derivado de la anotación. |
| `target_catalog` | `data/metabolism/targets/targets.tsv` | Catálogo curado P1/P2/P3 de targets esenciales. |

### Salidas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `curated_pathways` | `data/metabolism/curated_pathways/{genome}/curated_pathway_steps.tsv` | Pasos de rutas curadas P1/P2/P3 evaluados por genoma. |

- **Principal** (`deliverable`): `curated_pathways`.
- **Carpeta de ejecución**: `out/curated_pathways/<genoma>/` (o `out/curated_pathways/` si la salida no es por genoma).
- **Manifiesto**: cada ejecución deja `run_manifest.json` con el contrato, las opciones, las entradas, las salidas, las métricas y los créditos (ver `modules/store.py`).

### Créditos

- **DIAMOND** (`SRC:diamond`) — homología y genomas (decorador `@credit`) · [https://github.com/bbuchfink/diamond](https://github.com/bbuchfink/diamond)
- **KEGG** (`SRC:kegg`) — rutas y anotación (decorador `@credit`) · [https://www.kegg.jp/](https://www.kegg.jp/)
- **NCBI RefSeq / GenBank** (`SRC:ncbi`) — homología y genomas (decorador `@credit`) · [https://www.ncbi.nlm.nih.gov/](https://www.ncbi.nlm.nih.gov/)
- **Rhea** (`SRC:rhea`) — rutas y anotación (decorador `@credit`) · [https://www.rhea-db.org/](https://www.rhea-db.org/)
- **UniProt / Swiss-Prot** (`SRC:uniprot`) — rutas y anotación (decorador `@credit`) · [https://www.uniprot.org/](https://www.uniprot.org/)

### Benchmark

| Estado | Dataset | Métrica | Valor | Fuente |
|---|---|---|---|---|
| partial | GCF_000010305 + plantillas P1/P2/P3 | estado de ruta por especie | 17 pasos; 12 complete; 5 no_homolog; cobertura 0,7059 | `docs/CURATED_PATHWAYS_COVERAGE.md` |

### GUI

- Autodescubierto en la página **Módulos** (`modules/registry.py`); no hay registro central que editar.
- **5 opciones**: `min_identity`, `min_coverage`, `require_template`, `max_steps`, `threads`.
- Botón de ejecución: «Reconstruir rutas curadas»; `input_kind=genome`.

### Enlaces

- [`module.py`](module.py) — contrato y ejecución.
- [`docs/MODULE_CONTRACT.md`](../../docs/MODULE_CONTRACT.md) — plantilla y ciclo de vida de un módulo.
- [`docs/MODULE_REGISTRY.md`](../../docs/MODULE_REGISTRY.md) — registro generado (contrato + DAG).
- [`docs/CREDITS_MODULES.md`](../../docs/CREDITS_MODULES.md) — créditos por módulo y cobertura.
- [`provenance/sources.tsv`](../../provenance/sources.tsv) — registro de fuentes.

<!-- auto:contract:end -->
