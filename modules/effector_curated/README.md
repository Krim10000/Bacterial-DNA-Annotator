# Efectores TF curados (`effector_curated`)

> **Última modificación:** 2026-11-29
> **Tipo:** módulo GUI · **Orden:** 37 · **Categoría:** regulación
> **Alcance:** `catalog` · **Modos:** `catalog`
> **Fuente de verdad del comportamiento:** [`module.py`](module.py),
> [`tests/test_effector_curated.py`](../../tests/test_effector_curated.py) y
> [`docs/EFFECTOR_CURATED_ORTHOLOGY.md`](../../docs/EFFECTOR_CURATED_ORTHOLOGY.md).

## Qué hace

Publica la tabla **curada** de efectores de factores de transcripción que ya
existe en el proyecto. No infiere efectores para un genoma, no ejecuta
homología y no completa filas ausentes.

```text
data/metabolism/effectors_prodoric.tsv ──┐
                                         ├─ normalizar ─ deduplicar ─► TSV canónico
data/regulondb/gt/gt_tfs.tsv (opcional) ─┘                              + summary.json
```

Cada fila declara:

```text
claim_level = curated_reference
status      = curated_reference
genome      = __catalog__   (o all, si se pide)
```

`curated_reference` significa “esta fila estaba en una fuente curada”. **No**
significa que el proyecto la haya curado localmente, ni que el lazo esté
demostrado en un genoma consultado.

## Entradas

| Entrada | Obligatoria | Formato real | Uso |
|---|---|---|---|
| `data/metabolism/effectors_prodoric.tsv` | sí | TSV `source, organism, tf, mx, effector_type, effector, condition, regulation, protein, references` | tabla base de PRODORIC |
| `data/regulondb/gt/gt_tfs.tsv` | no | TSV `tf_id, name, gene, bnumber, active_conformation, effector` | fuente curada adicional de RegulonDB GT |

RegulonDB GT es *E. coli* K-12. Para poder deduplicar contra PRODORIC (que
declara `Escherichia coli`), la fila se publica con `organism = Escherichia
coli`; no se inventa un taxón ni un genoma. El `tf_id`, `gene` y `bnumber` se
conservan en `evidence`.

## Normalización

- **Limpieza:** se quitan etiquetas HTML y entidades (`Zn<SUP>2+</SUP>` →
  `Zn2+`, `&beta;` → `β`) y se colapsan espacios.
- **TF:** la clave de deduplicación usa solo alfanuméricos y minúsculas
  (`Fnr`, `FNR` y `fnr` son el mismo TF). La grafía de la fuente se conserva en
  la columna `tf`.
- **Signo:** `activated` → `+`; `repressed` → `-`; cualquier otro valor queda
  vacío. En RegulonDB GT se interpreta `active_conformation`; `dual regulator`
  no fija signo.
- **Ion:** solo se rellena si el efector **completo** es una especie iónica
  (`Na+`, `Zn2+`, `Fe2+`, `Cu+`, …). “sodium nitrate” no es un ion.
- **Tipo:** se conserva el tipo declarado por la fuente
  (`metabolite`/`condition`/`protein`). RegulonDB GT no declara tipo: queda
  vacío salvo que el efector sea un ion literal, en cuyo caso es `ion`.
- **PMID:** solo se promueven referencias con forma de PMID (6–9 dígitos o
  `PMID:...`). Las referencias cortas de PRODORIC (`1;2;3`) son índices de su
  propia matriz y quedan en `evidence`, no en `pmid`.
- **`mechanism`:** queda vacío. La fuente no lo declara y el módulo no lo
  inventa; el campo `protein` de PRODORIC se conserva en `evidence`.

### Deduplicación

Clave: `(organism, tf, effector, condition)`, sin distinguir mayúsculas.

- Se conserva una fila representante (PRODORIC antes que RegulonDB).
- `n_sources` cuenta fuentes distintas; `sources` las lista separadas por `;`.
- Si las fuentes discrepan en el signo, `sign` queda vacío y
  `conflict = sign:+|-`. No se elige un lado.
- Si discrepan en `effector_type`, se registra en `conflict`, pero no se
  reclasifica la evidencia.
- `evidence` agrega la procedencia de cada fuente:
  `PRODORIC[matrix_mx=4;regulation=repressed;references=1;2] |
  RegulonDB[gt_tf_id=...;active_conformation=...]`.

Deduplicar **no** es borrar: `n_sources`, `sources` y `conflict` conservan la
procedencia y la discrepancia.

## Salidas

```text
out/effector_curated/effector_curated.tsv
out/effector_curated/summary.json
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
| `genome` | `__catalog__` o `all`; nunca un genoma local inventado |
| `tf` | TF de la fuente curada |
| `reference_tf` | igual a `tf`: la fila **es** la referencia |
| `organism` | organismo declarado por la fuente |
| `source_taxon` | igual a `organism`; no se inventa taxonomía |
| `effector` | metabolito, condición o proteína curada |
| `effector_type` | `metabolite`, `condition`, `protein` o `ion` |
| `ion` | solo si el efector completo es un ion literal |
| `condition` | condición declarada por la fuente |
| `sign` | `+`, `-` o vacío si no se declara o hay conflicto |
| `mechanism` | vacío: la fuente no lo declara |
| `source` | fuente representante (`PRODORIC` o `RegulonDB`) |
| `pmid` | solo PMID con forma verificable; normalmente vacío |
| `identity`, `coverage`, `evalue` | vacíos: no hay alineamiento |
| `evidence` | método, matriz/GT, regulación, proteína y referencias |
| `claim_level` | `curated_reference` |
| `status` | `curated_reference` |
| `n_sources` | fuentes distintas que apoyan la fila |
| `sources` | todas las fuentes, separadas por `;` |
| `conflict` | discrepancias conservadas (`sign:+|-`, `effector_type:...`) |

`summary.json` registra rutas de entrada, parámetros, conteos
(`n_rows`, `n_duplicates_removed`, `n_multi_source`, `n_conflict`, `n_ion`,
`n_pmid`, por fuente/tipo/signo), reglas, advertencias y limitaciones.

## API

```python
from modules.effector_curated.module import MODULE

MODULE.status_fn(data_root)          # ModuleStatus
MODULE.run_fn(ctx, None)             # ModuleResult; no usa especie activa
MODULE.selftest_fn()                 # str, rápido, sin red
```

- `status_fn(data_root)` exige `effectors_prodoric.tsv`; RegulonDB GT solo se
  informa en `detail` y no bloquea.
- `run_fn(ctx, inputs)` ignora la especie activa y escribe las dos salidas.
  `outputs` expone `tsv`, `table`, `effector_curated`, `summary` y
  `summary_json`.
- `selftest_fn()` construye tablas temporales mínimas y prueba deduplicación,
  iones, signo y contrato, sin leer `data/`.

## Opciones

| Opción | Default | Qué controla |
|---|---|---|
| `include_regulondb` | `true` | añade `gt_tfs.tsv` si existe; si no existe, solo PRODORIC |
| `genome_label` | `__catalog__` | etiqueta de las filas de catálogo: `__catalog__` o `all` |
| `parse_ions` | `true` | rellena `ion` solo cuando el efector completo es un ion literal |

## Herramientas y bases de datos

| Recurso | Uso | Licencia | Crédito |
|---|---|---|---|
| **PRODORIC** | tabla curada de efectores TF | CC BY-NC 4.0; uso académico, no comercial | [PRODORIC](https://www.prodoric.de/) · [Münch et al. 2003](https://doi.org/10.1093/nar/gkg037) |
| **RegulonDB GT** | efectores de TF de *E. coli* K-12 | académico, no comercial; no se redistribuye | [Tierrafría et al. 2022](https://doi.org/10.1093/nar/gkab1050) |
| **Python estándar** (`csv`, `json`, `re`, `html`) | lectura, normalización y escritura | PSF | — |

El proyecto **no redistribuye** PRODORIC ni RegulonDB. La tabla de PRODORIC se
regenera desde su API con
[`scripts/validation/120_curate_prodoric_effectors.py`](../../scripts/validation/120_curate_prodoric_effectors.py).
Créditos completos y licencias:
[`CREDITOS.md`](../../CREDITOS.md); limitaciones de datos:
[`DATA_NOTICE.md`](../../DATA_NOTICE.md).

## Benchmark

**Estado:** `partial` · **Gold:** `no_gold`.

No existe un gold universal de TF→efector. PRODORIC y RegulonDB GT son
referencias curadas por especie, no una verdad independiente para un genoma
nuevo. Este módulo no reporta precisión: publica cobertura de la tabla curada,
deduplicación, multi-fuente y conflictos.

El módulo **no** está inscrito en `benchmarks/registry.tsv` en esta entrega
(no se modifican archivos existentes). Ver
[`docs/EFFECTOR_CURATED_ORTHOLOGY.md`](../../docs/EFFECTOR_CURATED_ORTHOLOGY.md).

## Límites

- **No es curación local.** Publica lo que ya estaba curado en PRODORIC o
  RegulonDB GT.
- **No asigna un genoma.** Las filas de catálogo no se copian a un genoma
  consultado; ese enlace lo hace un módulo de ortología/consenso.
- **No demuestra el lazo.** Un efector curado en otra especie no prueba que el
  TF regule un operón concreto en el genoma de interés.
- **`condition` no es un metabolito.** “Hypoxia”, “Oxygen” y similares se
  conservan como condición; no se convierten en moléculas.
- **`protein` no se convierte en mecanismo.** El nombre de la proteína efectora
  queda en `evidence`; `mechanism` no se inventa.
- **RegulonDB GT es *E. coli* K-12.** El `organism` se publica a nivel de
  especie para poder deduplicar; no se afirma que aplique a otra cepa.
- **Referencias cortas ≠ PMID.** No se promueven sin comprobación.
- **Sin DIAMOND.** No se ejecuta ni se usan identidades: `identity`,
  `coverage` y `evalue` quedan vacíos.
- La tabla de PRODORIC puede contener efectores genéricos o condiciones; el
  módulo no los depura biológicamente.

## Cómo se ejecuta

```bash
# Autoprueba rápida, sin red y sin datos del proyecto
python -m modules --selftest effector_curated

# Desde la GUI: Módulos → Efectores TF curados → Publicar efectores curados
```

No requiere especie activa. Escribe en `out/effector_curated/`.

## Documentación relacionada

- [Fase 1 de efectores](../../docs/EFFECTOR_PHASE1.md)
- [Método y contrato de los dos módulos](../../docs/EFFECTOR_CURATED_ORTHOLOGY.md)
- [Efectores PRODORIC](../../docs/PRODORIC_EFFECTORS.md)
- [Módulos](../README.md)
- [Créditos](../../CREDITOS.md)

<!-- auto:contract:start -->

## Contrato del módulo (generado)

> Generado por `tools/modules/docgen.py` a partir de `module.py`, `modules/artifacts.py`, `provenance/sources.tsv` y `benchmarks/registry.tsv`.
> No editar a mano: edita el contrato y ejecuta `python3 tools/modules/docgen.py --write`.

| Campo | Valor |
|---|---|
| `id` | `effector_curated` |
| `name` | Efectores TF curados |
| `version` | `0.1.0` |
| `scope` | `catalog` — solo catálogo precalculado; no usa especie activa. |
| `modes` | `catalog` (Catálogo) |
| `input_kind` | `None` — sin entrada de archivo: lee catálogo/proyecto o recibe `None`. |
| `deliverable` | `effector_curated` |
| `experimental` | no |
| `gpu` | no |

### Entradas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `regulondb_gt` | `data/regulondb/gt/gt_operons.tsv` | Verdad curada de operones de RegulonDB (K-12). |
| `prodoric_effectors` | `out/<módulo>/<genoma>/ (id lógico)` | entrada lógica sin `ArtifactSpec` (deuda declarada). |

### Salidas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `effector_curated` | `out/<módulo>/<genoma>/ (id lógico)` | artefacto lógico sin `ArtifactSpec`; deuda declarada en `modules/artifacts.py`. |

- **Principal** (`deliverable`): `effector_curated`.
- **Carpeta de ejecución**: `out/effector_curated/<genoma>/` (o `out/effector_curated/` si la salida no es por genoma).
- **Manifiesto**: cada ejecución deja `run_manifest.json` con el contrato, las opciones, las entradas, las salidas, las métricas y los créditos (ver `modules/store.py`).
- **Deuda de registro**: `effector_curated` son ids lógicos fuera de `data_root`; ver `docs/MODULE_CONTRACT.md`.

### Créditos

- **PRODORIC** (`SRC:prodoric`) — efectores curados (decorador `@credit`) · [https://www.prodoric.de/](https://www.prodoric.de/)
- **RegulonDB** (`SRC:regulondb`) — efectores curados (decorador `@credit`) · [https://regulondb.ccg.unam.mx/](https://regulondb.ccg.unam.mx/)

### Benchmark

| Estado | Dataset | Métrica | Valor | Fuente |
|---|---|---|---|---|
| partial | PRODORIC/RegulonDB | TF→efector curado | 252 filas; 171 TF; 3 conflictos; sin gold | `docs/EFFECTOR_PHASE1_RESULTS.md` |

### GUI

- Autodescubierto en la página **Módulos** (`modules/registry.py`); no hay registro central que editar.
- **3 opciones**: `include_regulondb`, `genome_label`, `parse_ions`.
- Botón de ejecución: «Publicar efectores curados»; `input_kind=None`.

### Enlaces

- [`module.py`](module.py) — contrato y ejecución.
- [`docs/MODULE_CONTRACT.md`](../../docs/MODULE_CONTRACT.md) — plantilla y ciclo de vida de un módulo.
- [`docs/MODULE_REGISTRY.md`](../../docs/MODULE_REGISTRY.md) — registro generado (contrato + DAG).
- [`docs/CREDITS_MODULES.md`](../../docs/CREDITS_MODULES.md) — créditos por módulo y cobertura.
- [`provenance/sources.tsv`](../../provenance/sources.tsv) — registro de fuentes.

<!-- auto:contract:end -->
