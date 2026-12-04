# Efectores TF curados de RegPrecise (`effector_regprecise`)

> **Última modificación:** 2026-11-30
> **Tipo:** módulo GUI · **Orden:** 42 · **Categoría:** regulación
> **Alcance:** `catalog` · **Modos:** `catalog`
> **Fuente de verdad del comportamiento:** [`module.py`](module.py),
> [`tests/test_effector_regprecise.py`](../../tests/test_effector_regprecise.py)
> y [`docs/EFFECTOR_REGPRECISE.md`](../../docs/EFFECTOR_REGPRECISE.md).

## Qué hace

Publica los efectores de factores de transcripción que **RegPrecise ya cura**
para un conjunto de genomas bacterianos. El módulo no infiere efectores, no
ejecuta homología, no completa filas ausentes y no inventa un genoma local.

```text
data/allostery/work/regprecise_effectors.tsv
        │  organismo, genome_id, tf, efector, ruta, fuente
        ▼
normalizar ─ mapear especie ─ separar efectores ─ deduplicar
        │
        ▼
out/effector_regprecise/effector_regprecise.tsv  (contrato canónico, 22 columnas)
out/effector_regprecise/summary.json
```

Cada fila declara:

```text
claim_level = curated_reference
status      = curated_reference
source      = RegPrecise
```

`curated_reference` significa “esta fila estaba en RegPrecise”. **No**
significa que el proyecto la haya curado localmente, ni que el lazo esté
demostrado en un genoma consultado.

## Entradas

| Entrada | Obligatoria | Formato real | Uso |
|---|---|---|---|
| `data/allostery/work/regprecise_effectors.tsv` | sí | TSV `organismo, genome_id, tf, efector, ruta, fuente` | tabla base de RegPrecise |

`genome_id` es el identificador interno de RegPrecise (`genome.jsp?genome_id=`),
**no** un `taxid` de NCBI ni un ensamblado del proyecto. Se conserva en
`evidence` y nunca se usa para asignar la columna `genome`.

La tabla se genera con el script existente
[`scripts/allostery/21_regprecise_effectors.py`](../../scripts/allostery/21_regprecise_effectors.py),
que consulta las páginas públicas de RegPrecise. Este módulo solo lee el TSV.

## Mapa de organismo a genoma

El mapa es **explícito y de especie**. Solo estas especies reciben una etiqueta
de genoma del proyecto:

| Organismo (alias aceptados) | `genome` |
|---|---|
| *Escherichia coli*, *E. coli* | `ecoli_k12` |
| *Bacillus subtilis*, *B. subtilis* | `subtilis` |
| *Pseudomonas aeruginosa*, *P. aeruginosa* | `paeruginosa` |
| *Staphylococcus aureus*, *S. aureus* | `saureus` |
| *Mycobacterium tuberculosis*, *M. tuberculosis* | `mtb_h37rv` |
| *Vibrio cholerae*, *V. cholerae* | `vcholerae` |
| *Clostridioides difficile*, *Clostridium difficile*, *C. difficile* | `cdifficile` |
| cualquier otro organismo | `__catalog__` |

Reglas del mapa:

- Coincidencia por palabras completas sobre el nombre normalizado (sin
  acentos, sin distinguir mayúsculas).
- `genome` se asigna a nivel de **especie**; no se afirma una cepa concreta.
- Lo que no está en la tabla se publica con `genome="__catalog__"`. **No** se
  deduce un genoma por nombre, por `genome_id` ni por homología.
- En la tabla de esta entrega (2026-11-30) hay 19 organismos y ninguno de los
  siete del mapa; por eso las 352 filas publicadas quedan en
  `__catalog__` (K-12: 0, *B. subtilis*: 0). Las pruebas sintéticas cubren el
  mapa completo.

## Normalización

- **Limpieza:** se quitan etiquetas HTML, entidades y espacios repetidos; la
  grafía de `organism` y `tf` se conserva.
- **TF:** la clave de deduplicación usa solo alfanuméricos y minúsculas
  (`Fnr`, `FNR` y `fnr` son el mismo TF). La columna `tf` conserva la grafía de
  la fuente.
- **Efectores múltiples:** RegPrecise enumera algunos efectores con `;` o `|`
  (`Adenine; Guanine`). Por defecto se publica **una fila por efector**; el
  valor original queda en `evidence` como `effector_raw=...`. No se separa por
  comas: `Zinc ion, (Zn2+)` es un único efector.
- **Ion:** se rellena `ion` solo si el texto del efector nombra explícitamente
  una especie con carga: `Zinc ion, (Zn2+)` → `Zn2+`,
  `Cadmium, ion (Cd2+)` → `Cd2+`, `Fe2+` → `Fe2+`. `Molybdate`, `Iron` o una
  frase con varios iones no se convierten en ion.
- **Tipo:** `effector_type=ion` solo cuando `ion` se pudo leer del texto. Para
  el resto queda vacío: RegPrecise no declara el tipo y el módulo no lo
  inventa.
- **Signo, condición y mecanismo:** vacíos. La fuente no los declara; no se
  deducen de la ruta ni del nombre del TF.
- **PMID:** vacío. La tabla de entrada no trae referencias; no se inventan.
- **Alineamiento:** `identity`, `coverage` y `evalue` vacíos: no hay
  alineamiento ni DIAMOND.

### Deduplicación

Clave: `(organism, tf, effector)`, sin distinguir mayúsculas.

- Se conserva una fila representante.
- `n_sources` cuenta fuentes distintas (siempre `1` para esta tabla) y
  `sources` las lista (`RegPrecise`).
- `evidence` une la procedencia de las filas agrupadas; no se borra una ruta
  ni un `genome_id` en silencio.
- `conflict` queda vacío: una única fuente no puede discrepar consigo misma en
  signo o tipo. Las rutas diferentes se conservan en `evidence`.

Deduplicar **no** es borrar: la clave impide publicar dos veces el mismo
`(organism, tf, effector)`, y la evidencia conserva todas las filas de origen.

## Salidas

```text
out/effector_regprecise/effector_regprecise.tsv
out/effector_regprecise/summary.json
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
| `genome` | etiqueta del mapa explícito o `__catalog__`; nunca un genoma inventado |
| `tf` | TF de RegPrecise, grafía original |
| `reference_tf` | igual a `tf`: la fila **es** la referencia |
| `organism` | organismo declarado por RegPrecise |
| `source_taxon` | igual a `organism`; no se inventa taxonomía |
| `effector` | efector curado (o un componente si la fuente enumeraba varios) |
| `effector_type` | `ion` si el texto lo declara con carga; vacío en el resto |
| `ion` | especie iónica explícita (`Zn2+`, `Fe2+`, `Cd2+`, …) |
| `condition` | vacío: la fuente no declara condición |
| `sign` | vacío: la fuente no declara activación/represión |
| `mechanism` | vacío: la fuente no declara mecanismo |
| `source` | `RegPrecise` |
| `pmid` | vacío: la entrada no trae PMID |
| `identity`, `coverage`, `evalue` | vacíos: no hay alineamiento |
| `evidence` | `RegPrecise[...]` con fuente, `genome_id`, ruta, `effector_raw` y mapa |
| `claim_level` | `curated_reference` |
| `status` | `curated_reference` |
| `n_sources` | `1` |
| `sources` | `RegPrecise` |
| `conflict` | vacío |

`summary.json` registra rutas de entrada, parámetros, mapa de especie, conteos
(`n_input_rows`, `n_rows`, `n_duplicates_removed`,
`n_input_multi_effector_rows`, `n_rows_from_multi_effector`, `n_ion`,
`n_mapped_genome`, `n_catalog_genome`, `n_organisms`, `n_tfs`, `n_effectors` y
desgloses por genoma, organismo, tipo y fuente), reglas, advertencias y
limitaciones.

## API

```python
from modules.effector_regprecise.module import (
    MODULE, build, ion_from_effector, map_organism_to_genome, split_effectors,
)

MODULE.status_fn(data_root)          # ModuleStatus
MODULE.run_fn(ctx, None)             # ModuleResult; no usa especie activa
MODULE.selftest_fn()                 # str, rápido, sin red
```

- `status_fn(data_root)` exige
  `data/allostery/work/regprecise_effectors.tsv`; si falta, el módulo no está
  disponible.
- `run_fn(ctx, inputs)` ignora la especie activa y escribe las dos salidas.
  `outputs` expone `tsv`, `table`, `effector_regprecise`, `summary` y
  `summary_json`.
- `build(data_root, out_dir, split_effectors=True, parse_ions=True)` devuelve
  `rows`, `summary`, `metrics`, `tsv` y `summary_path`.
- `map_organism_to_genome("E. coli K-12") == "ecoli_k12"`;
  `map_organism_to_genome("Organismo inventado") == "__catalog__"`.
- `split_effectors("Adenine; Guanine") == ("Adenine", "Guanine")`.
- `ion_from_effector("Zinc ion, (Zn2+)") == "Zn2+"`.
- `selftest_fn()` construye una tabla temporal mínima y prueba mapa, separación
  de efectores, iones, deduplicación y contrato, sin leer `data/`.

## Opciones

| Opción | Default | Qué controla |
|---|---|---|
| `split_effectors` | `true` | publica una fila por efector cuando la fuente enumera varios con `;` o `|`; el valor original queda en `evidence` |
| `parse_ions` | `true` | rellena `ion` y `effector_type=ion` solo cuando el texto declara una especie iónica con carga |

## Herramientas y bases de datos

| Recurso | Uso | Licencia / acceso | Crédito |
|---|---|---|---|
| **RegPrecise** | tabla curada de efectores TF y rutas | datos sin licencia explícita; acceso web para uso académico; el proyecto no redistribuye la base | [RegPrecise](https://regprecise.lbl.gov/) · [Novichkov et al. 2010](https://doi.org/10.1093/nar/gkp894) · [Novichkov et al. 2013](https://doi.org/10.1186/1471-2164-14-745) |
| **Script de extracción existente** | descarga y parseo de `genome.jsp` | código del proyecto | [`scripts/allostery/21_regprecise_effectors.py`](../../scripts/allostery/21_regprecise_effectors.py) |
| **Python estándar** (`csv`, `json`, `re`, `html`, `unicodedata`) | lectura, normalización y escritura | PSF | — |

Este módulo **no** consulta la red y **no** redistribuye datos de RegPrecise.
Créditos completos y licencias del proyecto:
[`CREDITOS.md`](../../CREDITOS.md); limitaciones de datos:
[`DATA_NOTICE.md`](../../DATA_NOTICE.md).

## Benchmark

**Estado:** `partial` · **Gold:** `no_gold`.

No existe un gold universal de TF→efector. RegPrecise reconstruye regulones
por genómica comparativa: sus efectores son una referencia curada/inferida por
genoma, no una verdad experimental independiente para un genoma nuevo.
Este módulo no reporta precisión: publica cobertura de la tabla curada, mapeo de especie,
separación de efectores múltiples, iones explícitos, deduplicación y
procedencia.

El módulo **no** está inscrito en `benchmarks/registry.tsv` en esta entrega
(no se modifican archivos existentes). Ver
[`docs/EFFECTOR_REGPRECISE.md`](../../docs/EFFECTOR_REGPRECISE.md).

## Límites

- **No es curación local ni experimento.** Publica lo que RegPrecise ya
  registra; sus regulones se reconstruyen por genómica comparativa.
- **No asigna un genoma por parecido.** Solo usa el mapa explícito de especie;
  el resto queda en `__catalog__`.
- **No demuestra el lazo.** Un efector curado en otra especie o cepa no prueba
  que el TF regule un operón concreto en el genoma de interés.
- **El mapa es de especie.** `E. coli → ecoli_k12` no afirma que cualquier
  cepa de *E. coli* sea K-12.
- **No se infiere el tipo.** `effector_type` vacío no significa “no es
  metabolito”: significa que la fuente no lo declara. Solo `ion` se marca
  cuando el texto lo dice con carga.
- **`condition` no es un metabolito.** “Heat shock” o “DNA damage” se conservan
  como efectores de la fuente; no se reclasifican a condición ni a molécula.
- **Sin PMID local.** La tabla de entrada no aporta referencias; `pmid` queda
  vacío y no se promueven identificadores internos.
- **Sin DIAMOND.** `identity`, `coverage` y `evalue` quedan vacíos.
- **Una fila por efector.** La separación de `;`/`|` es una decisión de
  publicación; el valor original siempre queda en `evidence`.

<!-- auto:contract:start -->

## Contrato del módulo (generado)

> Generado por `tools/modules/docgen.py` a partir de `module.py`, `modules/artifacts.py`, `provenance/sources.tsv` y `benchmarks/registry.tsv`.
> No editar a mano: edita el contrato y ejecuta `python3 tools/modules/docgen.py --write`.

| Campo | Valor |
|---|---|
| `id` | `effector_regprecise` |
| `name` | Efectores curados de RegPrecise |
| `version` | `0.1.0` |
| `scope` | `catalog` — solo catálogo precalculado; no usa especie activa. |
| `modes` | `catalog` (Catálogo) |
| `input_kind` | `None` — sin entrada de archivo: lee catálogo/proyecto o recibe `None`. |
| `deliverable` | `effector_regprecise` |
| `experimental` | no |
| `gpu` | no |

### Entradas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `regprecise_effectors` | `out/<módulo>/<genoma>/ (id lógico)` | entrada lógica sin `ArtifactSpec` (deuda declarada). |

### Salidas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `effector_regprecise` | `out/<módulo>/<genoma>/ (id lógico)` | artefacto lógico sin `ArtifactSpec`; deuda declarada en `modules/artifacts.py`. |

- **Principal** (`deliverable`): `effector_regprecise`.
- **Carpeta de ejecución**: `out/effector_regprecise/<genoma>/` (o `out/effector_regprecise/` si la salida no es por genoma).
- **Manifiesto**: cada ejecución deja `run_manifest.json` con el contrato, las opciones, las entradas, las salidas, las métricas y los créditos (ver `modules/store.py`).
- **Deuda de registro**: `effector_regprecise` son ids lógicos fuera de `data_root`; ver `docs/MODULE_CONTRACT.md`.

### Créditos

- **RegPrecise** (`SRC:regprecise`) — efectores curados (decorador `@credit`) · [http://regprecise.lbl.gov/](http://regprecise.lbl.gov/)

### Benchmark

| Estado | Dataset | Métrica | Valor | Fuente |
|---|---|---|---|---|
| partial | RegPrecise | efectores curados | 352 filas catálogo; 0 de 7 especies | `docs/EFFECTOR_REGPRECISE.md` |

### GUI

- Autodescubierto en la página **Módulos** (`modules/registry.py`); no hay registro central que editar.
- **2 opciones**: `split_effectors`, `parse_ions`.
- Botón de ejecución: «Publicar efectores RegPrecise»; `input_kind=None`.

### Enlaces

- [`module.py`](module.py) — contrato y ejecución.
- [`docs/MODULE_CONTRACT.md`](../../docs/MODULE_CONTRACT.md) — plantilla y ciclo de vida de un módulo.
- [`docs/MODULE_REGISTRY.md`](../../docs/MODULE_REGISTRY.md) — registro generado (contrato + DAG).
- [`docs/CREDITS_MODULES.md`](../../docs/CREDITS_MODULES.md) — créditos por módulo y cobertura.
- [`provenance/sources.tsv`](../../provenance/sources.tsv) — registro de fuentes.

<!-- auto:contract:end -->
