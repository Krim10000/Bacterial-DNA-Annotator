# Layout de datos y salidas

> **Última modificación:** 2026-12-01
> **Qué es:** el contrato de dónde vive cada cosa. Lo cumplen los módulos
> (`modules/store.py`), lo verifican `tools/audit_data_layout.py` y
> `tests/test_data_layout.py`, y lo complementa
> [`docs/REPO_LAYOUT.md`](REPO_LAYOUT.md) (rol de cada carpeta del repo).
> **Comprobación rápida:** `python tools/audit_data_layout.py --check`

## 1. Las tres reglas

1. **`data/` es solo lectura para los módulos.** Contiene el catálogo y las
   tablas precalculadas (entradas de análisis). Un módulo nunca escribe,
   renombra ni borra nada ahí. Lo que produce va a `out/`.
2. **Todo derivado vive en `out/<module_id>/`** (con `<genoma>/` cuando la
   salida es por genoma) y deja un `run_manifest.json` junto a sus archivos.
   El manifiesto y el `out/run_ledger.jsonl` global son la trazabilidad mínima
   de qué produjo cada cosa y con qué opciones.
3. **Nada generado se commitea.** Datos, salidas, cachés, modelos y pesados se
   quedan fuera de git (`.gitignore`). A git solo van código, documentación,
   `benchmarks/registry.tsv` y `provenance/sources.tsv`.

## 2. Raíces

| raíz | qué es | escritura | git | estado |
|---|---|---|---|---|
| `data/` | catálogo, FASTA, tablas precalculadas, modelos, bases externas | solo scripts de preparación (`scripts/data_prep/`, `webapp.setup_data`); **los módulos solo leen** | ignorada salvo `data/README.md` | activo |
| `out/` | salidas derivadas por corrida (`out/<module_id>/<genoma>/` + manifiestos + ledger) | `Module.run` vía `modules/store.py` | ignorada | activo |
| `benchmarks/` | métricas publicadas y gold de benchmarks | a mano, revisado | **committeada** (`registry.tsv`, `external/`) | activo |
| `provenance/` | registro de fuentes, licencias y procedencia | a mano, revisado | **committeada** (`sources.tsv`) | activo |
| `reports/` | informes históricos del proyecto (snapshot) | **congelada: no se añaden informes nuevos** | mixta: snapshot trackeado; generados nuevos ignorados | legado |
| `results/` | salidas antiguas de scripts/ML y benchmarks previos al contrato | **congelada: no nuevas** | ignorada (nueva) | legado |
| `cache/`, `.cache/`, `logs/`, `.scratch/` | cachés, logs y borradores efímeros | cualquiera; borrable | ignoradas | efímero |
| `docs/` | documentación curada | a mano, revisado | committeada | activo |
| `scripts/` | scripts históricos numerados por dominio | en cuarentena: no se añaden nuevos | committeada | legado controlado |
| `archive/` | cuarentena de archivos sueltos movidos de la raíz | no | ignorada | cuarentena |

`data/` y `out/` pueden no existir en un clon recién descargado: el proyecto
publicado no redistribuye datos de terceros (ver `DATA_NOTICE.md`). Las
herramientas tienen que degradar con gracia cuando faltan (los tests lo fijan).

## 3. `data/`: entradas y catálogo

**Solo lectura para módulos.** La convención de contenido es
`data/<capa>/<archivo>.tsv` y `data/<capa>/<genoma>/...`; el detalle capa por
capa está en [`DATA_ORGANIZATION.md`](DATA_ORGANIZATION.md) y el inventario de
activos en [`DATA_ASSET_REGISTRY.md`](DATA_ASSET_REGISTRY.md).

| ruta | contenido |
|---|---|
| `data/catalog/catalog.sqlite` | catálogo de proteínas y especies |
| `data/catalog/genome_ids.tsv` | tabla generada id→organismo (400 catálogo + 42 referencia); regenerar con `python3 tools/catalog/build_id_table.py --write` | `tools/catalog/build_id_table.py` |
| `data/models/`, `data/db/`, `data/rfam_models/`, `data/kegg/`, `data/reactions/` | modelos y bases de referencia |
| `data/annotations_ab_initio/<genoma>/` | anotación ab initio (genes, GFF3, proteínas) |
| `data/regulation/<genoma>/`, `data/operon_finder/`, `data/sigma/` | capas precalculadas |
| `data/reference_genomes/`, `data/taxonomy/`, `data/taxdump/` | referencia y taxonomía |
| `data/raw/`, `data/raw_excluded/` | FASTA libres y excluidos (ver `DATA_ORGANIZATION.md`) |

Reglas:

- Un módulo recibe `ctx.data_root` y **solo lee** de ahí.
- Generar o actualizar `data/` es tarea de scripts de preparación, no de la
  GUI ni de `Module.run`.
- Si falta una tabla, el módulo devuelve `not_available`/`blocked` con motivo;
  no la crea ni inventa valores.
- Los datos de terceros no se commitean (licencias en `data/README.md`,
  `DATA_NOTICE.md` y `THIRD_PARTY_LICENSES.md`).

## 4. `out/`: salidas derivadas

### 4.1 Convención

```text
out/
├── run_ledger.jsonl                  # una línea JSON por corrida (global)
├── annotation/
│   └── ecoli_k12/
│       ├── run_manifest.json
│       ├── genes.gff3
│       └── proteins.faa
├── oric/
│   ├── ecoli_k12.json                # salida global (no por genoma)
│   └── oric_summary.json
└── genome_ir/
    └── ecoli_k12/
        ├── run_manifest.json
        └── genome_ir.json
```

- **Preferido:** `out/<module_id>/<genoma>/`.
- **Permitido:** `out/<module_id>/<archivo>` cuando el artefacto es global y
  no se parte por genoma (catálogos, resúmenes, tablas de un benchmark).
- `<module_id>` es exactamente la carpeta `modules/<module_id>/` que
  `modules.registry.discover()` registra. Una carpeta de primer nivel en `out/`
  que no sea un `module_id` es legado (la auditoría la marca `out-ajeno`).
- `<genoma>` es un id seguro (`[A-Za-z0-9._-]`, sin `/` ni `..`):
  `modules/store.py` valida ambos ids para que no puedan escapar de `out/`.
- El archivo suelto en la raíz de `out/` es legado (`out-archivo-suelto`); el
  único archivo global permitido ahí es `run_ledger.jsonl`.
- `out/` también guarda salidas de **herramientas** (`tools/…`, scripts de
  análisis fuera del contrato de módulos): se registran como categoría permitida
  `out-herramienta` en
  [`docs/DATA_LAYOUT_BASELINE.json`](DATA_LAYOUT_BASELINE.json), no son
  `out-ajeno`. Las carpetas ocultas (`out/.algo/`) son artifacts de
  verificación/scratch (`out-oculto`, informativas): no se publican.

### 4.2 `run_manifest.json`

Lo escribe **automáticamente** `Module.run` después de cada ejecución (aunque
la ejecución falle) mediante `modules.store.write_manifest`; nunca rompe el
módulo si no se puede escribir. Es el contrato entre módulo y consumidores:

| campo | significado |
|---|---|
| `schema` | versión del esquema del manifiesto (`MANIFEST_SCHEMA`) |
| `module`, `version` | `module_id` y versión del módulo |
| `ok`, `elapsed_s`, `started_at`, `finished_at` | resultado y tiempos (UTC) |
| `genome` | genoma de la corrida (si aplica) |
| `config` | opciones efectivas de la corrida |
| `inputs` | resumen serializable de lo que leyó (nunca bytes de archivos) |
| `outputs` | `{nombre: ruta relativa a out/}` de lo producido |
| `metrics` | métricas de la corrida |
| `warnings`, `error` | avisos y error (si hubo) |
| `contract` | contrato declarado por el módulo |
| `credits` | fuentes/créditos aplicables |

Ejemplo abreviado:

```json
{
  "schema": 1,
  "module": "oric",
  "version": "1.0.0",
  "ok": true,
  "elapsed_s": 1.234,
  "started_at": "2026-12-01T14:03:10+00:00",
  "finished_at": "2026-12-01T14:03:11+00:00",
  "genome": "",
  "config": {"min_score": 0.5},
  "inputs": {"kind": "path", "value": "webapp/samples/demo.fna"},
  "outputs": {"json": "oric/oric_summary.json"},
  "metrics": {"validated": 1},
  "warnings": [],
  "error": null,
  "contract": {"scope": "species", "modes": ["species"]},
  "credits": []
}
```

### 4.3 `run_ledger.jsonl`

Una línea JSON por corrida, en `out/run_ledger.jsonl`. Es append-only y sirve
para responder «¿qué corrió y cuándo?» sin abrir carpeta por carpeta. Campos de
la línea: `module`, `version`, `ok`, `elapsed_s`, `started_at`, `genome`,
`outputs` y `manifest` (ruta del manifiesto). No se commitea.

### 4.4 API (`modules/store.py`)

| función | para qué |
|---|---|
| `module_root(out_root, module_id)` | `out/<module_id>` validando el id |
| `module_dir(out_root, module_id, genome=None)` | `out/<module_id>[/<genoma>]` |
| `output_dir(out_root, module_id, outputs, genome)` | carpeta que contiene las salidas de la corrida |
| `write_manifest(...)` | escribe el manifiesto y la línea del ledger; nunca lanza |
| `load_manifest(path)` | lee un manifiesto; `None` si falta o está corrupto |
| `find_manifests(out_root)` / `run_dirs(out_root)` | inventario de corridas |

Uso recomendado dentro de un módulo: no escribir el manifiesto a mano; basta
devolver `ModuleResult(outputs={...})` y `Module.run` lo registra. Solo se usa
`store.write_manifest` directamente en scripts que no pasan por `Module.run`.

## 5. `benchmarks/`: métricas publicadas

Es la única carpeta de métricas que se commitea. `benchmarks/registry.tsv`
tiene una fila por módulo con dataset, métrica, valor, fuente y estado
(`validated`, `partial`, `no_gold`, `descriptive`, `not_applicable`); las reglas
están en [`benchmarks/README.md`](../benchmarks/README.md) y se validan con
`python tools/benchmarks/check_benchmarks.py --strict`. `benchmarks/external/`
contiene gold y arneses reproducibles de benchmarks externos.

Un resultado **no** se publica como benchmark si solo existe en `reports/` o en
una corrida local de `out/`: primero se documenta la fuente y el método, y se
añade la fila al registro.

## 6. `provenance/`: fuentes y procedencia

`provenance/sources.tsv` registra, por fuente: `source_id`, nombre, tipo
(`curated_db`, `public_db`, `automatic_tool`, `publication`, `inference`,
`user`), URL/DOI, licencia, versión y módulos que la usan. Es la referencia
para créditos y para no mezclar curado con predicho. Reglas en
[`provenance/README.md`](../provenance/README.md).

## 7. Carpetas efímeras

`cache/`, `.cache/`, `logs/`, `.scratch/`, `__pycache__/` y `.pytest_cache/`
son **efímeras**: gitignored, borrables en cualquier momento y nunca fuente de
verdad. Un resultado que importa se reproduce y se publica en `out/` (o se
documenta en `benchmarks/`/`docs/`); no se «guarda» en caché.

- `logs/`: logs de ejecuciones largas (locales).
- `cache/` y `.cache/`: cachés de datos/UI (p. ej. `.cache/ui_config.json`).
- `.scratch/`: borradores y pruebas descartables.

## 8. `reports/` y `results/`: legado de solo lectura

Ambas nacieron antes del contrato de salidas. Se conservan como archivo
histórico (**no se borran**), pero **no se añaden informes nuevos**:

- `reports/` (≈460 MB): informes de campañas (benchmarks, pocket, sigma,
  calibraciones). Una parte es snapshot trackeado; el resto son generados
  ignorados por `.gitignore`.
- `results/` (≈2 GB): salidas de scripts/ML y benchmarks previos
  (`results/<genoma>/`, `results/_real/`, etc.). Gitignorada.

Migración (cuando se toque un tema):

| si el contenido es… | destino |
|---|---|
| métrica publicable con fuente | `benchmarks/registry.tsv` + documento en `docs/` |
| informe curado que se sigue usando | `docs/` (documento nuevo, no copia) |
| salida reproducible de un análisis | regenerarla con el módulo → `out/<module_id>/` |
| decisión histórica que ya no se usa | se queda congelada en `reports/`/`results/` |

Nunca se convierte `reports/` en una segunda fuente de verdad ni se lee desde
código nuevo.

## 9. Estado y migración de carpetas

| carpeta | estado | qué contiene | migración / política |
|---|---|---|---|
| `data/` | activo | catálogo e insumos | solo lectura para módulos |
| `out/` | activo | derivados por corrida | convención de §4 |
| `benchmarks/` | activo | métricas y gold | committeado y revisado |
| `provenance/` | activo | fuentes y licencias | committeado y revisado |
| `docs/` | activo | documentación curada | committeado |
| `modules/` | activo | 90 módulos con contrato | ver `MODULE_CONTRACT.md` |
| `tools/` | activo | CLI, auditoría y utilidades | no es pipeline científico |
| `webapp/` | activo | GUI Streamlit | ver webapp |
| `tests/` | activo | pytest | CI |
| `scripts/` | legado controlado | scripts históricos numerados | **cuarentena: no añadir nuevos** |
| `reports/` | legado | informes históricos | congelado, no nuevos |
| `results/` | legado | salidas antiguas | congelado, no nuevas |
| `out_fl/` | legado | salidas de Foldseek/estructura de una campaña | congelado; se ignora |
| `archive/` | cuarentena | archivos sueltos movidos de la raíz | ver `ARCHIVE_MOVES.md` |
| `checkpoints_descargados/` | congelado | modelos descargados | ignorado; no committear |
| `foldseek/` | congelado | binario descargado | ignorado; `foldseek-linux-*.tar.gz` es descarga local |
| `AUTO_20MIN_SETS/` | congelado local | sets TSV para ESMFold (49 sets) | dato de entrada referenciado por `modules/pocket_pipeline` y `scripts/sigma/125_structure_identity.py`; ignorado; plan: mover a `data/` |
| `FREE_ESMFOLD_START/`, `esmfold_notebook_pkg/`, `notebooks/` | congelado | paquetes y notebooks de ESMFold | committeados; no crecen |
| `literatura/` | congelado | notas de literatura | committeado; nuevas notas → `docs/` |
| `packaging/`, `docker/`, `lib/`, `assets/`, `.streamlit/`, `.github/` | activo | empaquetado, contenedores, JS vendorizado, iconos, CI | committeado |
| `build/`, `dist/` | generado | paquetes de release | ignorados |
| `cache/`, `.cache/`, `logs/`, `.scratch/`, `out_fl/` | efímero/legado | cachés y logs | ignorados; borrables |

## 10. Regla de commit

**Se commitea:** código (`modules/`, `tools/`, `webapp/`, `scripts/`, `tests/`),
documentación (`docs/`, READMEs), configuración (`.github/`, `pyproject.toml`,
`requirements*.txt`, `docker/`, `packaging/`), `benchmarks/registry.tsv`,
`benchmarks/external/` (gold), `provenance/sources.tsv` y el baseline de deuda
([`docs/DATA_LAYOUT_BASELINE.json`](DATA_LAYOUT_BASELINE.json)).

**No se commitea:** `data/`, `out/`, `results/`, `out_fl/`, `cache/`,
`.cache/`, `logs/`, `.scratch/`, `archive/`, modelos (`.pt`, `.pth`, `.pkl`,
`.ckpt`), bases grandes (`.dmnd`, `.hmm`, `.cm`), zips/tar de descargas y
pesos, ni informes generados (`.json`/`.tsv` masivos) bajo `reports/`.

Antes de commitear datos dudosos:

```bash
git status --short                 # ¿aparecen data/, out/, results/…?
python tools/audit_data_layout.py --check
python -m pytest tests/test_data_layout.py -q
```

Si algo generado aparece como untracked, o se ignora en `.gitignore` o se
mueve a `archive/` con su entrada en `docs/ARCHIVE_MOVES.md`. `git add -f` no
se usa para saltarse el contrato; si de verdad es documentación o benchmark, se
mueve a la raíz correcta y se commitea desde ahí.

## 11. Deuda conocida

| deuda | evidencia | plan |
|---|---|---|
| Salidas de herramientas en `out/` | `audit_data_layout.py` → `out-herramienta` (permitidas y documentadas): `out/dna_interface_data_recovery`, `out/hypothesis_benchmark`, `out/loop_hypothesis_catalog`, `out/motif_autoreg_cycles`, `out/new_species_loop_benchmark`, `out/ortholog_annotation` | el registro vive en [`docs/DATA_LAYOUT_BASELINE.json`](DATA_LAYOUT_BASELINE.json) (`tool_outputs`: productor + doc); si una se promociona a módulo, se mueve a `out/<module_id>/` |
| Carpetas de primer nivel en `out/` sin módulo ni productor actual | `audit_data_layout.py` → `out-ajeno` (deuda conocida): `out/dna_interface_dictionary_expanded` y `out/new_species_benchmark` | deuda versionada en el baseline; mover a `results/` (solo lectura) o registrar módulo; **no borrar** |
| Archivos sueltos en la raíz de `out/` | `out/GCF_*_ghost_*.{tsv,json,faa}` | legado de scripts ghost; congelado, no repetir |
| `out/` sin manifiestos | `audit_data_layout.py` → `out-sin-manifiestos` (0 manifiestos al migrar) | se llenan al re-ejecutar módulos; las salidas viejas no se regeneran solas |
| README de módulo sin `## Salidas` | `audit_data_layout.py` → `readme-sin-salidas`; los pendientes actuales están en el baseline y el agente de contrato los normaliza | completar la sección con los archivos reales; al hacerlo la entrada del baseline queda obsoleta (tolerada) y se regenera con `--write-baseline` |
| El staging publica artefactos en `data/` | `webapp/staging.py` crea una raíz de trabajo que los módulos ven como `data/` (lo usan `webapp/pipeline_adapter.py` y `webapp/module_pipeline.py`); `modules/executor.py::_stage_module` publica en el `data_root` real con `staging.publish(..., real_data_root)`. No sobrescribe, pero escribe | deuda aceptada de la orquestación v1: publicar en `out/` y que el catálogo (`data/catalog/`) se regenere desde ahí |
| Resúmenes sueltos en la raíz de `out/` | un módulo podría escribir `out_root / "x_summary.json"`; hoy no hay casos en `module.py` (la auditoría los marcaría `out-archivo-suelto`), pero sí legado (`out/GCF_*_ghost_*`) | los resúmenes globales van a `out/<module_id>/archivo`; no a la raíz de `out/` |
| `python -m modules.executor` usa `results/executor` por defecto | `--out` default en `modules/executor.py` | migrar el default a `out/executor` cuando el staging deje de publicar en `data/` |
| Módulos que leen catálogo desde `out/` | `structure_fetch` lee `out/structure_catalog/structures.tsv`; `sign_normalization` lee salidas de `effector_consensus`/`tf_ligand_evidence` desde `out/` | mover esos insumos al catálogo (`data/catalog/` o `data/`) o declararlos artefactos del DAG; documentar la dependencia |
| `AUTO_20MIN_SETS/` en la raíz | referenciado por `modules/pocket_pipeline/module.py` y `scripts/sigma/125_structure_identity.py` | dato de entrada, no salida: plan mover a `data/sigma/`; mientras queda local e ignorado |
| Restos en la raíz del repositorio (fuera de `dna_poc/`) | `cr.json`, `es.json`, `.scratch/`, `new_species_pipeline.png` | `es.json`/`cr.json` movidos a `archive/repo_root/`; falta un `.gitignore` en la raíz del repo (deuda del layout global) |
| `scripts/` sigue creciendo como histórico | nuevo análisis que no es módulo ni herramienta | cuarentena: no añadir; crear módulo (`modules/<id>/`) o herramienta (`tools/`) |

## 12. Ejemplos

```bash
# Ejecutar un módulo (deja out/<module_id>/… + run_manifest.json)
python -m modules --selftest oric
python -m modules.executor --genome demo --out out/executor --dry-run

# Ver qué produjo la última corrida
python -c "from modules import store; print(store.find_manifests('out')[-1])"
tail -n 1 out/run_ledger.jsonl | python -m json.tool

# Auditar el layout (solo lectura)
python tools/audit_data_layout.py
python tools/audit_data_layout.py --check --json | python -m json.tool
```

Estructura de un módulo típico:

```text
modules/<module_id>/
├── module.py        # declara contrato y run(); Module.run deja el manifiesto
└── README.md        # sección «## Salidas» con out/<module_id>/…
```

## 13. Auditoría del contrato

`tools/audit_data_layout.py` (sin Streamlit, sin modificar datos) comprueba las
categorías de §11 y es la puerta de CI del layout. La deuda que ya existe se
versiona en [`docs/DATA_LAYOUT_BASELINE.json`](DATA_LAYOUT_BASELINE.json):

```bash
python tools/audit_data_layout.py              # informe legible
python tools/audit_data_layout.py --check      # rc=1 solo con errores NUEVOS
python tools/audit_data_layout.py --json       # informe machine-readable
python tools/audit_data_layout.py --write-baseline  # versiona la deuda actual
```

| modo | falla si… |
|---|---|
| `--check` | hay un **error** (`out-ajeno`, `readme-sin-salidas`) que no esté en el baseline |
| `--check --strict` | hay **cualquier** hallazgo, conocido o nuevo (tolerancia cero) |
| sin `--check` | nunca; solo informa (siempre rc=0) |

Los hallazgos del baseline se reportan como `BASELINE·…` / `known: true` y no
ocultan los nuevos: `new_errors` cuenta los errores no tolerados. Un baseline
obsoleto (una entrada que ya no aparece, p. ej. porque se corrigió un README) se
tolera y se informa en `baseline.stale`; se regenera cuando se quiera.
`out-herramienta` y `out-oculto` son informativas y los manifiestos/escrituras a
`data_root` son deuda: no rompen `--check`. En un clon sin `data/` ni `out/`
informa `0` hallazgos.

## 14. Documentos relacionados

- [`docs/REPO_LAYOUT.md`](REPO_LAYOUT.md): rol de cada carpeta y política de
  scripts.
- [`docs/MODULE_CONTRACT.md`](MODULE_CONTRACT.md): contrato de módulos.
- [`scripts/README.md`](../scripts/README.md): mapa de scripts y cuarentena.
- [`docs/DATA_ORGANIZATION.md`](DATA_ORGANIZATION.md): contenido de `data/`.
- [`docs/DATA_ASSET_REGISTRY.md`](DATA_ASSET_REGISTRY.md): activos y caché.
- [`benchmarks/README.md`](../benchmarks/README.md) y
  [`provenance/README.md`](../provenance/README.md).
- [`docs/ARCHIVE_MOVES.md`](ARCHIVE_MOVES.md): qué se movió a `archive/`.
- `modules/store.py`: implementación del contrato de salidas y manifiestos.
