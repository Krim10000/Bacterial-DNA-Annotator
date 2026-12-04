# Layout del repositorio

> **Última modificación:** 2026-12-01
> **Qué es:** el mapa de la raíz de `dna_poc/`: qué rol tiene cada carpeta,
> dónde va cada cosa nueva, cómo se mueve o se retira algo y qué está
> congelado. Complementa [`docs/DATA_LAYOUT.md`](DATA_LAYOUT.md) (contrato de
> datos y salidas) y [`docs/MODULE_CONTRACT.md`](MODULE_CONTRACT.md) (contrato
> de módulos).
> **Regla:** un archivo nuevo tiene que caber en una de estas carpetas; si no
> cabe, la discusión es sobre el layout, no sobre el archivo.

## 1. Mapa de la raíz

| carpeta | rol | estado | documento |
|---|---|---|---|
| `modules/` | módulos con contrato (`<id>/module.py` + README); la GUI los descubre | activo | `MODULE_CONTRACT.md` |
| `tools/` (incluye `tools/gui/a11y_audit.py` y `tools/perf/browser_bench.py`) | CLI, auditorías y utilidades de mantenimiento (no son pipeline científico) | activo | `tools/README.md` |
| `scripts/` | scripts históricos numerados por dominio (data prep, oric, sigma, structure…) | **legado controlado / cuarentena** | `scripts/README.md` |
| `webapp/` | GUI Streamlit rediseñada: `shell.py`/`context.py`/`persona.py` (navegación, contexto y perfiles), `home.py`, `annotate_wizard.py`, `runs.py`, `result_view.py`, `section_regulation.py`, `section_structure.py`, `catalog.py` (+ `tools/catalog/build_id_table.py`), `downloads_view.py`, `benchmarks_view.py`, `api_view.py`, navegador, `doctor.py`, `onboarding.py` y `panels/` | activo | `webapp/` + `I18N.md` + `GUI_REDESIGN_2026-12.md` |
| `tests/` | pytest (contrato, layout, módulos, GUI) | activo | `pyproject.toml` |
| `docs/` | documentación curada (contratos, informes, planes) | activo | este documento |
| `data/` | catálogo e insumos; **solo lectura para módulos** | activo | `DATA_LAYOUT.md` §3 |
| `out/` | salidas derivadas por corrida + manifiestos + ledger | activo | `DATA_LAYOUT.md` §4 |
| `benchmarks/` | `registry.tsv` con las métricas publicadas y gold de benchmarks | activo (committeado) | `benchmarks/README.md` |
| `provenance/` | registro de fuentes y licencias (`sources.tsv`) | activo (committeado) | `provenance/README.md` |
| `reports/` | informes históricos del proyecto | **legado: congelado** | `DATA_LAYOUT.md` §8 |
| `results/` | salidas antiguas de scripts/ML y benchmarks previos | **legado: congelado** | `DATA_LAYOUT.md` §8 |
| `out_fl/` | salidas de una campaña de estructura/Foldseek | legado, ignorado | `DATA_LAYOUT.md` §9 |
| `archive/` | cuarentena de archivos sueltos movidos de la raíz (nada se borra) | cuarentena, ignorada | `ARCHIVE_MOVES.md` |
| `cache/`, `.cache/`, `logs/`, `.scratch/`, `build/`, `dist/` | cachés, logs, borradores y paquetes generados | efímero, ignorado | `DATA_LAYOUT.md` §7 |
| `assets/` | icono y previsualización social de la app | activo | — |
| `lib/` | JavaScript vendorizado de la GUI (bindings, tom-select, vis) | congelado | — |
| `literatura/` | notas de literatura por tema | congelado; nuevas notas van a `docs/` | — |
| `notebooks/`, `FREE_ESMFOLD_START/`, `esmfold_notebook_pkg/` | material de ESMFold (notebooks y lots de ejemplo) | congelado | `docs/ESMFOLD_*.md` |
| `docker/`, `packaging/`, `docker-compose.yml` | empaquetado, contenedor y recetas (Galaxy, bioconda); instalación en Windows/macOS | activo | `INSTALL_DOCKER.md` |
| `LICENSES/` | textos de licencias de terceros | congelado | `THIRD_PARTY_LICENSES.md` |
| `checkpoints_descargados/` | modelos descargados | congelado, ignorado | `DATA_LAYOUT.md` §9 |
| `foldseek/`, `diamond-linux64.tar.gz`, `doric*.tar.gz` | binarios/bases descargadas (algunos trackeados por historia) | congelado | `DATA_LAYOUT.md` §10 |
| `.github/` | CI e issue templates | activo | — |
| `.streamlit/` | configuración de Streamlit | activo | — |

Rutas de datos especiales que **no** son carpetas nuevas: `AUTO_20MIN_SETS/`
es una entrada local del módulo `pocket_pipeline` y de `scripts/sigma/125_structure_identity.py`
(ignorada; plan: mover a `data/`), y `.venv/` es el entorno virtual (ignorado).

## 2. Regla de decisión para algo nuevo

Preguntas en orden; la primera que responda «sí» decide el destino:

```text
¿Es un análisis reutilizable con entradas y salidas declaradas?
    → modules/<module_id>/ (contrato completo; ver MODULE_CONTRACT.md)
¿Es una CLI, una auditoría o una utilidad de mantenimiento?
    → tools/ (+ test en tests/ y fila en tools/README.md)
¿Es una interfaz, una vista o un componente de la GUI?
    → webapp/
¿Es métrica de un benchmark con fuente declarada?
    → benchmarks/registry.tsv + documento en docs/
¿Es una fuente externa, su licencia o su procedencia?
    → provenance/sources.tsv
¿Es documentación curada que se consulta a futuro?
    → docs/ (enlazarla desde el documento maestro que corresponda)
¿Es un experimento histórico de un solo uso?
    → NO se añade: se queda en scripts/ (ya existente) o se documenta; si de
      verdad hay que reproducirlo, se convierte en módulo.
```

Todo lo generado por cualquiera de esos caminos va a `out/…` con su
manifiesto. **No** se escribe en `data/`, **no** se commitea y **no** se deja
suelto en la raíz.

## 3. Ciclo de vida de un script

```text
idea / experimento
      │
      ├─ se usa una vez y no se vuelve a tocar ─────────► se documenta en docs/
      │                                                   y no se añade código
      ├─ se repite con entradas/salidas claras ────────► módulo con contrato
      └─ es operación de mantenimiento/auditoría ──────► tools/
```

- **`scripts/` no crece.** Es el histórico numerado por dominio: se conserva
  como registro y para reproducir campañas. Las copias anteriores a la
  reorganización viven en `.scratch/reorg_backup/` (local) y en el historial de
  git; ver `scripts/README.md`.
- Un script nuevo que solo llama a `modules.*` no es un módulo: o se convierte
  en módulo (con README, `Salidas`, benchmark/estado y autoprueba) o es
  `tools/`.
- Un script histórico que empieza a usarse de forma recurrente se migra a
  módulo; mientras no se migre, se marca en `scripts/README.md`.
- No se renombran carpetas de `scripts/`: 130 scripts calculan la raíz con
  `parents[2]` y los `audit_script_paths.py`/`run_pipeline.sh` dependen de la
  profundidad.

## 4. Política para mover o retirar

1. **Nunca se borran datos.** Mover es aceptable solo con evidencia (tracked /
   referencias comprobadas) y queda documentado.
2. **Trackeado = no se mueve sin lista.** Antes de mover algo:
   `git ls-files --error-unmatch <ruta>`. Si está trackeado, no se mueve en
   este refactor: se deja y se documenta como deuda en
   [`ARCHIVE_MOVES.md`](ARCHIVE_MOVES.md). Si hay que moverlo, se lista en el
   informe y se coordina (es un cambio de historia, no de orden).
3. **Untracked y sin referencias → `archive/`.** Se comprueba con `grep` en el
   repo (excluyendo `data/`, `out/`, `reports/`, `results/`, `dist/`,
   `.venv/`, `.scratch/`), se crea el destino dentro de `archive/` con su
   README y se anota en `docs/ARCHIVE_MOVES.md` (archivo, desde→hacia, motivo,
   referencias comprobadas, fecha). `archive/` está en `.gitignore`.
4. **Untracked pero referenciado → se deja.** Se documenta la referencia y, si
   corresponde, se le da un hogar definitivo (`data/` para entradas, `docs/`
   para documentación).
5. **Nada de `rm -rf` ni `git clean`.** Verificar siempre que la ruta absoluta
   de destino está dentro del repo antes de mover.
6. Un archivo de la raíz que sea un shim de compatibilidad (p. ej.
   `orchestrator.py`) se queda en la raíz, delegando en el CLI nuevo con aviso
   de deprecación; no se duplica lógica.

Los movimientos hechos en este refactor y los archivos que se dejaron (con su
motivo) están en [`ARCHIVE_MOVES.md`](ARCHIVE_MOVES.md). La cuarentena
`archive/` no forma parte del producto: es recuperable, pero no se importa.

## 5. Deuda de la raíz (trackeada, no se mueve)

Estos archivos están **trackeados** y se quedan por compatibilidad/historia;
no son el hogar de nada nuevo:

| archivo(s) | por qué se queda | sustituto |
|---|---|---|
| `orchestrator.py` | punto de entrada histórico; hoy es un shim deprecado | `python -m modules` / `python -m modules.executor` |
| `app_dashboard.py` | dashboard histórico de escritorio | GUI en `webapp/` |
| `modal_train*.py` | entrenamiento GPU puntual (no lo usa el anotador) | documentar como deuda; no crece |
| `test_3d_view.py`, `test_esmfold.py`, `test_orca_configs.py`, `test_orca_gbk.py` | pruebas manuales históricas de la raíz | `tests/` (pytest) |
| `PLAN_*.md` | planes históricos de campañas | `docs/` (documento consolidado) |
| `metabolic_graph.html`, `betalactamasa_neurosnap.pdb`, `Rfam.cm*`, `doric*.tar.gz`, `diamond-linux64.tar.gz` | assets/insumos históricos trackeados | datos en `data/` (ignorados) |
| `FREE_ESMFOLD_START/`, `esmfold_notebook_pkg/`, `notebooks/` | paquetes y notebooks de ESMFold congelados | — |

Los archivos sueltos **untracked** que no tenían referencias se movieron a
`archive/` (ver `ARCHIVE_MOVES.md`); lo que estaba referenciado se quedó y se
documentó. La deuda de layout del propio repo (`.scratch/`, `cr.json` en la
raíz de `DNA_TOKEN_BAC/`) se anota en `DATA_LAYOUT.md` §11.

## 6. Cómo comprobar que no se rompió el orden

```bash
python tools/audit_data_layout.py --check     # contrato; la deuda conocida
                                              # del baseline no rompe CI
python tools/audit_script_paths.py            # rutas scripts/ citadas
python -m pytest tests -q                     # contrato y layout
git status --short                            # nada generado debe aparecer
```

Antes de publicar: `python tools/make_release_repo.sh …` construye un repo
limpio (sin datos, modelos ni salidas); ver `tools/README.md`.

## 7. Documentos hermanos

- [`docs/DATA_LAYOUT.md`](DATA_LAYOUT.md) — contrato de datos/salidas.
- [`docs/MODULE_CONTRACT.md`](MODULE_CONTRACT.md) — contrato de módulos.
- [`docs/ORCHESTRATION.md`](ORCHESTRATION.md) — orquestación por ramas.
- [`docs/REFACTOR_2026-12.md`](REFACTOR_2026-12.md) — informe maestro.
- [`docs/ARCHIVE_MOVES.md`](ARCHIVE_MOVES.md) — movimientos a cuarentena.
- [`scripts/README.md`](../scripts/README.md) — mapa y cuarentena de scripts.
- [`docs/MODULE_QUARANTINE.md`](MODULE_QUARANTINE.md) — módulos en cuarentena.
