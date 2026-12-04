# Movimientos a cuarentena

> **Última modificación:** 2026-12-01
> **Qué es:** el registro auditable de la limpieza de la raíz. Para cada archivo
> movido: desde dónde, hacia dónde, por qué, qué referencias se comprobaron y
> cuándo. Regla del refactor: **nada se borra**; lo trackeado o referenciado se
> queda y se documenta como deuda.
> **Destino:** [`archive/`](../archive/README.md) (gitignored). Ver también
> [`DATA_LAYOUT.md`](DATA_LAYOUT.md) y [`REPO_LAYOUT.md`](REPO_LAYOUT.md).

## 1. Cómo se comprobó cada archivo

Para cada candidato:

```bash
# ¿está trackeado? (git ls-files --error-unmatch devuelve 0 si lo está)
git ls-files --error-unmatch <ruta>; echo "rc=$?"

# ¿alguien lo referencia? (se excluyen datos y salidas generadas)
grep -rIn --exclude-dir=.git --exclude-dir=data --exclude-dir=out \
  --exclude-dir=out_fl --exclude-dir=results --exclude-dir=reports \
  --exclude-dir=dist --exclude-dir=.venv --exclude-dir=.scratch \
  --exclude-dir=.pytest_cache -E '<patrón>' .

# ¿la ruta absoluta de destino está dentro del repo?
case "$(realpath <destino>)" in "$(git rev-parse --show-toplevel)"/*) ;; esac
```

Regla aplicada: **untracked + 0 referencias → `archive/`**; **trackeado o
referenciado → se deja** (§3). No se usó `git clean`, `rm -rf` ni
`git checkout/reset`.

## 2. Movimientos (2026-12-01)

Todos parten de la raíz de `dna_poc/` salvo los dos últimos, que parten de la
raíz del repositorio `DNA_TOKEN_BAC/`.

| qué | desde → hacia | motivo | referencias comprobadas | fecha |
|---|---|---|---|---|
| `orchestrator.py.new` (2,3 KB) | `dna_poc/orchestrator.py.new` → `archive/orchestrator.py.new` | variante nueva del orquestador que nunca se adoptó; el canónico es `python -m modules` + `modules/executor.py` | `grep -rn "orchestrator.py.new"` → 0 referencias; untracked | 2026-12-01 |
| `ESMFOLD_FREE_NOTEBOOK.zip` (50 KB) | raíz → `archive/esmfold/` | zip de notebook de una campaña ESMFold; el notebook está versionado en `notebooks/` | 0 referencias; untracked | 2026-12-01 |
| `ESMFOLD_ITERATE_CHUNKS.zip` (3,4 KB) | raíz → `archive/esmfold/` | zip de notebook de iteración por chunks | 0 referencias; untracked | 2026-12-01 |
| `FREE_ESMFOLD_START.zip` (50 KB) | raíz → `archive/esmfold/` | zip redundante: su contenido ya está trackeado en `FREE_ESMFOLD_START/` | 0 referencias al zip; untracked | 2026-12-01 |
| `cost_test_Q0THH1.pdb` (17 KB), `cost_test_Q0THH1_job.json` (473 B), `cost_test_Q0THH1_metrics.json` (10 KB) | raíz → `archive/cost_tests/` | prueba puntual del coste de una proteína; no es dato del catálogo ni salida de módulo | solo auto-referencias dentro del propio `job.json`; ningún código/doc los usa; untracked | 2026-12-01 |
| `foldseek-linux-avx2.tar.gz` (12,3 MB) | raíz → `archive/downloads/` | descarga reproducible de Foldseek; el binario ya está en `foldseek/` (ignorado) | la única mención es la URL `wget` en `foldseek/README.md`, no la ruta local; untracked | 2026-12-01 |
| `proteins-all-find_aligner.log` (21 KB) | raíz → `archive/logs/` | log de una corrida de alineamiento; los logs son efímeros | 0 referencias; untracked | 2026-12-01 |
| `summary.json` (206 B), `summary.md` (242 B) | raíz → `archive/summaries/` | resumen de dossier sigma generado suelto en la raíz, sin versión ni fecha | 0 referencias a estos archivos de raíz (las menciones a `summary.json`/`.md` son salidas de módulos); untracked | 2026-12-01 |
| carpeta con nombre de un espacio (`" "`) con `tmp/enzymm_dbg/` (3 archivos, 1,2 KB) | raíz → `archive/carpeta_espacio/` | directorio accidental creado por una ruta con espacio (` /tmp/enzymm_dbg`); debug de EnzyMM | 0 referencias; untracked | 2026-12-01 |
| `cr.json` (0 B) | `DNA_TOKEN_BAC/cr.json` → `archive/repo_root/cr.json` | archivo vacío accidental en la raíz del repo | 0 referencias; untracked | 2026-12-01 |
| `es.json` (1,9 KB) | `DNA_TOKEN_BAC/es.json` → `archive/repo_root/es.json` | respuesta JSON de un `esearch` de NCBI (sigma factors) guardada por error en la raíz; no es `webapp/locales/es.json` | las menciones a `es.json` son `webapp/locales/es.json` (otro archivo); untracked | 2026-12-01 |

Los nombres y el contenido se conservaron tal cual; `archive/` está en
`.gitignore` y su README explica la cuarentena. **Total: 13 archivos
sueltos movidos + 1 carpeta (que contiene 3 archivos de debug); 0
borrados.**

## 3. Se dejó en su sitio (y por qué)

### 3.1 Trackeados: no se mueven (deuda documentada)

| archivo(s) | por qué se queda | sustituto / nota |
|---|---|---|
| `orchestrator.py` | trackeado; queda como **shim deprecado** que delega en `python -m modules.executor` | `modules/executor.py`, `modules/dag.py` |
| `app_dashboard.py` | trackeado; dashboard histórico | GUI en `webapp/` |
| `modal_train.py`, `modal_train_v2.py` | trackeados; entrenamiento GPU puntual. `docs/GPU_STATUS.md` los documenta | no lo usa el anotador |
| `test_3d_view.py`, `test_esmfold.py`, `test_orca_configs.py`, `test_orca_gbk.py` | trackeados; pruebas manuales históricas de la raíz (no son pytest) | `tests/` |
| `PLAN_CONTINUACION.md`, `PLAN_LEAD_ANNOTATION.md`, `PLAN_PARALLEL_INDEX.md`, `PLAN_REGULON_BUILDER.md` | trackeados; planes históricos de campañas y se citan entre sí | `docs/` |
| `metabolic_graph.html` | trackeado; lo genera/lee `app_dashboard.py` | — |
| `betalactamasa_neurosnap.pdb` | trackeado; fixture de `test_3d_view.py` y `scripts/tests/test_neurosnap.py` | — |
| `Rfam.cm*` (~700 MB), `doric12.1.rar`, `doric14.tar.gz`, `diamond-linux64.tar.gz` | trackeados por historia del repo; quitarlos exige reescribir historia, fuera del alcance del layout | datos en `data/` (ignorados) |
| `joblib` (0 B) | trackeado; residuo de una ejecución antigua de `joblib.dump` con nombre mal formado | deuda mínima |
| `esmfold_notebook_pkg/`, `FREE_ESMFOLD_START/`, `notebooks/` | trackeados; material de ESMFold congelado | ver `REPO_LAYOUT.md` §1 |
| `dna_cloud_package.tar.gz` | aparece como *deleted* en `git status` de otro agente; **no lo tocamos** | — |

### 3.2 Referenciados: se quedan aunque sean untracked

| archivo | quién lo referencia | decisión |
|---|---|---|
| `AUTO_20MIN_SETS/` (52 archivos TSV) y `AUTO_20MIN_SETS.zip` | `modules/pocket_pipeline/module.py:392`, `scripts/sigma/125_structure_identity.py:251`, `docs/LABEL_AUDIT.md`, `docs/POCKET_PIPELINE_MODULE.md`, `docs/STRUCTURE_IDENTITY_CRITERION.md` | **se queda**: es una entrada local de datos (no salida). Añadido a `.gitignore`; plan: mover a `data/sigma/` y actualizar las referencias |
| `MULTIMER_TOP_PAIRS.zip` | `IMPORTANT_NOTE.md:40` (trackeado) | **se queda** por estar referenciado; si se archiva, primero se corrige la nota |
| `betalactamasa_neurosnap.pdb` | ver §3.1 | se queda (trackeado) |

### 3.3 Fuera de `dna_poc/`: no se movió

| archivo | motivo |
|---|---|
| `DNA_TOKEN_BAC/new_species_pipeline.png` (untracked, 258 KB) | su copia canónica trackeada es `docs/diagrams/new_species_pipeline.png` (referenciada por `docs/PIPELINE_NEW_SPECIES.md`); el duplicado en la raíz del repo queda anotado como deuda del layout global (falta `.gitignore` en la raíz del repositorio) |
| `DNA_TOKEN_BAC/.scratch/` | borradores locales (varios agentes/etapas); no es un archivo suelto ni se puede archivar sin arriesgar trabajo ajeno. Deuda del layout global: el `.gitignore` de `dna_poc/` no aplica a la raíz del repo |

## 4. Qué cambia para quien busque un archivo

- Los archivos de `archive/` **no se importan** ni se citan desde código nuevo.
- Si alguien necesita uno de vuelta: se mueve a su hogar correcto según
  `REPO_LAYOUT.md` §2 y se anota aquí una fila nueva (nunca se borra la
  historia de este documento).
- `git status` de la raíz de `dna_poc/` ya no muestra los archivos movidos;
  `archive/` queda ignorada (ver `.gitignore`).
