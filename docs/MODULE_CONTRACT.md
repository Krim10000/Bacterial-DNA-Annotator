# Contrato de módulo: plantilla, ciclo de vida y deuda

> **Última modificación:** 2026-12-01

🌐 **Español** · [English](MODULES.en.md)

> **Qué es este documento:** la referencia única para escribir un módulo nuevo
> y para cambiar el contrato de uno existente. Complementa
> [`MODULES.md`](MODULES.md) (vista general), [`MODULE_DAG.md`](MODULE_DAG.md)
> (grafo), [`MODULE_SCOPES.md`](MODULE_SCOPES.md) y
> [`MODULE_MODES.md`](MODULE_MODES.md).
>
> **Regla de oro:** el contrato se deriva del código, no se inventa. Si un dato
> no está en `module.py`, en el `run_fn` o en el registro de artefactos, no se
> declara.

## 1. Qué es el contrato

Un módulo es una carpeta `modules/<id>/` con `module.py` que exporta una
instancia de `modules.base.Module`. El contrato es esa instancia más sus
consecuencias operativas:

| Campo | Para qué sirve | Dónde se valida |
|---|---|---|
| `id` | Identidad estable (= carpeta). | `registry.discover()` |
| `name`, `summary`, `category`, `order` | Presentación y orden en la GUI. | tests de módulos |
| `scope` | Qué alcance arquitectónico tiene (`species`, `catalog`, …). | `Module.__post_init__` |
| `modes` | Backends implementados (`catalog`, `species`, `comparative`, `benchmark`). | `Module.__post_init__` |
| `input_kind` | Entrada que la GUI entrega: `fasta`, `genome`, `proteins`, `structure` o `None`. | `modules/executor.py` |
| `consumes` | Artefactos lógicos que necesita. | DAG, `tests/test_module_contract.py` |
| `produces` | Artefactos lógicos que entrega. | DAG, tests |
| `deliverable` | **Output principal** (uno, y debe estar en `produces` si `produces` no está vacío). | `Module.__post_init__` |
| `options` | Controles que la GUI dibuja sola. | `Module.config()` |
| `requires`, `status_fn`, `selftest_fn`, `estimate_fn` | Disponibilidad, autoprueba y coste. | GUI / CI |
| `run_fn` | Ejecución; puede llevar `@credit(...)`. | `Module.run()` |
| `docs` | README del módulo. | docs |
| `version`, `experimental`, `gpu` | Madurez y requisitos. | GUI |

El contrato **serializable** está en `Module.contract()` y se registra en cada
`run_manifest.json` (ver `modules/store.py`).

### Artefactos: `data_root` vs `out_root`

- **`data_root`** (`data/`): catálogo y tablas precalculadas del proyecto. Es
  de solo lectura para los módulos. Cada artefacto tiene un `ArtifactSpec` en
  `modules/artifacts.py` (id, ruta relativa con `{genome}`, tipo, productor).
- **`out_root`** (`out/`): salidas de ejecución. La convención es
  `out/<module_id>/` o `out/<module_id>/<genoma>/`, con `run_manifest.json`
  dentro. Los artefactos que solo viven aquí **no** se registran como
  `ArtifactSpec`; los que ya tienen ruta conocida están en
  `modules/planner.py::OUT_ARTIFACTS`.

## 2. Plantilla de módulo nueva

### 2.1. Estructura de archivos

```text
modules/mi_modulo/
  __init__.py
  module.py          # obligatorio: exporta MODULE
  README.md          # obligatorio: qué hace, límites, entradas/salidas, créditos
```

No hay registro central: `modules/registry.py` descubre la carpeta y
`webapp/module_ui.py` dibuja selector, opciones, estado y botones.

### 2.2. `module.py`

```python
"""Mi módulo: una frase con lo que decide y lo que NO decide."""
from __future__ import annotations

from pathlib import Path
from typing import Any

from modules.base import Module, ModuleResult, ModuleStatus, Option, RunContext
from modules.credits import credit


def _status(data_root: Path) -> ModuleStatus:
    # Barato: no descarga, no ejecuta herramientas.
    return ModuleStatus(True)


def _selftest() -> str:
    return "lectura de tablas OK"


def _estimate(cfg: dict[str, Any]) -> str:
    return "~5 s por genoma"


@credit("SRC:fuente-real", role="qué aporta la fuente")
def _run(ctx: RunContext, genome: str) -> ModuleResult:
    outdir = ctx.out_root / "mi_modulo" / genome
    outdir.mkdir(parents=True, exist_ok=True)
    path = outdir / "resultado.tsv"
    path.write_text("...", encoding="utf-8")
    return ModuleResult("mi_modulo", True, outputs={"resultado": path},
                        metrics={"filas": 0})


MODULE = Module(
    id="mi_modulo",
    name="Mi módulo",
    summary="Qué decide, con qué evidencia y qué no demuestra.",
    order=200,
    category="general",
    scope="species",              # ver MODULE_SCOPES.md
    modes=("species",),           # ver MODULE_MODES.md
    input_kind="genome",          # fasta | genome | proteins | structure | None
    consumes=("genes",),          # artefactos registrados o deuda declarada
    produces=("mi_resultado",),   # id lógico estable en snake_case
    deliverable="mi_resultado",   # el principal, incluido en produces
    options=(
        Option("max_rows", "Máximo de filas", "int", 1000, min=1, max=100000,
               help="Cota de la tabla; el resumen declara el truncamiento."),
    ),
    docs="modules/mi_modulo/README.md",
    run_fn=_run,
    selftest_fn=_selftest,
    estimate_fn=_estimate,
    status_fn=_status,
)
```

Reglas:

- `deliverable` es **uno** y está en `produces` cuando `produces` no está
  vacío (lo valida `Module.__post_init__`).
- Los IDs de artefacto son estables y `snake_case`. Si el artefacto vive en
  `data/`, se añade un `ArtifactSpec` en `modules/artifacts.py`; si vive en
  `out/`, se declara como id lógico (y, si se conoce su ruta, se registra en
  `modules/planner.py::OUT_ARTIFACTS`).
- Si el módulo usa una herramienta o base de datos, se acredita con
  `@credit("SRC:...")` (ver §4). No se inventan fuentes.
- No se importa Streamlit en `module.py`.
- El `run_fn` no escribe en `data_root` salvo que sea un productor explícito y
  documentado (el proyecto está migrando a `out_root`).

### 2.3. `README.md` ideal

La prosa es manual; el bloque generado va al final y no se toca a mano:

```markdown
# Mi módulo (`mi_modulo`)

> **Última modificación:** AAAA-MM-DD
> **Tipo:** módulo GUI · **Orden:** 200 · **Categoría:** general

## Qué hace
...y qué NO demuestra.

## Entradas
| Entrada | Obligatoria | Formato |
|---|---|---|
| Genoma / genes | sí | `data/regulation/<genoma>/genes.tsv` |

## Salidas
`out/mi_modulo/<genoma>/resultado.tsv` con columnas `a, b, c`.

## Herramientas y bases de datos
| Recurso | Uso | Licencia | Crédito |
|---|---|---|---|
| **Herramienta real** | para qué | licencia | [cita](https://doi.org/...) |

## Cómo se ejecuta
```bash
python -m modules --selftest mi_modulo
```

## Benchmark
**Estado:** `partial` / sin gold; ver `benchmarks/registry.tsv`.

<!-- auto:contract:start -->
(el bloque lo escribe tools/modules/docgen.py; no editar)
<!-- auto:contract:end -->
```

El bloque generado resume contrato, entradas, salidas (incluida la convención
`out/<id>/<genoma>/` y `run_manifest.json`), créditos, benchmark, GUI y enlaces.
Se regenera con `docgen.py --write`; `--check` falla si está desactualizado.

## 3. Ciclo de vida: de script a módulo

1. **Script** (`scripts/…`): prototipo. No es contrato; puede cambiar.
2. **Módulo**: se crea `modules/<id>/{__init__.py,module.py,README.md}` con el
   mínimo del §2 y se prueba `python -m modules --selftest <id>` y
   `python -m modules --list`.
3. **Contrato**: se completan `scope`, `modes`, `input_kind`, `consumes`,
   `produces` y `deliverable` **derivándolos** de la sección Entradas/Salidas
   del README, del `run_fn` (claves de `outputs`, escrituras/lecturas bajo
   `ctx.data_root`/`ctx.out_root`) y de `modules/artifacts.py`. Herramienta de
   apoyo: `python3 tools/modules/audit_contract.py` (muestra candidatos y
   deuda; `--check` falla si queda deuda sin declarar).
4. **DAG**: `python3 -c "from modules.dag import build_dag; build_dag()"` no
   debe tener ciclos (`dag.cycles == ()`); `tests/test_module_dag.py` lo cubre.
5. **Docs**: `python3 tools/modules/docgen.py --write` (bloque por README),
   `python3 tools/modules/sync_credits.py --write` (créditos) y
   `python3 tools/modules/generate_registry.py --write` (registro).
6. **CI**: `pytest tests/test_module_contract.py tests/test_credits.py
   tests/test_docgen.py tests/test_module_dag.py`.

## 4. Créditos por decoradores

El vínculo módulo → fuente se declara junto al `run_fn`
(`modules/credits.py`):

```python
from modules.credits import credit

@credit("SRC:pyrodigal", role="predicción de CDS")
@credit("SRC:trnascan", role="anotación de tRNA")
def _run(ctx, inputs):
    ...
```

- `@credit(*source_ids, role="")` **solo** adjunta atributos; no envuelve la
  función ni cambia su comportamiento. Se puede apilar.
- `declare(module_id, *source_ids, role="")` hace lo mismo para `run_fn`
  generados o importados.
- `credits_for(module_id)` combina decoradores/declaraciones con la columna
  `module` de `provenance/sources.tsv` (pista histórica) y devuelve
  diccionarios con `source_id`, `name`, `role`, `origin`, `url`, `license`.
- `validate()` falla si un módulo cita un `SRC:*` desconocido o duplicado.
- `modules/base.py` incluye los créditos en cada `run_manifest.json`.
- Documentación generada: `docs/CREDITS_MODULES.md` y `.json`; la GUI de
  créditos los lee con `webapp/credits.py::module_sources`.
- **Honestidad:** si el README menciona una herramienta que el módulo no
  ejecuta, no se acredita; se anota como deuda en `docs/CREDITS_MODULES.md`.

## 5. Benchmark y GUI

- **Benchmark**: cada módulo declara su estado en `benchmarks/registry.tsv`
  (`module`, `status`, `dataset`, `metric`, `value`, `source`). Estados
  habituales: `partial`, `no_gold`, `validated`. Un benchmark no convierte una
  predicción en verdad: `no_gold` es un estado válido.
- **GUI**: no se edita `app.py` para añadir un módulo. `registry.discover()`
  lo descubre, `module_ui.py` dibuja sus `options`, `status()`, `selftest()`,
  `estimate()`, `run_label` e `input_kind`. Un módulo experimental se marca con
  `experimental=True`.

## 6. Deuda del registro `out_root` (2026-12-01)

El contrato de los módulos (88 actuales; 86 al cerrar la task-3) se completó en la task-3, pero el catálogo de
artefactos no creció al mismo ritmo. Para no refactorizar el DAG en esa tarea,
la deuda quedó **declarada y visible**:

- `modules/artifacts.py::UNREGISTERED_ARTIFACTS`: conjunto de ids lógicos que
  los módulos citan y que **no** tienen `ArtifactSpec`. Son dos familias:
  1. **salidas `out_root`** (`out/<módulo>/<genoma>/…`): p. ej.
     `metabolism_network`, `dna_loop_sites`, `pocket_metal_labels`,
     `tf_effector_structure`, `condition_edges`, `closure_audit`. Algunas ya
     están en `modules/planner.py::OUT_ARTIFACTS`; el resto espera ese mapa.
  2. **entradas externas todavía sin catalogar**: `chebi_names`,
     `ligand_names`, `candidate_decision_matrix`, `dna_sites`, `transport`,
     `sigma_factors`, `cycles`/`cycle_edges` (estas dos dependen del refactor
     GenomeIR).
- `tools/modules/audit_contract.py` distingue «sin registrar» de «sin registrar
  y sin declarar»: un artefacto en `UNREGISTERED_ARTIFACTS` es deuda declarada;
  uno fuera de la lista es un error de CI.
- `docs/MODULE_REGISTRY.md` lista la deuda por módulo y
  `docs/CREDITS_MODULES.md` el inventario completo.

Artefactos **data-root** incorporados al registro al completar el contrato
(porque su `run_fn` escribe de verdad en `data/`):

| Artefacto | Ruta en `data_root` | Productor |
|---|---|---|
| `prodoric_pwms` | `regulatory/external/prodoric/pwms/{genome}.tsv` | `prodoric_pwms` |
| `pocket_allosteric_allopred` | `sigma/structures/pocket_allosteric_allopred.tsv` | `pocket_pipeline` |
| `allosteric_consensus` | `sigma/structures/allosteric_consensus.tsv` | `pocket_pipeline` |

Para cerrar la deuda: (a) si el artefacto vive en `data_root`, añadir su
`ArtifactSpec` y su productor; (b) si vive en `out_root`, añadir su plantilla a
`modules/planner.py::OUT_ARTIFACTS`; (c) quitar el id de
`UNREGISTERED_ARTIFACTS` y regenerar docs + tests.

## 7. Comandos de referencia

```bash
# Auditoría del contrato (candidatos, deuda, README sin bloque)
python3 tools/modules/audit_contract.py
python3 tools/modules/audit_contract.py --json build/contrato.json

# Documentación por módulo (bloque generado)
python3 tools/modules/docgen.py --write
python3 tools/modules/docgen.py --check

# Créditos por módulo
python3 tools/modules/sync_credits.py --write
python3 tools/modules/sync_credits.py --check

# Registro de módulos y artefactos
python3 tools/modules/generate_registry.py --write
python3 tools/modules/generate_registry.py --check

# Pruebas
pytest tests/test_module_contract.py tests/test_credits.py \
       tests/test_docgen.py tests/test_module_dag.py
```

## 8. Estado actual (2026-12-01)

Ver cifras vivas en [`MODULE_REGISTRY.md`](MODULE_REGISTRY.md):

- **90** módulos autodescubiertos (1 paquete aislado: `dna_loop_discovery`).
- **85/86** con contrato completo (`deliverable` + `consumes` + `produces`);
  los 5 módulos del refactor GenomeIR (`genome_ir`, `control_loops`,
  `regulatory_cycles`, `case_template_transfer`, `operon_regulator_candidates`)
  cierran su contrato en su propia tarea.
- **69/86** con al menos una fuente acreditada; **17** sin crédito verificado
  (deuda visible en `CREDITS_MODULES.md`; no se inventan fuentes).
- **68** artefactos `data_root` registrados; **72** ids lógicos declarados como
  deuda.
