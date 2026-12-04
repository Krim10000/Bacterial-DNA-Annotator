# Aristas condición/entorno → TF (`condition_edges`)

> **Última modificación:** 2026-11-30
> **Tipo:** módulo GUI · **Orden:** 45 · **Categoría:** regulación
> **Fuente de verdad del comportamiento:**
> [`module.py`](module.py) y
> [`docs/CONDITION_EDGES.md`](../../docs/CONDITION_EDGES.md).

## Qué hace

Enlaza una **tabla de referencia curada** condición/metabolito→TF con los TF
del genoma y con las aristas locales ya publicadas por `effector_consensus`:

```text
data/regulatory/conditions/condition_sensor_map.tsv   (referencia curada)
        +
data/regulation/<genoma>/genes.tsv
data/regulation/<genoma>/regulon.json
data/tf_candidates/<genoma>/tf_candidates.tsv
        +
out/effector_consensus/<genoma>/tf_effector_edges.tsv   (opcional)
out/transport_inference/<genoma>/transport_inference.tsv (opcional)
        │
        ▼
modules/condition_edges
        │
        ├─ out/condition_edges/<genoma>/condition_edges.tsv
        └─ out/condition_edges/<genoma>/summary.json
```

No calcula sensores, no hace homología y no crea pares nuevos: solo publica
los diez pares conocidos de la tabla cuando el TF está presente en el genoma o
cuando existe una arista local de efector para ese TF.

## Entradas

| Entrada | Ruta | Obligatoria | Uso |
|---|---|---|---|
| Referencia | `data/regulatory/conditions/condition_sensor_map.tsv` | sí | filas `curated_reference`; sin ella `run()` falla |
| Genes | `data/regulation/<genoma>/genes.tsv` | no | anota el gen local en `evidence`; **no** basta para emitir |
| Regulón | `data/regulation/<genoma>/regulon.json` | no | confirma TF local (`tfs_present`, nodos `tf` y aristas) |
| Candidatos TF | `data/tf_candidates/<genoma>/tf_candidates.tsv` | no | confirma TF local (`tf_candidate=yes`) |
| Consenso de efectores | `out/effector_consensus/<genoma>/tf_effector_edges.tsv` | no | soporte local curado del par |
| Transporte | `out/transport_inference/<genoma>/transport_inference.tsv` | no | contexto de transporte del metabolito; nunca demuestra sensor |

`genes.tsv` se usa para evidencia, pero un gen aislado no emite fila. La
presencia local válida es `tf_candidates`/`regulon` o una arista de
`effector_consensus`, tal como pide el contrato.

## Tabla de referencia

Columnas exactas:

```text
tf, condition, metabolite, effect, sign, source, evidence
```

Pares publicados (la fuente completa está en
[`condition_sensor_map.tsv`](../../data/regulatory/conditions/condition_sensor_map.tsv)):

| TF | Condición | Metabolito | `effect` | `sign` |
|---|---|---|---|---|
| FNR | anaerobiosis | O2 | inhibits | − |
| Fur | iron-replete | Fe2+ | co_repressor | + |
| PerR | H2O2 stress | H2O2 | inactivates | − |
| PhoP | phosphate limitation | phosphate | activates | + |
| VpsT | high c-di-GMP | c-di-GMP | activates | + |
| LasR | C12-HSL quorum sensing | C12-HSL | activates | + |
| RhlR | C4-HSL quorum sensing | C4-HSL | activates | + |
| AgrA | AIP quorum sensing | AIP | activates | + |
| CcpA | glucose excess | glucose | activates | + |
| CRP | glucose limitation | cAMP | activates | + |

`sign` es el efecto de la condición/metabolito sobre la **actividad del TF**:
`+` la aumenta y `−` la reduce. No es el signo sobre los genes diana. `effect`
es un vocabulario corto (`activates`, `inhibits`, `inactivates`,
`co_repressor`).

## Salida

```text
out/condition_edges/<genoma>/condition_edges.tsv
out/condition_edges/<genoma>/summary.json
```

`condition_edges.tsv` tiene exactamente:

```text
genome, tf, condition, metabolite, effect, sign, source, evidence,
claim_level, status
```

`claim_level` siempre es `curated_reference`. `source` es la cita de la tabla
de referencia; `evidence` concatena la referencia con la evidencia local
(`tf_candidates`, `regulon`, `effector_consensus`, `transport_inference`) sin
copiar tablas completas.

Estados:

| `status` | Significado |
|---|---|
| `reference` | TF confirmado localmente y una arista curada de `effector_consensus` coincide en metabolito/condición y signo |
| `candidate` | TF confirmado localmente, pero sin coincidencia local curada |
| `not_checked` | el TF solo consta como gen no candidato o arista de efector; no se comprobó su identidad como TF |

`summary.json` declara `n_rows`, `n_reference`, `n_candidate`,
`n_not_checked`, `n_tfs_present`, `n_tfs_confirmed`, `n_reference_pairs`,
`missing_pairs`, `skipped_pairs`, disponibilidad de cada entrada, conteos por
TF/condición/metabolito y advertencias.

## Opciones

| Opción | Default | Qué hace |
|---|---|---|
| `include_candidates` | `true` | emite pares de referencia con TF confirmado pero sin soporte local curado |
| `include_not_checked` | `true` | emite pares cuyo TF solo consta como gen o arista de efector |

## Cómo se ejecuta

```bash
python -m modules --describe condition_edges
python -m modules --selftest condition_edges
```

Desde Python:

```python
from pathlib import Path
from modules import get
from modules.base import RunContext

mod = get("condition_edges")
ctx = RunContext(Path("data"), Path("out"), mod.defaults())
res = mod.run(ctx, "ecoli_k12")
print(res.ok, res.error, res.metrics)
```

Autoprueba sintética, sin red ni datos reales: FNR/O2 y Fur/Fe como
`reference`, PerR/H2O2 como `candidate` sin soporte local, y LasR ausente sin
inventar fila.

## Límites

- **El enlace es por nombre de TF**, como en el resto de la cadena de
  efectores. No se verifica ortología ni especificidad de especie. Una fila
  `reference` no demuestra que el par esté demostrado en este genoma.
- `transport_inference` es una inferencia suave: se usa como contexto y nunca
  convierte una fila en `reference`.
- `effector_consensus` puede traer `status=conflict`; la coincidencia curada se
  conserva y se anota el conflicto, no se oculta.
- **No cierra** ningún lazo: condición→TF no implica regulación de genes,
  unión al ADN, transporte ni fenotipo.
- No se consultan PRODORIC ni RegulonDB en runtime, y no se usan CASES/GT.
- No hay gold universal condición→TF: el benchmark es `partial`/`no_gold` y no
  se reporta F1.
- Si falta la tabla de referencia, `run()` falla con un error explícito; no
  devuelve una tabla vacía como si hubiera comprobado algo.

## Herramientas y bases de datos

| Recurso | Uso en este módulo | Crédito |
|---|---|---|
| Literatura primaria/revisiones | pares conocidos de la tabla de referencia | citas en `source` y en [`docs/CONDITION_EDGES.md`](../../docs/CONDITION_EDGES.md) |
| `tf_candidates`, `regulon.json`, `genes.tsv` | presencia local del TF | anotaciones internas del proyecto |
| `effector_consensus` | soporte local curado | ver ficha y [`CREDITOS.md`](../../CREDITOS.md) |
| `transport_inference` | contexto de transporte (opcional) | ver ficha y créditos |

El módulo no descarga ni redistribuye bases externas. No usa PRODORIC ni
RegulonDB en runtime.

## Créditos

Fuentes y créditos completos del proyecto: [`CREDITOS.md`](../../CREDITOS.md).
Aviso de datos: [`DATA_NOTICE.md`](../../DATA_NOTICE.md). Este módulo solo
agrega referencias bibliográficas ya citadas en la tabla y artefactos internos;
no incorpora datos nuevos de terceros.

## Benchmark

**Estado:** `partial` · **Gold:** `no_gold` · **Métrica:** cobertura de pares y
soporte local, no F1.

Los diez pares son una lista curada de referencia, no un conjunto de
validación. El módulo informa cuántos pares se emiten, cuántos tienen soporte
local y cuántos TF de la tabla no aparecen en el genoma. Las pruebas
[`tests/test_condition_edges.py`](../../tests/test_condition_edges.py) son
sintéticas, sin red y sin datos reales.

## Documentación relacionada

- [Aristas condición/entorno → TF](../../docs/CONDITION_EDGES.md)
- [Consenso de efectores](../effector_consensus/README.md)
- [Contexto de efectores](../effector_context/README.md)
- [Módulos](../README.md)
- [Créditos](../../CREDITOS.md)

<!-- auto:contract:start -->

## Contrato del módulo (generado)

> Generado por `tools/modules/docgen.py` a partir de `module.py`, `modules/artifacts.py`, `provenance/sources.tsv` y `benchmarks/registry.tsv`.
> No editar a mano: edita el contrato y ejecuta `python3 tools/modules/docgen.py --write`.

| Campo | Valor |
|---|---|
| `id` | `condition_edges` |
| `name` | Aristas condición → TF |
| `version` | `0.1.0` |
| `scope` | `catalog_species` — especie activa + catálogo del proyecto. |
| `modes` | `species` (Especie) |
| `input_kind` | `genome` — id del genoma activo (lo elige la GUI). |
| `deliverable` | `condition_edges` |
| `experimental` | no |
| `gpu` | no |

### Entradas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `genes` | `data/regulation/{genome}/genes.tsv` | Genes normalizados con coordenadas, hebra y producto. |
| `regulon` | `data/regulation/{genome}/regulon.json` | Regulón TF–operón con aristas y evidencia; lo produce ``regulon``. |
| `tf_candidates` | `data/tf_candidates/{genome}/tf_candidates.tsv` | Candidatos de factor de transcripción. |
| `effector_consensus` | `out/effector_consensus/<genoma>/tf_effector_edges.tsv` | salida lógica bajo `out_root` (sin `ArtifactSpec`). |
| `transport_inference` | `out/<módulo>/<genoma>/ (id lógico)` | entrada lógica sin `ArtifactSpec` (deuda declarada). |

### Salidas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `condition_edges` | `out/<módulo>/<genoma>/ (id lógico)` | artefacto lógico sin `ArtifactSpec`; deuda declarada en `modules/artifacts.py`. |

- **Principal** (`deliverable`): `condition_edges`.
- **Carpeta de ejecución**: `out/condition_edges/<genoma>/` (o `out/condition_edges/` si la salida no es por genoma).
- **Manifiesto**: cada ejecución deja `run_manifest.json` con el contrato, las opciones, las entradas, las salidas, las métricas y los créditos (ver `modules/store.py`).
- **Deuda de registro**: `condition_edges` son ids lógicos fuera de `data_root`; ver `docs/MODULE_CONTRACT.md`.

### Créditos

Sin fuentes externas verificables para este módulo. No se inventan créditos: la deuda está documentada en `docs/CREDITS_MODULES.md`.

### Benchmark

| Estado | Dataset | Métrica | Valor | Fuente |
|---|---|---|---|---|
| partial | tabla curada+TF locales | condición→TF | K-12 5 reference; Bsub 5 candidate | `docs/CONDITION_EDGES.md` |

### GUI

- Autodescubierto en la página **Módulos** (`modules/registry.py`); no hay registro central que editar.
- **2 opciones**: `include_candidates`, `include_not_checked`.
- Botón de ejecución: «Construir aristas condición→TF»; `input_kind=genome`.

### Enlaces

- [`module.py`](module.py) — contrato y ejecución.
- [`docs/MODULE_CONTRACT.md`](../../docs/MODULE_CONTRACT.md) — plantilla y ciclo de vida de un módulo.
- [`docs/MODULE_REGISTRY.md`](../../docs/MODULE_REGISTRY.md) — registro generado (contrato + DAG).
- [`docs/CREDITS_MODULES.md`](../../docs/CREDITS_MODULES.md) — créditos por módulo y cobertura.
- [`provenance/sources.tsv`](../../provenance/sources.tsv) — registro de fuentes.

<!-- auto:contract:end -->
