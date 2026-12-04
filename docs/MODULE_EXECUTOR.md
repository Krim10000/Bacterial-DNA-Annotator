# Ejecutor del DAG de módulos

> **Última modificación:** 2026-11-29
> **Qué es este archivo:** la capa que convierte el plan de
> `modules/dag.py` en ejecución real sobre un genoma, con staging, omisiones
> explícitas y un informe serializable.
> **Código:** `modules/executor.py`, `webapp/staging.py`
> **Pruebas:** `tests/test_module_executor.py`

## 1. Qué resuelve

`modules/dag.py` responde *qué falta y quién lo produce* sin ejecutar nada.
`modules/executor.py` da el paso siguiente:

1. construye el DAG con `build_dag()` y obtiene el orden topológico;
2. resuelve cada módulo por artefactos con `DAG.resolve()`;
3. ejecuta `Module.run(ctx, inputs)` con el `RunContext` correcto y la entrada
   que declara `Module.input_kind`;
4. publica los artefactos producidos en `data_root`/`out_root` **sin
   sobrescribir** tablas existentes;
5. degrada con motivo: `skipped` si falta un recurso externo, gold, FASTA o
   estructura; `blocked` si un productor falló u omitió su salida.

No inventa datos ni intenta resolver todos los binarios. Si un módulo no está
disponible, se omite con el texto de su `status()`; si un productor falla, sus
dependientes quedan `blocked`.

## 2. API

```python
from modules.executor import execute

report = execute(
    genome,                 # id del genoma
    data_root,              # raíz de datos del proyecto
    out_root,               # raíz de salidas / espacio de trabajo
    module_ids=None,        # None = todos; str o iterable de ids
    dry_run=False,          # True = solo planifica
    max_modules=0,          # 0 = sin límite
    *,
    dag=None,               # DAG ya construido (pruebas)
    config=None,            # {"modulo": {"opcion": valor}}
    sandbox=True,           # trabajar sobre copia temporal de data_root
    genome_path=None,       # FASTA explícito
    log=None,               # callable(str); por defecto silencioso
    cleanup=True,           # borrar el espacio de trabajo al terminar
)
```

Devuelve un `ExecutionReport` con:

| Campo | Tipo | Contenido |
|---|---|---|
| `status` | `str` | Estado global (`planned`, `ok`, `partial`, `error`, `blocked`, `skipped`, `empty`). |
| `elapsed` | `float` | Segundos totales. |
| `outputs` | `dict` | `{módulo: {clave_salida: ruta}}` de los módulos ejecutados. |
| `skip_reason` | `dict` | `{módulo: motivo}` de módulos `skipped` o `blocked`. |
| `benchmark` | `dict` | Conteos, módulos ejecutados, tiempo y throughput. |
| `modules` | `list[ModuleExecution]` | Detalle por módulo. |
| `counts` | `dict` | Conteo por estado de módulo. |
| `plan` | `dict` | `Plan.as_dict()` inicial. |
| `staging` | `dict` | Espacio de trabajo, enlaces/copias y artefactos publicados. |

`report.as_dict()` devuelve solo tipos JSON (`Path`, `set`, `NaN` y dataclasses
se normalizan) y `report.to_json()` lo serializa. También se puede indexar:
`report["status"]`, `report["outputs"]`, `report["skip_reason"]`,
`report["benchmark"]`, `report["modules"]`.

### `ModuleExecution`

Campos: `module`, `status`, `dag_status`, `elapsed`, `outputs`, `skip_reason`,
`error`, `metrics`, `warnings`, `benchmark`, `staged`, `inputs`.

`staged` mapea `artefacto -> {"status", "source", "target", ...}`. Los estados
de publicación son `published`, `kept_existing`, `present`, `not_produced`,
`missing_source` y `unavailable`.

### `resolve_inputs`

```python
from modules.executor import resolve_inputs

inputs, skip_reason, detail = resolve_inputs(
    module, genome, data_root, out_root,
    genome_path=None, registry=None, shared_results=None)
```

Resuelve la entrada de un módulo sin ejecutarlo. Es útil para probar el
staging y para saber por qué un módulo se omitiría. Nunca lanza procesos ni
escribe archivos.

## 3. Entradas según `Module.input_kind`

| `input_kind` | Entrada que recibe `Module.run` | Búsqueda |
|---|---|---|
| `genome` | `str` con el id del genoma | — |
| `fasta` | `[(f"{genome}.fna", bytes_descomprimidos)]` | `genomes/{genome}.{fna,fa,fasta,...}` y `raw/{genome}_genomic.fna.gz` (también `raw_excluded/`) |
| `proteins` | `[{"id": ..., "aa": ...}]` | `annotations_ab_initio/{genome}/proteins.faa`; si no existe, reutiliza el resultado de `annotation` en memoria |
| `structure` | `[(nombre, bytes)]` de PDB/mmCIF | `metabolism/targets/structures`, `structures/{genome}`, `sigma/structures/{genome}`; máx. 200 archivos |
| `None` | `None` (salvo ids especiales) | `annotation`, `rrna`, `oric` y `ghost` reciben FASTA; `metabolism` recibe proteínas |

Los módulos con `input_kind=None` que solo leen tablas (`evidence`,
`structure`, `pocket_metals`, `pocket_allostery`, `targets`, `validation`)
reciben `None`. No se les inventa un archivo.

Si no hay FASTA, los módulos que lo necesitan se marcan `skipped` con un motivo
que incluye la ruta buscada. Si no hay estructura, los módulos que consumen
`structures` (o declaran `input_kind="structure"`) se marcan `skipped` con
`sin estructura ...`. El ejecutor no descarga ni pliega nada.

## 4. Estados

### Estado de un módulo

| `status` | Significado |
|---|---|
| `done` | `Module.run` devolvió `ok=True`; se publicaron sus artefactos. |
| `skipped` | No se ejecutó con motivo: externo/gold ausente, sin FASTA/estructura, `status()` no disponible o límite `max_modules`. |
| `blocked` | Un productor directo falló u omitió su salida, o faltan productores que no llegaron a ejecutarse. |
| `error` | `Module.run` lanzó o devolvió `ok=False`. |
| `planned` | Solo en `dry_run`: el módulo está listo para ejecutarse. |

Cada módulo conserva además `dag_status` con el estado de `DAG.resolve()`
(`ready`, `waiting`, `skipped_external`, `skipped_gold`,
`blocked_missing_producer`, `blocked_unknown`, `blocked_cycle`).

### Estado global

| `status` | Significado |
|---|---|
| `planned` | `dry_run=True`; no se ejecutó ni escribió nada. |
| `ok` | Al menos un módulo `done` y ningún `error` (las omisiones son esperadas). |
| `partial` | Hay `done` y también `error`. |
| `error` | Hay `error` y ningún `done`. |
| `blocked` | Ningún `done`, ningún `error`, y al menos un `blocked`. |
| `skipped` | Ningún `done` ni `error`; todo se omitió. |
| `empty` | `module_ids` no seleccionó ningún módulo. |

## 5. Staging y no sobrescritura

Con `sandbox=True` (por defecto) el ejecutor crea
`out_root/exec_<genoma>_<aleatorio>/data` y trabaja ahí:

- enlaza las bases de solo lectura (`db`, `models`, `rfam_models`,
  `reactions`, `regulondb`, `dbtbs`, `reference_genomes`, etc.);
- copia las tablas pequeñas por genoma y enlaza las grandes o globales;
- materializa `sigma/structures` archivo por archivo porque
  `pocket_evidence` escribe ahí;
- al terminar, publica cada artefacto en `data_root` **solo si el destino no
  existe** (`kept_existing` en caso contrario);
- borra el espacio de trabajo salvo `cleanup=False`.

`webapp/staging.py` expone las piezas reutilizables:

```python
from webapp.staging import create_workspace, seed_workspace, publish

ws = create_workspace("ecoli_k12", "data", "results/executor")
seed_workspace(ws, "data", "ecoli_k12", registry=dag.registry)
publish("results/executor/annotation/x.gff3",
        "data/annotations_ab_initio/ecoli_k12/annotation.gff3")
ws.cleanup()
```

`publish()` nunca pisa un destino existente por defecto y devuelve
`published`, `kept_existing`, `missing_source` o `conflict`. La copia de
archivos es atómica (`temporal` + `os.replace`).

`build(res, data_root, out_root)` se mantiene con la misma API que usaba
`webapp.module_pipeline`: crea una raíz temporal con enlaces a las bases y las
tablas mínimas de un FASTA anotado en memoria.

### Sin sandbox

`execute(..., sandbox=False)` pasa `data_root` directamente a los módulos. Es
más rápido y útil para inspeccionar, pero un módulo que escriba en
`data_root` puede pisar una tabla existente. El ejecutor **nunca** publica
encima de un destino existente; el riesgo lo asume el propio módulo.

## 6. CLI

```bash
python -m modules.executor \
  --genome ecoli_k12 \
  --data-root data \
  --out results/executor \
  --dry-run
```

Opciones:

| Opción | Efecto |
|---|---|
| `--genome ID` | Obligatoria. |
| `--data-root PATH` | Raíz de datos (default `data`). |
| `--out PATH` / `--out-root PATH` | Raíz de salidas (default `results/executor`). |
| `--module ID` | Limita a ese módulo; repetible. |
| `--dry-run` / `--plan` | Solo planifica; no ejecuta ni escribe. |
| `--max-modules N` | Máximo de módulos a ejecutar (0 = sin límite). |
| `--no-sandbox` | Trabaja directo sobre `data_root`. |
| `--genome-path PATH` | FASTA explícito. |
| `--quiet` | No imprime progreso en `stderr`. |

Sin `--dry-run` el informe se escribe en
`out_root/<genoma>_execution.json`. La salida estándar es el JSON del informe.
Código de salida: `0` para `ok`/`planned`/`skipped`/`empty`, `1` para
`partial`/`error`/`blocked`, `2` para un error de argumentos o de genoma.

## 7. Ejemplo

```python
from modules.executor import execute

# 1) Plan en seco: no crea directorios ni ejecuta.
plan = execute("ecoli_k12", "data", "results/executor", dry_run=True)
print(plan.status, plan.counts)
for step in plan.modules:
    print(step.status, step.module, step.skip_reason or "")

# 2) Ejecución real de la cadena de regulación.
report = execute("ecoli_k12", "data", "results/executor",
                 module_ids=["regulation", "regulon"])
print(report.status, report.elapsed)
for step in report.modules:
    if step.status == "done":
        print("✅", step.module, step.outputs)
    else:
        print("⏸️", step.module, step.skip_reason or step.error)
```

Ejemplo de genoma nuevo sin FASTA:

```python
r = execute("nuevo_genoma", "data_vacia", "out",
            module_ids=["annotation"])
r.modules[0].status        # 'skipped'
r.modules[0].skip_reason   # 'sin FASTA para nuevo_genoma: ...'
```

## 8. Pruebas

```bash
python -m pytest tests/test_module_executor.py -q
```

Las 17 pruebas cubren, sin depender de `data/`:

- `dry_run` no ejecuta, no crea salidas y no toca un `data_root` con datos;
- un registro sintético ejecuta un módulo falso y publica su artefacto;
- un productor fallido marca `blocked` a su dependiente;
- un recurso externo y uno gold ausentes producen `skipped` con motivo;
- `annotation` real no corre sin FASTA y no crea nada;
- `find_fasta` encuentra `raw/{genoma}_genomic.fna.gz` y descomprime;
- la entrada `proteins` se lee del artefacto y se entrega como `[{id, aa}]`;
- un módulo `input_kind="structure"` se omite sin PDB/mmCIF y corre con uno;
- el staging no sobrescribe una tabla existente (`kept_existing`);
- `max_modules` limita la ejecución;
- `module_ids` acota sin bloquear si el artefacto ya existe y bloquea si falta;
- el informe serializa `Path`, `set` y `NaN`;
- el CLI `--dry-run` devuelve JSON y no crea `out_root`.

Resultado esperado: **17 passed**.

## 9. Límites

- **Binarios y datos externos**: el ejecutor no instala, descarga ni configura
  herramientas. Usa `Module.status()` y omite con el motivo; un módulo listo
  por artefactos puede seguir fallando si falta un binario, y eso se reporta
  como `skipped` (status) o `error` (run).
- **Envoltorios que lanzan scripts**: varios productores (`regulon`,
  `mobile_typing`, `taxonomy_assign`, `structure_fetch`, `gap_evidence`,
  `gap_target`, `target_map`, `pocket_evidence`) ejecutan scripts que escriben
  rutas del proyecto o un prefijo `data/` extra. El sandbox no puede impedir
  que un subprocess escriba fuera de `ctx.data_root`; esos módulos se ejecutan
  solo si el usuario los pide y el informe conserva sus advertencias.
- **Artefactos de alcance proyecto**: `gaps`, `gap_evidence`, `gap_target`,
  `target_map`, `pockets`, `structures` son tablas/directorios agregados. Que
  existan no garantiza filas para el genoma; `DAG.resolve()` ya lo advierte.
- **Artefacto ya existente**: dentro de la ejecución, los consumidores ven la
  versión recién calculada en el espacio de trabajo; en `data_root` se conserva
  la tabla existente (`kept_existing`). Así el run es coherente sin pisar el
  proyecto. Si se quiere reemplazar una tabla, hay que hacerlo fuera del
  ejecutor, de forma explícita.
- **Módulos resumen**: `regulation`, `complexes`, `membrane`, `taxonomy`,
  `mobile`, `protein_class` leen tablas ya calculadas y escriben un resumen en
  `out_root`; no crean una capa nueva en `data_root`. El ejecutor no les
  inventa una salida: quedan `done` con su resumen, pero no publican una tabla
  canónica.
- **`module_ids` es un filtro, no una expansión**: si se pide solo un módulo y
  su productor no está seleccionado ni sus artefactos existen, el módulo queda
  `blocked` con el productor pendiente. El ejecutor no ejecuta dependencias
  fuera de la selección.
- **Sin reanudación ni paralelismo**: el orden es secuencial y topológico. No
  hay reanudación de un paso a medias, checkpointing ni ejecución paralela.
- **`ctx.results` compartido**: los módulos ven los resultados de los
  anteriores en la misma ejecución (por ejemplo, `metabolism` puede reutilizar
  las proteínas de `annotation`). No se persiste entre ejecuciones.
- **Espacio de trabajo**: con `cleanup=True` el directorio temporal se borra;
  el informe conserva sus rutas, pero dejan de existir. Usa `cleanup=False`
  para depurar. Los artefactos publicados y las salidas de `out_root`
  permanecen.
- **Rutas de salida**: `outputs` usa rutas absolutas o relativas tal como las
  devuelve el módulo; no se normalizan a un esquema único.
- **No se modificaron** los módulos existentes, la webapp, los documentos ni
  los créditos. Este ejecutor solo consume su contrato.
