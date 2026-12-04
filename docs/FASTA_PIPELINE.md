# ¿Qué corre cuando un usuario sube un FASTA?

> **Última modificación:** 2026-11-27
> **Respuesta corta:** hoy corre un **pipeline base** de capas, no los 24
> módulos. Los módulos que dependen de estructuras o de tablas de los 400
> genomas no se pueden ejecutar sobre un FASTA crudo sin un paso previo.
> **Plan visible:** `python -m modules --plan-fasta`.

## 1. Lo que sí corre hoy

La GUI de **Anotar FASTA** llama a `webapp/pipeline_adapter.py`. Esa ruta
ejecuta, en orden y degradando si falta una dependencia:

```text
annotate (CDS/tRNA/rRNA/ORFs/desiertos)
  → ncRNA (Infernal/Rfam)
  → taxonomía local (si hay panel)
  → regulación por reglas
  → función (DIAMOND/Swiss-Prot)
  → dominios (Pfam/HMMER)
  → estructura B (estado/filtros)
  → contexto C
  → complejos (vecindad/firma/transferencia)
  → membrana (hmmscan)
  → oriC (ORCA/skew)
  → metabolismo (opcional)
  → informe
```

Eso cubre los módulos marcados `core`:

```text
annotation, rrna, oric, regulation, complexes, ghost, membrane
```

`taxonomy`, `metabolism` y `structure` aparecen en el adapter con matices:
taxonomía necesita panel precalculado; metabolismo es opcional; estructura B no
es el módulo `structure` (que resume tablas del proyecto).

## 2. Lo que no corre hoy

| modo | módulos | por qué |
|---|---|---|
| `derived` | `metabolism`, `protein_cost`, `tf_candidates`, `ncrna_go`, `go_mf_cc`, `go_bp`, `labels`, `sigma`, `protein_class` | **cadena derivada integrada** con staging; `protein_class` sigue requiriendo `gene_evidence` |
| `structure` | `pockets` | necesita PDB/mmCIF plegado o descargado |
| `project` | `evidence`, `structure`, `pocket_metals`, `pocket_allostery`, `mobile`, `taxonomy`, `targets`, `validation` | leen tablas precalculadas de los 400 genomas o de bases curadas |

No es un olvido: ejecutar `targets` o `validation` sobre un FASTA nuevo sin
datos produciría errores o “ceros” falsos. El módulo debe declarar
`not_available` con motivo, no inventar.

## 2.1 Cadena derivada integrada

Después de anotar, la GUI puede ejecutar en orden:

```text
protein_cost
tf_candidates
ncrna_go
go_mf_cc → go_bp
labels
sigma
```

`metabolism` se ejecuta solo si el usuario lo pide en el pipeline base.

Cada módulo:

1. comprueba que su dependencia anterior terminó;
2. comprueba `status()` sobre una raíz de staging;
3. si falta un insumo, se omite con motivo;
4. si falla, los dependientes no arrancan.

Implementación:

```text
webapp/staging.py         escribe el genoma nuevo en una raíz temporal
webapp/module_pipeline.py ordena y ejecuta la cadena
```

La raíz temporal enlaza las bases del proyecto (`db`, `regulondb`, `labels/
external`, `sigma/structures`, etc.) y escribe `annotations/`,
`annotations_ab_initio/`, `regulation/` y `labels/go_mf_cc/` del genoma nuevo.

CLI equivalente:

```bash
python -m webapp.module_pipeline genoma.fna --outdir results/
```

En la GUI, la casilla **“Ejecutar módulos derivados”** está activada por
defecto después de anotar.

## 3. Orden correcto

```bash
python -m modules --plan-fasta
```

Salida resumida:

```text
✅ 10 annotation      core
✅ 11 rrna            core       después de annotation
✅ 15 oric            core       después de annotation
⏸️ 20 metabolism      derived    después de annotation
🗂️ 21 evidence        project    después de metabolism
⏸️ 25 protein_cost    derived    después de annotation
⏸️ 28 protein_class   derived    después de annotation
⏸️ 29 ncrna_go        derived    después de annotation
✅ 30 regulation      core       después de annotation
⏸️ 31 go_mf_cc        derived    después de annotation
⏸️ 32 labels          derived    después de regulation
⏸️ 33 go_bp           derived    después de go_mf_cc
⏸️ 35 sigma           derived    después de regulation/labels
🗂️ 40 structure       project    después de annotation
🧬 41 pockets         structure  después de annotation
🗂️ 42 pocket_metals   project    después de pockets
🗂️ 43 pocket_allostery project   después de pockets
✅ 45 complexes       core       después de annotation
🗂️ 50 mobile          project    después de annotation
✅ 60 ghost           core       después de annotation
🗂️ 70 taxonomy        project    después de annotation
✅ 80 membrane        core       después de annotation
🗂️ 90 targets         project    después de metabolism
🗂️ 100 validation     project    —
```

## 4. Qué falta para que “corran todos”

No es un botón: es una capa de **staging** y un **orquestador por dependencias**.

1. **Staging**: ya implementado para `protein_cost`, `ncrna_go`, `go_mf_cc`,
   `go_bp`, `labels` y `sigma`; falta para `protein_class` y para los módulos
   que requieren estructuras.
2. **Dependencias**: cada módulo declara `after` y `mode` (`core`, `derived`,
   `structure`, `project`); el orquestador ejecuta solo lo que tiene insumos.
3. **Estructuras**: para `pockets` hay que descargar/plegar las proteínas del
   FASTA; no se puede detectar un bolsillo sin coordenadas 3D.
4. **Datos de proyecto**: `targets`, `validation`, `mobile`, `taxonomy`,
   `pocket_metals` y `pocket_allostery` requieren tablas curadas; se ejecutan
   cuando el genoma ya está en el proyecto o cuando el usuario aporta esas
   tablas.
5. **Benchmarks**: cada capa nueva debe traer su benchmark antes de entrar al
   pipeline completo.

## 5. Decisión de diseño

No forzar los módulos sobre un FASTA crudo. El orden correcto es:

```text
core → derived → structure → project
```

y cada salto debe declarar `ok`, `status` y `reason`. Un `not_available` es un
resultado válido; un “cero” inventado no.

## 6. Relación con la estructura 3D

La estructura no es el cuello de botella: ya hay **2.187 estructuras con
P2Rank** y **12.371 bolsillos**, y las que faltan se pliegan en Kaggle. Lo que
falta es el **mapeo estructura↔UniProt** y la validación de metales/alostería,
no la descarga. Por eso `pockets` es `structure`, no `core`.
