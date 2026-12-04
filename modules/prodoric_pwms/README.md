# PWMs PRODORIC por especie (`prodoric_pwms`)

> **Última modificación:** 2026-11-30
> **Tipo:** capa de datos · **Orden:** 46 · **Categoría:** regulación
> **Alcance:** `catalog` · **Modos:** `catalog`
> **Fuente de verdad del comportamiento:** [`module.py`](module.py),
> [`tests/test_prodoric_pwms.py`](../../tests/test_prodoric_pwms.py) y
> [`docs/PRODORIC_PWMS.md`](../../docs/PRODORIC_PWMS.md).

## Qué hace

Convierte las matrices curadas de PRODORIC en **una PWM log-odds por TF y
genoma**, con el nombre del TF normalizado para cruzarlo con el inventario
`tf_candidates` del genoma. Es una capa de datos derivada: no descarga nada, no
infiere organismos ni TFs y **no escribe `data/` salvo con `--write` o al
ejecutar el módulo desde la GUI**.

```text
data/regulatory/external/prodoric/matrices.json.gz
        │  matrices PRODORIC (name, organism, consensus, pwm A/C/G/T)
        ▼
  filtrar deprecadas / huecos / PWM inválida
        │
  normalizar nombre TF ──► índice tf_candidates + genes.tsv
        │                  (gene, gene_name, locus_tag, gene_id, protein_id)
        ▼
  una PWM por TF (deduplicar variantes)
        │
        ├─ data/regulatory/external/prodoric/pwms/<genoma>.tsv
        ├─ out/prodoric_pwms/<genoma>/summary.json
        └─ out/prodoric_pwms/summary.json          (copia agregada)
```

La PWM resultante sirve como biblioteca para `motif_tf_assignment`. **No**
demuestra unión TF–ADN in vivo: es una referencia curada con procedencia.

## Entradas

| Entrada | Obligatoria | Formato real | Uso |
|---|---|---|---|
| `data/regulatory/external/prodoric/matrices.json.gz` | sí | lista JSON de 409 matrices con `name`, `organism.name`, `consensus`, `pwm.A/C/G/T` y `mx` | fuente de las PWMs |
| `data/regulation/<genoma>/genes.tsv` | sí para símbolos | TSV con `gene_id`, `locus_tag`, `gene_name` | completa el símbolo del TF cuando `tf_candidates` no lo trae |
| `data/tf_candidates/<genoma>/tf_candidates.tsv` | sí | TSV con `protein_id`, `gene`, `tf_candidate`, `status` | inventario contra el que se cruza el nombre |
| `data/regulatory/external/prodoric/prodoric_binding_sites.tsv` | no | TSV de sitios de unión | **no se usa** en esta versión; queda como contraste opcional |

## Mapeo organismo PRODORIC → genoma

El mapeo es explícito y por especie. No se aproxima una especie parecida.

| Organismo PRODORIC | Genoma local |
|---|---|
| *Escherichia coli* | `ecoli_k12` |
| *Bacillus subtilis* | `subtilis` |
| *Pseudomonas aeruginosa* | `paeruginosa` |
| *Staphylococcus aureus* | `saureus` |
| *Mycobacterium tuberculosis* | `mtb_h37rv` |
| *Vibrio cholerae* | `vcholerae` |
| *Clostridioides difficile* | `cdifficile` |

Un organismo fuera de la tabla se cuenta en `unmapped_organisms` y **no genera
archivo**. Se aceptan sufijos de cepa (`Escherichia coli K-12`) porque el
destino es la especie, pero no se intenta resolver otra especie.

## Normalización

### Organismo

- minúsculas, espacios colapsados;
- coincidencia exacta con la tabla o prefijo `especie + espacio` (cepa).

### Nombre de TF

La clave de cruce `normalize_tf_name()`:

1. minúsculas;
2. se eliminan los paréntesis y su contenido (`Crp (22mer)` → `crp`);
3. se reemplaza `+` por espacio;
4. se quitan todos los caracteres no alfanuméricos.

Así, `CRP`, `Crp` y `Crp (22mer)` comparten la clave `crp`. Después se prueban
estos **alias curados**, solo si la clave directa no está en el índice del
genoma:

| Alias normalizado | Candidatos locales |
|---|---|
| `ntrc` | `glnG`, `ntrC` |
| `sigma54` | `rpoN` |
| `sigma28` | `fliA` |
| `emrr` | `mprA` |
| `dnaaatp` | `dnaA` |
| `dinr` | `lexA` |
| `yycf` | `walR` |
| `lrpleucin` | `lrp` |
| `rpoesige` | `rpoE`, `algU` |

La lista de candidatos permite que el mismo alias resuelva al símbolo local:
`NtrC` → `glnG` en *E. coli* y → `ntrC` en *P. aeruginosa*. Un alias que no
existe en el genoma no se inventa.

### Índice del genoma

Se indexan únicamente filas de `tf_candidates.tsv`, con los nombres `gene`,
`gene_name`, `locus_tag`, `gene_id` y `protein_id` que aportan la propia tabla
y `genes.tsv`. El nombre canónico prefiere `gene` y luego `gene_name`/`locus_tag`.
Si dos filas comparten una clave, gana la marcada `tf_candidate=yes` y la que
tiene símbolo de gen.

### Filtros y deduplicación

- **Deprecadas:** `deprecated=true` se omite por defecto (las 55
  deprecadas de la fuente están vacías). La opción `include_deprecated` las
  conserva.
- **Huecos:** `pwm.gap_pos >= 0` se omite. El contrato `width × 4` no
  representa un espaciador variable; no se aplana ni se inventa una longitud.
- **Inválidas:** faltan bases, anchos distintos, cuentas negativas o una
  columna sin cuentas y sin pseudoconteo.
- **Sin TF:** la matriz no cruza con ninguna clave del genoma. Se cuenta y se
  lista en `unmatched`, pero no se escribe.
- **Variantes del mismo TF:** se elige una representante por TF. Ranking:
  no deprecada, sin paréntesis, mayor ancho, menor `mx`, nombre estable. Las
  variantes descartadas quedan en `summary.json → tfs[].variants`.

No se inventa un TF para una matriz no cruzada ni se copia una matriz a un
genoma de otra especie.

## PWM

Para cada columna se suman las cuentas A/C/G/T, se añade `pseudocount`
(0.5 por defecto), se normaliza a probabilidad y se calcula:

```text
score = log2( p(base) / 0.25 )
```

El fondo es uniforme (`0.25` por base), de modo que una columna sin sesgo da
`0`. La matriz se redondea a 4 decimales y se publica en orden **A, C, G, T**,
`width` filas × 4 columnas. El `width` es la longitud de las listas de cuentas,
no necesariamente la del consenso si hubiera una discrepancia (se cuenta en
`n_consensus_derived` y el consenso se deriva por base mayoritaria).

La PWM es **log-odds aditiva**, no una probabilidad ni un p-valor. Los scores
no son comparables entre anchos distintos sin calibrar.

## Salidas

```text
data/regulatory/external/prodoric/pwms/<genoma>.tsv
out/prodoric_pwms/<genoma>/summary.json
out/prodoric_pwms/summary.json
```

Columnas exactas del TSV (4):

```text
tf, width, consensus, pwm
```

| Columna | Contenido |
|---|---|
| `tf` | símbolo canónico del genoma (minúsculas en la clave de cruce; se conserva la grafía del gen, p. ej. `sigB`) |
| `width` | número de posiciones |
| `consensus` | consenso de PRODORIC (o derivado si faltaba) |
| `pwm` | JSON de matriz `width × 4` en orden A/C/G/T |

`summary.json` registra ruta y SHA-256 de la fuente, parámetros, conteos por
genoma (`n_matrices`, `n_rows`, `n_unmatched`, `n_deprecated_skipped`,
`n_gapped_skipped`, `n_invalid_skipped`, `n_deduped`, `n_candidate_rows`,
`n_non_candidate_rows`, `n_consensus_derived`), la lista de TF publicados con
sus variantes, los nombres no cruzados y las rutas de salida. `out/prodoric_pwms/
summary.json` es la copia agregada de todos los genomas.

Un genoma mapeado con matrices pero sin ninguna PWM (por ejemplo `saureus`)
produce un TSV con **solo cabecera** y un resumen con `n_rows=0`; no se
rellena con matrices de otra especie.

## Cobertura observada (2026-11-30)

Fuente: `matrices.json.gz` con SHA-256
`b3c8483b3f6a94e6bb893106fa1a6cdbd888966088208cc7a12f7f56fc92dad1`.

| Genoma | Matrices | PWMs | Deprecadas | Hueco | Sin TF |
|---|---:|---:|---:|---:|---:|
| `ecoli_k12` | 109 | 83 | 17 | 2 | 7 |
| `subtilis` | 93 | 51 | 29 | 8 | 5 |
| `paeruginosa` | 50 | 40 | 5 | 1 | 4 |
| `saureus` | 6 | 0 | 1 | 0 | 5 |
| `mtb_h37rv` | 6 | 4 | 0 | 0 | 1 |
| `vcholerae` | 11 | 3 | 0 | 0 | 8 |
| `cdifficile` | 15 | 3 | 1 | 7 | 4 |
| **Total** | **290** | **184** | **53** | **18** | **34** |

- 119 matrices de 21 organismos no mapeados quedaron fuera (409 totales).
- 184 filas publicadas: 178 con `tf_candidate=yes` y 6 con `tf_candidate=no`
  (`dnaA`, `algZ`, `devR`, `zur`, `rgaR`, `spo0A`). Son matrices reales de
  PRODORIC; el inventario local no las marca como candidatas. Se publican para
  que `motif_tf_assignment` las trate como `pwm_only`; el resumen conserva el
  estado.
- 1 deduplicación: `DevR` tiene dos matrices válidas en *M. tuberculosis*.
- 0 PWM inválidas y 0 consensos derivados en la corrida real.
- `saureus` da 0 porque `genes.tsv`/`tf_candidates.tsv` no traen símbolos para
  `AgrA`, `LexA`, `MgrA`, `SaeR` ni `SarA`. No se inventan alias para forzar el
  cruce.

## API

```python
from modules.prodoric_pwms.module import MODULE, build

MODULE.status_fn(data_root)              # ModuleStatus
MODULE.run_fn(ctx, None)                 # ModuleResult; los genomas mapeados
MODULE.selftest_fn()                     # str, sin red ni datos reales

result = build(
    data_root,
    out_root,
    genomes=["ecoli_k12"],               # None = los 7 mapeados
    write=False,                         # True = materializa data/ y out/
    pseudocount=0.5,
    include_deprecated=False,
)
```

Funciones puras útiles para pruebas o reutilización:

```python
normalize_tf_name("Crp (22mer)")         # "crp"
genome_for_organism("Vibrio cholerae")   # "vcholerae"
counts_to_pwm(counts, pseudocount=0.5)    # matriz width × 4
resolve_tf("NtrC", index)                # registro canónico o None
```

`build()` devuelve un diccionario con `source`, `params`, `genomes`, `totals`,
`unmapped_organisms` y `warnings`. Es determinista: no incluye timestamps, de
modo que dos corridas con las mismas entradas producen los mismos bytes.

## Opciones

| Opción | Default | Qué controla |
|---|---|---|
| `pseudocount` | `0.5` | cuentas añadidas a cada base antes de normalizar; evita columnas con cero |
| `include_deprecated` | `false` | conserva matrices `deprecated=true` (casi todas vacías) |

## Reproducir

```bash
# dry-run: calcula y muestra conteos, sin escribir data/
python -m modules.prodoric_pwms.module

# capa de datos real (escribe data/.../pwms y out/)
python -m modules.prodoric_pwms.module --write

# un solo genoma
python -m modules.prodoric_pwms.module --genome ecoli_k12 --write

# pruebas sintéticas
python -m pytest tests/test_prodoric_pwms.py -q
```

## Herramientas y bases de datos

| Recurso | Uso | Licencia | Crédito |
|---|---|---|---|
| **PRODORIC** (2021.9) | matrices TF curadas | CC BY-NC 4.0; uso académico, no comercial | [PRODORIC](https://www.prodoric.de/) · [Münch et al. 2003](https://doi.org/10.1093/nar/gkg037) |
| **Python estándar** (`csv`, `gzip`, `json`, `math`, `re`, `hashlib`) | lectura, normalización, PWM y escritura | PSF | — |

El proyecto **no redistribuye** PRODORIC. La entrada local se regenera desde su
API; este módulo solo la transforma. Créditos completos:
[`CREDITOS.md`](../../CREDITOS.md); limitaciones de datos:
[`DATA_NOTICE.md`](../../DATA_NOTICE.md).

## Benchmark

**Estado:** `partial` · **Gold:** `no_gold`.

No existe un gold independiente de PWMs por TF y especie. PRODORIC es una
referencia curada, no una verdad para un genoma nuevo, y las matrices no traen
un conjunto de sitios positivo/negativo común. Este módulo no reporta
precisión: reporta cobertura del cruce, deduplicación y omisiones explícitas.
No está inscrito en `benchmarks/registry.tsv` porque esta entrega no modifica
archivos existentes.

## Límites

- **No es evidencia de unión.** Una PWM log-odds describe un motivo; no prueba
  que el TF se una in vivo ni que regule un operón concreto.
- **No maneja huecos.** Las matrices con `gap_pos >= 0` se omiten; aplanarlas
  cambiaría la geometría del motivo.
- **El cruce es por nombre.** Un símbolo ausente o distinto produce
  `unmatched`; no se resuelve por ortología ni por secuencia.
- **`saureus` queda en 0** por falta de símbolos en la anotación local, no por
  ausencia de matrices en PRODORIC.
- **Filas no candidatas.** Seis PWMs corresponden a genes que
  `tf_candidates.tsv` no marca como candidatos; se conservan con su estado y
  `motif_tf_assignment` decide si las usa.
- **Mapeo por especie.** Una cepa distinta de *E. coli* se asigna a
  `ecoli_k12` porque la tabla pedida es por especie; no se afirma identidad de
  cepa.
- **Sin secuencias.** El módulo no escanea genomas, no calcula umbrales nulos y
  no usa `prodoric_binding_sites.tsv`.
- **No redistribución.** La capa derivada se puede usar localmente; respetar
  CC BY-NC 4.0 de PRODORIC.

## Créditos

- Matrices: **PRODORIC** (Münch et al. 2003; versión 2021.9). Ver
  [`CREDITOS.md`](../../CREDITOS.md).
- Inventario TF local: módulo `tf_candidates` del proyecto.
- Código y pruebas: este repositorio, sin cambios en módulos, webapp, docs,
  créditos ni datos existentes.

> **Nota de entrega:** `CREDITOS.md` no se modifica por indicación explícita.
> Por eso `tools/docs/check_credits.py --strict` puede reportar
> `CREDITOS.md: no menciona el módulo prodoric_pwms`; la ficha enlaza los
> créditos existentes y no duplica la fuente.

<!-- auto:contract:start -->

## Contrato del módulo (generado)

> Generado por `tools/modules/docgen.py` a partir de `module.py`, `modules/artifacts.py`, `provenance/sources.tsv` y `benchmarks/registry.tsv`.
> No editar a mano: edita el contrato y ejecuta `python3 tools/modules/docgen.py --write`.

| Campo | Valor |
|---|---|
| `id` | `prodoric_pwms` |
| `name` | PWMs PRODORIC por especie |
| `version` | `1.0.0` |
| `scope` | `catalog` — solo catálogo precalculado; no usa especie activa. |
| `modes` | `catalog` (Catálogo) |
| `input_kind` | `None` — sin entrada de archivo: lee catálogo/proyecto o recibe `None`. |
| `deliverable` | `prodoric_pwms` |
| `experimental` | no |
| `gpu` | no |

### Entradas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `genes` | `data/regulation/{genome}/genes.tsv` | Genes normalizados con coordenadas, hebra y producto. |
| `tf_candidates` | `data/tf_candidates/{genome}/tf_candidates.tsv` | Candidatos de factor de transcripción. |

### Salidas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `prodoric_pwms` | `data/regulatory/external/prodoric/pwms/{genome}.tsv` | PWMs PRODORIC normalizadas por TF y genoma (las escribe prodoric_pwms). |

- **Principal** (`deliverable`): `prodoric_pwms`.
- **Carpeta de ejecución**: `out/prodoric_pwms/<genoma>/` (o `out/prodoric_pwms/` si la salida no es por genoma).
- **Manifiesto**: cada ejecución deja `run_manifest.json` con el contrato, las opciones, las entradas, las salidas, las métricas y los créditos (ver `modules/store.py`).

### Créditos

- **PRODORIC** (`SRC:prodoric`) — PWMs curadas (decorador `@credit`) · [https://www.prodoric.de/](https://www.prodoric.de/)

### Benchmark

| Estado | Dataset | Métrica | Valor | Fuente |
|---|---|---|---|---|
| partial | PRODORIC matrices | PWMs por especie | 184 PWMs; saureus 0 | `docs/PRODORIC_PWMS.md` |

### GUI

- Autodescubierto en la página **Módulos** (`modules/registry.py`); no hay registro central que editar.
- **2 opciones**: `pseudocount`, `include_deprecated`.
- Botón de ejecución: «Construir PWMs PRODORIC»; `input_kind=None`.

### Enlaces

- [`module.py`](module.py) — contrato y ejecución.
- [`docs/MODULE_CONTRACT.md`](../../docs/MODULE_CONTRACT.md) — plantilla y ciclo de vida de un módulo.
- [`docs/MODULE_REGISTRY.md`](../../docs/MODULE_REGISTRY.md) — registro generado (contrato + DAG).
- [`docs/CREDITS_MODULES.md`](../../docs/CREDITS_MODULES.md) — créditos por módulo y cobertura.
- [`provenance/sources.tsv`](../../provenance/sources.tsv) — registro de fuentes.

<!-- auto:contract:end -->
