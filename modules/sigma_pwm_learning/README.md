# `sigma_pwm_learning`: PWMs de novo por especie

> **Última modificación:** 2026-11-30
> **Tipo:** módulo GUI/CLI · **Orden:** 37 · **Categoría:** regulación
> **Estado:** experimental (v0.1.0) · CPU · sin GPU · sin red
> **Fuente de verdad:** [`module.py`](module.py) y
> [`docs/SIGMA_PWM_LEARNING.md`](../../docs/SIGMA_PWM_LEARNING.md).

## Qué hace

Aprende **PWMs de novo por especie** desde los sitios candidatos que ya produjo
`sigma_general`/TREEMM, **sin depender de las 6 PWMs de referencia** de
RegulonDB. Para cada clase:

1. Agrupa los promotores por `treemm_motif`. Si una fila no tiene clase TREEMM,
   la agrupa por su `site_seq`/k-mer enriquecido.
2. Para TREEMM lee `treemm/promoters.seq` y, si se puede parsear,
   `treemm/oalloc.txt`; extrae una ventana de `site_width` nt centrada en la
   posición asignada.
3. Construye una PWM de 4 columnas A/C/G/T con pseudoconteo y calcula
   `width`, `consensus`, `pwm`, `n_sites` e `info_bits`.
4. Si la clase tiene menos de `min_sites` sitios (5 por defecto), o no hay
   sitios alineados, **no emite PWM**: la fila queda `status=not_checked`.
5. Registra el inventario `data/sigma/<genoma>/sigma_factors.tsv` como
   **contexto** y compara opcionalmente con
   `data/regulondb/gt/promoter_pwms.tsv` por similitud. Ninguna de las dos
   asigna nombre de sigma.

Todas las filas usan `claim_level=de_novo_pwm`. Una PWM aprendida no demuestra
unión TF–ADN ni función.

## Lo que no hace

```text
PWM de novo            ≠ unión TF-ADN demostrada
clase TREEMM           ≠ sigma nombrado
k-mer enriquecido      ≠ motivo MEME/STREME
similitud con RegulonDB ≠ identidad de sigma
```

- No asigna nombre de sigma, TF ni motivo.
- No usa regulón curado ni casos de estudio.
- No usa las PWMs de referencia como verdad: solo como comparación contextual.
- No inventa posiciones, secuencias ni sitios cuando faltan entradas.

## Entradas

| Entrada | Ruta | Uso |
|---|---|---|
| Candidatos de promotor | `out/sigma_general/<genoma>/promoter_candidates.tsv` | agrupamiento |
| Ventanas TREEMM | `out/sigma_general/<genoma>/treemm/promoters.seq` | sitios por posición |
| Asignación TREEMM | `out/sigma_general/<genoma>/treemm/oalloc.txt` | clase y posición (opcional) |
| Inventario de sigmas | `data/sigma/<genoma>/sigma_factors.tsv` | contexto; no nombra |
| PWMs de referencia | `data/regulondb/gt/promoter_pwms.tsv` | comparación; no verdad |

`promoters.seq` usa cabeceras `p0`, `p1`, …; `oalloc.txt` usa `sp0`, `sp1`, …
El módulo normaliza ambos. Si falta `oalloc.txt`, las clases TREEMM quedan
`not_checked`; si falta `promoters.seq`, también. Las filas sin
`treemm_motif` todavía pueden aprender por `site_seq`.

## Salidas

En `out/sigma_pwm_learning/<genoma>/`:

| Archivo | Contenido |
|---|---|
| `learned_pwms.tsv` | una fila por clase, con PWM o `not_checked` |
| `summary.json` | parámetros, entradas, conteos, contexto, comparación, límites |

Columnas exactas de `learned_pwms.tsv`:

```text
genome  motif_class  width  consensus  pwm  n_sites  info_bits
source  evidence  claim_level  status
```

- `claim_level`: siempre `de_novo_pwm`.
- `status`: `learned` o `not_checked`.
- `motif_class`: `treemm:<n>` o `kmer:<SECUENCIA>`.
- `pwm`: matriz JSON `width × 4` en log-odds `log2(p/0.25)`.
- `info_bits`: información relativa esperada de la PWM contra fondo uniforme.
- `source`: `treemm:oalloc`, `treemm:no_position`, `treemm:no_sequence` o
  `site_seq`.
- `n_sites`: tamaño del grupo; `summary.json` declara `n_sites_used`.

Una fila `not_checked` deja `width`, `consensus`, `pwm` e `info_bits` vacíos.
No se rellena con una PWM inventada.

## API

```python
from modules.sigma_pwm_learning.module import (
    MODULE, run_pipeline, learn_pwms, pwm_from_sequences,
    load_candidates, load_treemm_sequences, load_treemm_alloc,
)

# Escribe out/sigma_pwm_learning/<genoma>/
learn_pwms(data_root, out_root, "ecoli_k12", min_sites=5)

# O el directorio final explícito:
run_pipeline(data_root, "ecoli_k12", out_dir,
             sigma_general_root=out_root,
             min_sites=5, pseudocount=0.5, site_width=15,
             compare_reference=True)

# Constructor unitario:
record = pwm_from_sequences(["ACGTACGT", "ACGTACGT"], pseudocount=0.5)
```

`status_fn(data_root)`, `run_fn(ctx, genome)` y `selftest_fn()` cumplen el
contrato de `modules.base`. La autoprueba usa un dataset sintético y no toca
datos reales.

### Opciones

| Opción | Defecto | Efecto |
|---|---|---|
| `min_sites` | 5 | mínimo de sitios para emitir PWM |
| `pseudocount` | 0.5 | suma por base en cada columna |
| `site_width` | 15 | ancho de ventana centrada en la posición TREEMM |
| `compare_reference` | True | compara similitud; nunca asigna sigma |

## Ejemplo K-12

Corrida de humo sobre `ecoli_k12` con las salidas existentes de
`out/sigma_general/ecoli_k12`:

```text
clases TREEMM: 5
PWMs learned: 4  (treemm:0, treemm:1, treemm:2, treemm:3)
not_checked: 1   (treemm:4: TREEMM no asignó posición)
sitios usados: 2032 de 2544
inventario: sigma28, sigma32, sigma38, sigma54, sigma70, sigmaE (contexto)
sigma asignados: 0
```

La mejor similitud de `treemm:1` con la referencia `sigma70/-10` fue
`r≈0.866`, pero **no se asignó** `sigma70`: la comparación es contexto, no
identidad.

## Benchmark

**Estado:** `partial` · **Gold:** `no_gold`.

No hay gold de PWMs de novo por especie. Se reporta cobertura de clases con PWM
aprendida, sitios usados y comparación de similitud; no se reporta F1 contra una
verdad inexistente. El detalle está en
[`docs/SIGMA_PWM_LEARNING.md`](../../docs/SIGMA_PWM_LEARNING.md).

## Herramientas y bases de datos

| Recurso | Uso | Estado |
|---|---|---|
| `sigma_general` | candidatos, ventanas y clases TREEMM | requerido |
| TREEMM | agrupamiento y posiciones de sitio | requerido para PWM TREEMM |
| `sigma_factors.tsv` | contexto del inventario de la especie | opcional; no nombra |
| RegulonDB GT `promoter_pwms.tsv` | comparación de similitud | opcional; no verdad |
| NumPy/SciPy | no usados; implementación en Python estándar | no requeridos |
| MEME/STREME | no usados; un k-mer no equivale a un motivo MEME | no requeridos |

Créditos y licencias de TREEMM, RegulonDB y del resto de herramientas:
[`CREDITOS.md`](../../CREDITOS.md).

## Pruebas

```bash
python -m pytest tests/test_sigma_pwm_learning.py -q
```

Las pruebas usan TSV/FASTA sintéticos en `tmp_path`, sin red ni datos reales.
Cubren el contrato del módulo, agrupamiento TREEMM y k-mer, `min_sites`,
`not_checked`, pseudoconteo, parsers de `promoters.seq`/`oalloc.txt`, ausencia
de entradas y la regla de no asignar sigma por similitud.

<!-- auto:contract:start -->

## Contrato del módulo (generado)

> Generado por `tools/modules/docgen.py` a partir de `module.py`, `modules/artifacts.py`, `provenance/sources.tsv` y `benchmarks/registry.tsv`.
> No editar a mano: edita el contrato y ejecuta `python3 tools/modules/docgen.py --write`.

| Campo | Valor |
|---|---|
| `id` | `sigma_pwm_learning` |
| `name` | PWMs de novo por especie |
| `version` | `0.1.0` |
| `scope` | `catalog_species` — especie activa + catálogo del proyecto. |
| `modes` | `species` (Especie) |
| `input_kind` | `genome` — id del genoma activo (lo elige la GUI). |
| `deliverable` | `learned_pwms` |
| `experimental` | sí |
| `gpu` | no |

### Entradas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `promoter_candidates` | `data/sigma/general/{genome}/promoter_candidates.tsv` | Candidatos promotor-primero (PWM o k-mer enriquecido). |
| `sigma_factors` | `out/<módulo>/<genoma>/ (id lógico)` | entrada lógica sin `ArtifactSpec` (deuda declarada). |
| `regulondb_pwms` | `data/regulondb/gt/promoter_pwms.tsv` | PWMs curadas de RegulonDB usadas como prior por sigma. |

### Salidas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `learned_pwms` | `out/<módulo>/<genoma>/ (id lógico)` | artefacto lógico sin `ArtifactSpec`; deuda declarada en `modules/artifacts.py`. |

- **Principal** (`deliverable`): `learned_pwms`.
- **Carpeta de ejecución**: `out/sigma_pwm_learning/<genoma>/` (o `out/sigma_pwm_learning/` si la salida no es por genoma).
- **Manifiesto**: cada ejecución deja `run_manifest.json` con el contrato, las opciones, las entradas, las salidas, las métricas y los créditos (ver `modules/store.py`).
- **Deuda de registro**: `learned_pwms` son ids lógicos fuera de `data_root`; ver `docs/MODULE_CONTRACT.md`.

### Créditos

- **RegulonDB** (`SRC:regulondb`) — PWMs curadas (decorador `@credit`) · [https://regulondb.ccg.unam.mx/](https://regulondb.ccg.unam.mx/)
- **TREEMM** (`SRC:treemm`) — motivos de promotor (decorador `@credit`) · [http://genome.jouy.inra.fr/~pnicolas/treemm/](http://genome.jouy.inra.fr/~pnicolas/treemm/)

### Benchmark

| Estado | Dataset | Métrica | Valor | Fuente |
|---|---|---|---|---|
| partial | sigma_general/TREEMM | PWM de novo por clase | K-12 4 learned/1 not_checked; no gold | `docs/SIGMA_PWM_LEARNING.md` |

### GUI

- Autodescubierto en la página **Módulos** (`modules/registry.py`); no hay registro central que editar.
- **4 opciones**: `min_sites`, `pseudocount`, `site_width`, `compare_reference`.
- Botón de ejecución: «Aprender PWMs de novo»; `input_kind=genome`.

### Enlaces

- [`module.py`](module.py) — contrato y ejecución.
- [`docs/MODULE_CONTRACT.md`](../../docs/MODULE_CONTRACT.md) — plantilla y ciclo de vida de un módulo.
- [`docs/MODULE_REGISTRY.md`](../../docs/MODULE_REGISTRY.md) — registro generado (contrato + DAG).
- [`docs/CREDITS_MODULES.md`](../../docs/CREDITS_MODULES.md) — créditos por módulo y cobertura.
- [`provenance/sources.tsv`](../../provenance/sources.tsv) — registro de fuentes.

<!-- auto:contract:end -->
