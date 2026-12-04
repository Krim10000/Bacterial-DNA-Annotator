# Implementación de `sigma_pwm_learning`

> **Última modificación:** 2026-11-30
> **Estado:** implementación experimental v0.1.0 · CPU · sin GPU · sin red
> **Alcance:** módulo nuevo y separado de `sigma` y `sigma_general`; no modifica
> módulos, webapp, docs existentes, créditos ni datos.

## 1. Archivos creados

| Archivo | Rol |
|---|---|
| `modules/sigma_pwm_learning/module.py` | lectura, agrupamiento, PWM, comparación, API y dataset sintético |
| `modules/sigma_pwm_learning/__init__.py` | docstring del paquete |
| `modules/sigma_pwm_learning/README.md` | uso, entradas/salidas, opciones, créditos y benchmark |
| `tests/test_sigma_pwm_learning.py` | 17 pruebas con TSV/FASTA temporales, sin red ni datos reales |
| `docs/SIGMA_PWM_LEARNING.md` | este documento |

No se editó ningún otro módulo, la webapp, los docs previos, `CREDITOS.md` ni
ningún archivo de `data/`. Las salidas se escriben solo en
`out/sigma_pwm_learning/<genoma>/` cuando el módulo se ejecuta.

## 2. Objetivo y separación

El objetivo es aprender **PWMs de novo por especie** desde los sitios candidatos
que ya produjo `sigma_general`/TREEMM, sin depender de las 6 PWMs de referencia
de RegulonDB. La PWM de referencia no es una verdad ni una etiqueta: es solo un
punto de comparación numérica.

```text
sitios candidatos sigma_general/TREEMM -> clases -> PWM de novo
PWM de referencia                      -> similitud contextual (sin nombre)
```

La separación es deliberada:

- `sigma_general` sigue siendo el productor de candidatos, ventanas y clases
  TREEMM. Este módulo **lee** sus salidas y no las reescribe.
- `modules/sigma` y `scripts/sigma/sigma_annotator.py` no se importan ni se
  modifican.
- No se usan regulón curado ni casos de estudio.

## 3. Entradas y resolución de rutas

| Entrada | Ruta | Obligatoria |
|---|---|---|
| Candidatos | `out/sigma_general/<genoma>/promoter_candidates.tsv` | sí |
| Ventanas TREEMM | `out/sigma_general/<genoma>/treemm/promoters.seq` | para PWM TREEMM |
| Asignación TREEMM | `out/sigma_general/<genoma>/treemm/oalloc.txt` | para PWM TREEMM |
| Inventario de sigmas | `data/sigma/<genoma>/sigma_factors.tsv` | no (contexto) |
| PWMs de referencia | `data/regulondb/gt/promoter_pwms.tsv` | no (comparación) |

`run_pipeline(data_root, genome, out_dir)` recibe el directorio final. Si
`sigma_general_root` no se pasa, se deriva de la convención
`<root>/sigma_pwm_learning/<genoma>`; también se puede pasar explícito.
`learn_pwms(data_root, out_root, genome)` es el atajo que construye
`out_root/sigma_pwm_learning/<genoma>`.

Si falta `promoter_candidates.tsv` se lanza `FileNotFoundError` con la ruta
exacta. Si faltan `promoters.seq` u `oalloc.txt`, el módulo no falla: avisa y
marca las clases TREEMM como `not_checked`. Los grupos k-mer todavía pueden
aprenderse porque no dependen de TREEMM.

## 4. Agrupamiento

La unidad de aprendizaje es una **clase**, no un promotor:

1. Fila con `treemm_motif` no vacío → clase `treemm:<n>`.
2. Fila sin `treemm_motif` pero con `site_seq`/`kmer` ACGT de longitud ≥ 4 →
   clase `kmer:<SECUENCIA>`.
3. Fila sin ninguno de los dos → no entra en ninguna clase; se cuenta en
   `counts.n_ungrouped` y se avisa.

Los grupos se ordenan de forma determinista: primero TREEMM por número de clase,
después k-mer por secuencia. El agrupamiento k-mer es un fallback explícito: no
se usa para mezclar filas TREEMM sin posición.

### 4.1 Mapeo fila de candidatos → ventana TREEMM

`sigma_general` escribe `promoter_candidates.tsv` en el mismo orden en que
construyó las ventanas enviadas a TREEMM. Solo las ventanas con secuencia
generan un `p<i>`. El módulo usa las filas con `window_len > 0` para mapear
`índice de fila → p<i>`; si el TSV no trae `window_len`, asume que todas las
filas tienen ventana. Si el número de filas válidas no coincide con el número de
ventanas, avisa y el mapeo puede ser parcial: nunca inventa una posición.

## 5. Extracción de sitios

### 5.1 TREEMM

`promoters.seq` se parsea como pares `p<i>\tSECUENCIA`, admitiendo también FASTA
con cabeceras `>p0`/`>sp0`. Solo se conservan secuencias formadas por A/C/G/T;
una secuencia con `N` se descarta para no inventar bases.

`oalloc.txt` se parsea desde la **última** línea que empieza por `alloc`. El
formato observado es:

```text
alloc sp0 <clase> <posición> <campo3> <score1> <score2> sp1 ...
```

Cada registro tiene 6 campos. `posición = -1` significa que TREEMM no asignó
sitio. Si el archivo no existe o los grupos no tienen al menos 3 campos, se
devuelve un diccionario vacío y las clases TREEMM quedan `not_checked`.

Para cada fila de la clase se extrae una ventana de `site_width` nt (15 por
defecto) **centrada** en la posición asignada, recortada a los bordes de la
secuencia de 100 nt. No se reorienta la secuencia: TREEMM ya entrega las
posiciones en la orientación de su modelo. Este PWM no modela el espaciador
bipartito de TREEMM; modela la caja alineada.

### 5.2 K-mer

Para una clase `kmer:<SECUENCIA>`, cada fila aporta su `site_seq` ya enriquecido.
Como todas las secuencias del grupo son idénticas, la PWM es la representación
del k-mer (sin alineamiento múltiple). La evidencia lo declara explícitamente y
no se presenta como un motivo MEME/STREME/TREEMM.

## 6. PWM, consenso e información

Para cada columna `j` y base `b`, con pseudoconteo `c`:

```text
p(j,b) = (count(j,b) + c) / (n + 4c)
pwm(j,b) = log2(p(j,b) / 0.25)
info_bits = sum_j sum_b p(j,b) * log2(p(j,b) / 0.25)
```

- La PWM publicada es `width × 4` en **log-odds** con fondo uniforme 0.25, la
  misma convención que `data/regulondb/gt/promoter_pwms.tsv`.
- El consenso es la base mayoritaria por columna; en empate se respeta el orden
  A, C, G, T.
- `pseudocount=0.5` por defecto. Con `pseudocount=0`, una base ausente recibe
  `-99.0` en log-odds para evitar `log2(0)`; no se usa como probabilidad.
- `info_bits` es información relativa esperada contra fondo uniforme, no una
  probabilidad de unión ni un log-likelihood de sitio.

## 7. `min_sites` y `not_checked`

`min_sites` (5 por defecto) se evalúa sobre el tamaño del grupo:

- `n_group < min_sites`: no se construye PWM. Fila con `width`, `consensus`,
  `pwm` e `info_bits` vacíos y `status=not_checked`.
- `n_group >= min_sites` pero sin posición TREEMM o sin secuencias: no se
  construye PWM; `status=not_checked` con el motivo exacto.
- `n_group >= min_sites` pero menos de `min_sites` sitios alineados utilizables:
  `status=not_checked`.
- Si la PWM se construye: `status=learned`.

`n_sites` de la fila es el tamaño del grupo. `summary.json` añade
`n_sites_used` por clase y el total `counts.n_sites_used`. Así se distingue
«cuántas filas tiene la clase» de «cuántos sitios entraron en la PWM».

Todas las filas, incluidas las `not_checked`, llevan
`claim_level=de_novo_pwm`. No se emite una PWM vacía ni una PWM inventada.

## 8. Comparación con PWMs de referencia

`load_reference_pwms` lee `promoter_pwms.tsv` y descarta filas con PWM inválida
(se cuentan en `n_bad`). Para cada PWM aprendida se calcula la mejor correlación
de Pearson deslizando offsets entre las dos matrices log-odds, con al menos 4
posiciones de solape. `best_reference_match` elige la referencia de mayor `r`.

La comparación:

- **no** cambia `motif_class`;
- **no** añade una columna de sigma;
- **no** asigna nombre de sigma;
- se registra en `summary.json` con `assigned_sigma_names: false` y
  `match.assigned: false`;
- se declara en `evidence` como «similitud contextual, sin asignación».

El umbral `r >= 0.8` solo se usa para contar `n_high_similarity`; no asigna
nada. Un `r` alto con `sigma70/-10` no convierte la clase en `sigma70`.

## 9. Inventario de sigmas como contexto

`data/sigma/<genoma>/sigma_factors.tsv` se registra en
`summary.context.sigma_inventory` con `n_types`, `types`, `classes` y
`used_for_naming: false`. Los tipos del inventario son contexto de la especie:
no se usan para etiquetar la PWM ni para elegir una referencia. Una clase TREEMM
puede existir sin que su PWM corresponda a ningún sigma del inventario.

## 10. Salidas

En `out/sigma_pwm_learning/<genoma>/`:

### 10.1 `learned_pwms.tsv`

Columnas exactas, en este orden:

```text
genome  motif_class  width  consensus  pwm  n_sites  info_bits
source  evidence  claim_level  status
```

`source` toma `treemm:oalloc`, `treemm:no_position`, `treemm:no_sequence` o
`site_seq`. `pwm` es JSON compacto de `width` filas × 4 columnas.

### 10.2 `summary.json`

Incluye:

- `parameters`: `min_sites`, `pseudocount`, `site_width`,
  `compare_reference`, `background`, `pwm_scale`;
- `inputs`: rutas y si se parsearon `promoters.seq`/`oalloc.txt`;
- `context.sigma_inventory`: inventario y `used_for_naming: false`;
- `counts`: candidatos, grupos, clases TREEMM/k-mer, learned/not_checked,
  sitios totales/usados, ventanas, filas alloc, referencias;
- `classes`: por clase, `n_sites`, `n_sites_used`, `status`, `source`,
  `width`, `consensus`, `info_bits` y `reference_match`;
- `reference_comparison`: disponibilidad, `assigned_sigma_names: false`,
  umbral, `n_high_similarity`, `best_by_class` y nota;
- `benchmark`: `partial` / `no_gold`;
- `warnings`, `limitations` y `outputs`.

## 11. API

```python
from modules.sigma_pwm_learning.module import (
    MODULE, run_pipeline, learn_pwms, pwm_from_sequences,
    pwm_similarity, best_reference_match, build_pwm,
    load_candidates, load_treemm_sequences, load_treemm_alloc,
    load_sigma_inventory_context, load_reference_pwms,
)

learn_pwms(data_root, out_root, "ecoli_k12", min_sites=5)
run_pipeline(data_root, "ecoli_k12", out_dir,
             sigma_general_root=out_root,
             min_sites=5, pseudocount=0.5, site_width=15,
             compare_reference=True)
pwm_from_sequences(["ACGTACGT", "ACGTACGT"], pseudocount=0.5)
```

`status_fn`, `run_fn`, `selftest_fn` y `MODULE` cumplen el contrato de
`modules.base`; `registry.discover()` descubre el módulo sin lista central.

## 12. Resultado K-12

Corrida de humo con las salidas reales de `out/sigma_general/ecoli_k12` y
`data/` del proyecto, escribiendo en un directorio temporal para no alterar
`out/`:

| Clase | n_sites | Estado | width | Consenso | info_bits |
|---|---:|---|---:|---|---:|
| `treemm:0` | 89 | learned | 15 | `TGTTCTCTTGCATTC` | 4.8567 |
| `treemm:1` | 870 | learned | 15 | `TGGTATAATTACCGC` | 5.622 |
| `treemm:2` | 434 | learned | 15 | `TAAAATTCGCCGAAA` | 2.8692 |
| `treemm:3` | 639 | learned | 15 | `TTATACTGATTATTT` | 3.9331 |
| `treemm:4` | 512 | not_checked | — | — | — |

Conteos: 2544 candidatos, 5 clases, 4 PWMs learned, 1 not_checked, 2032 sitios
usados de 2544. `treemm:4` no tiene posición en `oalloc.txt`; no se inventó una
PWM.

La mejor similitud de `treemm:1` fue con `sigma70/-10` (`r≈0.8659`), pero
`assigned_sigma_names=false` y la evidencia dice «sin asignación». El inventario
de la especie (`sigma28`, `sigma32`, `sigma38`, `sigma54`, `sigma70`, `sigmaE`)
se registró como contexto, no como etiqueta.

Reproducción:

```bash
python - <<'PY'
from pathlib import Path
from modules.sigma_pwm_learning.module import learn_pwms
learn_pwms(Path("data"), Path("out"), "ecoli_k12")
PY
```

Eso escribe en `out/sigma_pwm_learning/ecoli_k12/` y no toca
`out/sigma_general/`.

## 13. Pruebas

```bash
python -m pytest tests/test_sigma_pwm_learning.py -q
```

17 pruebas sintéticas:

- contrato del módulo y validación de opciones;
- `status` con y sin `data_root`;
- autoprueba sin datos reales;
- extremo a extremo con clases TREEMM learned/not_checked y fallback k-mer;
- `min_sites` que desactiva todas las PWMs;
- regla de no asignar sigma ni por inventario ni por similitud;
- comparación de referencia opcional;
- constructor PWM, pseudoconteo, consenso y errores;
- parsers de `promoters.seq` (nativo/FASTA) y `oalloc.txt` (última iteración);
- similitud Pearson y `best_reference_match`;
- `MODULE.run`, `learn_pwms`, raíz de salida, entradas faltantes y determinismo.

## 14. Benchmark

**Estado:** `partial` · **Gold:** `no_gold`.

No hay gold de PWMs de novo por especie. La evaluación reporta cobertura de
clases con PWM aprendida, sitios usados y comparación de similitud; no F1 contra
una verdad inexistente. Un `r` alto no es una etiqueta de sigma.

## 15. Límites declarados

- PWM de novo ≠ unión TF–ADN demostrada.
- Clase TREEMM ≠ sigma nombrado.
- K-mer enriquecido ≠ motivo MEME/STREME/TREEMM.
- Similitud con RegulonDB ≠ identidad de sigma.
- El PWM usa un ancho fijo (`site_width`) y no modela el espaciador bipartito.
- `n_sites` es el tamaño de la clase; `n_sites_used` es lo que entró en la PWM.
- Si faltan ventanas, posiciones o sitios suficientes, la clase queda
  `not_checked`; no se rellena con datos sintéticos.
- No se usa regulón curado ni un gold de sitios.

## 16. Créditos

TREEMM, RegulonDB GT y el resto de recursos citados se describen en
[`CREDITOS.md`](../CREDITOS.md). Este módulo no añade dependencias nuevas:
usa la biblioteca estándar de Python.
