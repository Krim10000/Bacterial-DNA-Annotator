# Benchmark de lazos en una especie nueva

> **Última modificación:** 2026-11-30
> **Herramienta:** [`tools/regulation/benchmark_new_species.py`](../tools/regulation/benchmark_new_species.py)
> **Salidas:** `out/new_species_loop_benchmark/<genoma>/new_species_loop_benchmark.tsv` y `summary.json`
> **Estado:** benchmark descriptivo, `no_gold`

## 1. Objetivo

Evaluar si `regulatory_cycles` identifica lazos en un genoma **sin usar la
lista de 49 lazos como entrada ni las aristas `documented`/`curated_reference`
como prueba de descubrimiento**. La pregunta operativa es:

> ¿Cuántos ciclos detectados se sostienen, al menos parcialmente, por canales
> de evidencia independientes (motivo, inferencia suave, metabolismo,
> transporte, estructura o de novo) y no solo por anotación documentada?

El benchmark 49 se usa **solo como referencia externa** para comparar
`expected_closed` contra `independent`. No es un gold de ciclos, no se usa
como entrada y no se reporta F1.

## 2. Qué no hace

- No lee la lista 49 para construir ni filtrar ciclos.
- No convierte una arista documentada en evidencia independiente.
- No calcula sensibilidad/especificidad ni F1: la coincidencia con el
  benchmark 49 es solo por genoma y TF normalizado.
- No valida nodos, dirección, signo ni tipo de lazo.
- No escribe `gold`, no usa GT y no modifica módulos, datos ni webapp.
- No commit: es una herramienta de análisis y sus salidas quedan en `out/`.

## 3. Entradas

| Argumento | Default | Qué espera |
|---|---|---|
| `--genome` | obligatorio | ID del genoma (`ecoli_k12`, `subtilis`, `GCF_...`) |
| `--cycles` | `out/regulatory_cycles/<genoma>/cycles.tsv` | ciclos detectados |
| `--network` | `out/regulatory_network/<genoma>/edges.tsv` | red regulatoria con `status`/`claim_level` |
| `--bench` | `docs/documented_regulatory_loops.tsv` | benchmark 49; acepta también `docs/documented_loops_benchmark.tsv` |
| `--out` | `out/new_species_loop_benchmark/<genoma>` | directorio de salida |

`--bench` admite el corpus crudo (`closure_status`) y la tabla derivada
(`expected_closed`). El genoma se reconoce por ID corto o por nombre completo
(`Escherichia coli K-12`, `Bacillus subtilis`, etc.).

## 4. Clasificación

Solo se consideran aristas relevantes para el cierre regulatorio:

```text
edge_type ∈ {tf_operon, metabolite_tf}
```

| Clase | Regla |
|---|---|
| `documented_only` | **todas** las aristas relevantes tienen `status`/`claim_level` en `documented`, `curated_reference` o `documented_reference` |
| `independent` | **al menos una** arista relevante viene de `motif`, `soft_inference`, `metabolic`, `transport`, `structure` o `de_novo`, y **ninguna** es documentada |
| `mixed` | cualquier otra combinación: documentada + independiente, documentada + no clasificada, solo evidencia no clasificada, o ciclo sin aristas relevantes |

La regla es deliberadamente estricta: `candidate`, `ortholog_candidate`,
`consensus`, `conflict` y `unknown` **no** cuentan como `independent`. Son
evidencia débil, de contexto o no resuelta; contarlas inflaría el resultado.
Un ciclo `mixed` no es un ciclo independiente.

### Alias de procedencia

Los artefactos reales usan variantes que se normalizan al vocabulario del
benchmark:

```text
structural        → structure
transport_reviewed → transport
transport_candidate → transport
de_novo_motif     → de_novo
soft_assignment   → soft_inference
metabolic_edge    → metabolic
```

`documented` gana sobre `independent` si una arista fusionada conserva ambas
procedencias. Así el benchmark no sobrecuenta descubrimiento independiente.

### Resolución de la arista

1. Se busca la arista en `--network` por `(source, target, edge_type)` exacto.
2. Si no aparece, se busca por clave normalizada: TF en minúsculas, metabolito
   sin prefijo `L-`/`D-`/`alpha`, cAMP unificado y estados metálicos
   (`Fe2+`/`Fe`).
3. Si sigue sin aparecer, se usa `cycle_edges.tsv` de la misma carpeta de
   ciclos como respaldo, y se declara `fallback=cycle_edges` en `notes`.
4. Si no hay ninguna procedencia, se declara `missing_network=N` y la arista
   cuenta como `unknown` (no como documentada).

La normalización de metabolitos es una heurística declarada, no una
validación de identidad química.

## 5. Salidas

### `new_species_loop_benchmark.tsv`

```text
genome, loop_id, tf, cycle_type, status, evidence_class,
n_edges, n_independent, matched_expected, notes
```

| Columna | Contenido |
|---|---|
| `genome` | genoma solicitado |
| `loop_id` | `cycle_id` de `cycles.tsv` |
| `tf` | TF o TFs del ciclo (`AbrB;SinR`) |
| `cycle_type` | tipo de ciclo (`autoregulation`, `feedback_metabolic`, ...) |
| `status` | estado del ciclo (`topological_candidate`/`incomplete`) |
| `evidence_class` | `documented_only`, `independent` o `mixed` |
| `n_edges` | aristas totales del ciclo (incluye estructurales) |
| `n_independent` | aristas **relevantes** con procedencia independiente |
| `matched_expected` | `yes` si el TF coincide con un `expected_closed` del benchmark 49; `no` en otro caso |
| `notes` | procedencia por arista, match con el benchmark, fallback y faltantes |

`matched_expected=yes` no significa que el lazo esté recuperado de forma
independiente: para eso hay que mirar `evidence_class`. Un ciclo documentado
puede coincidir con un lazo cerrado esperado sin aportar descubrimiento
independiente.

### `summary.json`

Incluye, entre otros:

- `inputs`: rutas, filas y aristas relevantes de la red;
- `counts`: ciclos por clase, estado y tipo; procedencia por arista;
- `benchmark_49`: `expected_closed` vs `independent`, recall de referencia y
  tabla cruzada de ciclos;
- `benchmark`: `status=no_gold`, `gold=false`, `warning=no_gold`;
- `warning`: `"no_gold"` explícito;
- `warnings`, `limitations` y `credits`.

## 6. Cómo correrlo

### K-12

```bash
python tools/regulation/benchmark_new_species.py --genome ecoli_k12
```

### B. subtilis

La red de B. subtilis está en `results/five_species/`, no en `out/`; hay que
pasarla explícitamente:

```bash
python tools/regulation/benchmark_new_species.py \
  --genome subtilis \
  --cycles out/regulatory_cycles/subtilis/cycles.tsv \
  --network results/five_species/regulatory_network/subtilis/edges.tsv
```

### Genoma nuevo de `results/other_species`

```bash
python tools/regulation/benchmark_new_species.py \
  --genome GCF_900169565.1_NSJP_Ch1 \
  --cycles results/other_species/regulatory_cycles/GCF_900169565.1_NSJP_Ch1/cycles.tsv \
  --network results/other_species/regulatory_network/GCF_900169565.1_NSJP_Ch1/edges.tsv
```

### Tests sintéticos

```bash
python -m pytest tests/test_benchmark_new_species.py -q
```

Los tests crean `cycles.tsv`, `edges.tsv` y un benchmark mínimo en `tmp_path`;
no dependen de datos reales.

## 7. Resultados K-12

Salida:
[`new_species_loop_benchmark.tsv`](../out/new_species_loop_benchmark/ecoli_k12/new_species_loop_benchmark.tsv)
y [`summary.json`](../out/new_species_loop_benchmark/ecoli_k12/summary.json).

```text
ciclos: 4
documented_only: 1
independent: 2
mixed: 1
aristas relevantes: 7 (documented 3, independent 2, other 2)
expected_closed en el benchmark: 8 de 9 filas
ciclos que coinciden con expected_closed: 2
ciclos independent que coinciden: 1
lazos cerrados esperados recuperados (TF): 3 de 8
lazos cerrados esperados recuperados por evidencia independent: 2 de 8
```

| loop | TF | tipo | estado | clase | n_ind | matched |
|---|---|---|---|---|---:|---|
| `rc:AraC:be58067af5` | AraC | feedback_metabolic | topological_candidate | documented_only | 0 | no |
| `rc:TrpR:16eb12176a` | TrpR | feedback_metabolic | topological_candidate | mixed | 0 | yes |
| `inc:FNR:3733133231` | FNR | redox_sensing | incomplete | independent | 1 | yes |
| `inc:CRP:555634ba85` | CRP | incomplete | incomplete | independent | 1 | no |

Lectura:

- **AraC** es `documented_only`: tanto `tf_operon` como `metabolite_tf`
  provienen de `documented`/`curated_reference`. No es descubrimiento
  independiente.
- **TrpR** es `mixed`: el `tf_operon` es documentado y el `metabolite_tf`
  quedó en conflicto (`unknown`). Coincide con un lazo cerrado esperado, pero
  no es independiente.
- **FNR** es `independent`: su `tf_operon` es `motif`. El ciclo está
  `incomplete`, así que el TF coincide con dos lazos cerrados esperados
  (`EC_fnr_anaerobic`, `EC_fnr_auto`) sin que el cierre esté demostrado.
- **CRP** es `independent` por el `tf_operon` `motif`; el benchmark 49 lo
  marca como `open_documented`, por eso `matched_expected=no`
  (`expected_open_only=EC_crp_cAMP`).
- El recall de referencia por TF es 3/8; el de independientes es 2/8. **No es
  F1** y no mide nodos, dirección ni signo.

## 8. Resultados B. subtilis

Salida:
[`new_species_loop_benchmark.tsv`](../out/new_species_loop_benchmark/subtilis/new_species_loop_benchmark.tsv)
y [`summary.json`](../out/new_species_loop_benchmark/subtilis/summary.json).

```text
ciclos: 86
documented_only: 1
independent: 0
mixed: 85
aristas relevantes: 152 (documented 1, independent 0, other 151)
expected_closed en el benchmark: 6 de 10 filas
ciclos que coinciden con expected_closed: 12 (todos mixed)
ciclos independent: 0
lazos cerrados esperados recuperados (TF): 5 de 6
lazos cerrados esperados recuperados por evidencia independent: 0 de 6
```

Por tipo de ciclo:

```text
autoregulation:      26
feedback_metabolic:  19
feed_forward:        11
incomplete:          25
sensing_environment:  4
redox_sensing:        1
status: topological_candidate 56, incomplete 30
```

| aspecto | valor |
|---|---|
| único `documented_only` | `rc:LexA:c952637773` (LexA, autoregulación, `tf_operon` documentado) |
| ciclos `independent` | 0 |
| ciclos `mixed` | 85 |
| procedencia de las 152 aristas relevantes | 1 documented, 0 independent, 151 other |

Lectura:

- B. subtilis **no tiene ningún ciclo clasificado `independent`** bajo la regla
  estricta. La mayoría de sus aristas `tf_operon` son `candidate` (importadas
  de PRODORIC como `prodoric_external`) y sus `metabolite_tf` son
  `consensus`/`ortholog_candidate` o `conflict`/`unknown`. Ninguna de esas
  etiquetas pertenece a los seis canales independientes.
- Por eso 85 ciclos quedan en `mixed`, no en `independent`. El benchmark no
  está diciendo que los ciclos sean falsos: está diciendo que, con la
  evidencia actual, no se sostienen por un canal independiente.
- El único `documented_only` es LexA, y no coincide con un lazo esperado de
  B. subtilis en el benchmark 49 (que no incluye LexA para esta especie).
- El recall de referencia por TF es 5/6 (PerR, SinR, Spo0A; Fur no tiene ciclo
  detectado). El recall por evidencia independiente es 0/6. La diferencia
  entre 5/6 y 0/6 es exactamente el hallazgo que este benchmark quiere
  visibilizar.

Si se quisiera una lectura laxa que contara `candidate`/`ortholog_candidate`
como independientes, habría que cambiar la regla de forma explícita y
reportarla aparte. Este documento no lo hace para no inflar el resultado.

## 9. Lectura conjunta

```text
K-12:       2 independent (FNR, CRP), 1 documented_only (AraC), 1 mixed (TrpR)
B. subtilis: 0 independent, 1 documented_only (LexA), 85 mixed
```

La comparación con los 49 lazos debe leerse en dos columnas separadas:

1. **coincidencia de TF** (`matched_expected`), que mide si el ciclo detectado
   corresponde a un lazo esperado por nombre;
2. **clase de evidencia** (`evidence_class`), que mide si esa coincidencia se
   sostiene sin la capa documentada.

Un `matched_expected=yes` con `evidence_class=mixed` **no** es una
recuperación independiente. Un `matched_expected=no` con
`evidence_class=independent` puede ser un lazo nuevo o un falso positivo: el
benchmark no lo decide.

## 10. Límites

- Coincidencia solo por genoma y TF normalizado; no valida nodos, dirección,
  signo ni tipo de lazo.
- `documented_only` describe la procedencia de las aristas, no que el lazo
  esté demostrado en el organismo.
- `independent` agrupa canales débiles o inferidos; no implica que el lazo sea
  correcto.
- La normalización de metabolitos es heurística; los casos no cubiertos usan
  `cycle_edges.tsv` y se declaran en `notes`.
- Un ciclo `incomplete` puede coincidir con un lazo cerrado esperado; el
  benchmark no lo presenta como cierre demostrado.
- No se infiere dirección de un efector ni un importe de transporte que la
  fuente no declare.
- No hay gold universal de ciclos regulatorios: `no_gold` es una advertencia
  permanente, no un estado transitorio.

## 11. Créditos

- **Camilo Rojas Bravo**: diseño del proyecto, pipeline y decisiones sobre qué
  evidencia cuenta como suficiente.
- **DeepSeek Harness (DSH)**, modelo **DeepSeek**, noviembre de 2026:
  asistencia de desarrollo, pruebas y documentación. No es autor ni fuente de
  evidencia biológica.
- **RegulonDB**, **PRODORIC**, **BSGatlas** y **Rhea**: datos y artefactos de
  entrada ya declarados por el proyecto. El benchmark no agrega fuentes
  nuevas; el registro central está en [`CREDITOS.md`](../CREDITOS.md) y
  [`THIRD_PARTY_LICENSES.md`](../THIRD_PARTY_LICENSES.md).

---

_Última modificación: 2026-11-30._
