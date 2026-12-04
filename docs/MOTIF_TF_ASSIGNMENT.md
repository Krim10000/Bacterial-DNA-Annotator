# Asignación suave de motivos de novo a TF (`motif_tf_assignment`)

> **Última modificación:** 2026-11-30
> **Fase:** regulación · **Estado:** implementado con benchmark `partial` /
> `no_gold`
> **Módulo:** [`motif_tf_assignment`](../modules/motif_tf_assignment/README.md)
> **Salida:** `out/motif_tf_assignment/<genoma>/motif_tf_assignment.tsv` y
> `summary.json`

## 1. Objetivo

Asignar cada clase de motivo de `de_novo_tfbs` a un factor de transcripción
(TF) candidato **sin usar `regulon.json` documentado ni ninguna verdad de
referencia (GT) como entrada**. La asignación es explícitamente suave:

```text
clase de motivo ≠ TF nombrado
PWM que predice sitios ≠ unión TF–ADN demostrada
PWM de familia ≠ PWM específica del TF
contexto de operón ≠ regulación demostrada
```

El módulo publica `claim_level=soft_assignment` y tres estados:
`assigned_candidate`, `assigned_candidate_family` o `not_checked`. Si no hay
evidencia suficiente, no se inventa un TF.

La transferencia por familia existe para especies nuevas o mal documentadas:
un TF puede no tener PWM propia, pero su familia DBD (LysR, LacI, TetR, …) sí
puede tener una PWM en la biblioteca. Esa PWM se usa como prior débil, nunca
como si fuera específica del TF.

## 2. Arquitectura

```text
out/de_novo_tfbs/<genoma>/de_novo_tfbs.tsv
        │  operon_id → motif_class
out/sigma_general/<genoma>/promoter_candidates.tsv
        │  operón, coordenadas, ventana, motivo/k-mer
        │  (o results/sigma_400/sigma_general/<genoma>/… como respaldo)
out/sigma_general/<genoma>/treemm/promoters.seq
        │  100 pb terminales por promotor (fuente preferida de secuencia)
data/regulation/<genoma>/genes_meta.json + genoma FASTA/GenBank
        │  respaldo para extraer la ventana si no hay promoters.seq
data/tf_candidates/<genoma>/tf_candidates.tsv
        │  inventario TF, tf_family, hmm_dbd, operón de contexto
data/regulatory/external/prodoric/pwms/<genoma>.tsv
        │  PWMs específicas de la especie (si existen)
data/regulondb/gt/tf_pwms.tsv
        │  biblioteca global de PWMs (referencia)
data/tf_candidates/ecoli_k12/tf_candidates.tsv
        │  solo etiqueta la familia DBD de PWMs donantes globales
        ▼
modules/motif_tf_assignment
        │
        ├─ out/motif_tf_assignment/<genoma>/motif_tf_assignment.tsv
        └─ out/motif_tf_assignment/<genoma>/summary.json
```

### Búsqueda de entradas

El módulo busca primero en `out/` y, si no existe, en los artefactos ya
calculados del proyecto:

```text
de_novo_tfbs.tsv      out/de_novo_tfbs/<g>/
                      results/sigma_400/de_novo_tfbs/<g>/
                      results/sigma_general_treemm9/de_novo_tfbs/<g>/
promoter_candidates   out/sigma_general/<g>/
                      results/sigma_400/sigma_general/<g>/
                      results/sigma_general_treemm9/sigma_general/<g>/
```

Las PWMs se unen de dos fuentes: primero las específicas del genoma
(PRODORIC) y después la biblioteca global (RegulonDB). Si una PWM tiene el
mismo nombre en ambas, gana la específica del genoma. Las PWMs globales no
marcadas como TF del genoma consultado solo pueden entrar por la rama
familiar; nunca crean un `assigned_candidate` exacto por sí solas.

No se lee `regulon.json`, `gt_tfs.tsv`, `gt_operons.tsv` ni ninguna tabla
marcada como `documented`. `data/metabolism/tsv/chebiId_name.tsv` no se usa.

## 3. Secuencias

La clase TREEMM se descubrió sobre las **100 pb terminales** de la ventana de
300 pb (`promoters.seq`). El módulo usa la misma región:

1. `window_seq` de `promoter_candidates.tsv`, si existe;
2. `treemm/promoters.seq` por posición, si el número de secuencias coincide
   con las filas de promotores;
3. extracción desde el genoma (`genes_meta.json → seq_source`, FASTA/GenBank)
   usando `contig`, `window_start`, `window_end` y `strand`.

En hebra negativa la ventana se extrae y se reverse-complementa, de modo que
todas las secuencias quedan en orientación de transcripción. Si no hay
secuencia, la rama PWM no se evalúa y todas las clases quedan `not_checked`.

## 4. Evidencia

### 4.1 PWM exacta (evidencia principal)

Para cada TF del inventario con PWM propia en alguna de las fuentes:

1. se escanea la ventana en **ambas orientaciones**;
2. se guarda el mejor score por promotor;
3. se calcula un **umbral nulo** como el percentil 95 del mejor score de
   secuencias barajadas (misma composición mononucleotídica, semilla fija);
4. `coverage` = fracción de promotores de la clase con mejor score ≥ umbral;
5. `AUC` = probabilidad de que un promotor de la clase puntúe más alto que uno
   del fondo (resto de promotores evaluables);
6. `p` de una cola por aproximación normal de Mann–Whitney y `q` por
   Benjamini–Hochberg **entre los TF con PWM de esa clase**.

Criterios por defecto:

```text
q       ≤ 0.05
AUC     ≥ 0.55
coverage ≥ 0.10
margen  ≥ 0.02 de AUC sobre el segundo TF
score   ≥ 0.30
```

`coverage ≥ 0.10` equivale a duplicar la tasa esperada por azar del umbral
nulo (5 %). El margen evita elegir en silencio cuando varias PWMs explican
igual de bien la clase.

### 4.2 PWM de familia (prior débil)

Se activa con `use_family_pwm=True` (defecto). Para un TF **sin PWM exacta**:

1. se normaliza su familia DBD desde `tf_family` o, si esa columna es genérica
   (`other`, `sigma`, vacía), desde `hmm_dbd` (`LysR_substrate` → `LysR`,
   `TetR_N` → `TetR`, `LacI` → `LacI`, `GntR` → `GntR`, …);
2. se buscan PWMs donantes de esa familia. El donante se identifica por nombre
   en el inventario del genoma; si no está, en el inventario de referencia de
   K-12. Una PWM nombrada directamente por su familia (`LysR`, `TetR`, …)
   también sirve como donante;
3. se evalúa cada PWM donante con el mismo escaneo, umbral nulo, AUC, cobertura
   y BH que la rama exacta;
4. se publica la fila solo si pasa los umbrales y el score penalizado alcanza
   `FAMILY_MIN_SCORE=0.15`.

La rama familiar **no se intenta** si la rama exacta ya asignó la clase. Si la
rama exacta quedó ambigua (`PWM empatadas`), tampoco se sustituye por una
familia: una PWM compartida no resuelve la especificidad. Sí se intenta cuando
no hay TF exacto elegible, cuando no hay PWM exacta evaluable o cuando el mejor
exacto no alcanza `score=0.30`.

Si dos TF de la misma familia comparten la PWM y no hay un contexto de operón
que distinga a uno solo, la clase queda `not_checked` con «familia ambigua».
Si dos familias distintas empatan en AUC dentro del margen, también.

`evidence` de una fila familiar incluye, de forma obligatoria:

```text
pwm_transfer=family:<familia>
PWM familiar <familia> (donante <tf_donante>, no específica de <tf>)
penalizacion=<family_penalty>
```

No se usa la etiqueta `source=documented` ni se presenta la PWM familiar como
unión demostrada.

### 4.3 Familia/DBD y contexto (prior)

Se consulta `hmm_dbd`, `diamond_tf` y `tf_family` del inventario. Un DBD
conocido suma `0.10` al score, pero **no basta por sí solo** para asignar: la
rama PWM (exacta o familiar) debe pasar sus umbrales.

- `operon_context`: el `context_operon` del TF es uno de los operones de la
  clase. Suma `0.07`.
- `coocurrencia_TF`: en ese operón hay al menos otro TF candidato. Suma
  `0.03`.

Ambos son apoyo contextual; no demuestran que el TF regule el operón.

### 4.4 Score

```text
exacta:
  auc_comp    = clamp((AUC - 0.50) / 0.30, 0, 1)
  cov_comp    = clamp((coverage - 0.05) / 0.25, 0, 1)
  spec_comp   = clamp((AUC - AUC_segundo) / 0.10, 0, 1)   # 1 si no hay segundo
  pwm_comp    = 0.50*auc_comp + 0.20*cov_comp + 0.10*spec_comp   # máx. 0.80
  score       = pwm_comp + 0.10*dbd + 0.07*operon + 0.03*coocurrencia

familia:
  pwm_comp    = (0.50*auc_comp + 0.20*cov_comp) * family_penalty
  score       = min(pwm_comp + 0.10*dbd + 0.07*operon + 0.03*coocurrencia,
                    0.29)
```

`score` es 0–1 y se publica con tres decimales. El tope `0.29` garantiza que
una asignación familiar nunca alcance el mínimo `0.30` de una PWM exacta. Sin
componente de especificidad, la PWM familiar no puede reclamar más de lo que
la familia aporta.

## 5. Contrato de salida

`motif_tf_assignment.tsv` tiene **exactamente 7 columnas**, en este orden:

```text
genome, motif_class, tf, score, evidence, claim_level, status
```

| Columna | Semántica |
|---|---|
| `genome` | genoma consultado |
| `motif_class` | clase de `de_novo_tfbs` (`treemm:N`) |
| `tf` | TF candidato; vacío en `not_checked` |
| `score` | score 0–1 del candidato; vacío en `not_checked` |
| `evidence` | detalle verificable: AUC, cobertura, q, umbral, DBD, familia, contexto, score y el límite «no demuestra unión in vivo»; en familia, `pwm_transfer=family:<familia>` y donante |
| `claim_level` | siempre `soft_assignment` |
| `status` | `assigned_candidate`, `assigned_candidate_family` o `not_checked` |

Una fila por clase de motivo. `summary.json` incluye, por clase, los tres
mejores TF con AUC/cobertura/q/umbral, el `evidence` completo, `branch`
(`exact`, `family` o `family_attempt`) y, en familia, `family`,
`pwm_donor` y `pwm_transfer`. También publica
`n_assigned`, `n_assigned_family`, `n_assigned_total`, `n_not_checked`,
`n_tf_with_pwm`, `n_tf_with_family_pwm`, `n_family_pwms` y
`n_family_candidates`.

### Estados

| Estado | Significado |
|---|---|
| `assigned_candidate` | un TF pasó PWM exacta + FDR + AUC + cobertura + margen y alcanzó `score ≥ 0.30`; sigue siendo candidato suave |
| `assigned_candidate_family` | un TF sin PWM exacta recibió una PWM de su familia como prior débil; pasó los umbrales estadísticos, el score penalizado quedó entre 0.15 y 0.29 y la evidencia declara `pwm_transfer=family:<familia>` |
| `not_checked` | no hubo evidencia suficiente: faltó secuencia, PWM, inventario, tamaño de clase, FDR, cobertura, margen, contexto familiar único o score; **no es una ausencia demostrada** |

## 6. Ambigüedad y silencios deliberados

- Varias PWMs con AUC casi idéntica sobre la misma clase producen
  `not_checked` con el detalle «PWM empatadas». No se elige la primera por
  orden alfabético.
- Varios TF de la misma familia con la misma PWM familiar producen
  `not_checked` con «familia ambigua», salvo que el contexto de operón
  distinga a un único TF.
- Una PWM familiar nunca se etiqueta como específica ni se publica con
  `status=assigned_candidate`.
- Un TF sin PWM y sin familia/PWM familiar sigue `not_checked`; el módulo no
  lo asigna por su DBD ni por contexto.
- Sin `tf_candidates.tsv` se usan solo los nombres de la biblioteca de PWMs;
  no hay familia ni contexto de operón y la rama familiar queda inactiva.
- Sin `promoters.seq` ni genoma no se evalúa PWM.
- Un operón con dos clases distintas se excluye de ambas (conflicto explícito).
- Las clases con menos de `min_class_size` promotores no se evalúan.

## 7. K-12 y B. subtilis con los valores por defecto

Entradas disponibles (2026-11-30):

```text
de_novo_tfbs        results/sigma_400/de_novo_tfbs/ecoli_k12/de_novo_tfbs.tsv
                    results/five_species/de_novo_tfbs/subtilis/de_novo_tfbs.tsv
promoter_candidates results/sigma_400/sigma_general/ecoli_k12/promoter_candidates.tsv
                    results/five_species/sigma_general/subtilis/promoter_candidates.tsv
tf_candidates       data/tf_candidates/ecoli_k12/tf_candidates.tsv
                    data/tf_candidates/subtilis/tf_candidates.tsv
PWMs                PRODORIC de la especie + RegulonDB global
```

Cobertura:

```text
                         K-12      B. subtilis
promotores                2544          2252
clases de motivo             5             5
TF en inventario           297           316
biblioteca de PWMs         112           127
TF con PWM exacta           98            56
TF con PWM familiar         73           113
PWMs donantes de familia    51            50
pares TF×PWM familiar      464           426
```

Resultado:

**K-12** (`out/motif_tf_assignment/ecoli_k12/`):

| Clase | Promotores | Estado | TF | Score | Evidencia principal |
|---|---:|---|---|---:|---|
| `treemm:0` | 89 | `assigned_candidate` | `malT` | 0.376 | AUC 0.630, cobertura 11/89 = 12.4 %, q 7.4e-4 |
| `treemm:1` | 870 | `not_checked` | — | — | mejor `glnG`: AUC 0.557, cobertura 7.2 %, q 1.2e-4 (no pasa cobertura); familia AraC (`rhaS`) AUC 0.535 |
| `treemm:2` | 434 | `assigned_candidate` | `mprA` | 0.363 | AUC 0.560, cobertura 72/434 = 16.6 %, q 1.4e-3 |
| `treemm:3` | 639 | `not_checked` | — | — | `basR` AUC 0.771 vs `glaR` 0.768: PWM exactas empatadas |
| `treemm:4` | 512 | `not_checked` | — | — | mejor `plaR`: AUC 0.537, cobertura 5.5 %, q 0.409; familia IclR (`plaR`) AUC 0.537 |

**B. subtilis** (`results/five_species/motif_tf_assignment/subtilis/`):

| Clase | Promotores | Estado | TF | Score | Evidencia principal |
|---|---:|---|---|---:|---|
| `treemm:0` | 338 | `not_checked` | — | — | mejor `comA`: AUC 0.576, cobertura 4.1 %, q 2.1e-4; familia GntR (`LldR`) AUC 0.497 |
| `treemm:1` | 954 | `not_checked` | — | — | mejor exacto `xylR`: score 0.298 < 0.30; familia AsnC ambigua (`alaR`, `azlB`, `chrS`) |
| `treemm:2` | 104 | `not_checked` | — | — | mejor `comA`: AUC 0.616, cobertura 4.8 %, q 1.9e-3; familia MerR (`mta`) AUC 0.501 |
| `treemm:3` | 784 | `assigned_candidate` | `ccpN` | 0.365 | AUC 0.592, cobertura 79/784 = 10.1 %, q 6.2e-12 |
| `treemm:4` | 72 | `not_checked` | — | — | mejor `spo0A`: AUC 0.578, cobertura 18.1 %, q 0.42; familia LacI (`kdgR`) AUC 0.521 |

**Lectura sobre la ganancia familiar:** en K-12 y B. subtilis la rama familiar
evaluó 464 y 426 pares TF×PWM respectivamente, pero **no asignó ninguna clase
nueva** (`n_assigned_family=0`). Los candidatos familiares no superaron
AUC/cobertura/FDR o quedaron ambiguos porque muchos TF de la misma familia
comparten la PWM. El valor de la rama es habilitar el caso de especies nuevas
sin PWM propia; se prueba con fixtures sintéticos (ver §8).

Respecto de la corrida anterior con solo RegulonDB (1/5 en K-12), la
incorporación de PRODORIC añade `mprA` como segunda asignación exacta; no es
una ganancia familiar. B. subtilis se mantiene en 1/5. Este resultado **no es
F1** ni una validación biológica: no existe un gold universal de asignación de
motivos de novo a TF.

## 8. Benchmark

**Estado:** `partial` · **Gold:** `no_gold` · **Métrica:** cobertura de
asignaciones suaves y trazabilidad de la evidencia; **no se reporta F1**.

- Prueba sintética exacta: una clase con un motivo plantado y su PWM asigna
  `assigned_candidate`; una clase sin señal queda `not_checked`; dos PWMs
  idénticas quedan `not_checked` por ambigüedad.
- Prueba sintética familiar: un TF sin PWM propia, con familia LysR y una PWM
  donante LysR de referencia, asigna `assigned_candidate_family` con
  `pwm_transfer=family:LysR`, score ≤ 0.29 y evidencia del donante. La misma
  PWM familiar con dos TF contextuales de la familia queda `not_checked` por
  «familia ambigua». Con `use_family_pwm=False` la clase vuelve a
  `not_checked`.
- Prueba sin familia/PWM donante: el TF sigue `not_checked`; no se inventa una
  familia.
- K-12: 2/5 exactas, 0/5 familiares, 3/5 `not_checked`; cada fila conserva
  AUC, cobertura, q, umbral y motivo del estado.
- B. subtilis: 1/5 exacta, 0/5 familiares, 4/5 `not_checked`.
- La prueba sintética verifica el contrato, no el rendimiento biológico.

## 9. API

```python
from modules.motif_tf_assignment import (
    MODULE, COLUMNS, build, run_fn, selftest_fn, status_fn,
)
from modules.motif_tf_assignment.module import ASSIGNED_FAMILY

result = build(data_root, out_root, genome,
               use_family_pwm=True, family_penalty=0.75)
result["rows"]              # filas del TSV
result["summary"]           # summary.json
result["n_assigned"]        # exactas
result["n_assigned_family"] # familiares
result["n_assigned_total"]
result["n_not_checked"]
```

`run_fn(ctx, genome)` escribe la tabla y el resumen. Sus métricas incluyen
`n_assigned`, `n_assigned_family`, `n_assigned_total`, `n_not_checked`,
`n_tf_with_pwm` y `n_tf_with_family_pwm`. `selftest_fn()` usa un fixture
sintético (PWM exacta + PWM familiar + clase sin señal) y no descarga datos.

## 10. Reproducir

```bash
cd dna_poc
python -m pytest tests/test_motif_tf_assignment.py -q
python -c "from modules.motif_tf_assignment import selftest_fn; print(selftest_fn())"
```

Para K-12, ejecutar el módulo desde la GUI o llamar a `run_fn` con
`data_root=data`, `out_root=out` y `genome=ecoli_k12`. Para B. subtilis, usar
`out_root=results/five_species` (allí viven `de_novo_tfbs` y `sigma_general`
de las cinco especies). El módulo no modifica entradas ni otros módulos.

## 11. Límites

- Una PWM que predice sitios no demuestra unión in vivo.
- Una clase TREEMM no es un operador ni un nombre de TF.
- Una PWM de familia no identifica al TF dentro de la familia: solo indica que
  la clase es compatible con ese DBD. Su score está penalizado y acotado.
- El contexto de operón y la co-ocurrencia de TF son apoyo, no regulación.
- El FDR es BH por clase entre TF con PWM (exacta o familiar); no controla
  todo el espacio de motivos ni todas las clases a la vez.
- El umbral nulo usa 512 secuencias y 2 réplicas por defecto; es una
  aproximación empírica, no una distribución exacta.
- El AUC es una medida de discriminación, no de afinidad.
- `not_checked` no prueba que el TF no regule la clase.
- No hay gold universal; cualquier coincidencia con RegulonDB sería
  evaluación posterior, no entrada del método.

## 12. Herramientas y créditos

Este módulo usa:

- **Python 3.10** y **NumPy** para el escaneo PWM y las estadísticas.
- **TREEMM** (vía `sigma_general`) para las clases de motivo de novo.
- **RegulonDB** y **PRODORIC** para las PWMs de TF de referencia.
- El panel **`tf_candidates`** del proyecto (HMMER/Pfam, DIAMOND/Swiss-Prot,
  RegulonDB/PRODORIC, arquitectura) para familia, DBD y contexto.

No ejecuta FIMO, MEME, STREME, HOMER ni docking. No usa `regulon.json`
documentado como entrada. Ver [`CREDITOS.md`](../CREDITOS.md), en particular
NumPy, RegulonDB, PRODORIC, el panel `tf_candidates` y TREEMM.


## PWM de otras especies

`_find_tf_pwm_sources` carga PWMs PRODORIC de otros genomas como reserva
cuando el TF no tiene PWM propia. La PWM específica del genoma sigue ganando
por orden.

Resultado:

```text
K-12: 105 TF con PWM (antes 98); asignaciones exactas siguen 2/5
B. subtilis: 60 TF con PWM; asignaciones exactas siguen 1/5
```

No se ganaron asignaciones reales. No se bajaron umbrales.
