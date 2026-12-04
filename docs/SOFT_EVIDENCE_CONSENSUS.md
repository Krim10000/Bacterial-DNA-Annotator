# Consenso de evidencia suave (`soft_evidence_consensus`)

> **Última modificación:** 2026-11-30
> **Fase:** integración de regulación · **Estado:** implementado con benchmark
> `partial` / `no_gold`
> **Módulo:** [`soft_evidence_consensus`](../modules/soft_evidence_consensus/README.md)
> **Salida:** `out/soft_evidence_consensus/<genoma>/soft_evidence_edges.tsv` y
> `summary.json`

## 1. Objetivo

Integrar evidencia suave ya calculada —transporte, motivo→TF, ligando, prior
funcional y signo— en un score y un estado **sin convertir una suma de señales
débiles en una afirmación fuerte**.

El problema que resuelve es concreto: el proyecto ya produce tablas parciales
de transporte, motivos, ligandos, prior funcional y signos. Cada una cubre una
parte del genoma y ninguna demuestra por sí sola una relación TF–efector–ciclo.
Sumarlas sin reglas produce dos errores:

1. contar dos veces la misma fuente;
2. tratar un `documented` como si fuera una corroboración independiente.

Este módulo evita ambos. Publica el score ponderado, la procedencia, la
separación entre curado e independiente y los conflictos. **Nunca** publica
`closed`.

## 2. Arquitectura

```text
out/transport_inference/<g>/transport_inference.tsv
        │  metabolito, dirección, score, estado
out/motif_tf_assignment/<g>/motif_tf_assignment.tsv
        │  motivo, TF, score, estado
out/tf_ligand_evidence/<g>/tf_ligand_edges.tsv
        │  TF, ligando, estado, evidencia
out/holo_ligand_evidence/<g>/holo_ligand_evidence.tsv
        │  TF, ligando holo, estado, claim
out/functional_prior/<g>/functional_prior.tsv
        │  rol/función, signo previo, estado
out/sign_normalization/<g>/tf_sign_normalization.tsv
        │  sign_target, sign_effector, semántica, conflicto
out/regulatory_cycles/<g>/cycles.tsv
        │  ciclo, estado, faltantes (solo contexto)
        ▼
modules/soft_evidence_consensus
        │
        ├─ agrupa por TF
        ├─ enlaza transporte si el metabolito coincide con el ligando
        ├─ excluye pocket_only del canal ligando
        ├─ separa curado de independiente
        ├─ calcula score normalizado y estado acotado
        ├─ conserva conflictos y contexto de ciclo
        ▼
out/soft_evidence_consensus/<g>/soft_evidence_edges.tsv
out/soft_evidence_consensus/<g>/summary.json
```

El módulo es **solo lector de `out/`**: no recalcula ninguna fuente, no ejecuta
docking, no consulta la red y no escribe en `data/`.

## 3. Pesos y normalización

Los pesos son una decisión explícita del proyecto, no una probabilidad:

| Canal | Peso | Justificación |
|---|---:|---|
| `functional_prior` | 0.25 | conocimiento funcional revisable, pero no específico de una arista |
| `transport` | 0.20 | disponibilidad del metabolito; no prueba unión al TF |
| `motif` | 0.20 | evidencia de unión TF–ADN, suave |
| `ligand` | 0.20 | co-ocurrencia estructural o holo; no prueba unión in vivo |
| `sign` | 0.15 | dirección del efecto; depende de la normalización |

`Σ pesos = 1.0`. Si sólo hay algunos canales presentes:

```text
soft_score = Σ_c (peso_c × score_c) / Σ_c peso_c        c ∈ canales con score > 0
```

Consecuencias:

- Una tabla ausente no aporta un cero: se excluye del denominador.
- Un canal con score `0` (signo `unknown`, motivo sin score) no participa.
- Si sólo hay un canal, el score normalizado es el score de ese canal, pero el
  estado no puede ser `supported_candidate` porque falta independencia.
- La fórmula se publica en `reasons` como
  `componentes=...;pesos_normalizados=...;score=...`.

Ejemplo con los cinco canales:

```text
transport 0.90 × 0.20 = 0.180
motif     0.80 × 0.20 = 0.160
ligand    0.65 × 0.20 = 0.130
prior     0.60 × 0.25 = 0.150
sign      0.80 × 0.15 = 0.120
                       ------
score                  0.740
```

## 4. Estados

```text
claim_level ∈ {supported_candidate, insufficient}
status      ∈ {supported_candidate, insufficient}
```

No existe `closed`, `confirmed` ni `validated`. `status` coincide con el claim
para que un consumidor no tenga que interpretar dos escalas.

`supported_candidate` exige simultáneamente:

1. `soft_score ≥ 0.55`;
2. `independent_evidence` con **≥ 2 canales**;
3. `conflict=no`.

En cualquier otro caso, `insufficient`. Un conflicto no oculta el score: la fila
se publica con `conflict=yes`, `claim_level=insufficient` y la razón del
conflicto. Una fila `supported_candidate` sigue siendo una **candidata**: no
cierra un ciclo, no demuestra regulación y no se propaga como verdad.

## 5. Evidencia curada e independiente

`documented` no es independiente. La separación es explícita en dos columnas:

```text
independent_evidence=transport;motif;ligand
curated_evidence=functional_prior;sign
```

Clasificación:

| Origen | Clase | Motivo |
|---|---|---|
| `claim_level`/`status` ∈ `documented`, `curated`, `curated_reference`, `holo_structure`, `holo_ligand`, `metal_curated` | curada | la fila declara curación/documentación |
| `source` contiene `documented` o `curated` | curada | etiqueta explícita de la fuente |
| `functional_prior` con `claim_level=functional_prior` | independiente | prior funcional revisable, no arista documentada |
| `sign_normalization` con `claim_level=soft`/`normalized_prior` | independiente | normalización suave |
| `ligand_candidate` | independiente | co-ocurrencia bolsillo × efector |
| `motif`/`transport` suaves | independientes | inferencia, no curación |

Un mismo canal puede mezclar filas curadas e independientes. En ese caso aparece
en ambas columnas y `reasons` incluye `evidencia_mixta=canal`. El peso del canal
se cuenta **una vez** en el score; la independencia se publica como conjunto.

El score incluye evidencia curada, pero el gate de `supported_candidate` sólo
cuenta canales independientes. Por eso un TF con prior funcional documentado
(`0.95`) y signo documentado (`0.90`) puede tener `soft_score=0.931` y aun así
`insufficient`: no hay dos canales independientes.

## 6. `pocket_only` no es ligando

`pocket_only` describe geometría de un bolsillo. No dice qué ligando lo ocupa ni
que haya unión. Reglas:

- no entra en el canal `ligand`;
- no entra en el numerador ni en el denominador del score;
- si el TF tiene otros canales, se anota
  `pocket_only=N|no_suma_como_ligando=true`;
- un TF con **solo** `pocket_only` no genera fila;
- `summary.json` cuenta las filas ignoradas en `n_pocket_only_ignored`.

Esto evita el error de convertir “hay una cavidad” en “hay un ligando”.

## 7. Conflictos

Se marca `conflict=yes` cuando:

| Conflicto | Detección |
|---|---|
| entrada conflictiva | columna `conflict` o texto `conflict=yes`/`status=conflict` |
| ligandos incompatibles | dos filas del mismo TF con conjuntos de ligandos disjuntos |
| signos opuestos | `+` y `-` dentro del mismo `sign_semantics` |
| motivo compartido | un `motif_class` asignado a más de un TF |
| dirección de transporte | el mismo metabolito con `import` y `export` |
| ciclo conflictivo | `cycles.tsv` con `conflicto` en `missing` o estado de conflicto |

Detalles de diseño:

- **La semántica del signo se respeta.** `sign_target` y `sign_effector` son
  ejes distintos; un `sign_target=-` con `sign_effector=+` no es conflicto. Es
  el caso TrpR: reprime el operón y el triptófano activa al represor.
- **La columna `conflict` manda.** Si `sign_normalization` ya resolvió un
  conflicto y publica `conflict=no`, el módulo no resucita un `conflict=yes`
  interno que aparezca en el texto de `evidence`. El texto libre se usa sólo
  cuando la tabla no tiene columna de conflicto (p. ej. `tf_ligand_edges.tsv`).
- **No se borra la evidencia.** El score y las fuentes se conservan; el estado
  baja a `insufficient`.
- `reasons` usa `;` entre claves y escapa los `;` internos como `|`, por ejemplo
  `conflicto=ligando_disjunto` o `signo_opuesto[target]`.

## 8. Ciclos

`cycles.tsv` es opcional y **sólo contexto**:

- añade `ciclo=<id>|<status>|missing=<n>`;
- añade `ciclo_incompleto=true` si hay faltantes;
- añade un conflicto de ciclo si `missing` contiene `conflicto` o el estado es
  conflictivo;
- no crea filas por sí solo;
- no suma al score;
- no puede producir `closed`.

La política global `closure_policy=never_closed` se publica en `summary.json`.
Un ciclo incompleto **no** degrada automáticamente un TF con dos canales
independientes: `supported_candidate` ya es un estado acotado y no afirma
cierre. Un ciclo conflictivo sí marca el TF como conflictivo.

## 9. Entradas

Todas las entradas son opcionales. El módulo busca exactamente:

```text
out/<módulo>/<genoma>/<archivo>
```

| Entrada | Archivo | Contrato mínimo |
|---|---|---|
| Transporte | `transport_inference.tsv` | `metabolite`, `score`, `status`, `direction`, `source` |
| Motivo→TF | `motif_tf_assignment.tsv` | `motif_class`, `tf`, `score`, `status` |
| Ligando | `tf_ligand_edges.tsv` | `tf`, `ligand`, `status`, `source` |
| Holo | `holo_ligand_evidence.tsv` | `tf`, `ligand_name`/`ligand_code`, `status`, `claim_level` |
| Prior funcional | `functional_prior.tsv` | `tf`, `role`, `score`/`prior`, `status`, `claim_level` |
| Signo | `tf_sign_normalization.tsv` | `tf`, `sign_target`, `sign_effector`, `conflict`, `status` |
| Ciclos | `cycles.tsv` | `tf`, `cycle_id`, `status`, `n_missing`, `missing` |

Se aceptan alias razonables (`tf`/`subject`/`regulator`, `ligand`/`ligand_name`/
`ligand_code`, `function`/`role`, `status`/`state`, `source`/`sources`). Los
scores se esperan en `0–1`; se recortan a ese rango.

### 9.1 Enlace transporte ↔ ligando

El transporte se asocia a un TF sólo si un metabolito transportado coincide con
un ligando del TF. No se inventa una arista TF–metabolito.

- Se compara por clave normalizada (minúsculas, espacios, alias conservadores
  como `cAMP`/`cyclic-AMP` y `Fe2+`/`Fe(2+)`).
- Si un lado no declara estereoquímica y el otro sí, se acepta el nombre base
  **sólo si es único**. Con `D-arabinose` y `L-arabinose` a la vez, `Arabinose`
  no se enlaza: sería elegir un enantiómero sin evidencia.
- Los transportes no enlazados se publican como `transport_metabolite` con
  `claim_level=insufficient` (canal único) salvo que se desactive la opción.

### 9.2 Scores por defecto

Si una tabla no trae columna numérica, se usa un valor neutro documentado y se
anota en `reasons`. No es una probabilidad:

| Canal/estado | Score |
|---|---:|
| transporte/motivo/prior/signo sin score | 0.50 |
| `ligand_candidate` | 0.65 |
| `ligand_alpha_fill` | 0.75 |
| `metal_predicted` | 0.80 |
| `metal_curated` | 0.95 |
| `holo_structure`/`holo_ligand` | 1.00 |

## 10. Salida

### 10.1 `soft_evidence_edges.tsv`

Exactamente 12 columnas, en este orden:

```text
genome, subject, edge_type, source, evidence_type, soft_score,
independent_evidence, curated_evidence, conflict, claim_level, status, reasons
```

| Campo | Descripción |
|---|---|
| `genome` | genoma consultado |
| `subject` | TF (`tf_soft_consensus`) o metabolito (`transport_metabolite`) |
| `edge_type` | `tf_soft_consensus` o `transport_metabolite` |
| `source` | módulos y etiquetas cortas que aportaron |
| `evidence_type` | canales presentes, orden fijo `transport;motif;ligand;functional_prior;sign` |
| `soft_score` | score normalizado, 3 decimales |
| `independent_evidence` | canales independientes, `;` |
| `curated_evidence` | canales curados, `;` |
| `conflict` | `yes`/`no` |
| `claim_level` | `supported_candidate`/`insufficient` |
| `status` | igual al claim; nunca `closed` |
| `reasons` | `clave=valor`; `;` entre claves; `|` dentro de valores |

### 10.2 `summary.json`

Incluye:

```text
module, version, genome, status (ok|no_inputs)
weights, weights_sum, claim_levels, statuses, max_claim_level
closure_policy=never_closed
thresholds {min_supported_score, min_independent_channels}
inputs {ruta, present, n_rows, n_used, n_skipped, ...}
n_rows, n_tf_rows, n_transport_rows
n_supported_candidate, n_insufficient, n_conflict_rows, n_curated_only
n_tfs, n_pocket_only_ignored
n_transport_linked, n_transport_unlinked
by_status, by_claim_level, by_evidence_type, by_edge_type, by_source
cycles {present, n_rows, n_tfs, n_conflict_cycles}
benchmark {status: partial, gold: false, metric, note}
warnings
```

## 11. API

```python
from pathlib import Path
from modules.soft_evidence_consensus.module import (
    MODULE, OUTPUT_COLUMNS, WEIGHTS, build, read_tsv, write_tsv,
)

result = build(Path("out"), "ecoli_k12")
rows = result["rows"]
summary = result["summary"]

# Ejecución desde la GUI / contrato:
from modules import get
from modules.base import RunContext

mod = get("soft_evidence_consensus")
ctx = RunContext(Path("data"), Path("out"), mod.defaults())
res = mod.run(ctx, "ecoli_k12")
```

`build()` no escribe en disco; `run_fn()` escribe los dos artefactos. Un genoma
vacío o con separadores de ruta se rechaza con `ValueError`; `run_fn` lo devuelve
como `ModuleResult(ok=False, error=...)`.

## 12. Pruebas

[`tests/test_soft_evidence_consensus.py`](../tests/test_soft_evidence_consensus.py)
cubre, sin red y sin datos reales:

- contrato, pesos, columnas y opciones;
- salida vacía honesta sin tablas;
- cinco canales, score `0.740`, `supported_candidate`;
- `documented` curado y no independiente;
- `pocket_only` ignorado como ligando;
- ligandos disjuntos e input `conflict=yes`;
- semántica de signo y signos opuestos;
- enlace transporte↔ligando, ambigüedad D/L y conflicto de dirección;
- holo curado que aporta score pero no independencia;
- ciclos como contexto, incluido conflicto y nunca `closed`;
- tablas de los módulos hermanos (`ligand_name`, `no_ligand`, `no_effector`,
  `sign_semantics`);
- opciones que desactivan transporte/standalone;
- ausencia de sockets.

## 13. Benchmark

**Estado:** `partial` · **Gold:** `no_gold`.

No existe una verdad de referencia universal de evidencia suave
TF–transporte–ligando–signo. El módulo reporta cobertura, conflictos y estados,
no F1. Las pruebas son sintéticas; la ejecución K-12 es una comprobación de
integración, no una validación biológica.

## 14. Ejemplo K-12 (snapshot 2026-11-30)

Con las tablas presentes ese día:

```text
filas totales            687
filas TF                 243
filas transporte         444 (no enlazadas a TF)
supported_candidate        2  (araC, fnr)
insufficient             685
conflict                  18  (3 TF: crp, fur, trpR; 15 transporte)
pocket_only ignorados      9
transporte enlazado        2  (cAMP, Fe(2+))
transporte no enlazado   444
canales: functional_prior 243 · sign 38 · ligand 4 · motif 1 · transport 446
```

Casos:

- `araC`: ligando `Arabinose` + prior funcional + signo; `0.550`,
  `supported_candidate`, conflicto `no`.
- `fnr`: ligando `Oxygen` + prior funcional + signo; `0.550`,
  `supported_candidate`, conflicto `no`.
- `crp`: transporte `cAMP` + ligando + prior + signo; `0.537`, conflicto de
  ligando de entrada, `insufficient`.
- `fur`: transporte `Fe(2+)` + ligando + prior; `0.669`, conflicto de ligando,
  `insufficient`.
- `trpR`: prior funcional + signo; `0.500`, conflicto de ciclo, `insufficient`.
- `malT`: motivo `0.386` + prior + signo; `0.462`, `insufficient`.
- El resto: principalmente sólo prior funcional (`0.500`), `insufficient`.

Estas cifras dependen de las tablas de entrada y del snapshot; no son un
resultado biológico ni un benchmark supervisado.

## 15. Límites

- El score es una política del proyecto, no una probabilidad calibrada.
- Los pesos no se aprendieron de un gold; son una regla revisable.
- `supported_candidate` no demuestra regulación ni unión in vivo.
- El enlace transporte↔ligando por nombre es heurístico y conservador.
- Un TF ausente de una fuente no implica ausencia biológica: puede ser falta de
  cobertura.
- Los conflictos de signo sólo se comparan dentro de la misma semántica.
- `pocket_only` no es unión; `ligand_candidate` no es unión demostrada; un holo
  curado no demuestra función in vivo.
- La suma de canales no cierra ciclos; el claim máximo es `supported_candidate`.

## 16. Herramientas y créditos

| Recurso | Uso | Crédito |
|---|---|---|
| Python 3 stdlib | lectura TSV, score, JSON | PSF |
| `transport_inference` | canal transporte | módulo del proyecto |
| `motif_tf_assignment` | canal motivo→TF | módulo del proyecto |
| `tf_ligand_evidence` | canal ligando | módulo del proyecto |
| `holo_ligand_evidence` | canal ligando holo | módulo del proyecto |
| `functional_prior` | canal prior funcional | módulo del proyecto; procedencia UniProt/GO/PDB |
| `sign_normalization` | canal signo | módulo del proyecto |
| `regulatory_cycles` | contexto | módulo del proyecto |
| PRODORIC | procedencia posible de efectores/signos | CC BY-NC 4.0 |
| RegulonDB | procedencia posible de GT K-12 | ver `DATA_NOTICE.md` |
| UniProt / GO / PDB | procedencia posible de prior/holo | CC BY 4.0 / CC BY 4.0 / dominio público |
| Rhea / KEGG | procedencia posible de reacciones | CC BY 4.0 / suscripción |

El módulo no descarga, no ejecuta herramientas externas y no redistribuye bases.
Créditos completos: [`CREDITOS.md`](../CREDITOS.md).

## 17. Documentación relacionada

- [README del módulo](../modules/soft_evidence_consensus/README.md)
- [Semántica del signo](SIGN_SEMANTICS.md)
- [Evidencia de ligando TF](TF_LIGAND_EVIDENCE.md)
- [Asignación de motivos a TF](MOTIF_TF_ASSIGNMENT.md)
- [Ciclos regulatorios](CONTROL_LOOPS_SCHEMA.md)
- [Créditos](../CREDITOS.md)

## Gates

La decisión no usa la suma: exige >=2 canales independientes, sin conflicto y
cada canal >=0,50. El score queda como orden.
