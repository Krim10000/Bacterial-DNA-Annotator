# Consenso vectorial con signo (`evidence_vector_consensus`)

> **Última modificación:** 2026-11-30
> **Fase:** integración de regulación · **Estado:** implementado con benchmark
> `partial` / `no_gold`
> **Módulo:** [`evidence_vector_consensus`](../modules/evidence_vector_consensus/README.md)
> **Salida:** `out/evidence_vector_consensus/<genoma>/evidence_vectors.tsv` y
> `summary.json`

## 1. Objetivo

Sustituir la idea binaria de que un ciclo regulatorio está `closed` por una
**acumulación vectorial con signo**. La pregunta deja de ser «¿el ciclo está
cerrado?» y pasa a ser «¿cuánta evidencia lo apoya, cuánta lo contradice y qué
tan estable es el signo de la suma?».

El módulo no descubre evidencia nueva. Lee tablas ya producidas por el proyecto
y las acumula con reglas explícitas. Su límite es deliberado: una suma de
evidencias suaves no demuestra regulación in vivo. Por eso el único
`claim_level` es `convergent_support`; **`closed` no existe**.

## 2. Por qué un vector y no un booleano

Un estado binario obliga a elegir entre «cerrado» y «no cerrado». Esa elección
esconde tres cosas:

1. la evidencia puede ser parcial y provenir de canales distintos;
2. una fuente puede **contradecir** a otra;
3. la ausencia de una tabla no es ausencia de biología.

El vector conserva las tres. Publica masa de apoyo, masa de conflicto, masa
neta, número de canales e intervalo de bootstrap. Un ciclo con mucha evidencia
a favor y otra tanta en contra no se convierte en «cerrado» ni en «descartado»:
queda `undetermined` con el conflicto visible.

## 3. Arquitectura

```text
out/regulatory_cycles/<g>/cycles.tsv
        │  loop_id, tf, cycle_type, nodes, edges, sign_product, missing
out/effector_consensus/<g>/tf_effector_edges.tsv
        │  efector/condición, signo, estado, conflicto
out/ligand_pathway_match/<g>/ligand_pathway_match.tsv
        │  TF–ligando–operón–reacción, score de calce
out/metabolic_edges/<g>/reaction_metabolite.tsv
        │  EC/reacción ↔ metabolito, rol producto/consumo
out/transport_inference/<g>/transport_inference.tsv
        │  metabolito, dirección, score
out/sign_normalization/<g>/tf_sign_normalization.tsv
        │  sign_target, sign_effector, cycle_sign
data/regulation/<g>/regulon.json
        │  TF→operón (opcional)
        ▼
modules/evidence_vector_consensus
        │  índice por TF/operón/metabolito/EC/condición
        │  enlaza evidencia al loop_id sin inventar lazos
        │  v_e = w_canal × d_e × r_e
        │  support/conflict/net + bootstrap determinista
        ▼
out/evidence_vector_consensus/<g>/evidence_vectors.tsv
out/evidence_vector_consensus/<g>/summary.json
```

El módulo es **solo lector de `out/` y `data/regulation/`**. No descarga, no
ejecuta docking, no consulta la red y no escribe en `data/`.

## 4. Entradas

Todas son opcionales. Las rutas son relativas a `out/` salvo el regulón:

| Entrada | Ruta | Columnas principales |
|---|---|---|
| Ciclos | `out/regulatory_cycles/<g>/cycles.tsv` | `cycle_id`, `cycle_type`, `nodes`, `edges`, `sign_product`, `tf`, `operon`, `enzyme`, `metabolite`, `condition`, `n_missing`, `missing`, `status` |
| Efectores | `out/effector_consensus/<g>/tf_effector_edges.tsv` | `tf`, `effector`, `effector_type`, `condition`, `sign`, `status`, `claim_level`, `conflict` |
| Calces ligando–ruta | `out/ligand_pathway_match/<g>/ligand_pathway_match.tsv` | `tf`, `ligand`, `operon_id`, `metabolite`, `direction`, `score`, `status` |
| Metabolismo | `out/metabolic_edges/<g>/reaction_metabolite.tsv` | `gene`, `ec`, `reaction_id`, `metabolite`, `role`, `status` |
| Transporte | `out/transport_inference/<g>/transport_inference.tsv` | `metabolite`, `direction`, `score`, `status` |
| Signos | `out/sign_normalization/<g>/tf_sign_normalization.tsv` | `tf`, `effector`, `sign_target`, `sign_effector`, `cycle_sign`, `conflict` |
| Regulón | `data/regulation/<g>/regulon.json` | `edges[].tf`, `target_operon`, `sign`, `status`, `confidence` |

Reglas de lectura:

- Los nombres de TF se comparan sin mayúsculas ni prefijo `tf:`.
- Los metabolitos se normalizan con alias conservadores
  (`L-tryptophan`/`Tryptophan`, `cAMP`/`cyclic-AMP`, `Oxygen`/`O2`,
  `H2O2`/`Hydrogen peroxide`, `Fe`/`iron`, `Mn`/`manganese`). No se colapsan
  enantiómeros D/L que la tabla distinga.
- Los operones se indexan por el identificador corto y por los identificadores
  completos que aparecen en `nodes`/`edges` (`operon:...`).
- Una evidencia con clave específica (operón, metabolito, condición) que no
  coincide **no se reparte** por el simple hecho de que el TF tenga un único
  ciclo. Si el ciclo no declara esa clave, la evidencia del TF puede aportarla.
- `cycles.tsv` es el andamio de `loop_id`. Sin ciclos no se inventan lazos: la
  salida es una tabla vacía con cabecera y un `summary.json` que lo declara.
- Las filas `not_checked`, `no_data`, `no_ligand`, `no_effector` e
  `insufficient` no crean evidencia.
- Las filas idénticas se deduplican por canal/fuente/clave/dirección. La
  deduplicación se puede desactivar, pero se advierte que infla la masa.

## 5. Modelo

Cada evidencia `e` aporta:

```text
v_e = w_canal × d_e × r_e
```

| Símbolo | Significado |
|---|---|
| `w_canal` | peso explícito del canal; unidades de masa calibrables |
| `d_e` | `+1` apoya, `-1` contradice, `0` neutral |
| `r_e` | fiabilidad 0–1: `score` de la fila o calidad declarada por estado/claim |

Agregación:

```text
support_mass  = Σ max(v_e, 0)
conflict_mass = Σ |min(v_e, 0)|
net_support   = support_mass − conflict_mass
n_channels    = |{canal(e) : v_e ≠ 0}|
```

`support_mass` y `conflict_mass` no se cancelan: se publican por separado.
Esto permite ver un ciclo con `net_support≈0` que en realidad tiene mucha
evidencia en ambas direcciones.

### 5.1 Pesos por canal

| Canal | Peso | Aporte |
|---|---:|---|
| `cycle_sign` | 0.20 | coherencia del signo topológico declarado |
| `tf_operon` | 0.20 | arista TF→operón del regulón local |
| `reaction` | 0.15 | enzima/EC ↔ metabolito del ciclo |
| `ligand` | 0.15 | efector/ligando del TF |
| `transport` | 0.10 | transporte del metabolito |
| `condition` | 0.10 | condición/ambiente del TF |
| `sign` | 0.10 | signo normalizado (`cycle_sign`) |

`Σ pesos = 1.0` en el perfil por defecto. No se exige que sumen 1 al
calibrar: son unidades de masa. El perfil usado, su suma y su origen
(`default`/`override`) se publican en `summary.json`. La opción
`weight_overrides` acepta un objeto JSON; `build(weights=...)` acepta un
diccionario.

### 5.2 Fiabilidad `r_e`

Si la fila trae `score`/`prior`/`reliability`/`confidence_score` numérico en
0–1, se usa ese valor. Si no, se deriva de:

| Estado/claim | `r` |
|---|---:|
| `validated` | 1.00 |
| `documented`, `curated`, `curated_reference` | 0.95 |
| `consensus`, `documented_reference` | 0.90 |
| `normalized`, `normalized_prior`, `supported` | 0.85 |
| `candidate`, `topological_candidate` | 0.70 |
| `soft`, `soft_match` | 0.65 |
| `partial` | 0.60 |
| `incomplete`, `mixed`, `conflict` | 0.55 |
| `rejected` | 0.30 |
| `not_checked`, `no_data`, `no_ligand`, `no_effector` | 0 (no entra) |

Una fila marcada como conflicto se limita a `r≤0.60` y aporta `d=-1`.

### 5.3 Dirección por canal

| Canal | `d=+1` | `d=-1` |
|---|---|---|
| `cycle_sign` | `sign_product` conocido y fila sin conflicto/rechazo | fila de ciclo con conflicto/rechazo |
| `tf_operon` | arista TF→operón enlazada | arista rechazada/contradicha |
| `reaction` | `product` en ciclo metabólico; `consume` en sensado | el rol opuesto al tipo de ciclo |
| `ligand` | efector/ligando enlazado | fila con conflicto/rechazo |
| `transport` | transporte del metabolito con score > 0 | fila con conflicto/rechazo |
| `condition` | condición/ambiente enlazada | fila con conflicto/rechazo |
| `sign` | signo normalizado coincide o completa el `sign_product` | discrepa o declara conflicto |

El signo de una arista TF→operón **no** se usa como apoyo/contradicción: una
represión documentada sigue apoyando esa arista. La coherencia direccional se
evalúa en el canal `sign`.

## 6. Bootstrap determinista

`lower_ci`/`upper_ci` son un intervalo percentil con:

- `iterations=2000` por defecto;
- `seed=20261130` por defecto;
- `ci_level=0.95` por defecto;
- unidad `evidence` (remuestrea aportes `v_e`) o `channel` (remuestrea la masa
  neta de cada canal).

El generador es `random.Random(seed)` y las unidades se ordenan antes de
remuestrear, de modo que el mismo insumo, semilla y unidad producen el mismo
IC. No es una probabilidad ni un intervalo experimental: mide estabilidad del
signo de la suma.

Si no hay unidades, el IC es `[0, 0]`. Si hay una sola unidad, el IC es
degenerado; el estado se decide con la regla publicada, no con una
significancia inventada.

## 7. Estados

Se evalúan en este orden:

```text
sin evidencia con signo y con topología   → topological_only
sin evidencia con signo y sin topología   → insufficient
net_support > 0 y lower_ci > 0            → supported
net_support < 0 y upper_ci < 0            → contradicted
en cualquier otro caso                    → undetermined
```

| Estado | Significado |
|---|---|
| `supported` | la masa neta es positiva y el IC no cruza 0 |
| `contradicted` | la masa neta es negativa y el IC no cruza 0 |
| `undetermined` | el IC cruza 0 o la masa neta es 0 |
| `insufficient` | no hay topología ni evidencia utilizable |
| `topological_only` | solo existe la topología del ciclo |

`claim_level` es siempre `convergent_support`, incluso en `contradicted` o
`insufficient`: describe el método, no el resultado. No existe `closed`,
`confirmed` ni `validated` como estado de esta tabla.

## 8. Salida

`evidence_vectors.tsv`, 15 columnas exactas:

```text
genome, loop_id, tf, cycle_type, status, net_support, support_mass,
conflict_mass, n_channels, lower_ci, upper_ci, top_positive, top_negative,
evidence, claim_level
```

| Columna | Semántica |
|---|---|
| `genome` | genoma consultado |
| `loop_id` | `cycle_id` de `cycles.tsv` |
| `tf` | factor de transcripción del ciclo |
| `cycle_type` | tipo declarado (`feedback_metabolic`, `redox_sensing`, …) |
| `status` | uno de los cinco estados |
| `net_support` | `support_mass − conflict_mass` |
| `support_mass` | suma de aportes positivos |
| `conflict_mass` | suma del valor absoluto de aportes negativos |
| `n_channels` | canales con evidencia con signo |
| `lower_ci`/`upper_ci` | IC percentil determinista |
| `top_positive` | canal(es) con mayor masa positiva, `canal=valor` |
| `top_negative` | canal(es) con mayor masa negativa, `canal=valor` |
| `evidence` | `topology|...` y cada aporte `canal|d=...|r=...|w=...|v=...|source=...|detalle` |
| `claim_level` | siempre `convergent_support` |

`summary.json` incluye: módulo, versión, genoma, estado de ejecución
(`ok`/`no_inputs`/`no_cycles`/`no_rows`), `claim_level`, `closure_policy=never_closed`,
reglas, reglas de estado, canales, pesos y suma, origen de pesos, configuración
del bootstrap, entradas disponibles con `n_rows/n_used/n_skipped`, conteos por
estado/tipo/canal, `benchmark: partial/no_gold`, limitaciones y advertencias.

## 9. API y ejecución

```python
from pathlib import Path
from modules.evidence_vector_consensus import module as evc

result = evc.build(
    Path("out"), "ecoli_k12", Path("data"),
    weights={"tf_operon": 0.25},
    bootstrap_iterations=2000,
    bootstrap_seed=20261130,
    bootstrap_unit="evidence",
    ci_level=0.95,
)
rows = result["rows"]
summary = result["summary"]
```

`build()` no escribe. `run_fn()` publica:

```text
out/evidence_vector_consensus/<genoma>/evidence_vectors.tsv
out/evidence_vector_consensus/<genoma>/summary.json
```

Autoprueba:

```bash
python -m modules --selftest evidence_vector_consensus
python -m modules --describe evidence_vector_consensus
```

## 10. Opciones

| Opción | Default | Qué hace |
|---|---|---|
| `bootstrap_iterations` | `2000` | remuestreos del IC |
| `bootstrap_seed` | `20261130` | semilla fija |
| `bootstrap_unit` | `evidence` | `evidence` o `channel` |
| `ci_level` | `0.95` | nivel del intervalo |
| `use_regulon` | `true` | lee `regulon.json` para `tf_operon` |
| `dedupe_evidence` | `true` | deduplica filas idénticas |
| `weight_overrides` | `""` | JSON de pesos calibrados |

## 11. Pruebas sintéticas

[`tests/test_evidence_vector_consensus.py`](../tests/test_evidence_vector_consensus.py)
no usa red, `data/` ni `out/` reales. Cubre:

| Caso | Fixture | Resultado esperado |
|---|---|---|
| TrpR-like | ciclo documentado + regulón + ligando + reacción + transporte + signo | `supported`, IC > 0 |
| FNR incomplete | topología incompleta + condición en conflicto | `undetermined`, IC cruza 0 |
| PerR conflict | tres efectores en conflicto, sin apoyo | `contradicted`, IC < 0 |
| HapR topological | solo nodos/aristas, sin evidencia | `topological_only` |
| sin evidencia | sin ciclos / sin topología | tabla vacía / `insufficient` |
| determinismo | dos builds y orden de filas distinto | filas idénticas |
| calibración | pesos override | suma y neto cambian explícitamente |
| contrato | `run_fn` | TSV con 15 columnas y JSON |

## 12. K-12 (snapshot 2026-11-30)

Con las tablas disponibles ese día:

```text
filas                      4
evidencias                43  (25 positivas, 18 negativas)
canales usados             7
supported                  1  (AraC)
contradicted               0
undetermined               3  (CRP, FNR, TrpR)
insufficient               0
topological_only           0
```

| TF | Estado | net | support | conflict | canales | IC 95 % |
|---|---|---:|---:|---:|---:|---|
| AraC | `supported` | +0.935 | 1.288 | 0.353 | 6 | [0.152, 1.633] |
| CRP | `undetermined` | +0.008 | 0.345 | 0.338 | 5 | [−0.498, 0.605] |
| FNR | `undetermined` | +0.290 | 0.350 | 0.060 | 2 | [−0.180, 0.570] |
| TrpR | `undetermined` | +0.153 | 0.970 | 0.818 | 5 | [−0.690, 1.053] |

Lectura:

- **AraC**: el apoyo domina y el IC queda por encima de 0; es `supported`, no
  `closed`.
- **CRP**: apoyo y conflicto de ligando casi se cancelan; el IC cruza 0.
- **FNR**: el ciclo está incompleto y la condición (`Oxygen`) aparece en
  conflicto; el apoyo de `tf_operon` no basta para un IC positivo.
- **TrpR**: hay mucha masa a favor y en contra (incluido conflicto de efector);
  el neto es pequeño y el IC cruza 0.

Las cifras dependen de las tablas y de los pesos; son una foto, no un
resultado permanente.

## 13. B. subtilis (snapshot 2026-11-30)

No hay `out/regulatory_cycles/subtilis/cycles.tsv`,
`out/effector_consensus/subtilis/`,
`out/metabolic_edges/subtilis/`, `out/transport_inference/subtilis/` ni
`out/sign_normalization/subtilis/` en el snapshot. Sí existen
`out/ligand_pathway_match/subtilis/ligand_pathway_match.tsv` (78 filas) y
`data/regulation/subtilis/regulon.json` (532 aristas).

El módulo los lee, pero **no inventa `loop_id`**: la salida queda vacía con
`status=no_cycles`. Es un resultado de cobertura, no una ausencia biológica.
Para obtener filas de B. subtilis hace falta generar primero sus ciclos
regulatorios.

## 14. Benchmark

**Estado:** `partial` · **Gold:** `no_gold` · **Métrica:** cobertura de canales,
masa de apoyo/conflicto y estados acotados.

No se reporta F1 porque no existe una verdad de referencia universal de ciclos
regulatorios. Las pruebas son sintéticas y no usan `CASES`, RegulonDB GT ni
datos reales. Los estados `supported`/`undetermined`/`contradicted` no son
positivos/negativos de benchmark: son estados de evidencia.

## 15. Herramientas, datos y créditos

Entradas del proyecto: `regulatory_cycles`, `effector_consensus`,
`ligand_pathway_match`, `metabolic_edges`, `transport_inference`,
`sign_normalization` y `regulation`. Procedencia posible de esas tablas:
RegulonDB, PRODORIC, RegPrecise, UniProt/GO/PDB, Rhea/KEGG y ChEBI.

| Recurso | Uso | Licencia / crédito |
|---|---|---|
| Python 3 stdlib (`csv`, `json`, `math`, `random`, `re`, `unicodedata`) | lectura, normalización y bootstrap | PSF |
| `regulatory_cycles` | andamio de `loop_id`, topología y `sign_product` | módulo del proyecto |
| `effector_consensus` | efectores, condiciones y conflictos | módulo del proyecto |
| `ligand_pathway_match` | calces TF–ligando–operón | módulo del proyecto |
| `metabolic_edges` | reacción/EC ↔ metabolito | módulo del proyecto; Rhea |
| `transport_inference` | transporte de metabolito | módulo del proyecto |
| `sign_normalization` | signos normalizados | módulo del proyecto |
| `regulation` / `regulon.json` | aristas TF→operón | módulo del proyecto; RegulonDB |
| **RegulonDB** | procedencia posible de GT de *E. coli* K-12 | ver [`DATA_NOTICE.md`](../DATA_NOTICE.md) |
| **PRODORIC / RegPrecise** | procedencia posible de efectores/condiciones | uso académico; ver créditos |
| **UniProt / GO / PDB** | procedencia posible de prior/estructura | UniProt CC BY 4.0; GO CC BY 4.0; PDB dominio público |
| **Rhea / KEGG / ChEBI** | procedencia posible de reacciones/metabolitos | Rhea CC BY 4.0; KEGG con suscripción; ChEBI CC BY 4.0 |

Créditos completos: [`CREDITOS.md`](../CREDITOS.md). Aviso de datos:
[`DATA_NOTICE.md`](../DATA_NOTICE.md). El módulo no descarga ni redistribuye
ninguna base.

## 16. Límites

- `convergent_support` no demuestra regulación, unión ni transporte in vivo.
- Los pesos son una decisión del proyecto, no una probabilidad calibrada.
- El bootstrap mide estabilidad del signo, no error experimental.
- Un ciclo incompleto puede conservar evidencia; el estado no lo convierte en
  cierre.
- La dirección de una reacción se interpreta respecto del tipo de ciclo; no es
  flujo metabólico medido.
- El enlace por metabolito/EC/nombre es textual y conservador; no demuestra
  identidad química.
- Sin `cycles.tsv` no hay `loop_id`: no se inventan lazos.
- Un TF ausente de una tabla no es evidencia de ausencia: puede ser falta de
  cobertura.
- No hay gold universal de ciclos regulatorios; el benchmark es
  `partial/no_gold` y no se reporta F1.

## 17. Documentación relacionada

- [Módulo `evidence_vector_consensus`](../modules/evidence_vector_consensus/README.md)
- [Ciclos regulatorios](../modules/regulatory_cycles/README.md)
- [Consenso de efectores](../modules/effector_consensus/README.md)
- [Calce ligando–ruta](../modules/ligand_pathway_match/README.md)
- [Aristas metabólicas](../modules/metabolic_edges/README.md)
- [Inferencia de transporte](../modules/transport_inference/README.md)
- [Normalización de signos](../modules/sign_normalization/README.md)
- [Créditos](../CREDITOS.md)
- [Aviso de datos](../DATA_NOTICE.md)


## Calibración descriptiva

`tools/regulation/calibrate_vector_weights.py --write` usa los ciclos enlazados
al benchmark de 49 y compara el soporte neto por canal entre documentados
cerrados y abiertos.

Corrida actual:

```text
14 ciclos enlazados: 7 cerrados / 7 abiertos
pesos: tf_operon 0.134; reaction 0.397; transport 0.469; resto 0
```

Es una calibración **descriptiva**, no un gold ni una probabilidad; puede
sobreajustar y debe validarse dejando fuera especie.
