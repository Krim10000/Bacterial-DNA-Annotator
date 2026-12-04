# Embudo catalítico 141: arquitectura y benchmark

**Versión:** 2026-11-29. **Estado:** motor + adaptador de proteasas con PWM
M16; el resto son stubs explícitos.

## Por qué “141”

El número es **orden de implementación** dentro de `scripts/sigma`, no una
prioridad ni un score. `140` fue el escaneo exploratorio; `141` es el embudo
formal con adaptadores. El identificador semántico es `catalytic_funnel`.

## Capas de clasificación que ya existían

- `protein_class`: enzyme_like / transporter / regulator / ribosomal / unknown.
- `labels` / `go_*`: procesos y anotación GO.
- `M-CSA` / EnzyMM: residuos catalíticos y EC aproximada.
- `V4_MCSA_COVERAGE`: solo **34/100** positivos con EC exacta y plantilla.
- `CALIBRATION_RETRACTION`: el benchmark **30+30 no es válido**.
- `labels.tsv`: 40 enzimas RCSB EC vs 40 sigma.
- `labels_audited.tsv`: 20 enzimas curadas vs 30 no enzimas; 10 ambiguas.
- `weak_labels.tsv`: 386 etiquetas por palabra clave; **no oficiales**.

No hay etiquetas oficiales de **sustrato** en local. El benchmark mide el
**gate de motivo** y el **PWM retrospectivo**, no la especificidad de sustrato
held-out.

## Arquitectura

| Adaptador | Sustrato | Especificidad | Estado |
|---|---|---|---|
| `protease` | proteoma | HXXEH + PWM M16 (MEROPS) | **implementado** |
| `esterase_phosphatase` | metaboloma | Rhea/BRENDA | stub |
| `glycosidase` | glicoma | CAZy | stub |
| `oxidoreductase` | metaboloma | Rhea/BRENDA | stub |
| `transferase` | metaboloma | Rhea/BRENDA | stub |

Los stubs fallan con el dato que falta; no fingen una implementación.

## M16: de motivo a PWM

- MEROPS M16 usa **HXXEH**, no HExxH.
- Q68XF0 tiene H72-E75-H76 → **HXXEH**.
- Se descargaron sitios de corte de M16.001, M16.002, M16.003 y M16.005:
  **214 sitios** con P2–P2′; 177 completos P4–P4′.
- PWM guardado en `data/reference/merops_m16_pwm.tsv`.

## Benchmark

| Etapa | Dataset | n | TP | FP | FN | TN | Precision | Recall | F1 |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Gate de motivo | `labels80` | 80 | 14 | 5 | 26 | 35 | 0,737 | 0,350 | 0,475 |
| Gate de motivo | `labels_audited60` | 50 | 3 | 4 | 17 | 26 | 0,429 | 0,150 | 0,222 |
| Gate de motivo | `protease_ec34_subset` | 41 | 0 | 5 | 1 | 35 | 0,000 | 0,000 | 0,000 |
| PWM M16 | MEROPS M16 | 177 | — | — | — | — | — | — | **AUC 0,786** |

- El **gate de motivo no es un clasificador de enzima**: 14/40 y 26 FN.
- Solo **1 proteasa EC 3.4** con secuencia; no calibrable.
- El PWM tiene AUC 0,786, pero es **retrospectivo/in-sample**: el mismo MEROPS
  se usó para construirlo. No es un benchmark de sustrato held-out.

## Held-out MEROPS (GroupKFold por sustrato)

PWM entrenado en 4/5 de los sustratos y evaluado en el 20 % restante;
negativos = barajado del sitio (no son sustratos negativos biológicos).

| Fold | n test | AUC | Precision | Recall | F1 |
|---|---:|---:|---:|---:|---:|
| 1 | 29 | 0,729 | 0,259 | 0,483 | 0,337 |
| 2 | 42 | 0,696 | 0,244 | 0,238 | 0,241 |
| 3 | 37 | 0,738 | 0,571 | 0,216 | 0,314 |
| 4 | 32 | 0,722 | 0,471 | 0,250 | 0,327 |
| 5 | 37 | 0,653 | 0,226 | 0,378 | 0,283 |

Media AUC ≈ **0,707**; precisión 0,23–0,57; recall 0,22–0,48.

> Ese 0,707 usa **negativos barajados** (fáciles). Con negativos duros
> (mutados + proteoma), la capa L1 baja a PR-AUC 0,217; ver
> [`SPECIFICITY_LAYERS.md`](SPECIFICITY_LAYERS.md).

Leave-one-family-out:

| Familia | n test | AUC |
|---|---:|---:|
| M16.001 | 18 | 0,628 |
| M16.002 | 69 | 0,580 |
| M16.003 | 84 | 0,503 |
| M16.005 | 6 | 0,533 |

Lectura: el PWM generaliza **moderadamente** entre sustratos, pero **casi no
transfiere entre subfamilias** (M16.003 ≈ azar). No es un predictor validado.

## Funnel Q68XF0

- *P. marina*: 2.053 proteínas.
- HXXEH en Q68XF0; PWM M16.
- 2.052 proteínas puntuadas; **top 50** guardado.
- Sin PWM: 185 candidatos por HxxxH (prefiltro, no shortlist).
- Salida: `catalytic_funnel_Q68XF0_p4.tsv`.

## Límites

1. Sin filtro de dominio, localización ni exposición.
2. Sin etiquetas oficiales de sustrato held-out.
3. Sin docking; no se modeló el Zn.
4. Un PWM M16 no distingue M16A/B/C; la especificidad es de familia.
5. No se puede presentar el top 50 como “sustratos de Q68XF0”.

## Capas 143

Comparación L0–L6 en [`SPECIFICITY_LAYERS.md`](SPECIFICITY_LAYERS.md):

- L0 (barajado) PR-AUC 0,435: **inflado**.
- L1 (negativos duros) PR-AUC 0,217.
- L2 (PWM por subfamilia) PR-AUC 0,240; ROC 0,737.
- L6 (ensemble familia+gboost) **ROC 0,757, PR 0,264, F1 0,277**.

Mejor capa: L6, pero sigue siendo un PWM de 8 aa; no es predictor validado.

## Refinamiento 142

`142_substrate_refine.py` añade dominio, localización, exposición y cola de
docking:

- dominio: `hmmscan` contra panel local de 144 HMMs (**no Pfam-A**);
- localización: heurística N-terminal/TM (**no SignalP**);
- exposición: composición de la ventana (**no SASA**);
- cola: top 20, `docking_status=queued_not_run`.

Resultado: 31/50 pasan; 20 en cola; **ningún dominio del panel solapa**.
El docking no se ejecutó: falta conformero peptídico y Zn del sitio.

Detalle: [`SUBSTRATE_REFINE.md`](SUBSTRATE_REFINE.md).

## Próximos pasos

1. Añadir Pfam/InterPro y límites de dominio.
2. Localización (SignalP/DeepLoc/PSMHMM) y exposición (SASA/desorden).
3. Benchmark con sustratos MEROPS held-out (split por proteína/familia).
4. Docking del top 5–20 (CABS-dock/HPEPDOCK/FlexPepDock).

## Regla

> **Un motivo no es un sustrato. Un PWM retrospectivo no es una validación
> held-out.**

---

_Última modificación: 2026-11-28._
