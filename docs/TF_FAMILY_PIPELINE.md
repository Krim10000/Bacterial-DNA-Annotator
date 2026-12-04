# Pipeline por familia: sigma, regulador de respuesta, antitoxina, arquitectónico

> **Última modificación:** 2026-11-27
> **Pregunta:** ¿mejora separar por familia en vez de un solo clasificador?
> **Respuesta:** sí. En K-12 F1 **0,925 → 0,935**; en *B. subtilis*
> **0,868 → 0,938**, sin falsos positivos nuevos.

## 1. Regla

```text
base = tf_candidates (HMM ∪ DIAMOND ∪ arquitectura)

rescue:
  sigma factor / sigma regulator (sin dominio negativo)
  response regulator
  → sí

  antitoxina
  → no automático: muchas no son TF de secuencia específica

veto:
  ribosomal / flagelar / esporulación / chaperona / septación /
  enzima / transporte
  y sin descripción TF
  → no
```

Las excepciones (`Spo0A`, `SpoIIID`, antitoxinas TF) se dejan como
`review_required`, no como veto.

## 2. K-12

| Regla | TP | FN | FP | TN | precision | recall | F1 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Baseline | 197 | 31 | 1 | 347 | 0,995 | 0,864 | 0,925 |
| **Por familia** | **200** | **28** | **0** | **348** | **1,000** | **0,877** | **0,935** |

Rescates:

```text
uvrY  response regulator
fliZ  regulator of sigma S
rpoN  sigma54
```

Veto: `cbpM` (chaperona).

Por familia:

| Familia | n | positivos | recall base | recall familia |
|---|---:|---:|---:|---:|
| sigma | 4 | 2 | 0,000 | **1,000** |
| response_regulator | 3 | 3 | 0,667 | **1,000** |
| antitoxin | 11 | 7 | 0,429 | 0,429 |
| architectural | 3 | 3 | 0,333 | 0,333 |
| other | 555 | 213 | 0,897 | 0,897 |

## 3. *B. subtilis*

| Regla | TP | FN | FP | TN | precision | recall | F1 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Baseline | 46 | 14 | 0 | 80 | 1,000 | 0,767 | 0,868 |
| **Por familia** | **53** | **7** | **0** | **80** | **1,000** | **0,883** | **0,938** |

Rescates:

```text
sigH, sigB, sigM, sigI, sigD, sigX, sigL
```

Por familia:

| Familia | n | positivos | recall base | recall familia |
|---|---:|---:|---:|---:|
| sigma | 9 | 9 | 0,222 | **1,000** |
| other | 130 | 51 | 0,863 | 0,863 |

## 4. Por qué no rescatar todas las antitoxinas

Al añadirlas se recuperan `yefM`, `relB`, `mazE`, `mqsA`, pero también entran
`YafN`, `YafW`, `YagB` y `CbeA`, que no están en el set curado. El F1 baja por
precisión. Se dejan como `review_required`.

## 5. Límites

- Usa el mejor hit Swiss-Prot; no es una prueba de función.
- K-12 y *B. subtilis* son las únicas especies con gold.
- La familia se asigna por descripción; puede confundir “regulator of sigma”
  con “sigma factor”.
- `Spo0A` y `SpoIIID` son TF con descripción de esporulación; no se vetan.
- No se probó en los 400 genomas sin gold.

## 5.1 Cruzar los dos gold sets

La extensión a otras especies no se calibra por filo sin datos. Se destilan
reglas de K-12 y *B. subtilis* y se validan en cruce bidireccional:
[`CROSS_GOLD_TRANSFER.md`](CROSS_GOLD_TRANSFER.md).

## 5.2 Tercera especie

*P. aeruginosa* PAO1 (mismo filo que K-12): F1 0,889 → **0,919** con familia,
sin FP nuevos. Es una prueba de transferencia dentro de Pseudomonadota:
[`TF_DETECTION_PAE.md`](TF_DETECTION_PAE.md).

## 6. Integración en el módulo

`tf_candidates` ya tiene la opción **`family_rescue`** (por defecto activa),
pero solo se aplica en filos calibrados:

```text
Pseudomonadota  → activo (K-12)
Bacillota       → activo (B. subtilis)
otro filo       → no calibrado; baseline + family_action=not_calibrated
```

Calibración versionada:
[`modules/tf_candidates/family_calibration.json`](../modules/tf_candidates/family_calibration.json).

Resultado del módulo integrado:

| Genoma | TP | FN | FP | F1 |
|---|---:|---:|---:|---:|
| K-12 | 199 | 29 | 0 | 0,932 |
| *B. subtilis* | 53 | 7 | 0 | 0,938 |

Diferencia con el prototipo (0,935 en K-12): `fliZ` queda como
`sigma_regulator` en revisión, no se rescata automáticamente. Es una decisión
conservadora.

Prueba de filo no calibrado: *Chloroherpeton* (Bacteroidota), 2.819 proteínas,
`family_calibrated=false`, `family_action=not_calibrated` para todas.

## 7. Reproducir

```bash
python scripts/regulatory/12_family_pipeline.py
```
