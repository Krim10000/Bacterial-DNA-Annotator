# ¿Longitud o composición de aminoácidos mejoran la detección de TF?

> **Última modificación:** 2026-11-27
> **Pregunta:** ¿se puede mejorar el benchmark con tamaño o composición?
> **Respuesta corta:** como **clasificador único, no**. Como **evidencia
> secundaria para rescatar falsos negativos**, sí en *B. subtilis*, pero
> todavía no en K-12.

## 1. Método

Solo secuencia:

- longitud y `log(length)`;
- 20 frecuencias de aminoácidos;
- básicos (`K/R/H`), ácidos (`D/E`), aromáticos (`F/W/Y`),
  hidrofóbicos (`A/V/I/L/M/F/W/Y`);
- GRAVY y pI.

Modelo: regresión logística con estandarización, `class_weight=balanced`,
validación cruzada estratificada de 5 folds en K-12. Transferencia: entrenar
en K-12 y evaluar en *B. subtilis* sin reentrenar.

## 2. K-12

| Features | precision | recall | F1 | AUC |
|---|---:|---:|---:|---:|
| Longitud | 0,521 | 0,772 | 0,622 | 0,665 |
| Fisicoquímicas | 0,517 | 0,667 | 0,582 | 0,693 |
| Composición 20 AA | 0,695 | 0,829 | 0,756 | 0,863 |
| Composición + físico | 0,750 | 0,842 | 0,793 | 0,882 |
| **Baseline HMM ∪ DIAMOND ∪ arquitectura** | **0,995** | **0,864** | **0,925** | — |

Regla de longitud (rango de los positivos, 70–1320 aa): precision 0,398,
recall 1,000, F1 0,569. No discrimina: casi todas las proteínas caen dentro.

Combinaciones con el baseline:

| Regla | precision | recall | F1 |
|---|---:|---:|---:|
| baseline ∪ composición ≥0,9 | 0,953 | 0,895 | 0,923 |
| baseline ∪ composición ≥0,8 | 0,892 | 0,908 | 0,900 |
| baseline ∩ composición ≥0,5 | 0,994 | 0,759 | 0,861 |

Ninguna supera el F1 0,925 del baseline. En K-12 la composición no aporta.

## 3. Transferencia a *B. subtilis*

Modelo entrenado en K-12, evaluado en B. subtilis:

| Regla | precision | recall | F1 |
|---|---:|---:|---:|
| Baseline | 1,000 | 0,767 | 0,868 |
| Composición sola | 0,726 | 0,883 | 0,797 |
| baseline ∪ composición ≥0,8 | 0,864 | 0,950 | **0,905** |
| baseline ∪ composición ≥0,7 | 0,803 | 0,950 | 0,870 |

Aquí sí hay mejora: rescata falsos negativos del baseline, a costa de 13
falsos positivos. Es una señal de que la composición puede servir como
**segunda opinión** en especies donde el panel HMM está sesgado.

## 4. Decisión

- **No** se usa composición para excluir candidatos.
- **Sí** se reportan descriptores en `tf_candidates.tsv`:
  `length`, `basic_frac`, `acidic_frac`, `aromatic_frac`, `hydrophobic_frac`.
- El clasificador de composición **no** se integra como filtro hasta tener
  validación por familia y más especies.
- La longitud no se usa como regla: su precisión es 0,40.

## 5. Límites

- CV aleatoria; puede haber fuga de familia. Falta *leave-one-family-out*.
- B. subtilis tiene solo 60 positivos; el intervalo de confianza es amplio.
- El gold de B. subtilis es PRODORIC, incompleto.
- La composición puede aprender sesgos de familia, no “TF-ness”.
- El baseline sigue siendo la referencia; composición es complemento.

## 7. Casos concretos

### K-12: falsos negativos del baseline con alta composición

31 falsos negativos; **10** tienen probabilidad ≥0,8 y **7** ≥0,9:

| Gen | Prob. | Longitud | Qué es |
|---|---:|---:|---|
| `yefM` | 0,994 | 83 | antitoxina/ADN |
| `fliZ` | 0,973 | 183 | regulador flagelar |
| `caiF` | 0,968 | 131 | activador CaiF |
| `relB` | 0,957 | 79 | antitoxina RelB |
| `uvrY` | 0,923 | 218 | regulador de respuesta |
| `rpoN` | 0,922 | 477 | sigma54 |
| `tdcR` | 0,908 | 72 | regulador TdcR |
| `hns` | 0,889 | 137 | H-NS arquitectónico |
| `hyfR` | 0,864 | 670 | activador HyfR |
| `yeiL` | 0,828 | 219 | regulador YeIL |

Con umbral 0,9: precision 0,953, recall 0,895, F1 **0,923**; no supera
0,925, pero recupera 7 TF que el baseline pierde.

### B. subtilis: sigma factors rescatados

14 falsos negativos; **11** tienen probabilidad ≥0,8:

```text
sigX, sigH, sigB, sigI, sigD, spo0A, sigL, sigM, pyrR, ahrC, licT
```

Aquí la composición captura un patrón real: **factores sigma** que el panel
HMM no detectó. Pero también aparecen 9 falsos positivos nuevos:

```text
spoIISB, fliE, rpsNB, grpE, ezrA, narJ, folK, yshB, hag
```

Son proteínas pequeñas, ribosomales, de esporulación o flagelares. La
composición las confunde con TF.

### El falso positivo que no se filtra

`cbpM` tiene probabilidad **0,889**: la composición no lo separa. Necesita
estructura/arquitectura de dominio (MerR_2) o contexto funcional, no otra
estadística de secuencia.

## 8. ¿Se pueden identificar los falsos positivos?

Sí por homología/dominio: `rpsNB` ribosomal, `fliE`/`hag` flagelares, `grpE`/
`narJ`/`cbpM` chaperonas, `spoIISB` esporulación, `ezrA` septación, `folK`
enzima. Pero un veto por “sporulation/antitoxin” también elimina TF reales
(`spo0A`, `spoIIID`, antitoxinas). Detalle:
[`TF_NEGATIVE_EVIDENCE.md`](TF_NEGATIVE_EVIDENCE.md).

## 9. Pipeline por familia

Separar sigma, regulador de respuesta, antitoxina y arquitectónico mejora:
K-12 F1 **0,925 → 0,935**; *B. subtilis* **0,868 → 0,938**, sin FP nuevos.
Detalle: [`TF_FAMILY_PIPELINE.md`](TF_FAMILY_PIPELINE.md).

## 10. Reproducir

```bash
python scripts/regulatory/09_benchmark_tf_composition.py
```
