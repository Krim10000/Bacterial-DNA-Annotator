> **RETRACTADO:** el benchmark 30+30 no es válido. Ver `CALIBRATION_RETRACTION.md`.

# Calibración 30+30 en Venn

## Diseño

- 30 enzimas con EC.
- 30 sigma factors como no enzimas.
- F1 Foldseek, F2 M-CSA, F3 P2Rank.
- F4/F5 no evaluados.

## Venn

![Venn](../data/benchmark/structural_filters/figures/venn_filters.png)

### Predichos positivos

| conjunto | PDBs |
|---|---:|
| solo F1 | 12 |
| solo F3 | 9 |
| F1∩F2 | 1 |
| F1∩F3 | 18 |
| F2∩F3 | 2 |
| F1∩F2∩F3 | 4 |
| solo F2 | 0 |

### Verdaderos positivos

| conjunto | TP |
|---|---:|
| solo F1 | 1 |
| solo F3 | 8 |
| F1∩F3 | 16 |
| F2∩F3 | 2 |
| F1∩F2∩F3 | 3 |
| solo F2 | 0 |

### Falsos positivos

| conjunto | FP |
|---|---:|
| solo F1 | 11 |
| solo F3 | 1 |
| F1∩F2 | 1 |
| F1∩F3 | 2 |
| F1∩F2∩F3 | 1 |
| solo F2 | 0 |

## Jaccard

![Jaccard](../data/benchmark/structural_filters/figures/jaccard_filters.png)

| par | Jaccard |
|---|---:|
| F1–F3 | **0,48** |
| F1–F2 | 0,14 |
| F2–F3 | 0,18 |

## Lectura

- **F3 es el motor de recall**: 29/30 TP; solo 4 FP.
- **F2 no aporta TP único**: sus 5 TP ya están en F1/F3.
- **F1 aporta 1 TP único** (10DT), pero también 11 FP únicos.
- **F1∩F3** cubre 19 TP con 3 FP; precision 0,864, recall 0,633.
- **F2** es preciso (0,714), pero pierde 25/30 enzimas.
- **F1/F3** tienen solapamiento moderado.
- **F2** se solapa poco con F1/F3.

## Confusión

| filtro | TP | FP | FN | TN |
|---|---:|---:|---:|---:|
| F1 | 20 | 15 | 10 | 15 |
| F2 | 5 | 2 | 25 | 28 |
| F3 | 29 | 4 | 1 | 26 |

## Consecuencia

- F3 sola es mejor que F1/F2 en este benchmark.
- F2 mejora precisión si ya hay F3, pero no recall.
- F1 no debe usarse sola.
- **F3 no se puede generalizar a todos los no-enzimas**: los negativos son sigma factors.

## Estado

- calibración piloto: completa;
- calibración estratificada: pendiente;
- confianza global: aún no calibrada;
- F4/F5: sin datos.

## Regla

> **F3 captura casi todas las enzimas de este set; F2 es específico pero incompleto; F1 es intermedio. El tipo de negativo cambia la conclusión.**

---

_Última modificación: 2026-11-26._
