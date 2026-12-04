# v4 — Venn y solapamientos

## Predichos positivos

![Venn v4](../data/benchmark/structural_filters/v4/figures/venn_v4.png)

| conjunto | PDBs |
|---|---:|
| solo F1 | 14 |
| solo F3 | 3 |
| solo F2 | 0 |
| F1∩F2 | 0 |
| F1∩F3 | 136 |
| F2∩F3 | 2 |
| F1∩F2∩F3 | 45 |

## Verdaderos positivos

| conjunto | TP |
|---|---:|
| solo F1 | 5 |
| solo F3 | 3 |
| solo F2 | 0 |
| F1∩F2 | 0 |
| F1∩F3 | 50 |
| F2∩F3 | 2 |
| F1∩F2∩F3 | 40 |

## Falsos positivos

| conjunto | FP |
|---|---:|
| solo F1 | 9 |
| solo F3 | 0 |
| solo F2 | 0 |
| F1∩F3 | 86 |
| F1∩F2∩F3 | 5 |

## Jaccard

![Jaccard v4](../data/benchmark/structural_filters/v4/figures/jaccard_v4.png)

| par | Jaccard |
|---|---:|
| F1–F3 | **0,91** |
| F1–F2 | 0,23 |
| F2–F3 | 0,25 |

## Lectura

- **F1 y F3 son casi el mismo conjunto**: Jaccard 0,91.
- F2 es pequeño y casi contenido en F1/F3.
- F2 no aporta TP único.
- F3 elimina 9 FP respecto a F1, pero también pierde 5 TP que F1 sí tiene; el balance global queda casi igual.
- La diferencia F1/F3 no justifica dos filtros independientes.

## Consecuencia

> **No hay dos señales independientes: F1 y F3 están midiendo casi lo mismo en v4. F2 aporta precisión, no cobertura.**

El siguiente paso no es combinar F1+F3 como si fueran evidencia independiente. Es tipar la cavidad y usar la clase de proteína.

## Archivos

- `data/benchmark/structural_filters/v4/figures/venn_v4.png`
- `data/benchmark/structural_filters/v4/figures/jaccard_v4.png`

---

_Última modificación: 2026-11-27._
