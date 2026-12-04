# v4 — análisis estratificado final

Archivo crudo:

```text
data/benchmark/structural_filters/v4/run/stratified.tsv
```

## Por fuente

| predictor | fuente | precision | recall |
|---|---|---:|---:|
| F1 | AFDB | 0,487 | 1,000 |
| F1 | PDB | 1,000 | 0,375 |
| F2 | AFDB | 0,886 | 0,424 |
| F2 | PDB | 1,000 | 0,375 |
| F3 | AFDB | 0,497 | 0,946 |
| F3 | PDB | 1,000 | 1,000 |

## Bins

| bin | F1 P/R | F2 P/R | F3 P/R |
|---|---|---|---|
| 150–199 | 0,500 / 1,000 | 1,000 / 0,333 | 0,500 / 0,800 |
| 200–299 | 0,492 / 0,969 | 1,000 / 0,469 | 0,526 / 0,938 |
| 300–399 | 0,471 / 0,889 | 1,000 / 0,444 | 0,500 / 1,000 |
| 400–499 | 0,500 / 1,000 | 0,800 / 0,333 | 0,522 / 1,000 |
| 500–699 | 0,500 / 1,000 | 0,667 / 0,222 | 0,500 / 1,000 |
| 700–899 | 0,400 / 0,667 | 0,667 / 0,333 | 0,500 / 1,000 |
| 900+ | 0,500 / 1,000 | 0,750 / 0,750 | 0,500 / 1,000 |

## Conclusiones

1. **F1 no separa AFDB**: 92 TP y 97 FP; 0 TN.
2. **F2 es preciso pero incompleto**: precision 0,886 en AFDB, recall 0,424.
3. **F3 no separa AFDB**: 87 TP y 88 FP; 9 TN.
4. **PDB vs AFDB está confundido**: solo 8 PDB positivos y 0 PDB negativos.
5. **Ningún umbral F3 arregla el problema**.
6. **No hay calibración global válida**.

## Decisión

```text
F1 -> homología, no filtro
F2 -> evidencia positiva
F3 -> cavidad, no enzima
```

La siguiente capa debe ser **tipo de cavidad + rama de clase**, no otro umbral.

---

_Última modificación: 2026-11-27._
