# v4 — parcial F1 + F2

> F3 todavía en curso. No es calibración.

## F1

```text
TP=95 FP=100 TN=0 FN=5
precision 0,487 recall 0,950 F1 0,644
```

## F2

```text
TP=42 FP=5 TN=95 FN=58
precision 0,894 recall 0,420 F1 0,571
```

## Por fuente

| filtro | fuente | TP | FP | TN | FN | precision | recall |
|---|---|---:|---:|---:|---:|---:|---:|
| F1 | AFDB | 92 | 97 | 0 | 0 | 0,487 | 1,000 |
| F1 | PDB | 3 | 0 | 0 | 5 | 1,000 | 0,375 |
| F2 | AFDB | 39 | 5 | 92 | 53 | 0,886 | 0,424 |
| F2 | PDB | 3 | 0 | 0 | 5 | 1,000 | 0,375 |

## Lectura

- F1 marca todos los AFDB; no separa.
- F2 tiene precisión alta y recall bajo.
- F2 tampoco detecta 5/8 positivos PDB.
- AF2LOCAL solo tiene negativos; no aporta positivos.

## Pendiente

F3 P2Rank; después métricas finales por fuente/bin.

---

_Última modificación: 2026-11-26._
