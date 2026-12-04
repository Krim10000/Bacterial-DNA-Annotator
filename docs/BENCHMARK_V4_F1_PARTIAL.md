# v4 — resultado parcial F1

> F2/F3 todavía no terminaron. Esto **no es calibración**.

## F1 Foldseek

```text
PDBs con hit: 195/200
```

| estrato | TP | FP | TN | FN | precision | recall | F1 |
|---|---:|---:|---:|---:|---:|---:|---:|
| global | 95 | 100 | 0 | 5 | 0,487 | 0,950 | 0,644 |
| AFDB | 92 | 97 | 0 | 0 | 0,487 | 1,000 | 0,655 |
| PDB | 3 | 0 | 0 | 5 | 1,000 | 0,375 | 0,545 |
| AF2LOCAL | 0 | 3 | 0 | 0 | 0,000 | 0,000 | 0,000 |

## Lectura

- F1 marca **todos** los AFDB: 92/92 positivos y 97/97 negativos.
- En AFDB no hay TN: F1 no separa nada.
- En PDB, F1 solo detecta 3/8 positivos.
- Global: precision 0,487; recall 0,950.

## Consecuencia

F1 no sirve como filtro independiente en v4.

No se debe usar para calibrar ni para priorizar hasta revisar F2/F3 y el efecto de fuente.

## Pendiente

- F2 EnzyMM.
- F3 P2Rank.
- Métricas estratificadas finales.

---

_Última modificación: 2026-11-26._
