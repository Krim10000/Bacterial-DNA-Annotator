# v4 — F1/F2 por fuente y bin

> F3 pendiente. No es calibración.

| estrato | F1 precision | F1 recall | F2 precision | F2 recall |
|---|---:|---:|---:|---:|
| global | 0,487 | 0,950 | 0,894 | 0,420 |
| AFDB | 0,487 | 1,000 | 0,886 | 0,424 |
| PDB | 1,000 | 0,375 | 1,000 | 0,375 |
| AF2LOCAL | 0,000 | 0,000 | — | — |

Bins:

| bin | F1 P/R | F2 P/R |
|---|---|---|
| 150–199 | 0,500 / 1,000 | 1,000 / 0,333 |
| 200–299 | 0,492 / 0,969 | 1,000 / 0,469 |
| 300–399 | 0,471 / 0,889 | 1,000 / 0,444 |
| 400–499 | 0,500 / 1,000 | 0,800 / 0,333 |
| 500–699 | 0,500 / 1,000 | 0,667 / 0,222 |
| 700–899 | 0,400 / 0,667 | 0,667 / 0,333 |
| 900+ | 0,500 / 1,000 | 0,750 / 0,750 |

## Lectura

- F1 no tiene TN en ningún bin: marca casi todo.
- F2 mantiene precisión alta en bins pequeños, pero recall bajo.
- El mejor bin F2 es 900+ (0,750/0,750).
- Los bins 500–699 y 700–899 son los peores para F2.

## Conclusión

F1 no es un filtro útil en v4.  
F2 es útil como evidencia positiva, no como exclusión.

---

_Última modificación: 2026-11-26._
