# Resultados finales benchmark v4 (100+100)

> **No es calibración global.** 100 enzimas vs 100 no enzimas curadas.
> 92+97 AFDB, 8 PDB, 3 AF2LOCAL. F4/F5 no evaluados.

## Métricas

| predictor | precision | recall | F1 |
|---|---:|---:|---:|
| F1 Foldseek | 0,487 | 0,950 | 0,644 |
| F2 EnzyMM | **0,894** | 0,420 | 0,571 |
| F3 P2Rank | 0,511 | **0,950** | 0,664 |
| ≥2 de 3 | 0,503 | 0,920 | 0,650 |

F3:

```text
TP=95  FP=91
TN=9   FN=5
```

## Por fuente

| filtro | fuente | TP | FP | TN | FN | precision | recall |
|---|---|---:|---:|---:|---:|---:|---:|
| F1 | AFDB | 92 | 97 | 0 | 0 | 0,487 | 1,000 |
| F1 | PDB | 3 | 0 | 0 | 5 | 1,000 | 0,375 |
| F2 | AFDB | 39 | 5 | 92 | 53 | 0,886 | 0,424 |
| F2 | PDB | 3 | 0 | 0 | 5 | 1,000 | 0,375 |
| F3 | AFDB | 87 | 88 | 9 | 5 | 0,497 | 0,946 |
| F3 | PDB | 8 | 0 | 0 | 0 | 1,000 | 1,000 |

## Umbral F3

| umbral | precision | recall | F1 |
|---:|---:|---:|---:|
| 0 | 0,500 | 1,000 | 0,667 |
| 2 | 0,520 | 0,900 | 0,659 |
| 5 | 0,555 | 0,810 | 0,659 |
| 10 | 0,592 | 0,610 | 0,601 |
| 20 | 0,600 | 0,240 | 0,343 |

No hay un umbral global que arregle F3.

## Lectura

- F1 marca todos los AFDB; no separa.
- F2 es preciso pero incompleto.
- F3 marca casi todas las enzimas y casi todos los AFDB negativos.
- F3 en PDB 8/8 es perfecto, pero n=8 y no hay negativos PDB.
- El resultado está confundido por fuente: AFDB vs PDB.

## Decisión

```text
F1: no usar como filtro.
F2: solo evidencia positiva.
F3: no usar como enzima global; solo cavidad.
≥2: no usar como clasificador final.
```

No se calibra un umbral global.

## Próximo

- Rama por clase.
- Tipo de cavidad.
- Benchmark experimental-only.
- F4/F5.
- Calibración por rama.

## Regla

> **v4 no valida F3 como filtro enzimático. Valida que P2Rank detecta cavidades y que el tipo de cavidad es el siguiente problema.**

## Venn

Ver `BENCHMARK_V4_VENN.md`.

- F1–F3 Jaccard 0,91;
- F1 y F3 son casi el mismo conjunto;
- F2 no aporta TP único.

---

_Última modificación: 2026-11-27._
