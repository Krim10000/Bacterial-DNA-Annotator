# Resultados benchmark v3 (30+30)

> **No es calibración global.** 30 enzimas vs 30 no enzimas curadas.
> 13 positivos PDB + 17 AF2; 30 negativos AF2. F4/F5 no evaluados.

## Métricas

| predictor | precision | recall | F1 |
|---|---:|---:|---:|
| F1 Foldseek | 0,434 | 0,767 | 0,554 |
| F2 EnzyMM | **0,857** | 0,400 | 0,545 |
| F3 P2Rank (cualquier pocket) | 0,517 | **1,000** | 0,682 |
| ≥2 de 3 | 0,481 | 0,867 | 0,619 |

Matriz F3:

```text
TP=30  FP=28
FN=0   TN=2
```

## Lectura

F3 marca **30/30 enzimas** y **28/30 no enzimas**.

No es un detector de enzimas. Es un detector de cavidades.

Los negativos incluyen:

- 8 TF/regulador;
- 18 transportador/canal/receptor;
- 2 sigma;
- 1 ribosomal;
- 1 estructural.

Casi todos tienen cavidades. Por eso F3 no separa.

## F2

- 12 TP, 2 FP.
- Precisión 0,857.
- Recall 0,400.
- No detecta 18/30 enzimas.
- `no_template` no es negativo.

## F1

- 23 TP, 30 FP.
- Detecta homología en todos los negativos.
- No sirve sola.

## Decisión

- No usar F3 como filtro enzimático global.
- No buscar un umbral global: los scores se solapan.
- F2 solo como evidencia positiva.
- F1 no como filtro único.
- La clasificación debe ser por rama y con evidencia combinada.

## Límites

- 30+30; 13 positivos PDB y 0 negativos PDB.
- Mezcla PDB/AF2.
- Sin F4/F5.
- No calibrar todavía como modelo final.

## Conclusión

> **A 30+30, F3 es sensible a cavidades y pésimo para distinguir enzima de no enzima. F2 es preciso pero incompleto. La arquitectura correcta sigue siendo router de clase + evidencia por rama, no umbral global de F3.**

---

_Última modificación: 2026-11-26._
