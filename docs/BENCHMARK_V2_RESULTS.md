# Resultados benchmark v2 (12+12)

> **No es calibración.** n=24, 12 PDB experimentales vs 12 modelos AF2, sin F4/F5.
> El set v1 30+30 está retractado.

## Ejecución

| filtro | cobertura |
|---|---:|
| F1 Foldseek | 24/24 |
| F2 EnzyMM | 24/24 |
| F3 P2Rank | 24/24 |
| F4/F5 | no evaluados |

## Métricas

| predictor | precision | recall | F1 |
|---|---:|---:|---:|
| F1 Foldseek | 0,333 | 0,500 | 0,400 |
| F2 EnzyMM | **1,000** | 0,417 | 0,588 |
| F3 P2Rank (cualquier pocket) | 0,545 | **1,000** | 0,706 |
| ≥2 de 3 | 0,444 | 0,667 | 0,533 |

Matriz F3:

```text
TP=12  FP=10
FN=0   TN=2
```

## F1: mucho falso positivo

- 6 TP, 12 FP.
- Detecta homología estructural en casi todos los negativos.
- precision 0,333.
- No sirve como filtro enzimático por sí solo.

## F2: precisa pero incompleta

- 5 TP, 0 FP.
- recall 0,417.
- No detecta 7/12 enzimas.
- `no_data` no es negativo.
- Su valor es precisión, no cobertura.

## F3: el hallazgo incómodo

F3 marca **12/12 enzimas** y **10/12 no enzimas**.

Puntajes:

```text
enzimas:   2.38, 6.37, 8.77, 10.54, 10.78, 11.39,
           16.60, 21.81, 25.31, 33.68, 36.25, 53.61
no enzimas: 2.38, 2.74, 2.76, 7.85, 9.48, 10.99,
           12.98, 15.62, 20.23, 25.55
```

Los rangos se solapan.

### Umbral

| umbral | precision | recall | F1 |
|---:|---:|---:|---:|
| 2 | 0,545 | 1,000 | 0,706 |
| 5 | **0,611** | 0,917 | **0,733** |
| 10 | 0,643 | 0,750 | 0,692 |
| 16 | 0,750 | 0,500 | 0,600 |
| 26 | 1,000 | 0,250 | 0,400 |

> El umbral 2 no arregla F3. Subirlo mejora precisión a costa de recall.

## Lectura

En este panel curado:

- TFs, sigma y transportadores **sí tienen pockets**;
- P2Rank detecta cavidades, no función;
- F3 como “enzima/no enzima” **no es válido**;
- F2 es la señal más específica;
- F1 es ruidosa.

Esto **confirma el router de clase**:

```text
sigma/regulador/transportador -> no usar F3 como enzima
```

## Casos

F3 acierta todas las enzimas, pero también:

- `Zur` 2,76;
- `A0A0H3CCX2` (sigma ECF) 2,38;
- `SrlR` 9,48;
- `CytR` 10,99;
- `GalR` 12,98;
- `LacI` 20,23;
- `P77504` 15,62;
- `A0A0H3KP92` 25,55.

F3 falla en:

- `A0A0M9ADP1` (ribosomal uL6): sin pocket;
- `A0A0H2ZGR9` (sigma-54): sin pocket.

## Límites

- n=12+12.
- 12 PDB experimentales vs 12 AF2.
- No F4/F5.
- No calibración.
- No se debe citar como métrica final.

## Conclusión

> **El benchmark v2 muestra que F3 no distingue enzimas de reguladores/transportadores en un panel curado. F2 mantiene precisión pero pierde cobertura; F1 es ruidosa. La decisión correcta es rama por clase, no un umbral global.**

---

_Última modificación: 2026-11-26._
