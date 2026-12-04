> **RETRACTADO:** el benchmark 30+30 no es válido. Ver `CALIBRATION_RETRACTION.md`.

# Calibración 30 + 30

## Diseño

- 30 enzimas PDB con EC.
- 30 sigma factors (no enzimas).
- Una cadena.
- F1 Foldseek, F2 EnzyMM/M-CSA, F3 P2Rank.
- F4/F5 no evaluados.

## Resultados

| predictor | precision | recall | F1 |
|---|---:|---:|---:|
| F1 Foldseek | 0,571 | 0,667 | 0,615 |
| F2 EnzyMM/M-CSA | 0,714 | 0,167 | 0,270 |
| F3 P2Rank | **0,879** | **0,967** | **0,921** |
| ≥2 de 3 | 0,840 | 0,700 | 0,764 |

Combinaciones:

| regla | precision | recall |
|---|---:|---:|
| F2+F3 | 0,833 | 0,167 |
| F1+F3 | 0,864 | 0,633 |
| F1+F2+F3 | 0,750 | 0,100 |

## Interpretación

- **F3/P2Rank** separa bien enzimas de sigma factors.
- **F2/M-CSA** es preciso pero pierde 83% de las enzimas.
- **F1/Foldseek** es intermedio.
- **≥2 filtros** es un compromiso razonable.
- F4/F5 no se evaluaron.

## Por qué no generalizar

Este benchmark usa **sigma factors** como negativos.

No representa:

- transportadores;
- proteínas de membrana;
- reguladores no sigma;
- ribosomales;
- estructurales;
- ORFs dudosos.

La calibración débil contra anotación mostró F3 precision 0,494, muy distinta.

Eso significa:

> **El rendimiento de P2Rank depende del tipo de negativo.**

## Estado

- calibración piloto: **hecha**;
- calibración estratificada: pendiente;
- F4/F5: sin datos;
- `confidence`: aún no debe declararse calibrada globalmente.

## Próximo benchmark

- 100 enzimas;
- 100 no enzimas **estratificadas**;
- 25 transportadores;
- 25 reguladores;
- 25 ribosomales;
- 25 estructurales/membrana;
- F4/F5 cuando haya datos.

## Regla

> **F3 es fuerte contra sigma factors, no necesariamente contra todo no-enzima.**

## Subcasos

Ver `CALIBRATION_FAILURE_ANALYSIS.md`.

- FP consistente: C0H3Q2 (sigma, score 7,69).
- FN de F3: 10DT (constructo Fgr sin dominio catalítico).
- F2 detecta solo 5/30 enzimas.
- F1 marca 15/30 sigma.
- Umbral P2Rank ≥2: precision 0,935; recall 0,967.

---

_Última modificación: 2026-11-26._
