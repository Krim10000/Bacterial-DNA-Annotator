> **RETRACTADO:** el benchmark 30+30 no es válido. Ver `CALIBRATION_RETRACTION.md`.

# Subcasos problemáticos de la calibración

## Resumen

- No hay ninguna enzima que falle en **todos** los filtros.
- Hay un no-enzima que pasa **F1+F2+F3**: `C0H3Q2`.
- El problema principal no es aleatorio:
  - P2Rank detecta cavidades en proteínas de unión a ADN;
  - M-CSA tiene baja cobertura;
  - hay etiquetas/constructos que no corresponden a la enzima.

## Falsos positivos consistentes

### C0H3Q2

- Sigma factor.
- F1 sí, F2 sí, F3 sí.
- P2Rank score máximo: **7,69**.
- Es el único FP de los tres filtros.
- Probable cavidad de unión a ADN, no sitio catalítico.

### ≥2 filtros

| PDB | F1 | F2 | F3 | score P2Rank | lectura |
|---|---|---:|---:|---:|---|
| C0H3Q2 | sí | sí | sí | 7,69 | sigma; cavidad |
| O32110 | sí | sí | no | — | sigma; F1/F2 |
| P54500 | sí | no | sí | 2,02 | sigma; bolsillo bajo |
| P75241 | sí | no | sí | 1,49 | sigma; bolsillo bajo |

## Falsos negativos de F3

| PDB | score P2Rank | lectura |
|---|---:|---|
| `10DT` | 0,00 | constructo Fgr SH3-SH2, sin dominio catalítico |

`10DT` está etiquetado como enzima por la entrada PDB, pero la cadena es un constructo regulador. Es un **problema de etiqueta/constructo**, no del clasificador.

## Falsos negativos de F2

F2 detecta solo 5/30 enzimas.

Ejemplos:

- lisozimas T4: `101M`–`109M`, `104L`;
- `10BE` AGO2;
- `10BW/10BY/10BZ` PTDSS;
- `10EO/10EP/10EQ` peptidasa.

Motivo:

- M-CSA no tiene plantilla para todas;
- el hit geométrico exige residuos catalíticos;
- `no_template` no significa “no enzima”.

## Falsos positivos de F1

F1 marca 15/30 sigma factors.

Motivo:

- homología estructural de pliegue;
- las sigma factors tienen dominios globulares;
- Foldseek no distingue función.

## Score P2Rank

![Scores](../data/benchmark/structural_filters/figures/p2rank_scores.png)

Umbrales:

| umbral | precision | recall | F1 |
|---:|---:|---:|---:|
| 0 | 0,879 | 0,967 | 0,921 |
| 2 | **0,935** | **0,967** | **0,951** |
| 3 | 0,966 | 0,933 | 0,949 |
| 5 | 0,964 | 0,900 | 0,931 |

Lectura:

- `≥2` maximiza F1;
- `≥3` maximiza precision;
- `≥2` deja 2 FP y 1 FN;
- `≥3` deja 1 FP y 2 FN.

## Etiquetas dudosas

- `10DT`: constructo Fgr SH3-SH2, no dominio quinasa.
- `101M`: mioglobina, no enzima clásica; sin embargo F3 le da score 40,32 por el bolsillo del hemo.

Esto muestra que **un bolsillo no es un sitio activo**.

## Patrones

1. **Sigma factors** → cavidades de unión a ADN → FP de P2Rank.
2. **Constructos sin dominio catalítico** → FN / etiqueta dudosa.
3. **M-CSA incompleto** → FN de F2.
4. **Homología estructural ubicua** → FP de F1.
5. **Umbral “cualquier bolsillo”** → FP de F3.

## Decisión provisional

No cambiar la GUI global todavía.

Para F3:

```text
pocket_score >= 2
```

es un mejor candidato que “cualquier bolsillo”, pero debe validarse en el benchmark estratificado.

## Regla

> **El fallo no es aleatorio: P2Rank detecta cavidades, no función; M-CSA tiene cobertura incompleta; algunas etiquetas no corresponden a la cadena enzimática.**

---

_Última modificación: 2026-11-26._
