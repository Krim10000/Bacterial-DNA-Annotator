# Calibración débil contra anotación

## Qué se hizo

- 1.000 candidatos con F1–F5 ya calculados.
- Etiquetas derivadas de la descripción:
  - positivos: enzima/oxidoreductasa/transferasa/etc.;
  - negativos: transportador/regulador/ribosomal/membrana.
- 386 casos:
  - 180 positivos;
  - 206 negativos.

No son etiquetas experimentales.

## Métricas

| predictor | TP | FP | TN | FN | precision | recall | F1 |
|---|---:|---:|---:|---:|---:|---:|---:|
| F1 Foldseek | 180 | 206 | 0 | 0 | 0,466 | 1,000 | 0,636 |
| F2 EnzyMM/M-CSA | 73 | 15 | 191 | 107 | **0,830** | 0,406 | 0,545 |
| F3 P2Rank | 177 | 181 | 25 | 3 | 0,494 | 0,983 | 0,658 |
| F4 AlphaFill | 175 | 144 | 62 | 5 | 0,549 | 0,972 | 0,701 |
| F5 sitio activo | 0 | 0 | 206 | 180 | 0,000 | 0,000 | 0,000 |
| ≥2 filtros | 180 | 198 | 8 | 0 | 0,476 | 1,000 | 0,645 |

## Combinaciones

| regla | precision | recall |
|---|---:|---:|
| F2 | 0,830 | 0,406 |
| F3 | 0,494 | 0,983 |
| F4 | 0,549 | 0,972 |
| F2+F3 | 0,830 | 0,406 |
| F2+F4 | 0,849 | 0,406 |
| F2+F3+F4 | 0,849 | 0,406 |

## Interpretación

- **F2/M-CSA** es específico: si hay hit, probablemente enzima.
- Su recall es bajo: **no detecta 59% de los positivos**.
- **F3/P2Rank** detecta casi todos, pero también casi todos los negativos.
- **F4/AlphaFill** tiene el mismo problema.
- **F1/Foldseek** tiene hits en casi todo; no discrimina.
- **F5** no tiene datos suficientes.
- La regla `F2+F3+F4` no mejora sobre F2.

## Consecuencia

No se puede usar:

```text
F3 solo → enzima
F4 solo → enzima
F1 solo → enzima
≥2 filtros → enzima
```

Sí se puede decir:

```text
F2 hit → mayor especificidad
```

## Límite

Las etiquetas vienen de anotación, no de experimentos.

- “Uncharacterized oxidoreductase” no es una enzima validada.
- “Transporter” puede tener bolsillo.
- Los negativos no son negativos bioquímicos.

## Estado

- calibración experimental: pendiente;
- calibración débil: hecha;
- `confidence`: aún heurística.

## Regla

> **F2 es la señal más específica; F1/F3/F4 no deben usarse solas como evidencia de enzima.**

---

_Última modificación: 2026-11-26._
