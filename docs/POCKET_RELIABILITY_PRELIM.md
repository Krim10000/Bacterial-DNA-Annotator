# Confiabilidad preliminar: MIB2, LMetalSite y BioMetAll

> **Limitación central:** MIB2 solo tiene 8 estructuras completadas y todas son positivas. Los 9 controles están bloqueados, así que **la tasa de falsos positivos real de MIB2 no se puede medir todavía**.

## MIB2 en 8 positivos

| accesión | res. MIB2 | high | iones AlphaFill | LMetalSite | cubiertos | BioMetAll | cubiertos | pockets MIB2/LM/Bio |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| O32133 | 242 | 84 | 55 | 7 | 7 | 46 | 30 | 9/2/6 |
| P0AAW3 | 144 | 48 | 39 | 5 | 5 | 17 | 14 | 3/1/2 |
| P38423 | 198 | 71 | 66 | 11 | 11 | 56 | 28 | 6/1/4 |
| Q60344 | 106 | 32 | 12 | 8 | 8 | 56 | 33 | 4/1/3 |
| O35045 | 187 | 73 | 41 | 8 | 8 | 103 | 57 | 7/2/6 |
| Q4L3L8 | 143 | 63 | 0 | 0 | 0 | 15 | 2 | 7/0/2 |
| O51044 | 150 | 41 | 37 | 4 | 4 | 19 | 14 | 16/0/5 |
| P94396 | 150 | 51 | 31 | 1 | 1 | 20 | 14 | 5/1/1 |

## Agregados

| Métrica | Valor |
|---|---:|
| Residuos MIB2 | 1320 |
| Residuos MIB2 de alta confianza | 463 |
| Residuos MIB2 con ion presente en AlphaFill | 281 (21.29 %) |
| Recall MIB2 vs LMetalSite | 100.0 % |
| Precisión MIB2 vs LMetalSite (proxy) | 3.33 % |
| Recall MIB2 vs BioMetAll | 57.83 % |
| Precisión MIB2 vs BioMetAll (proxy) | 14.55 % |
| **FN MIB2 vs LMetalSite** | 0/44 (0 %) |
| **FN MIB2 vs BioMetAll** | 140/332 (42.2 %) |
| Residuos MIB2 sin ion AlphaFill | 1039/1320 (78.7 %) |
| Pockets con MIB2 / LM / Bio | 57/58 · 8/58 · 29/58 |

## LMetalSite: negativos estrictos

- **3/9** estructuras con ≥1 residuo predicho; **2/9** con sitio en pocket.
- **4/64** pockets con sitio.
- **12/2630** residuos predichos (0.456 % de FP residuo-level).
- `P77539` (positivo posicional): **7/7** curados, precisión 87.5 %, enriquecimiento 44.75×.

## Lectura

1. **MIB2** tiene recall alto (cubre 100 % de LMetalSite y 58 % de BioMetAll) pero es muy permisivo: 1.320 residuos, 57/58 pockets y solo 21 % de sus residuos para iones que AlphaFill sí tiene. No sirve como discriminador; como máximo, como filtro de recall.
2. **LMetalSite** es mucho más selectivo: 0,46 % de FP residuo-level en los 9 negativos estrictos y 7/7 en el positivo posicional. El n es pequeño (1 positivo), pero es la señal más limpia que tenemos.
3. **BioMetAll** no se puede evaluar en los 9 negativos: su tabla solo cubre 72 accesiones del set de metales.

## Qué falta para FP/FN reales de MIB2

Enviar los **9 controles** (y Q9ZFU6) en las próximas ventanas de 8 trabajos/día. Solo entonces se podrá calcular especificidad, FP y FN sobre el set de 18. Mientras tanto, cualquier cifra de FP de MIB2 es un proxy de concordancia, no una tasa real.

---

_Última modificación: 2026-11-28._
