# Brechas y cierre autopoiético

> **Última modificación:** 2026-11-28
> **Concepto:** la bacteria es una red de reacciones que produce los
> componentes que sostienen la propia red: límite, catalizadores,
> información y energía. Una brecha en esas capas es una brecha de
> **cierre**, no solo una reacción faltante.

## Resumen

- Filas: **8655**
- Brechas abiertas: **4319**
- Riesgo alto: **1467**
- Riesgo medio: **670**
- En cola esencial: **643** core, **211** condicionales
- Rutas de cierre en riesgo alto: thermo_direction=1186, unknown=188, transport_or_import=49, cofactor_biosynthesis_or_scavenging=44

## Por capa

| Capa | Total | Abiertas |
|---|---:|---:|
| boundary | 62 | 62 |
| information | 1541 | 1112 |
| energy | 16 | 11 |
| cofactor | 701 | 282 |
| redox | 169 | 154 |
| central | 2466 | 516 |
| repair | 0 | 0 |
| other | 3700 | 2182 |

## Lectura

Las capas `boundary`, `information`, `energy` y `cofactor` son las que
pueden romper la autopoiesis: sin membrana no hay límite; sin
nucleótidos/aminoácidos no hay información ni catalizadores; sin ATP/NAD
no hay flujo; sin cofactores muchas enzimas no funcionan.

Una brecha abierta en estas capas es prioritaria para revisión, pero
**no es un cierre confirmado**. El cierre requiere enzima, transporte,
dirección termodinámica o experimento, según el caso.

El cuello dominante **no es la falta de homólogos**: de las brechas de
riesgo alto, la mayoría apunta a dirección termodinámica no resuelta.
Por eso el siguiente paso es revisar dirección/ΔG y reanotación, no solo
buscar una enzima parecida.

## Salida

```text
reports/autopoietic_gap_scores.tsv
reports/autopoietic_gap_summary.json
```

Script: `scripts/metabolism/50_autopoietic_gap_score.py`.

Hotspots recurrentes: [`AUTOPOIETIC_HOTSPOTS.md`](../docs/AUTOPOIETIC_HOTSPOTS.md).
