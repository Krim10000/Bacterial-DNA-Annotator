# Contexto de operón/complejo para brechas

> **Última modificación:** 2026-11-28
> **Qué es:** une cada brecha con el gen candidato, su operón y su
> complejo candidato. No cierra la brecha.

## Resumen

- Filas: **8655**
- Con gen candidato: **317**
- Con operón: **317**
- Con complejo: **0**

| Estado | Filas |
|---|---:|
| no_candidate_gene | 8338 |
| operon | 317 |

## Estados

- `complex`: el gen candidato está en un complejo candidato.
- `operon`: está en un operón, sin complejo.
- `gene_only`: hay gen candidato, pero no operón.
- `no_candidate_gene`: no se pudo mapear ninguna accesión a un gen.

## Límite

El operón y el complejo son **contexto**, no prueba de que la reacción
ocurra. Un gen en el mismo operón no es la enzima de la brecha; un
complejo candidato no demuestra interacción.

## Salida

```text
reports/gap_operon_complex_context.tsv
```

Script: `scripts/metabolism/52_gap_operon_complex_context.py`.
