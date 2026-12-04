# Benchmark TF → gen sigma

> **Última modificación:** 2026-11-27
> **Gold interno:** RegulonDB `NetworkRegulatorGene` (signo curado).
> **No es un gold independiente:** las tablas comparten base de datos.

## Resultados

| Comparación | pred | gold | TP | precision | recall | F1 |
|---|---:|---:|---:|---:|---:|---:|
| TF-RISet | 22 | 48 | 22 | 1.000 | 0.458 | 0.629 |
| PRODORIC | 10 | 48 | 5 | 0.500 | 0.104 | 0.172 |
| evidence_edges RegulonDB | 22 | 48 | 22 | 1.000 | 0.458 | 0.629 |

- Acuerdo de signo en la intersección: **20/22** (90.9%).
- Aristas curadas que TF-RISet no cubre: **26**.
- Conflictos de signo: **2**.

## Lectura

TF-RISet aporta sitio y distancia; NetworkRegulatorGene aporta signo
curado, incluidas sRNAs y ppGpp. La unión de ambas es la tabla
`tf_sigma_edges.tsv`. El benchmark mide **consistencia**, no precisión
biológica: las dos tablas vienen de RegulonDB.

## Límites

- K-12 es la única especie con gold de signo; las demás son transferencia
  o PRODORIC.
- `TF-RISet` no incluye sRNAs/ppGpp; por eso el recall contra Network es
  menor.
- Un desacuerdo de signo no se resuelve aquí: se marca `conflict`.
