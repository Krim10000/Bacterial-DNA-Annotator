# v4 — análisis por fuente

## AF2-only

```text
92 enzimas AFDB
97 no enzimas AFDB
```

| predictor | TP | FP | TN | FN | precision | recall | F1 |
|---|---:|---:|---:|---:|---:|---:|---:|
| F1 | 92 | 97 | 0 | 0 | 0,487 | 1,000 | 0,655 |
| F2 | 39 | 5 | 92 | 53 | 0,886 | 0,424 | 0,574 |
| F3 | 87 | 88 | 9 | 5 | 0,497 | 0,946 | 0,652 |
| ≥2 | 92 | 97 | 0 | 0 | 0,487 | 1,000 | 0,655 |

Lectura:

- F1 y F3 son casi el mismo detector.
- F3 elimina 9 FP pero pierde 5 TP.
- F2 es el único con precisión alta, pero recall 0,424.
- `≥2` no aporta nada sobre F1 en AF2.

## PDB-only

```text
8 enzimas PDB
0 no enzimas PDB
```

| predictor | TP | FP | TN | FN | precision | recall |
|---|---:|---:|---:|---:|---:|---:|
| F1 | 3 | 0 | 0 | 5 | 1,000 | 0,375 |
| F2 | 3 | 0 | 0 | 5 | 1,000 | 0,375 |
| F3 | 8 | 0 | 0 | 0 | 1,000 | 1,000 |

No evaluable: no hay negativos PDB.

## AF2LOCAL

```text
0 enzimas
3 no enzimas
```

No evaluable: no hay positivos.

## Conclusión

- El AF2-only es el único subconjunto con positivos y negativos comparables.
- F3 no separa AF2: 87 TP, 88 FP.
- F2 es preciso, pero incompleto.
- PDB-only no puede calibrar sin negativos experimentales.
- No se mezcla PDB y AFDB para calibrar.

## Próximo

1. Buscar negativos PDB curados.
2. Tipar cavidades en AF2.
3. No calibrar con PDB-only de 8/0.

## Artefactos AF2-only

```text
data/benchmark/structural_filters/v4/run/af2_only_labels.tsv
data/benchmark/structural_filters/v4/run/af2_only_filters.tsv
data/benchmark/structural_filters/v4/run/af2_only_metrics.tsv
data/benchmark/structural_filters/v4/run/af2_only_stratified.tsv
```

189 filas: 92 positivos + 97 negativos.

No hay descarga ni nuevos detectores; se derivan de v4.

---

_Última modificación: 2026-11-27._
