# Resultados Fase 1 de efectores (K-12)

> **Última modificación:** 2026-11-29
> **Estado:** ejecutado; no es gold.

## 1. `effector_curated`

```text
PRODORIC:       208
RegulonDB:       55
filas:          252
duplicados:      11
multi-fuente:     4
conflictos:       3
iones:            8
organismos:      26
TF:             171
```

## 2. `effector_orthology` en K-12

```text
TF locales:      298
TF mapeados:      64
no mapeados:     234
filas:           344
transferred:     110
not_checked:     234
con identity:     68
```

## 3. `effector_context` en K-12

```text
TF evaluados:      8
context_candidate: 0
not_checked:       8
```

No se inventó efector sin asociación.

## 4. `effector_consensus` en K-12

```text
TF:              299
filas:           344
consensus:        63
conflict:         73
no_data:           0
not_checked:     208
conflictos:      126
```

## 5. Lectura

```text
curado ≠ transferido
transferido ≠ función local
contexto ≠ efector
consenso ≠ demostración
```

La cobertura de efectores sigue siendo limitada; no hay gold universal.

## 6. Salidas

```text
out/effector_curated/effector_curated.tsv
out/effector_orthology/ecoli_k12/tf_effector_orthology.tsv
out/effector_context/ecoli_k12/tf_effector_context.tsv
out/effector_consensus/ecoli_k12/tf_effector_edges.tsv
out/effector_consensus/ecoli_k12/tf_effector_conflicts.tsv
```
