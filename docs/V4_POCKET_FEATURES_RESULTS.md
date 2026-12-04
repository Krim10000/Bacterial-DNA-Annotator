# v4 — features de cavidades AF2

Batch ejecutado:

```text
189 PDBs AF2 solicitados
175 PDBs con al menos un P2Rank pocket
816 pockets
```

## Distribución

```text
pockets en enzimas: 351
pockets en no enzimas: 465
```

| feature | mediana | mínimo | máximo |
|---|---:|---:|---:|
| P2Rank score | 2,525 | 0,5 | 72,01 |
| Jaccard P2Rank–fpocket | 0,588 | 0,0 | 1,0 |
| druggability | 0,014 | 0,0 | 0,999 |
| volumen | 417,1 | 74,4 | 3035,4 |
| SASA total | 124,7 | 14,4 | 838,8 |
| hidrofobicidad | 23,8 | -41,2 | 99,0 |

Jaccard:

```text
0.0: 19 pockets
>=0.5: 536 pockets
```

## Etiquetas catalíticas

```text
catalytic_candidate: 48 pockets AF2
```

Unido por `pdb + p2rank_pocket` con `pocket_type_labels.tsv`.

## Límites

- 14 PDBs AF2 no tienen pocket P2Rank.
- `catalytic_candidate` no es catálisis confirmada.
- No hay etiquetas ADN/efector.
- No se entrenó modelo.

## Archivos

```text
data/benchmark/structural_filters/v4/run/pocket_features_af2.tsv
data/benchmark/structural_filters/v4/run/pocket_features_af2_labeled.tsv
```

## PDB experimental

```text
8 PDBs
106 pockets
```

Salida:

```text
data/benchmark/structural_filters/v4/run/pocket_features_pdb.tsv
```

No hay negativos PDB; no se pueden evaluar umbrales en este subconjunto.

---

_Última modificación: 2026-11-27._
