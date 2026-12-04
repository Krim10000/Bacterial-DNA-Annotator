# Batch de features P2Rank + fpocket

Script:

```bash
python scripts/structure/29_pocket_features_batch.py \
  --labels data/benchmark/structural_filters/v4/labels.tsv \
  --source AFDB \
  --out data/benchmark/structural_filters/v4/run/pocket_features_af2.tsv \
  --workers 2
```

Salida por pocket:

```text
pdb, label, source,
p2rank_pocket, p2rank_score,
fpocket_id, jaccard,
fpocket_score, druggability, volume, sasa_total,
hydrophobicity, charge, fpocket_residues
```

No se ejecutó todavía: CPU ocupada por EnzyMM de sigma.
Cuando esté libre, este batch genera las features de las 189 estructuras AF2.

## Prueba de humo

Con una fila de 102L:

```text
pdbs=1
rows=3
```

Columnas verificadas:

```text
102L pocket1 -> fpocket1
Jaccard 0.3939
fpocket score 0.2
```

El batch funciona; falta ejecutarlo sobre las 189 AF2 cuando baje la CPU.

---

_Última modificación: 2026-11-27._
