# Tabla de features por pocket

Script:

```bash
python scripts/structure/28_pocket_feature_table.py \
  --pdb <pdb> --out <tsv>
```

Columnas:

```text
pdb, p2rank_pocket, p2rank_score,
fpocket_id, jaccard,
fpocket_score, druggability, volume, sasa_total,
hydrophobicity, charge, fpocket_residues
```

Es la entrada para el futuro modelo de tipo de cavidad.

## Prueba 102L

```text
3 P2Rank pockets
pocket1 <-> fpocket1
Jaccard 0.3939
volumen ~1637
druggability 0.133
```

No asigna tipo funcional todavía.

---

_Última modificación: 2026-11-26._
