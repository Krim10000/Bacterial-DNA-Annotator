# Cruce P2Rank vs fpocket

`webapp/pocket_compare.py` compara pockets por residuos.

Entradas:

```text
P2Rank: residue_ids como "A_11 A_20"
fpocket: residues como "GLU11:A;ASP20:A"
```

Salida:

```text
fpocket_id
jaccard
shared
```

No asigna función. Es una medida geométrica para:

- comparar detectores;
- priorizar pockets;
- construir features de tipo de cavidad.

## Prueba 102L

```text
P2Rank pockets: 3
fpocket pockets: 8
```

Mejor match:

```text
P2Rank pocket1 <-> fpocket 1
Jaccard 0.3939
```

No es identidad; los detectores definen el pocket con criterios distintos.

---

_Última modificación: 2026-11-26._
