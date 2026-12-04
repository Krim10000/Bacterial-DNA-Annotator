# Baseline por reglas de tipo de cavidad

`webapp/pocket_type_rules.py`

Prioridad:

```text
catalytic > dna_binding > effector > interface > unknown
```

Entradas:

```text
catalytic_overlap
dna_contacts
effector_ligand
interface_contacts
p2rank_score
```

Salida:

```text
pocket_type
compatible_types
reason
confidence
notes
```

Regla:

> Un tipo compatible no confirma función. Es una hipótesis para priorizar.

No usa entrenamiento ni probabilidad calibrada.

---

_Última modificación: 2026-11-26._
