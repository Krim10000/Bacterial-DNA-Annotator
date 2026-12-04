# Contrato de evidencia de pockets

Implementación:

```text
webapp/pocket_evidence.py
```

Campos:

```text
genome, gene_id, protein_id, source, evidence, aspect,
term_id, term_name, confidence, with_from, coverage, notes,
p2rank_score, residues, structure_origin, plddt, ptm
```

Uso:

```python
from pocket_evidence import from_p2rank, from_fpocket
```

Reglas:

- `aspect=structure`;
- `source=p2rank|fpocket`;
- `evidence=geometric`;
- `pocket_type=unknown` hasta tipar;
- `confidence=low` por defecto;
- `pocket` no confirma función.

Pruebas:

```text
tests/test_pocket_evidence.py
3 passed
```

---

_Última modificación: 2026-11-26._
