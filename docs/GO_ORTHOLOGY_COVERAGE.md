# Cobertura real de `go_orthology`

> **Última modificación:** 2026-11-29
> **Método:** accesión propia o DIAMOND/RBH contra Swiss-Prot + GOA.
> **No es gold:** cobertura y procedencia, no F1 universal.

## Resultados

| Genoma | Genes | Direct | Transferred | Not checked | No data | Filas GO |
|---|---:|---:|---:|---:|---:|---:|
| `ecoli_k12` | 4.533 | 2.788 | 0 | 271 | 1.474 | 16.047 |
| `GCF_000010305.1_ASM1030v1` | 4.059 | 793 | 0 | 2.059 | 1.207 | 4.696 |

## Lectura

- K-12 tiene muchas accesiones propias; la mayoría es `direct`.
- `GCF_000010305` tiene menos accesiones propias y más `not_checked`.
- `transferred=0` en estos dos genomas: no hubo hits RBH que superaran los
  umbrales para los genes sin accesión.
- `not_checked` no es ausencia de función; es falta de hit/accesión.
- `no_data` es GOA consultado sin término transferible.

## Comando

```bash
.venv/bin/python - <<'PY'
from pathlib import Path
from modules import get
from modules.base import RunContext
m = get("go_orthology")
ctx = RunContext(data_root=Path("data"), out_root=Path("results/go_orthology"),
                 config=m.config({"threads": 4}))
print(m.run(ctx, "GCF_000010305.1_ASM1030v1").metrics)
PY
```

## Regla

```text
GO transferida ≠ GO curada local
ISS/IEA ≠ evidencia experimental
```

Los TSV completos están en:

```text
data/labels/go_orthology/<genoma>/go_orthology.tsv
data/labels/go_orthology/<genoma>/go_orthology_summary.json
```
