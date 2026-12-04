# v4 — cobertura M-CSA de positivos

Fuente:

```text
data/benchmark/structural_filters/v4/run/v4_mcsa_ec_coverage.tsv
```

Para cada positivo se busca su EC exacta en `MCSA_EC_mapping.json`.

## Resultado

```text
100 positivos
EC exacta con al menos una entrada M-CSA: 34
EC sin entrada M-CSA: 66
```

Solo 34/100 tienen una entrada M-CSA por EC exacta. Eso no significa que
EnzyMM encuentre el sitio; solo que existe una plantilla de esa EC.

La tabla incluye `mcsa_ids` y `n_templates`.

## Límite

Tener una entrada M-CSA no garantiza que EnzyMM encuentre el sitio:
la plantilla puede ser de otra familia o geometría.

## Uso

- priorizar familias para plantillas;
- saber qué positivos no tienen ninguna cobertura;
- no convertir `sin plantilla` en no-enzima.

---

_Última modificación: 2026-11-27._
