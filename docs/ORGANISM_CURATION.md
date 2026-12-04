# Curación de ecología, cultivo y bioseguridad

401 genomas · 2 lotes.

> `unknown` no significa ausencia de riesgo. Si `bsl=unknown`, `risk_flag=review`; no se proponen cultivos para BSL≥2.

## Cobertura

| campo | valor |
|---|---:|
| Filas | 401 |
| Con fuente | 401 |
| Con URL | 401 |
| Filas de especie sin accesión de genoma | 1 |
| `lifestyle_curated` conocido | 189 |
| `culture_status` conocido | 344 |
| `risk_flag` distinto de review | 119 |
| BSL≥2 con cultivo directo (debe ser 0) | 0 |

## Distribuciones

```json
{
  "by_lifestyle": {
    "unknown": 212,
    "free_living": 168,
    "pathogen": 18,
    "obligate_symbiont": 3
  },
  "by_culture": {
    "cultivable": 344,
    "unknown": 57
  },
  "by_risk": {
    "review": 282,
    "low": 89,
    "bsl_ge_2": 30
  },
  "by_feasibility": {
    "review": 282,
    "direct": 87,
    "bsl_required": 30,
    "unknown": 2
  }
}
```

## Reglas

- `bsl >= 2` → `risk_flag=bsl_ge_2`; nunca `culture_feasibility=direct`.
- `bsl` desconocido → `review`; no asumir BSL-1.
- `culture_status=not_cultivable` → `heterologous`.
- Cada dato debe tener `source`, `source_url` y `retrieved_at`.

---

_Última modificación: 2026-11-28._
