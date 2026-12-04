# Matriz de decisión de candidatos metálicos

Versión candidate_decision_v1_2026-11-28 · 453 candidatos P1–P4.

> Esta matriz **no elige por ti**. Cruza toda la información, marca riesgos y desconocidos, y deja `decision` vacía para que el usuario decida. No se debe cultivar nada con `risk_flag != low`.

## Buckets

| bucket | filas |
|---|---:|
| `ready` | 7 |
| `review_risk` | 248 |
| `exclude_risk` | 45 |
| `exploratory` | 153 |

## Riesgo

| risk_flag | filas |
|---|---:|
| `low` | 160 |
| `review` | 248 |
| `bsl_ge_2` | 45 |

## Función

| clase | filas |
|---|---:|
| `metal_enzyme` | 27 |
| `metal_transporter` | 8 |
| `hypothetical` | 329 |
| `enzyme_other` | 49 |
| `regulator_other` | 7 |
| `ribosomal` | 26 |
| `transporter_other` | 7 |

## Top `ready`

| accesión | pocket | organismo | función | coordinación | contexto | conservación |
|---|---:|---|---|---|---|---:|
| O08343 | 1 | Deinococcus radiopugnans | metal_enzyme | B | isolated_metal_gene | 0.331 |
| O32133 | 1 | Geobacillus thermoleovorans | metal_enzyme | B | metal_gene_in_operon | 0.225 |
| P44718 | 1 | Phycisphaera mikurensis NBRC 102666 | metal_enzyme | B | isolated_metal_gene | 0.191 |
| Q58171 | 1 | Neomoorella humiferrea | metal_transporter | B | isolated_metal_gene | 0.165 |
| Q57899 | 1 | Janibacter melonis | metal_transporter | B | isolated_metal_gene | 0.14 |
| Q9ZM43 | 1 | Thermanaerovibrio acidaminovorans DSM 6589 | metal_enzyme | B | metal_gene_in_operon | 0.106 |
| P45305 | 1 | Geobacillus thermoleovorans | metal_enzyme | B | isolated_metal_gene | 0.078 |

## Reglas

- `exclude_risk`: BSL≥2. Solo metadatos.
- `review_risk`: BSL/riesgo desconocido o discrepante. No asumir BSL-1.
- `heterologous`: no cultivable; expresión heteróloga.
- `ready`: riesgo bajo + cultivable + P2/P3 + coordinación/contexto.
- `exploratory`: el resto; el usuario decide.

## Seguridad

`risk_flag != low` no es una autorización para cultivar. La decisión final requiere evaluación de bioseguridad local.

---

_Última modificación: 2026-11-28._
