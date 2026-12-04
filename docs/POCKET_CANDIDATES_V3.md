# Candidatos metálicos v3

Versión pocket_metal_v3_2026-11-28 · 15962 pockets · 597 candidatos P1–P4.

> Evidencia ordinal y trazable. **No** hay probabilidad compuesta. MIB2 no entra como evidencia positiva.

## Niveles

| nivel | pockets |
|---|---:|
| `confirmed` | 1 |
| `strong` | 538 |
| `moderate` | 445 |
| `weak` | 948 |
| `none` | 14030 |

## Prioridades

| prioridad | pockets |
|---|---:|
| P1 | 1 |
| P2 | 113 |
| P3 | 225 |
| P4 | 258 |
| P5 | 1335 |
| none | 14030 |

## Clases

| clase | pockets |
|---|---:|
| `metal_confirmed` | 1 |
| `metal_catalytic` | 95 |
| `metal_both` | 85 |
| `metal_allosteric` | 7 |
| `metal_only` | 796 |
| `metal_weak` | 948 |
| `none` | 14030 |

## Top P2

| accesión | pocket | nivel | clase | metales | prob | catálisis | tier |
|---|---:|---|---|---|---:|---:|---|
| Q9ZFU6 | 2 | strong | metal_catalytic | ZN | 0.9980 | 3 | A |
| P76162 | 3 | strong | metal_catalytic | MN;ZN | 0.9978 | 3 | A |
| P76463 | 1 | strong | metal_catalytic | MN;ZN | 0.9975 | 6 | A |
| P77360 | 6 | strong | metal_catalytic | ZN | 0.9972 | 2 | B |
| P10426 | 1 | strong | metal_both | MN;ZN | 0.9971 | 6 | A |
| Q57517 | 1 | strong | metal_catalytic | CA;MG;MN;ZN | 0.9970 | 3 | A |
| P77360 | 5 | strong | metal_catalytic | ZN | 0.9970 | 2 | B |
| O31596 | 1 | strong | metal_both | MN;ZN | 0.9967 | 4 | A |
| P73079 | 1 | strong | metal_both | MN;ZN | 0.9967 | 4 | A |
| P40982 | 1 | strong | metal_catalytic | ZN | 0.9962 | 3 | A |
| P67699 | 1 | strong | metal_catalytic | MN;ZN | 0.9954 | 2 | B |
| P77316 | 1 | strong | metal_allosteric | MN;ZN | 0.9952 | 0 | A |
| P67700 | 1 | strong | metal_catalytic | MN;ZN | 0.9952 | 3 | A |
| P9WL84 | 1 | strong | metal_both | MN;ZN | 0.9944 | 7 | A |
| P40982 | 2 | strong | metal_allosteric | ZN | 0.9944 | 0 | A |
| P9WLT2 | 11 | strong | metal_catalytic | ZN | 0.9931 | 3 | A |
| P77554 | 1 | strong | metal_catalytic | CA;MG;MN;ZN | 0.9930 | 4 | A |
| P9WLT2 | 8 | strong | metal_catalytic | ZN | 0.9929 | 2 | B |
| Q68XF0 | 2 | strong | metal_catalytic | MN;ZN | 0.9922 | 4 | A |
| Q68XF0 | 4 | strong | metal_catalytic | MN;ZN | 0.9922 | 5 | A |
| O31449 | 1 | strong | metal_catalytic | MG;MN;ZN | 0.9919 | 3 | A |
| P30795 | 1 | strong | metal_both | CA;MG;MN;ZN | 0.9907 | 4 | A |
| P75115 | 1 | strong | metal_both | CA;MG;MN;ZN | 0.9897 | 6 | A |
| Q5UQJ8 | 1 | strong | metal_catalytic | CA;MG;MN;ZN | 0.9896 | 6 | A |
| P33968 | 1 | strong | metal_catalytic | MN;ZN | 0.9891 | 3 | A |
| P9WL84 | 2 | strong | metal_both | MN;ZN | 0.9890 | 2 | B |
| P44058 | 1 | strong | metal_both | CA;MG;MN;ZN | 0.9887 | 3 | A |
| P96660 | 3 | strong | metal_catalytic | MN;ZN | 0.9887 | 2 | B |
| P47699 | 1 | strong | metal_both | CA;MG;MN;ZN | 0.9875 | 5 | A |
| P9WI88 | 1 | strong | metal_both | CA;MG;MN;ZN | 0.9875 | 3 | A |

## Reglas

- `confirmed`: metal curado + identidad posicional.
- `strong`: LMetalSite ≥2 residuos y max_prob ≥0,90.
- `moderate`: 1 residuo con prob ≥0,90, o ≥2 con 0,70–0,90.
- `weak`: LMetalSite débil, o solo BioMetAll/AlphaFill.
- P2: strong + catálisis fuerte o consenso alostérico + tier A/B.
- MIB2 se usa solo para validación; no sube prioridad.

## Límites

1. LMetalSite solo cubre Zn, Ca, Mg y Mn.
2. El metal curado solo existe en 1 pocket (`P77539`).
3. La categoría alostérica incluye candidatos de un solo método.
4. Los umbrales se calibraron con 1 positivo y 9 negativos; son provisionales.

---

_Última modificación: 2026-12-01._
