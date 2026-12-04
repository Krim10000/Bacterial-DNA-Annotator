# Candidatos LMetalSite cruzados con catálisis y alostería

Versión lmetalsite_candidates_v1_2026-11-27 · 1326 pockets.

> LMetalSite es **evidencia débil**. Este cruce prioriza revisión; no confirma unión de metales ni función.

## Categorías

| categoría | pockets |
|---|---:|
| `solo_metal` | 1081 |
| `catalitico` | 121 |
| `catalitico+alosterico` | 114 |
| `alosterico` | 10 |

## Prioridad

| prioridad | pockets |
|---|---:|
| high | 129 |
| medium | 469 |
| low | 728 |

## Top 20

| accesión | pocket | metales | prob | catálisis | categoría | tier |
|---|---:|---|---:|---:|---|---|
| Q9ZFU6 | 2 | ZN | 0.9980 | 3 | catalitico | A |
| P76162 | 3 | MN;ZN | 0.9978 | 3 | catalitico | A |
| P76463 | 1 | MN;ZN | 0.9975 | 6 | catalitico | A |
| P77360 | 6 | ZN | 0.9972 | 2 | catalitico | B |
| P10426 | 1 | MN;ZN | 0.9971 | 6 | catalitico+alosterico | A |
| Q57517 | 1 | CA;MG;MN;ZN | 0.9970 | 3 | catalitico | A |
| P77360 | 5 | ZN | 0.9970 | 2 | catalitico | B |
| O35045 | 1 | MN;ZN | 0.9969 | 0 | alosterico | B |
| O31596 | 1 | MN;ZN | 0.9967 | 4 | catalitico+alosterico | A |
| P73079 | 1 | MN;ZN | 0.9967 | 4 | catalitico+alosterico | A |
| P77360 | 1 | MN;ZN | 0.9966 | 0 | alosterico | B |
| P40982 | 1 | ZN | 0.9962 | 3 | catalitico | A |
| P67699 | 1 | MN;ZN | 0.9954 | 2 | catalitico | B |
| P77316 | 1 | MN;ZN | 0.9952 | 0 | alosterico | A |
| P67700 | 1 | MN;ZN | 0.9952 | 3 | catalitico | A |
| P9WL84 | 1 | MN;ZN | 0.9944 | 7 | catalitico+alosterico | A |
| P40982 | 2 | ZN | 0.9944 | 0 | alosterico | A |
| P9WLT2 | 11 | ZN | 0.9931 | 3 | catalitico | A |
| P77554 | 1 | CA;MG;MN;ZN | 0.9930 | 4 | catalitico | A |
| P9WLT2 | 8 | ZN | 0.9929 | 2 | catalitico | B |

## Reglas

- `high`: prob ≥ 0,90, ≥2 residuos predichos y además catálisis o alostería.
- `medium`: catálisis/alostería o prob ≥ 0,90.
- `low`: solo metal predicho, sin otra evidencia.

## Límites

1. Los 288 pockets son predicción de secuencia, no sitios confirmados.
2. El metal curado solo existe en 1 pocket (`P77539`), fuera de este set.
3. La categoría alostérica incluye `allosteric_candidate` (un solo método); no equivale a consenso.

---

_Última modificación: 2026-11-28._
