# Química de coordinación y conservación

Versión coordination_conservation_v1_2026-11-28 · 113 pockets P2.

> Capa ortogonal de plausibilidad. **No** predice metal ni confirma función: cuenta residuos coordinantes, detecta motivos y mide conservación de homólogos.

## Resumen

| métrica | valor |
|---|---:|
| Pockets | 113 |
| Con soporte de coordinación + conservación (`A`) | 6 |
| Soporte parcial (`B`) | 106 |
| Sin soporte (`C`) | 1 |
| Con ≥2 Cys/His | 85 |
| Con ≥4 O-dadores | 102 |

## Top 25

| accesión | pocket | clase | motivo | C/H | O | conservación | soporte |
|---|---:|---|---|---:|---:|---:|---|
| P9WLH6 | 1 | mixed/ambiguous | — | 2 | 9 | 0.91 | strong |
| Q68XF0 | 4 | mixed/ambiguous | HxH | 2 | 6 | 0.85 | strong |
| Q04223 | 1 | O-rich (Ca/Mg-like) | — | 0 | 10 | 0.81 | strong |
| O31432 | 3 | O-rich (Ca/Mg-like) | — | 0 | 4 | 0.80 | strong |
| Q8CQE3 | 3 | O-rich (Ca/Mg-like) | — | 0 | 4 | 0.80 | strong |
| P73341 | 1 | mixed/ambiguous | HxxxH;His-rich | 3 | 16 | 0.72 | strong |
| O67787 | 1 | Cys/His (Zn/Ni/Co-like) | HxxxH;His-rich | 3 | 3 | 1.00 | partial |
| P9WKQ4 | 10 | mixed/ambiguous | — | 1 | 3 | 0.81 | partial |
| P96660 | 3 | mixed/ambiguous | — | 2 | 4 | 0.75 | partial |
| P54591 | 1 | O-rich (Ca/Mg-like) | — | 1 | 8 | 0.66 | partial |
| Q68XF0 | 2 | mixed/ambiguous | HxH;His-rich | 3 | 7 | 0.66 | partial |
| O34631 | 1 | O-rich (Ca/Mg-like) | — | 0 | 8 | 0.64 | partial |
| Q8DUF7 | 1 | O-rich (Ca/Mg-like) | — | 0 | 8 | 0.61 | partial |
| P25885 | 1 | O-rich (Ca/Mg-like) | — | 0 | 5 | 0.61 | partial |
| P44058 | 1 | mixed/ambiguous | His-rich | 3 | 10 | 0.58 | partial |
| Q9X8H0 | 1 | mixed/ambiguous | HxxxH;His-rich | 5 | 7 | 0.53 | partial |
| O51040 | 1 | O-rich (Ca/Mg-like) | — | 0 | 13 | 0.51 | partial |
| O27977 | 1 | mixed/ambiguous | — | 2 | 19 | 0.50 | partial |
| P10426 | 1 | mixed/ambiguous | HxH;His-rich | 4 | 9 | 0.50 | partial |
| P41060 | 1 | mixed/ambiguous | HxH | 2 | 9 | 0.46 | partial |
| Q8DUF7 | 5 | O-rich (Ca/Mg-like) | — | 0 | 5 | 0.46 | partial |
| Q5UR03 | 1 | mixed/ambiguous | — | 3 | 8 | 0.46 | partial |
| Q58129 | 1 | O-rich (Ca/Mg-like) | — | 0 | 6 | 0.46 | partial |
| O05071 | 1 | Cys/His (Zn/Ni/Co-like) | Cys-rich;His-rich | 7 | 6 | 0.45 | partial |
| P33968 | 1 | Cys/His (Zn/Ni/Co-like) | CxxxC;Cys-rich | 5 | 5 | 0.43 | partial |

## Método

- Residuos del pocket desde P2Rank; identidad desde el PDB.
- Motivos: CxxC, CxxxC, HxH, HExxH, HxxxH, DxDxDG, Cys-rich, His-rich.
- Conservación: DIAMOND contra `all_proteomes` (1.337.745 secuencias); alineamientos con 25–95 % de identidad y ≥70 % de cobertura; hasta 20 homólogos; conservación química por posición.

## Límites

1. Los motivos son necesarios pero no suficientes: un CxxC no prueba unión de metal.
2. La conservación se mide contra proteomas completos; no es una filogenia.
3. Un residuo conservado puede deberse a plegamiento, no a metal.
4. No sustituye validación experimental (ICP-MS, ITC, estructura con ion).

---

_Última modificación: 2026-11-28._
