# Química de coordinación y conservación

Versión coordination_conservation_v1_2026-11-28 · 453 pockets P1,P2,P3,P4.

> Capa ortogonal de plausibilidad. **No** predice metal ni confirma función: cuenta residuos coordinantes, detecta motivos y mide conservación de homólogos.

## Resumen

| métrica | valor |
|---|---:|
| Pockets | 453 |
| Con soporte de coordinación + conservación (`A`) | 31 |
| Soporte parcial (`B`) | 408 |
| Sin soporte (`C`) | 14 |
| Con ≥2 Cys/His | 313 |
| Con ≥4 O-dadores | 345 |

## Top 25

| accesión | pocket | clase | motivo | C/H | O | conservación | soporte |
|---|---:|---|---|---:|---:|---:|---|
| Q97J51 | 8 | Cys/His (Zn/Ni/Co-like) | CxxC;Cys-rich | 3 | 0 | 1.00 | strong |
| P08304 | 1 | mixed/ambiguous | — | 2 | 5 | 0.94 | strong |
| P52131 | 1 | O-rich (Ca/Mg-like) | — | 0 | 11 | 0.93 | strong |
| P9WLH6 | 1 | mixed/ambiguous | — | 2 | 9 | 0.91 | strong |
| Q1XDQ8 | 4 | Cys/His (Zn/Ni/Co-like) | — | 2 | 2 | 0.91 | strong |
| P42979 | 3 | O-rich (Ca/Mg-like) | — | 0 | 5 | 0.91 | strong |
| Q8DET1 | 3 | O-rich (Ca/Mg-like) | — | 0 | 4 | 0.90 | strong |
| P73844 | 1 | O-rich (Ca/Mg-like) | — | 1 | 11 | 0.90 | strong |
| Q1XDQ8 | 1 | mixed/ambiguous | — | 3 | 5 | 0.89 | strong |
| Q8CW10 | 1 | Cys/His (Zn/Ni/Co-like) | — | 2 | 1 | 0.89 | strong |
| P42979 | 1 | O-rich (Ca/Mg-like) | — | 0 | 4 | 0.87 | strong |
| Q68XF0 | 4 | mixed/ambiguous | HxH | 2 | 6 | 0.85 | strong |
| Q60379 | 1 | O-rich (Ca/Mg-like) | — | 0 | 7 | 0.85 | strong |
| Q1XDQ8 | 2 | Cys/His (Zn/Ni/Co-like) | CxxC;CxxxC;Cys-rich | 4 | 3 | 0.84 | strong |
| O51112 | 3 | Cys/His (Zn/Ni/Co-like) | CxxC;Cys-rich | 3 | 1 | 0.83 | strong |
| P9WQI0 | 1 | mixed/ambiguous | — | 2 | 23 | 0.83 | strong |
| Q04223 | 1 | O-rich (Ca/Mg-like) | — | 0 | 10 | 0.81 | strong |
| O31432 | 3 | O-rich (Ca/Mg-like) | — | 0 | 4 | 0.80 | strong |
| P43979 | 1 | mixed/ambiguous | — | 2 | 5 | 0.79 | strong |
| P9WL98 | 2 | mixed/ambiguous | — | 2 | 4 | 0.79 | strong |
| P56739 | 1 | Cys/His (Zn/Ni/Co-like) | HxH;HxxxH;His-rich | 6 | 4 | 0.78 | strong |
| Q8XNG6 | 5 | Cys/His (Zn/Ni/Co-like) | CxxC;CxxxC;Cys-rich | 4 | 1 | 0.78 | strong |
| Q8CQE3 | 3 | O-rich (Ca/Mg-like) | — | 0 | 4 | 0.78 | strong |
| O67138 | 2 | Cys/His (Zn/Ni/Co-like) | CxxC;Cys-rich | 3 | 3 | 0.76 | strong |
| Q57639 | 2 | O-rich (Ca/Mg-like) | — | 0 | 5 | 0.76 | strong |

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
