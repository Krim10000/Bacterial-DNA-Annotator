# MIB2 vs LMetalSite vs BioMetAll (8 estructuras)

> MIB2 devuelve cientos de sitios por proteína. Esta comparación mide **cobertura**, no especificidad.

| accesión | sitios MIB2 | res. MIB2 | res. LMetalSite | cubiertos | Jaccard | res. BioMetAll | cubiertos | pockets MIB2/LM |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| O32133 | 765 | 242 | 7 | 7 | 0.0289 | 46 | 30 | 9/2 |
| P0AAW3 | 426 | 144 | 5 | 5 | 0.0347 | 17 | 14 | 3/1 |
| P38423 | 1004 | 198 | 11 | 11 | 0.0556 | 56 | 28 | 6/1 |
| Q60344 | 393 | 106 | 8 | 8 | 0.0755 | 56 | 33 | 4/1 |
| O35045 | 594 | 187 | 8 | 8 | 0.0428 | 103 | 57 | 7/2 |
| Q4L3L8 | 427 | 143 | 0 | 0 | 0.0 | 15 | 2 | 7/0 |
| O51044 | 761 | 150 | 4 | 4 | 0.0267 | 19 | 14 | 16/0 |
| P94396 | 382 | 150 | 1 | 1 | 0.0067 | 20 | 14 | 5/1 |

- LMetalSite cubierto: **44/44** residuos.
- BioMetAll cubierto: **192/332** residuos.
- Pockets con MIB2: **57/58**; con LMetalSite: 8.

## Lectura

MIB2 es un **superset**: cubre el 100 % de los residuos LMetalSite y la mayoría de BioMetAll, pero predice 106–242 residuos por proteína. No discrimina; sirve para no perder sitios, no para confirmarlos.

---

_Última modificación: 2026-11-28._
