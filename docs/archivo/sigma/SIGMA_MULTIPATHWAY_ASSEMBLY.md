# Ensamblaje multi-ruta: primera generalización

> **Objetivo:** no depender de lactosa. Probar el mismo motor de piezas en
> varias rutas conocidas y, sobre todo, en una bacteria no anotada.

---

## 1. Rutas del piloto

| Ruta | Señal | Default | Piezas clave |
|---|---|---|---|
| Lactosa | lactosa/alolactosa | off | LacY, LacZ, LacI, CRP |
| Arabinosa | L-arabinosa | off | AraA, AraB, AraD, AraC, CRP |
| Maltosa | maltosa/maltotriosa | off | MalE/F/G, MalT |
| Triptófano | L-triptófano | on_if_no_trp | TrpE/D/C/B/A, TrpR |
| Galactosa | D-galactosa | off | GalE/T/K/M, GalR, CRP |

`data/sigma/pathways/loop_specs.json` define piezas, roles, señales y target.

---

## 2. Resultado K-12

| Ruta | Estado | Target |
|---|---|---|
| Lactosa | `complete_parts_candidate` | `lacZYA` |
| Arabinosa | `complete_parts_candidate` | `araBAD` |
| Maltosa | `complete_parts_candidate` | `malEFG` |
| Triptófano | `complete_parts_candidate` | `trpLEDCBA` |
| Galactosa | `complete_parts_candidate` | `galETKM` |

Todas las piezas requeridas están presentes. Eso **no** significa que los cinco
lazos estén activos: significa que el rompecabezas tiene las piezas.

---

## 3. Resultado en bacteria no anotada

`GCF_007990505.1_ASM799050v1`:

| Ruta | Estado | Faltantes |
|---|---|---|
| Lactosa | `partial_missing_lacY_lacI_sigma70` | LacY, LacI, sigma70 |
| Arabinosa | `partial_missing_araB_araA_araC_sigma70` | AraA/B/C, sigma70 |
| Maltosa | `partial_missing_malE_malF_malG_malT_sigma70` | MalE/F/G/T, sigma70 |
| Triptófano | `partial_missing_trpE...trpR_sigma70` | TrpE/D/C/B/A/R, sigma70 |
| Galactosa | `partial_missing_galR_sigma70` | GalR, sigma70 |

En galactosa encontró las enzimas `galE/T/K/M` y CRP, pero **no el represor
GalR** (o no lo detectó por producto). El motor dice `partial`, no `complete`.

---

## 4. Qué funciona

1. **Un solo motor** para cinco rutas.
2. **Piezas por rol**, no por nombre exacto.
3. **Preferencia por nombre exacto** antes que producto, para evitar que Sxy
   matchee CRP o MalY matchee MalT.
4. **Faltantes explícitos** por ruta.
5. **Target operón** identificado.
6. **No hay falso “completo”** en la bacteria no anotada.

---

## 5. Qué no funciona

- **Detección por producto génico**, no por dominio/interfaz.
- `sigma70` no se detecta si el producto no lo dice; hay que usar
  `regulators_inventory.tsv`.
- En no anotadas, la ausencia de un producto **no prueba ausencia del gen**:
  puede estar mal anotado o ser homólogo no detectado.
- No hay posición de sitio, condición, expresión ni cinética.
- `complete_parts_candidate` no es lazo activo.
- No hay transferencia por ortología/sintenía.
- El motor no distingue “no está” de “no lo sé”: eso debe ir a `unknown`.

---

## 6. Lección

La generalización funciona como **estructura**, no como verdad:

```text
K-12: 5/5 rutas con piezas completas
No anotada: 0/5 rutas completas, faltantes explícitos
```

Eso es lo que queríamos: **no forzar el rompecabezas**.

---

## 7. Reproducir

```bash
python scripts/sigma/97_assemble_pathways.py --genome ecoli_k12
python scripts/sigma/97_assemble_pathways.py \
  --genome GCF_007990505.1_ASM799050v1
```

Salidas:

```text
data/sigma/loops/<genoma>/pathway_loops.json
data/sigma/loops/<genoma>/pathway_pieces.tsv
data/sigma/loops/<genoma>/pathway_loops.md
```

---

## 8. Frase

**El motor ya no es “lactosa”: es un ensamblador de rutas por piezas. En K-12
completa cinco rompecabezas; en la bacteria no anotada no inventa ninguno y
declara qué piezas faltan. La generalización es estructural, no una promesa de
función.**

---

_Última modificación: 2026-11-26._
