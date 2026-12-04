# K-12: proteínas necesarias para cerrar lazos y ETA

> **Última modificación:** 2026-11-29
> **Objetivo:** priorizar proteínas, no correr el proteoma entero sin orden.

## 1. Estado de K-12

```text
genes:                  4.534
con EC:                 1.455
TF candidatos:            298
target genes del regulón: 119
target genes con EC:       48
efectores consensus:        63
efectores conflict:         73
efectores not_checked:     208
Rhea reaction→metabolito: 3.219
transporte:                 44
estructuras K-12:            7
pockets K-12:               20 P2Rank
```

## 2. P0 — proteínas para los 7 casos

| Caso | Proteínas | Estado |
|---|---|---|
| lac | LacI | estructura AFDB, sin O1/O2/O3 |
| trp | TrpR, TrpA, TrpB | ciclo topológico; signo desconocido |
| SOS | LexA, RecA | condición, no reacción |
| Fur | Fur | metal; sin estructura integrada |
| CRP | CRP, CyaA | falta CyaA→cAMP en el operón diana |
| FNR | FNR | redox; falta condición→gen |
| LacI loop | LacI + O1/O2/O3 | `dna_loop`, no ciclo metabólico |

Proteínas concretas:

```text
LacI    P03023
TrpR    A7ZVT5
TrpA    C4ZTV3
TrpB    A7ZL79
AraC    P0A9X5
AraF    P02924
AraG    P0AAF5
AraH    P0AE26
AraE    P0AE25
CRP     P0ACK0
CyaA    P00936
FNR     P0A9E7
Fur     P0A9B1
LexA    A7ZUR5
RecA    P0A7G6
```

## 3. P1 — proteínas que pueden cerrar más lazos

```text
119 target genes del regulón
 48 con EC
  4 transportadores de arabinosa
  CyaA
  enzimas de Trp
```

Prioridad:

1. target genes con EC;
2. transportadores;
3. enzimas de rutas con efector consensus;
4. TF con efector consensus.

## 4. P2 — 298 TF

Para `effector_structure`/`pocket_metals`:

```text
298 TF
 7 con estructura modelo
291 sin estructura integrada
```

No todos necesitan estructura: primero los que tienen efector consensus/conflict.

## 5. P3 — proteoma completo

```text
4.534 proteínas
1.455 con EC
```

## 6. ETA

Supuestos:

```text
AFDB v6 accesible
P2Rank + fpocket local
8 cores
sin red inestable
```

| Fase | Trabajo | ETA |
|---|---|---|
| P0 análisis de los 7 casos | datos + aristas + tests | **4–8 h** |
| P0 validación manual | revisar reacciones/transporte | **1–2 días** |
| P1 target genes (119) | descargar/mapear EC/Rhea | **1–2 días** |
| P1 estructuras de 119 | AFDB + pockets | **1–2 días** |
| P2 298 TF | AFDB + P2Rank/fpocket | **2–4 días** |
| P3 4.534 proteínas | AFDB + pockets + metal, 8–16 workers | **2–6 h de cómputo** |
| P3 validación/benchmark | contra GT/literatura | **1–2 días** |

## 7. Corrección de ETA

La estimación anterior de 7–12 días era serial y sobreestimada. El catálogo ya
tiene 392 estructuras K-12 en caché y 3.820 por descargar; la descarga y
P2Rank/fpocket se pueden paralelizar. El cuello real es la validación, no el
cómputo.

## 8. Camino crítico

```text
P0: 7 casos → 2–4 h
P1: target genes → 4–8 h
P2: TF con efector → 1–2 días
P3: proteoma completo → 2–6 h de cómputo
```

## 8. Regla

```text
no analizar 4.534 proteínas si primero no se cierran 7 casos
no correr pockets si la estructura no está en catálogo
no integrar un pocket si no hay identidad UniProt
```

## 9. Módulos que sostienen el ETA

Faltan:

```text
structure_catalog
structure_fetch
metabolic_edges
transport_edges
```

Ya existen:

```text
pockets
pocket_metals
effector_structure
effector_consensus
regulatory_cycles
```
