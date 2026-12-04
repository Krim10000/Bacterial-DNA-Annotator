# K-12: prioridad de estructuras y pockets para cierre

> **Última modificación:** 2026-11-29

## 1. Prioridad P0: proteínas de los lazos

| Gen | Accesión | Estructura | P2Rank |
|---|---|---|---|
| lacI | P03023 | caché | 2 |
| trpR | A7ZVT5 | caché | 0 (8 fpocket) |
| trpA | C4ZTV3 | descargada | 2 |
| trpB | A7ZL79 | descargada | 7 |
| araC | P0A9E1 | descargada | 5 |
| araF | P02924 | descargada | 1 |
| araG | P0AAF5 | descargada | 5 |
| araH | P0AE26 | descargada | 6 |
| araE | P0AE25 | descargada | 7 |
| crp | P0ACK0 | caché | 3 |
| cyaA | P00936 | descargada | 13 |
| fnr | P0A9E7 | caché | 6 |
| fur | P0A9B1 | caché | 3 |
| lexA | A7ZUR5 | descargada | 1 |
| recA | A7ZQC8 | descargada | 4 |

Añadidas además:

```text
rpoD P00579
rpoS P13445
```

## 2. Resultado

```text
estructuras P0:        17
P2Rank pockets:        71
fpocket pockets:      433
```

`TrpR` no tiene P2Rank pocket, pero sí 8 fpocket.

## 3. Qué falta para integrar

```text
pocket_catalog / merge al catálogo
identidad estructura ↔ UniProt
metal/BioMetAll/LMetalSite
effector_structure
```

Hoy `effector_structure` sigue leyendo el catálogo antiguo, no
`results/pockets_k12_priority/`.

## 4. ETA

Con 8–16 workers:

```text
17 P0 structures + pockets:     hechos
298 TF restantes:               1–2 h
4.534 proteínas:                2–6 h de cómputo
validación:                     1–2 días
```

El cuello real es integrar pockets al catálogo y validar, no descargar.

## 5. Regla

```text
no descargar 4.534 si primero no se integran 17
no correr pockets si la estructura no está en catálogo
no llamar metal a una cavidad
```
