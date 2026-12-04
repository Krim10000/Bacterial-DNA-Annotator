# Cierres independientes vs curados

> **Última modificación:** 2026-11-30
> **Pregunta:** ¿qué lazos cierran por descubrimiento independiente y cuáles no?

## 1. Criterio

Llamo cierre independiente a que la arista no venga de `source=documented` ni de
un caso/curaduría específica:

```text
TF→operón:  motivo/descubrimiento, no documented
efector:    no solo PRODORIC/RegulonDB/caso
transporte: evidencia revisada, no tabla creada para cerrar el caso
reacción:   Rhea/EC, no reacción elegida ad hoc
signo:      inferido o unknown, no forzado
```

Rhea/EC se aceptan como referencia de reacción, no como curaduría del lazo.

## 2. K-12

| Caso | TF→operón | Transporte | Reacción | Efector | ¿Independiente? |
|---|---|---|---|---|---|
| AraC | `documented` | tabla curada `araFGH/araE` | Rhea 5.3.1.4 | PRODORIC/consenso | **No** |
| TrpR | `documented` | — | Rhea 4.2.1.20 | consenso en conflicto | **No** |
| FNR | `motif` | — | — | condición de consenso | **Parcial** |
| CRP | `motif` | — | HPRT 2.4.2.8 (no cAMP) | consenso | **Parcial/No cierra** |
| LexA (K-12) | `documented` | — | — | condición RecA* | **No** |

## 3. Detalle

### AraC

```text
tf_operon:        data/regulation/ecoli_k12/regulon.json
                  source=documented
metabolite_tf:    out/effector_consensus/...
                  effector_curated[PRODORIC]
transporte:       transport_curated.tsv
reacción:         Rhea 5.3.1.4
```

Cierra topológicamente, pero **no es independiente**.

### TrpR

```text
tf_operon:        source=documented
metabolite_tf:    conflicto L-tryptophan - / Tryptophan +
reacción:         Rhea 4.2.1.20
```

Cierra topológicamente; el signo queda `unknown`. No es independiente.

### FNR

```text
tf_operon:        source=motif
condición:        O₂ desde consenso
```

La arista TF→operón es independiente de `documented`, pero la condición/efector
viene de consenso; el ciclo es `redox_sensing` incompleto.

### CRP

```text
tf_operon:        source=motif
efector:          cAMP desde consenso
reacción usada:   HPRT 2.4.2.8
problema:         HPRT no produce cAMP
```

La arista TF→operón es independiente, pero el cierre es incorrecto/incompleto.

### LexA

```text
tf_operon:        source=documented
```

En K-12 y en las 193 especies, LexA→lexA es curado, no descubierto.

## 4. Otras especies

| Genoma | Lazo | Fuente | ¿Independiente? |
|---|---|---|---|
| GCF_002157165.1 | LexA→lexA | documented | No |
| GCF_034259205.1 | LexA→lexA | documented | No |
| ... 193 genomas | LexA→lexA | documented | No |

## 5. Resultado

```text
Cierres topológicos K-12: 2 (AraC, TrpR)
Cierres independientes:   0
Parciales:                FNR, CRP (solo TF→operón por motivo)
Recuperados curados:      LexA en 193 genomas
```

## 6. Qué haría falta para un cierre independiente

### AraC

```text
motivo AraC de novo
importe de arabinosa experimental
unión arabinosa–AraC
signo sin PRODORIC
```

### TrpR

```text
motivo TrpR de novo
unión triptófano–TrpR
signo resuelto
```

### FNR

```text
condición O₂ medida
Fe-S/redox
motivo FNR de novo
```

### CRP

```text
motivo CRP de novo
CyaA→cAMP
unión cAMP–CRP
signo
```

### LexA

```text
motivo SOS de novo
RecA*/ADN dañado
```

## 7. Regla

```text
cierra topológicamente ≠ cierra independientemente
motivo PWM curado ≠ motivo de novo
Rhea ≠ curaduría del lazo
consenso ≠ unión
```
