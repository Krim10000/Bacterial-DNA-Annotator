# Validación de los 4 ciclos K-12 con estructuras y pockets

> **Última modificación:** 2026-11-30
> **Estado:** topológico, no experimental.

## 1. Pockets disponibles

```text
structure_catalog K-12:   17 estructuras
pocket_catalog:           71 pockets P2Rank
estructuras con pocket:   16
identidad:                17/17 AFDB ↔ genes
```

P2Rank por proteína de los casos:

```text
LacI  2
TrpR  0 (solo 8 fpocket)
AraC  5
FNR   6
CRP   3
Fur   3
LexA  1
```

## 2. `effector_structure` K-12

```text
modo:          pocket_catalog
TF:            298
filas:         316
pocket_only:    26
no_data:       290
not_checked:     0
predicted_metal: 0
curated_pocket:  0
structural_candidate: 0
```

Conclusión:

```text
hay geometría de bolsillo
no hay metal ni ligando
pocket_only ≠ efector
```

## 3. Validación por caso

### TrpR

```text
ciclo:   TrpR → trpLEDCBA → TrpA/TrpB (4.2.1.20) → L-tryptophan → TrpR
estado:  feedback_metabolic / topological_candidate
signo:   unknown
pocket:  sin P2Rank; 8 fpocket
```

Veredicto: topología correcta; no hay evidencia de unión de triptófano en el
bolsillo. Falta resolver signo.

### AraC

```text
ciclo:   AraC → araBAD → AraB (2.7.1.16)
         arabinosa entra por araFGH/araE
estado:  feedback_metabolic / topological_candidate
signo:   +
pocket:  5 P2Rank
transporte: L-arabinose import revisado (araFGH/araE)
consumo:   AraA 5.3.1.4
```

Veredicto: con el importe revisado y el consumo por AraA, cierra como ciclo
topológico. No demuestra unión de arabinosa a AraC ni signo biológico validado.

### FNR

```text
ciclo:   O₂ → FNR → ndh
estado:  redox_sensing / incomplete
pocket:  6 P2Rank
```

Veredicto: falta condición→gen; no se inventa transportador.

### CRP

```text
ciclo:   CRP → hpt → HPRT (2.4.2.8) → ? → cAMP
estado:  incomplete
pocket:  3 P2Rank
```

Veredicto: HPRT no produce cAMP; CyaA (4.6.1.1) sí. El cierre no está en `hpt`.

## 4. Lo que NO se puede afirmar

```text
pocket_only no es unión
no hay metal demostrado
no hay ligando demostrado
no hay ChIP
no hay lazo experimental
```

## 5. Estado del grafo

```text
metabolic_edges_source = reused
transport_edges_source = reused
nodos: 9.691
aristas: 10.554
ciclos: 4
```

## 6. Siguiente

```text
1. resolver signo TrpR
2. importe revisado AraC
3. condición FNR
4. CyaA→cAMP para CRP
5. recién después 298 TF y 4.534 proteínas
```
