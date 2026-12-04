# Semántica del signo en lazos regulatorios

> **Última modificación:** 2026-11-30
> **Problema:** `effector_consensus` mezcla dos signos distintos.

## 1. Dos signos diferentes

```text
sign_target:
  efecto del TF sobre el operón
  + activa
  - reprime

sign_effector:
  efecto del metabolito/condición sobre la actividad del TF
  + activa al TF
  - inhibe al TF
```

No son intercambiables.

## 2. TrpR

Hechos disponibles:

```text
TrpR = represor transcripcional
trpLEDCBA = biosíntesis de triptófano
TrpR une L-triptófano
```

Deducción natural:

```text
triptófano alto
→ TrpR unido a triptófano
→ TrpR activo como represor
→ reprime trpLEDCBA
→ menos biosíntesis
```

Signos correctos:

```text
sign_target(TrpR→trpLEDCBA) = -
sign_effector(L-tryptophan→TrpR) = +
producto = -
```

Es un lazo de **feedback negativo**.

## 3. Por qué hay conflicto

En `effector_consensus` aparecen:

```text
L-tryptophan   -
Tryptophan     +
```

No son dos biología distintas: son dos convenciones/alias.

- `-` puede venir de “regulation=repressed” del **target**.
- `+` puede venir de “tryptophan activates TrpR”.
- `L-tryptophan` y `Tryptophan` son el mismo metabolito.

El sistema los trata como nombres distintos y no normaliza la semántica.

## 4. Regla

```text
no comparar signos de distinta semántica
no usar regulation=repressed como sign_effector
normalizar alias antes de conflicto
si no se puede: sign=unknown
```

## 5. AraC

```text
AraC = activador de araBAD en presencia de arabinosa
sign_target(AraC→araBAD) = +
sign_effector(arabinose→AraC) = +
```

El `-` de PRODORIC (`regulation=repressed`) no debe usarse como signo del
efector.

## 6. CRP

```text
cAMP → CRP: +
CRP → operones catabólicos: +
```

## 7. FNR

```text
O₂ alto → FNR inactivo
O₂ → FNR: -
FNR → genes anaerobios: +
```

Es redox, no metal obligatorio.

## 8. RecA/LexA

```text
ADN dañado → ssDNA
ssDNA → RecA* (activo)
RecA* → autolisis de LexA
LexA → genes SOS: -
```

El lazo:

```text
daño → RecA* → menos LexA → más SOS
```

No es una reacción metabólica; es una condición.

## 9. Conocimiento funcional válido

Usar:

```text
UniProt: “DNA-binding transcriptional repressor”
GO: respuesta a triptófano / SOS
PDB: ligando unido
familia/DBD
```

no es trampa. Es **evidencia funcional**, no un `CASE` específico.

Debe etiquetarse:

```text
claim_level = functional_prior
source = UniProt/GO/PDB
```

y seguir siendo revisable.

## 10. Qué falta en el código

```text
sign_target
sign_effector
sign_semantics
alias normalization
```

Hoy `regulatory_cycles` usa un solo `sign` y por eso TrpR queda `unknown`.
