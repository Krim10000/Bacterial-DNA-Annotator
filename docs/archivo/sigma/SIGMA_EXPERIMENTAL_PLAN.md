# Plan experimental sigma (5 casos)

> **Qué es:** un plan mínimo para medir 5 candidatos del dossier. Incluye
> promotor extraído, primers candidatos, mutante, controles, lectura y criterio
> de aceptación.
>
> **Qué no es:** una validación hecha. Los primers son **in silico** y hay que
> verificar especificidad antes de sintetizar.

---

## 1. Los 5 casos

| ID | Rol | Sigma | Operón | Mutante | Lectura |
|---|---|---|---|---|---|
| `k12_sigma32_chaperone` | control positivo | σ32 | `dnaKJ` | Δ`rpoH` | Reportero P_dnaKJ + qPCR `dnaK` |
| `k12_sigma28_flagellar` | control positivo | σ28 | `flgBCDEFGHIJKL` | Δ`fliA` | Reportero P_flgB + qPCR `flgB` |
| `k12_sigma38_oxidative` | candidato nuevo | σ38 | `sodB` | Δ`rpoS` | Reportero P_sodB + qPCR `sodB` |
| `k12_sigma54_phosphorus` | candidato nuevo | σ54 | `ppk-ppx` | Δ`rpoN` | Reportero P_ppk + qPCR `ppk` |
| `sub_sigma54_ec1814` | candidato nuevo | σ54 | `BSGatlas-operon-1364` | Δ`sigL` | Reportero P_bkd + qPCR `bkdB` |

---

## 2. Diseño común

Para cada caso:

1. **Promotor:** 300 pb aguas arriba + 50 pb aguas abajo del inicio del operón,
   en orientación de transcripción.
2. **Reportero:** fusión del amplicón a `gfp`/`lacZ` en plásmido de copia baja.
3. **Mutante:** deleción del sigma; complementación con el gen WT.
4. **qPCR:** ARN de WT, mutante y complementado; normalizar con `rrsA`/`gapA`
   (K-12) o `rrsA`/`sigA` (Subtilis).
5. **Control negativo:** promotor de un gen no regulado por ese sigma.
6. **Control positivo:** los dos primeros casos.

---

## 3. Controles

| Control | Para qué |
|---|---|
| WT | Expresión basal |
| Δsigma | Dependencia del factor |
| Δsigma + sigma+ | Restauración |
| Gen no regulado | Especificidad del reportero |
| qPCR sin RT | Contaminación de ADN |
| Primers de housekeeping | Normalización |

Sin control negativo y sin complementación no se puede atribuir el cambio al
sigma.

---

## 4. Criterio de aceptación

Un caso se considera **soportado** si:

- el reportero cambia ≥2× en Δsigma vs WT;
- la complementación restaura al menos el 70 % del nivel WT;
- qPCR del gen endógeno muestra el mismo sentido de cambio;
- el control negativo no cambia;
- el TSS/5′RACE coincide con la región del reportero.

Si cambia el reportero pero no qPCR, o no hay complementación, se reporta como
`inconcluso`, no como positivo.

---

## 5. Casos y caveats

### `k12_sigma32_chaperone`

- Operón `dnaKJ` (b0014–b0015), promotor 11863–12212.
- Regulón σ32 canónico; **control positivo**.
- Esperado: caída en Δ`rpoH`, restauración con `rpoH+`.

### `k12_sigma28_flagellar`

- Operón `flgBCDEFGHIJKL`, promotor 1130718–1131067.
- Regulón σ28 canónico; **control positivo**.
- Esperado: caída en Δ`fliA`.

### `k12_sigma38_oxidative`

- Operón `sodB` (b1656), promotor 1735078–1735427.
- Módulo nominal; puede ser regulación combinada con FNR.
- Esperado: caída parcial en Δ`rpoS`; si no cambia, puede ser FNR o σ70.

### `k12_sigma54_phosphorus`

- Operón `ppk-ppx` (b2501–b2502), promotor 2622744–2623093.
- σ54 requiere bEBP/IHF; el PWM solo no basta.
- Esperado: dependencia de `rpoN` y de bEBP; si no, el sitio es ambiguo.

### `sub_sigma54_ec1814`

- Operón `BSGatlas-operon-1364` (`bkdB`, `bkdAB`, `bkdAA`, …).
- Gold auxiliar de Subtilis, no regulón de predicción.
- Esperado: caída en Δ`sigL`; si no, el módulo es nominal.

---

## 6. Primeros pasos de banco

1. Verificar especificidad de primers con BLAST/primers3.
2. Clonar los 5 amplicones en el reportero.
3. Generar mutantes Δ y complementaciones.
4. Medir WT, Δ, complementado y control negativo en la misma condición.
5. Repetir 3 réplicas biológicas.

---

## 7. Salidas

```text
data/sigma/validation/experimental_plan.tsv
data/sigma/validation/experimental_plan.md
data/sigma/validation/promoters.fa
```

`promoters.fa` contiene los 5 amplicones extraídos; sirve para clonar o revisar
las secuencias.

---

## 8. Límites

- Los primers son candidatos; no se validó especificidad ni dimerización.
- Las coordenadas son del operón, no de un TSS medido.
- K-12 no alcanza FDR; los casos nuevos son nominales.
- Subtilis usa gold auxiliar, no regulón de predicción.
- Un reportero no prueba unión directa; para eso hace falta EMSA/ChIP.

---

## 9. Frase

**El plan no promete que los 5 casos sean ciertos: promete que, si se miden con
WT, Δsigma, complementación y control negativo, el resultado va a distinguir
entre regulación por sigma, regulación combinada y ruido.**

---

_Última modificación: 2026-11-26._
