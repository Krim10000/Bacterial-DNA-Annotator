# Detección de TF sin anotación: prueba positiva/negativa

> **Última modificación:** 2026-11-27
> **Genoma:** *E. coli* K-12.
> **Positivos:** genes de RegulonDB `TFSet`.
> **Negativos:** enzimas, transportadores y ribosomales bien anotados,
> fuera de `TFSet`, sin producto de TF/regulador.

## Conjuntos

- Positivos: **228**
- Negativos fáciles: **228**
- Negativos difíciles (pliegues DBD no-TF): **120**

## Resultados

| Capa | TP | FN | FP | TN | precision | recall | F1 |
|---|---:|---:|---:|---:|---:|---:|---:|
| HMM de dominio DBD (todos) | 154 | 74 | 7 | 341 | 0.957 | 0.675 | 0.792 |
| DIAMOND vs Swiss-Prot TF (todos) | 153 | 75 | 0 | 348 | 1.000 | 0.671 | 0.803 |
| Unión HMM ∪ DIAMOND (todos) | 197 | 31 | 7 | 341 | 0.966 | 0.864 | 0.912 |
| Arquitectura HMM (sin dominios móviles) | 154 | 74 | 1 | 347 | 0.994 | 0.675 | 0.804 |
| Arquitectura ∪ DIAMOND | 197 | 31 | 1 | 347 | 0.995 | 0.864 | 0.925 |
| Arquitectura ∪ DIAMOND + contexto | 197 | 31 | 1 | 347 | 0.995 | 0.864 | 0.925 |
| Intersección HMM ∩ DIAMOND | 110 | 118 | 0 | 348 | 1.000 | 0.482 | 0.651 |
| HMM solo negativos fáciles | 154 | 74 | 0 | 228 | 1.000 | 0.675 | 0.806 |
| Unión solo negativos fáciles | 197 | 31 | 0 | 228 | 1.000 | 0.864 | 0.927 |
| HMM con negativos difíciles | 154 | 74 | 7 | 113 | 0.957 | 0.675 | 0.792 |
| Unión con negativos difíciles | 197 | 31 | 7 | 113 | 0.966 | 0.864 | 0.912 |
| Arquitectura ∪ DIAMOND con difíciles | 197 | 31 | 1 | 119 | 0.995 | 0.864 | 0.925 |
| Baseline de producto | 222 | 6 | 0 | 348 | 1.000 | 0.974 | 0.987 |

## Falsos negativos HMM (muestra)

- `caiF` — DNA-binding transcriptional activator CaiF
- `sgrR` — DNA-binding transcriptional dual regulator SgrR
- `mraZ` — DNA-binding transcriptional repressor MraZ
- `dksA` — RNA polymerase-binding transcription factor DksA
- `matA` — DNA-binding transcriptional dual regulator MatA
- `pdeL` — DNA-binding transcriptional regulator/c-di-GMP phosphodiesterase PdeL
- `frmR` — DNA-binding transcriptional repressor FrmR
- `phoB` — DNA-binding transcriptional dual regulator PhoB
- `nrdR` — NrdR transcriptional repressor
- `bolA` — DNA-binding transcriptional dual regulator BolA

## Falsos positivos en negativos difíciles (muestra)

- `insI1` — IS30 transposase · dominio `HTH_38`
- `yagA` — integrase core domain-containing protein YagA · dominio `HTH_32`
- `cbpM` — chaperone modulator CbpM · dominio `MerR_2`
- `pinE` — site-specific DNA recombinase · dominio `HTH_7`
- `pinR` — putative site-specific recombinase · dominio `HTH_7`
- `insI2` — IS30 transposase · dominio `HTH_38`
- `pinQ` — putative recombinase PinQ · dominio `HTH_7`

## Falsos positivos tras arquitectura (muestra)

- `cbpM` — chaperone modulator CbpM · dominio `MerR_2`

## Falsos positivos HMM en negativos fáciles (muestra)


## Contexto genómico

- Positivos con operón: **228/228**
- Negativos difíciles con operón: **120/120**
- Positivos con sigma en el operón: **228/228**
- Negativos difíciles con sigma en el operón: **120/120**

El contexto no se usa para excluir: se usa como prior y para ordenar
candidatos. Un TF puede estar en un operón sin sigma anotado.

## Lectura

El HMM de dominio tiene buena sensibilidad pero no distingue un TF de
una proteína con HTH u otro dominio de unión. DIAMOND contra Swiss-Prot
aporta homología, pero no cubre familias sin representante. La unión
mejora el recall a costa de precisión; la intersección es conservadora.

Ninguna capa sola es suficiente. La arquitectura de dominios móviles bajó los
7 falsos positivos a **1** (`cbpM`, un modulador de chaperona con dominio
MerR_2) sin perder positivos. El contexto K-12 está saturado (todos los genes
tienen operón y sigma), así que no discrimina aquí; servirá en genomas nuevos.

Foldseek se probó en un subconjunto con estructura: ver
[`TF_FOLDSEEK_SUBSET.md`](TF_FOLDSEEK_SUBSET.md). No cubre el benchmark completo
porque faltan estructuras para 562/576 candidatos.

## Segunda especie: *B. subtilis*

La prueba se repitió en *B. subtilis* con 60 positivos de PRODORIC, 60 negativos
y 20 negativos difíciles:

| Capa | precision | recall | F1 |
|---|---:|---:|---:|
| HMM DBD | 1,000 | 0,550 | 0,710 |
| DIAMOND TF | 1,000 | 0,600 | 0,750 |
| Unión | 1,000 | 0,767 | 0,868 |
| Unión + arquitectura | 1,000 | 0,767 | 0,868 |

Detalle: [`TF_DETECTION_BSU.md`](TF_DETECTION_BSU.md). El panel HMM está
sesgado a *E. coli*; el recall baja y el gold de PRODORIC es incompleto.

## Herramientas externas

DeepTFactor se ejecutó como baseline. Su unión con nuestro módulo sube:
K-12 0,932 → 0,969; *B. subtilis* 0,938 → 0,974; *P. aeruginosa* 0,919 →
0,974. Detalle: [`TF_EXTERNAL_BENCHMARK.md`](TF_EXTERNAL_BENCHMARK.md).

## Tercera especie: *P. aeruginosa*

PAO1 (Pseudomonadota, mismo filo que K-12): 40 positivos PRODORIC, 40 negativos,
40 difíciles. Unión F1 0,889; módulo con familia F1 **0,919** (34 TP, 6 FN, 0 FP).
Detalle: [`TF_DETECTION_PAE.md`](TF_DETECTION_PAE.md).

## Tamaño y composición

Se probaron longitud y composición de aminoácidos. Como clasificador único no
mejoran el baseline (F1 0,925); en *B. subtilis*, la composición como rescate
sube el F1 de 0,868 a 0,905. Detalle:
[`TF_COMPOSITION_BENCHMARK.md`](TF_COMPOSITION_BENCHMARK.md).

## Componentes no-TF

El módulo no descarta las proteínas que no son TF: las clasifica como
`ribosomal`, `flagellar`, `sporulation`, `chaperone`, `septation`,
`transporter`, `enzyme`, `mobile`, `toxin_antitoxin`, `architectural`,
`sigma_regulator` u `other`. Criterios y límites:
[`TF_CRITERIA.md`](TF_CRITERIA.md).

## Censo en los 400 genomas

Hay 400 proteomas; el censo completo aún no se ejecutó. Muestra de 24 genomas:
**76.642 proteínas, 2.590 candidatos, 226 de alta confianza**. Detalle y comando:
[`TF_CANDIDATES_CENSUS.md`](TF_CANDIDATES_CENSUS.md).

## Reproducir

```bash
python scripts/regulatory/05_benchmark_tf_detection.py
python scripts/regulatory/08_benchmark_tf_bsu.py
```
