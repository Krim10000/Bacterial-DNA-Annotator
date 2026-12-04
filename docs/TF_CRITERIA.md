# Criterios para encontrar TF y clasificar lo que no es TF

> **Última modificación:** 2026-11-27
> **Pregunta:** ¿qué criterios usa el proyecto para decir “esto puede ser un TF”?
> **Regla:** ningún criterio solo basta. Un TF es una **hipótesis con evidencia
> por capas**, no una etiqueta de un dominio aislado.

## 1. Criterios de TF

| # | Criterio | Cómo se mide | Qué aporta | Límite |
|---:|---|---|---|---|
| 1 | Dominio de unión a ADN | HMMER/Pfam/DBD: HTH, ZnF, etc. | potencial de unión | HTH aislado no es TF |
| 2 | Arquitectura | dominio DBD + dominio de familia | familia probable (LysR, TetR, AraC…) | familia no decide función |
| 3 | Homología | DIAMOND vs Swiss-Prot TF | TF conocido o familia | no cubre familias nuevas |
| 4 | Sigma | `Sigma70_r2/r3/r4`, `Sigma54`, RNAP sigma | factor sigma | sigma no es TF de operador |
| 5 | Regulador de respuesta | `REC` + HTH + sensor vecino | TF de dos componentes | no todos tienen HTH |
| 6 | Estructura | Foldseek/PDB/AFDB | pliegue de unión a ADN | pliegue ≠ especificidad |
| 7 | Ortología | OrthoDB/eggNOG | transferencia de familia | puede propagar error |
| 8 | Contexto | operón, promotor, sigma, vecinos, **función de los otros genes** y complejo candidato | prior de regulación/complejo | no es prueba |
| 9 | Motivo/operador | PWM/FIMO | diana candidata | motivo ≠ identidad del TF |
| 10 | Evidencia negativa | ribosoma, flagelo, chaperona, enzima, transporte | descarta no-TF | puede haber excepciones (Spo0A) |

### Secuencia de decisión

```text
dominio/familia
  → arquitectura
  → homología/descripción
  → componente no-TF
  → contexto/ortología
  → familia calibrada
  → decisión + revisión
```

## 2. Clases de TF

No todos los “TF” son iguales:

| Clase | Ejemplo | Decisión |
|---|---|---|
| TF de secuencia específica | LacI, LysR, TetR | candidato principal |
| Sigma | RpoD, SigB | capa sigma |
| Regulador de respuesta | PhoB, UvrY | REC+HTH |
| Antitoxina/TA | MqsA, HipB | revisión; no automático |
| Arquitectónico | H-NS, Fis, IHF | revisión; no operador discreto |
| Regulador de sigma | FliZ, RseA | revisión; no sigma factor |
| TF sin DBD canónico | DksA, MraZ | familia/ortología/estructura |

## 3. Clases de componentes no-TF

La misma evidencia que descarta un TF sirve para **clasificar componentes**:

| Componente | Señal | Uso |
|---|---|---|
| Ribosomal | `ribosomal`, Rps/Rpl/uS | negativo fuerte |
| Flagelar | `flagellin`, Fli/Flg/Hag | negativo fuerte |
| Esporulación | `sporulation`, Spo | revisión; puede ser TF |
| Chaperona | GrpE, DnaK, GroEL, Hsp | negativo |
| Septación | EzrA, Fts, MinD | negativo |
| Transportador | permeasa, MFS, ABC | negativo |
| Enzima | kinasa, sintasa, reductasa… | negativo si no hay TF |
| Móvil | transposasa, integrasa, recombinasa | negativo |
| Toxina/antitoxina | toxina, antitoxina | revisión |
| Arquitectónico | H-NS, Fis, IHF, HU | revisión |
| Regulador de sigma | anti-sigma, regulator of sigma | revisión |
| Otro | sin señal | no concluyente |

Esto permite que una proteína descartada como TF **no se pierda**: se reporta
como componente con su evidencia.

## 2.1 ¿Cuántos TF por cromosoma?

Decenas a varios cientos de TF diferentes; una copia por gen es la regla, con
parálogos de familia como excepción común. Rangos y datos del proyecto:
[`TF_COUNT_CONTEXT.md`](TF_COUNT_CONTEXT.md).

## 3.1 Prueba de diversidad

El clasificador se probó en 8 filos sin gold. Corre y clasifica componentes,
pero **no se puede medir FP/FN** sin verdad curada:
[`TF_DIVERSITY_SMOKE.md`](TF_DIVERSITY_SMOKE.md).

## 3.2 Auditoría de gold

Solo hay gold de TF en K-12, *B. subtilis* y *P. aeruginosa*. El resto de los
400 genomas no tiene verdad curada: [`TF_GOLD_AUDIT.md`](TF_GOLD_AUDIT.md).

## 3.3 Cobertura de operones

442/442 genomas tienen `operon_genes.tsv`; son hipótesis por reglas, no
cotranscripción: [`OPERON_COVERAGE.md`](OPERON_COVERAGE.md).

## 3.4 Estructuras recuperadas

Hay 555 estructuras AlphaFold para candidatos TF de *B. subtilis* y
*P. aeruginosa*: [`STRUCTURE_RECOVERY.md`](STRUCTURE_RECOVERY.md).

## 4. Fuentes

### Proyecto

- [TF_DETECTION_WITHOUT_ANNOTATION.md](TF_DETECTION_WITHOUT_ANNOTATION.md)
- [TF_NEGATIVE_EVIDENCE.md](TF_NEGATIVE_EVIDENCE.md)
- [CROSS_GOLD_TRANSFER.md](CROSS_GOLD_TRANSFER.md)
- [FRAMEWORK_INFERENCIA_ACOTADA.md](FRAMEWORK_INFERENCIA_ACOTADA.md)
- [REGULATOR_CHARACTERIZATION.md](REGULATOR_CHARACTERIZATION.md)
- [CENSUS_REPRESSORES.md](CENSUS_REPRESSORES.md)
- [TF_MOTIF_EVIDENCE.md](TF_MOTIF_EVIDENCE.md)
- [HMMER_DOMAINS.md](HMMER_DOMAINS.md)

### Bases y recursos

| Recurso | Uso | URL |
|---|---|---|
| RegulonDB | gold K-12, TF→gen, PWM | https://regulondb.ccg.unam.mx/ |
| PRODORIC | TF/sitios procariotas | https://www.prodoric.de/ |
| DBTBS | gold *B. subtilis* | https://dbtbs.hgc.jp/ |
| RegPrecise | regulones comparativos | https://regprecise.lbl.gov/ |
| CollecTF | sitios curados | https://collectf.org/ |
| Pfam/InterPro | dominios | https://www.ebi.ac.uk/interpro/ |
| DBD | dominios de unión a ADN | https://dbd.biocomp.unibo.it/ |
| UniProt | descripciones y anotaciones | https://www.uniprot.org/ |
| PDB / AlphaFold DB | estructura | https://www.rcsb.org/ · https://alphafold.ebi.ac.uk/ |
| GO | proceso/función | https://geneontology.org/ |

## 5. Reglas de honestidad

- `HTH` no es TF.
- `familia` no es función.
- `motivo` no es identidad del TF.
- `bolsillo` no es cofactor.
- `ortología` no es experimento.
- `no evidencia` no es `no existe`.
- Un `unknown` no se convierte en negativo.
