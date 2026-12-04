# Factores de transcripción: criterios y recursos

> **Última modificación:** 2026-11-27
> **Pregunta:** ¿con qué criterios se identifica un TF y qué recursos existen?
> **Regla:** un TF es una hipótesis con evidencia por capas; ningún dominio
> aislado lo define.

## 1. Criterios

| Criterio | Qué aporta | Límite |
|---|---|---|
| Dominio DBD (HTH, ZnF, etc.) | potencial de unión a ADN | HTH aislado no es TF |
| Arquitectura de familia | LysR, TetR, AraC, CRP, LuxR… | familia no decide función |
| Homología a TF curado | familia/función probable | no cubre familias nuevas |
| Sigma | Sigma70_r2/r4, Sigma54 | sigma no es TF de operador |
| Regulador de respuesta | REC + HTH + sensor | no todos tienen HTH |
| Estructura | Foldseek/PDB/AFDB | pliegue ≠ especificidad |
| Ortología | OrthoDB/eggNOG | puede propagar error |
| Contexto | operón, promotor, sigma, vecinos | prior, no prueba |
| Motivo/operador | PWM/FIMO | motivo ≠ identidad |
| Evidencia negativa | ribosoma, flagelo, chaperona, enzima | excepciones (Spo0A) |

Detalle y capas: [`docs/TF_CRITERIA.md`](../docs/TF_CRITERIA.md),
[`docs/TF_DETECTION_WITHOUT_ANNOTATION.md`](../docs/TF_DETECTION_WITHOUT_ANNOTATION.md).

## 2. Herramientas existentes

| Herramienta | Qué hace | Límite | Enlace |
|---|---|---|---|
| **DeepTFactor** | red neuronal sobre secuencia para predecir TF | entrenada en *E. coli*; no es gold | https://bitbucket.org/kaistsystemsbiology/deeptfactor · https://www.pnas.org/doi/10.1073/pnas.2021171118 |
| **PredicTF** | TF + familia en genomas y comunidades | BacTFDB; port Python3 disponible; F1 bajo en nuestros sets | https://github.com/mdsufz/PredicTF |
| **DBD** | predicción por dominios de unión a ADN, amplia taxonomía | basada en dominios; no contexto | https://dbd.biocomp.unibo.it/ |
| **P2TF** | base de TF procariotas predichos (372.877 TF, 1.987 genomas) | predicción, no gold | http://www.p2tf.org |
| **Pfam/InterPro** | dominios HMM | dominio ≠ TF | https://www.ebi.ac.uk/interpro/ |

**No estamos reinventando la detección desde cero.** Nuestra capa es un
**consenso** de dominio + homología + arquitectura + componente + operón.
Las herramientas de arriba deben entrar como evidencia y como baseline.

## 2.1 Resultado del benchmark externo

DeepTFactor se ejecutó con torch CPU. La unión con nuestro módulo sube F1 en
K-12, *B. subtilis* y *P. aeruginosa*. Detalle:
[`docs/TF_EXTERNAL_BENCHMARK.md`](../docs/TF_EXTERNAL_BENCHMARK.md).

## 3. Bases de datos

| Recurso | Uso | URL |
|---|---|---|
| RegulonDB | gold K-12, TF→gen, PWM | https://regulondb.ccg.unam.mx/ |
| PRODORIC | TF/sitios procariotas | https://www.prodoric.de/ |
| DBTBS | gold *B. subtilis* | https://dbtbs.hgc.jp/ |
| RegPrecise | regulones comparativos | https://regprecise.lbl.gov/ |
| CollecTF | sitios curados | https://collectf.org/ |
| Pfam/InterPro | dominios | https://www.ebi.ac.uk/interpro/ |
| DBD | dominios de unión a ADN | https://dbd.biocomp.unibo.it/ |
| UniProt | descripciones/anotaciones | https://www.uniprot.org/ |
| PDB | estructuras experimentales | https://www.rcsb.org/ |
| AlphaFold DB | modelos predichos | https://alphafold.ebi.ac.uk/ |
| GO | proceso/función | https://geneontology.org/ |

## 4. Qué no se puede concluir

- `HTH` no es TF.
- `familia` no es función.
- `motivo` no es identidad del TF.
- `bolsillo` no es cofactor.
- `ortología` no es experimento.
- `no evidencia` no es `no existe`.

## 5. Recursos del proyecto

- [`docs/TF_NEGATIVE_EVIDENCE.md`](../docs/TF_NEGATIVE_EVIDENCE.md): ribosomas,
  flagelos, chaperonas y excepciones.
- [`docs/CROSS_GOLD_TRANSFER.md`](../docs/CROSS_GOLD_TRANSFER.md): cruzar K-12
  y *B. subtilis*.
- [`docs/TF_FAMILY_PIPELINE.md`](../docs/TF_FAMILY_PIPELINE.md): reglas por
  familia.
- [`modules/tf_candidates/`](../modules/tf_candidates/README.md): módulo.
