# Identificar los falsos positivos: ribosomas, flagelos, esporas y chaperonas

> **Última modificación:** 2026-11-27
> **Pregunta:** ¿se pueden identificar claramente las proteínas pequeñas,
> ribosomales, de esporulación o flagelares que la composición confunde con TF?
> **Respuesta corta:** muchas sí, por homología/dominio; pero **no todas con una
> regla única**, porque algunas son TF reales con descripción de esporulación.

## 1. Los falsos positivos de *B. subtilis*

Mejor hit de Swiss-Prot para los 9 falsos positivos que introdujo la
composición:

| Gen | Descripción | Clase |
|---|---|---|
| `spoIISB` | Stage II sporulation protein SB | esporulación |
| `fliE` | Flagellar hook-basal body complex protein FliE | flagelar |
| `rpsNB` | Small ribosomal subunit protein uS14A | ribosomal |
| `grpE` | Protein GrpE | chaperona |
| `ezrA` | Septation ring formation regulator EzrA | división |
| `narJ` | Nitrate reductase assembly chaperone NarJ | chaperona |
| `folK` | HMPK pyrophosphokinase | enzima |
| `yshB` | Uncharacterized transmembrane protein | membrana |
| `hag` | Flagellin | flagelar |

Son identificables por descripción/dominio. `cbpM` (K-12) también:
**chaperone modulatory protein**.

## 2. El problema de la regla única

Un veto por palabra clave (“sporulation”, “antitoxin”, “flagellar”) también
elimina TF verdaderos:

| Gen | Descripción | Realidad |
|---|---|---|
| `spo0A` | Stage 0 sporulation protein A | **TF** (respuesta de esporulación) |
| `spoIIID` | Stage III sporulation protein D | **TF** |
| `hicB`, `hipB`, `higA` | Antitoxin | TF de la familia TA en RegulonDB |
| `yefM`, `relB` | Antitoxin | TF pequeños, 79–83 aa |

Por eso no se puede usar “sporulation/antitoxin” como filtro ciego.

## 3. Efecto de un veto por descripción

En K-12, aplicar veto a los candidatos del baseline:

```text
baseline:        197 TP · 31 FN · 1 FP · F1 0,925
veto:            194 TP · 34 FN · 0 FP · F1 0,920
```

Elimina `cbpM` (bueno) pero también `hicB`, `hipB` y `higA` (malo).
No mejora el F1 global.

En *B. subtilis*, un veto de las 9 falsas composiciones dejaría fuera también
`spo0A` y `spoIIID` si la regla es “sporulation”. Hay que exceptuar TF.

## 4. Proteínas pequeñas

No se pueden identificar por longitud:

```text
yefM  83 aa  TF
relB  79 aa  TF
tdcR  72 aa  TF
```

Un corte `<80 aa` perdería tres positivos. La longitud sola tiene precision
0,398 y F1 0,569.

## 5. Regla que sí tiene sentido

```text
negative_evidence =
    ribosomal_domain
  | flagellar_domain
  | chaperone_domain
  | septation_domain
  | enzyme_domain
  | transmembrane_domain

pero:
  si description contiene transcription/DNA-binding/sigma/response regulator
    → no vetar
  si gen está en lista curada de TF (Spo0A, SpoIIID, antitoxinas)
    → no vetar
```

Es un **flag de revisión**, no un `tf_candidate=no` automático.

## 6. Qué falta

- Un panel HMM negativo curado: ribosomal, flagelar, esporulación,
  chaperonas, septación.
- Excepciones curadas para TF con descripción “sporulation/antitoxin”.
- Validar por filo: los flagelos de *B. subtilis* no son los de *E. coli*.
- No usar la descripción como verdad: es homología, no experimento.

## 7. Reproducir

```bash
python scripts/regulatory/11_analyze_negative_evidence.py
```

Requiere `data/db/swissprot.dmnd`; si falta, el script lo dice.
