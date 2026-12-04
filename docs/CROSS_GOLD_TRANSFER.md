# Cruzar dos gold sets para extender reglas a otras especies

> **Última modificación:** 2026-11-27
> **Premisa:** la biología humana es incompleta y solo hay dos gold sets
> (K-12 y *B. subtilis*). No se puede entrenar un modelo grande ni calibrar
> 400 filos. Sí se pueden **destilar reglas** de esos dos genomas y probar si
> sobreviven al cruce inverso.

## 1. Los gold sets no son verdad universal

K-12 y *B. subtilis* son **dos puntos de calibración**, no la definición de TF.
Una regla que solo funciona en uno es una regla de linaje, no una ley.

El cruce correcto es bidireccional:

```text
regla candidata en K-12
  → ¿se cumple en B. subtilis?
  → si sí: regla transferible
  → si no: regla específica de linaje o mal formulada
```

Y al revés. Una regla que sobrevive a ambos tiene más valor que una que solo
ajusta K-12.

## 2. Qué tipos de regla se pueden destilar

| Regla | Evidencia | ¿Transferible? |
|---|---|---|
| Dominio/arquitectura | HMM, Pfam, DBD | alta, si la familia existe |
| Sigma/RR | dominio + familia | alta |
| Operón conservado | sintenia, genes vecinos | media-alta |
| Complejo conservado | complejo + ortología | media |
| Bolsillo de cofactor | estructura + plantilla | media, solo clase |
| Motivo de ADN | PWM + posición | baja/media, depende del motivo |
| Signo | curado/posición | baja sin condición |
| Condición | expresión | no sin datos |

## 3. Protocolo de transferencia

### Paso 1 — Ortogrupos

Agrupar proteínas de los 400 genomas con MMseqs2/DIAMOND/OrthoDB. Cada regla
se ancla a un **ortogrupo**, no a un nombre de gen.

### Paso 2 — Extraer la regla

```text
rule_id
feature          dominio, arquitectura, operón, complejo, bolsillo
family
evidence
support_k12
support_bsub
exceptions
scope            global | linaje | especie
```

### Paso 3 — Cruce bidireccional

- Entrenar/derivar en K-12, evaluar en *B. subtilis*.
- Derivar en *B. subtilis*, evaluar en K-12.
- Solo las reglas que sobreviven pasan a `transferible`.
- Las que fallan se guardan como `lineage_specific`, no se borran.

### Paso 4 — Añadir estructura y operón

Dos priors independientes de la secuencia:

**Complejo**

```text
si TF y pareja están en el mismo operón conservado
y el complejo se conserva en ≥N genomas
→ sube la confianza de la interacción
```

**Bolsillo de cofactor**

```text
si el bolsillo coincide con una plantilla de cofactor
y el plegado es homólogo
→ transfiere la CLASE de cofactor, no la molécula exacta
```

Un bolsillo no dice “FAD”; dice “posible dinucleótido”. Se reporta como
`cofactor_class_candidate`, no como identidad.

### Paso 5 — Aplicar con confianza

```text
regla global + ortología + operón/complejo → high
regla global + una evidencia → medium
regla de linaje + contexto → low / review
sin gold ni contexto → unknown
```

### Paso 6 — Auditar

Cada transferencia conserva:

```text
rule_id
source_gold       K-12 | Bsub
target_genome
orthogroup
evidence
confidence
contradiction
```

## 4. Dónde encaja en el proyecto

| Capa | Qué aporta |
|---|---|
| `tf_candidates` | detección por dominio/arquitectura/homología |
| `control_graph` | TF→sigma→operón |
| `complexes` | complejo por vecindad/firma/transferencia |
| `pockets` / `pocket_metals` | geometría y evidencia de cofactor |
| `structure` | Foldseek/PDB/AFDB |
| `protein_evidence` | estructura, pLDDT, pocket, ligando |

La regla no vive en un módulo nuevo: vive en un **registro de reglas** que
varios módulos consultan.

## 5. Ejemplos concretos

### Sigma/anti-sigma

- Regla: `sigma factor` + `anti-sigma` en el mismo operón conservado.
- Transferencia: si el par se conserva en 400 genomas, la interacción es
  candidata; el signo sigue sin probarse.

### Regulador de respuesta

- Regla: `REC` + HTH + gen sensor vecino.
- Transferencia: alta entre proteobacterias; media en filos singold.

### Cofactor

- Regla: bolsillo conservado + plegado de familia + cofactor clase.
- Transferencia: la clase (metal, FAD, SAM) es más estable que la molécula.
- No se transfiere “cofactor X” sin estructura del complejo.

### Complejo

- Regla: subunidades en el mismo operón y conservadas juntas.
- Transferencia: si el operón se conserva, el complejo es candidato; si solo
  se conserva una subunidad, no.

## 6. Qué no hacer

- No entrenar un transformer con 2 gold sets.
- No llamar “global” a una regla que solo se probó en K-12.
- No calibrar por filo sin gold.
- No transferir identidad de cofactor desde un bolsillo.
- No borrar las reglas que fallan: son `lineage_specific`.

## 7. Próximo entregable

```text
1. ortogrupos de los 400
2. reglas K-12 y Bsub en un TSV
3. cruce bidireccional
4. features de operón/complejo/bolsillo
5. tabla de transferencia con confianza
6. auditoría de contradicciones
```

El objetivo no es “predecir todo”, sino **saber qué regla se puede transferir y
cuál no**.
