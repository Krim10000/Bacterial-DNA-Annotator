# Matriz de identificación de familias uncharacterized/DUF

## Unidad

Una fila por **familia**, no por proteína.

```text
FAM_0001
```

## Dimensiones

Cada dimensión se puntúa 0–4.

| dimensión | peso | qué mide |
|---|---:|---|
| Secuencia/familia | 20 | conservación, orthogroups, tamaño |
| Estructura | 20 | pLDDT/pTM, Foldseek, fold |
| Dominio/sitio | 15 | Pfam/DUF, M-CSA, P2Rank, AlphaFill |
| Contexto génico | 20 | operón, vecinos, sintenía |
| Evolución | 10 | distribución taxonómica, ganancia/pérdida |
| Cuaternario | 10 | AF-Multimer, ipTM/PAE |
| Experimental | 5 | ensayo, complementación, unión |

## Fórmula

```text
total = Σ (score_i / 4 × peso_i) / Σ peso_evaluado × 100
```

Si una dimensión no se evaluó, se excluye del denominador.

## Puntajes

### Secuencia/familia

- 0: sin homólogos.
- 1: 1–2 genomas.
- 2: 3–10 genomas.
- 3: 11–50 genomas.
- 4: >50 genomas o core.

### Estructura

- 0: pLDDT <0,50.
- 1: pLDDT 0,50–0,60.
- 2: pLDDT 0,60–0,70.
- 3: pLDDT 0,70–0,80.
- 4: pLDDT ≥0,80 y pTM ≥0,70.

### Dominio/sitio

- 0: nada.
- 1: dominio general.
- 2: DUF/Pfam.
- 3: M-CSA/P2Rank/AlphaFill.
- 4: sitio catalítico y cofactor coherentes.

### Contexto génico

- 0: sin vecinos.
- 1: vecindad no conservada.
- 2: operón en 1 genoma.
- 3: sintenía en ≥3 genomas.
- 4: vecino conocido de ruta/complejo.

### Evolución

- 0: singleton.
- 1: linaje estrecho.
- 2: varios géneros.
- 3: varios filos.
- 4: amplia y conservada.

### Cuaternario

- 0: no evaluado.
- 1: solo proximidad.
- 2: operón conservado.
- 3: AF-Multimer ipTM ≥0,70 y PAE bajo.
- 4: evidencia experimental.

### Experimental

- 0: sin datos.
- 1: expresión.
- 2: copurificación/SEC.
- 3: ensayo bioquímico.
- 4: estructura experimental/función.

## Niveles

| total | nivel | uso |
|---:|---|---|
| ≥75 | A | familia sólida, priorizar |
| 55–74 | B | candidata |
| 35–54 | C | débil |
| <35 | D | no priorizar |

## Clase tentativa

Separada del total:

```text
enzyme_like
transporter_like
regulator_like
structural_accessory
defense_mobile
unknown
dubious_orf
```

El total no asigna función; solo confianza de familia.

## Vecindad génica

Protocolo:

1. Ventana ±5 genes.
2. Mismo contig y hebra.
3. Repetir en 400 genomas.
4. Medir conservación de vecindad.
5. Buscar vecino conocido.
6. Puntuar contexto.
7. No usar un solo genoma.

## Cuaternario

Solo familias con contexto ≥2:

1. Elegir representante.
2. Elegir pareja por operón conservado.
3. AlphaFold-Multimer.
4. ipTM ≥0,70 y PAE bajo.
5. Si no, no afirmar complejo.
6. Confirmar con experimento si es posible.

## Banderas rojas

- <50 aa sin conservación.
- pLDDT <0,50.
- pTM <0,40.
- sin homólogos.
- vecindad no conservada.
- ORF solapado.
- inicio dudoso.
- un solo genoma.

No eliminan automáticamente; bajan prioridad.

## Procedencia y confianza

Incluir:

```text
db_evidence_sources
predicted_evidence_sources
provenance_class
structure_origin
structure_confidence
annotation_confidence
overall_confidence
confidence_rationale
```

Ver `PROVENANCE_AND_CONFIDENCE.md`.

## Estado oficial y experimental

Toda fila debe declarar:

```text
official_db_status
experimental_data
resolution_level
resolution_warning
```

Valores:

```text
official_db_status: uncharacterized | annotated_homolog | no_hit | unknown
experimental_data: none | available | unknown
resolution_level: R0 | R1 | R2 | R3
```

Aviso obligatorio si no hay caracterización oficial ni datos experimentales:

```text
Sin caracterización funcional oficial; sin datos experimentales asociados.
```

## Salida

Una fila por familia:

```text
FAM_id
representante
miembros
genomas
clusters
scores
total
nivel
clase
evidencia
límites
```

## Regla

> **La matriz identifica familias y prioriza; no nombra funciones. La función requiere ensayo.**

---

_Última modificación: 2026-11-26._
