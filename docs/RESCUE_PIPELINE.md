# Pipeline de rescate para casos negativos

> **Última modificación:** 2026-11-28
> **Qué es:** diseño de una capa futura para convertir “no encontrado” en
> hipótesis priorizadas y experimentos sugeridos.
> **No es:** una promesa de función, reacción o cierre.

## Principio

Un negativo no es “no existe”. Es:

```text
no hay gen detectado
no hay homólogo fuerte
no hay dominio
no hay transporte resuelto
no hay dirección
no hay efector
no hay estructura
```

El rescate debe decir **qué evidencia falta** y **qué experimento la resolvería**.

## Dos clases de negativos

| Clase | Ejemplo | Rescate |
|---|---|---|
| brecha de reacción | falta enzima para un metabolito | familia/EC, homología lejana, dominio, transporte |
| brecha de control | TF sin sitio/efector | PWM, familia DBD, contexto, efector, estructura |
| brecha de complejo | subunidad faltante | vecindad, homología, complejo parcial |
| brecha de función | gen hipotético | dominio, estructura, contexto, no homología sola |

## Pipeline propuesto

```text
1. recolectar negativos
2. agrupar por reacción/EC, familia, operón, ruta
3. generar hipótesis de rescate
4. puntuar plausibilidad
5. proponer experimento
6. marcar estado (no confirmado)
```

## Hipótesis de rescate

Para una brecha metabólica:

- enzima homóloga divergente;
- enzima multifuncional;
- ruta alternativa;
- transportador/importación;
- reacción espontánea;
- dependencia de hospedador/comunidad (Black Queen).

Para control:

- TF de la misma familia DBD;
- sitio PWM degenerado;
- regulación indirecta;
- efector desconocido;
- sigma alternativo;
- ARN regulatorio.

## Puntuación

No un score único. Vector:

```text
homology
domain
operon_context
pathway_context
structure
effector
direction
```

Salida:

```text
hypothesis_id
negative_id
route
evidence
plausibility
missing_evidence
suggested_experiment
status = hypothesis
```

## Experimentos sugeridos

Sin inventar resultados:

- clonar/gen complamento;
- ensayo enzimático con sustrato propuesto;
- transporte marcado;
- mutante/deleción;
- RNA-seq/TSS;
- EMSA/SPR para TF–DNA;
- ITC/DSF para efector–TF;
- estructura + mutagénesis.

## Regla

```text
hipótesis ≠ cierre
plausibilidad ≠ confirmación
```

El pipeline de rescate propone; no valida.

## Herramientas que ya lo hacen

Antes de implementar, revisar
[`EXTERNAL_CONTROL_RESCUE_TOOLS.md`](EXTERNAL_CONTROL_RESCUE_TOOLS.md):
GapMind, gapseq, CarveMe, Abasy Atlas, RegPrecise/RegPredict, DOOR/Operon-mapper.

## Conexión

- [`GAP_TARGET_GENE.md`](GAP_TARGET_GENE.md)
- [`GAP_OPERON_COMPLEX_CONTEXT.md`](GAP_OPERON_COMPLEX_CONTEXT.md)
- [`AUTOPOIESIS.md`](AUTOPOIESIS.md)
- [`CONTROL_LOOPS_SCHEMA.md`](CONTROL_LOOPS_SCHEMA.md)
- [`STRUCTURE_RECOVERY.md`](STRUCTURE_RECOVERY.md)
