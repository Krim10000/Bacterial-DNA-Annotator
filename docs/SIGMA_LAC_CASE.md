# Por qué lacZYA recibe sigma32 unresolved

> **Última modificación:** 2026-11-28
> **Pregunta:** ¿por qué el escaneo PWM no distingue lac?
> **Respuesta:** porque sigma32 y sigma70 quedan empatados. Para K-12 se usa
> después el promotor **curado** de RegulonDB (`lacZp1`, sigma70); el PWM no se
> fuerza.

## Fila actual

```text
operon_label: lacZYA
sigma:        sigma32
sigma_status: ambiguous
status:       unresolved
confidence:   low
pvalue:       0.10945
zscore:       1.271
spacer:       16
dist_to_start: 111
```

## Alternativas del escaneo

| sigma | score | p-value | z | spacer |
|---|---:|---:|---:|---:|
| sigma32 | 10.858 | 0.109 | 1.271 | 16 |
| sigma70 | 9.680 | 0.109 | 1.239 | 18 |
| sigma54 | 7.693 | 0.189 | 0.834 | 11 |

La diferencia entre sigma32 y sigma70 es **0.032**. No es un margen
significativo; ambos quedan por encima de p=0.05 y el pipeline marca
`ambiguous`.

## Por qué el PWM solo no elige

- El PWM no distingue sigma32 de sigma70.
- El inventario de sigma sí tiene `rpoD` y `rpoH`, pero no decide qué promotor
  usa este operón.
- Sin promotor curado, la frase debe quedar en “sigma32/sigma70 (ambiguous)”.
- No se cambia `sigma_promoters.tsv`; la ambigüedad se conserva.

## Resolución por promotor curado

RegulonDB GT tiene `lacZp1` con:

```text
sigma: sigma70
TSS:   366343
promoter: lacZp1
```

`control_loops` usa ese promotor curado para K-12 y reporta:

```text
sigma70 (documented, RegulonDB GT lacZp1)
```

El escaneo PWM sigue siendo ambiguo; no se cambió el dato de `sigma_promoters`.

Si no hubiera promotor curado, la frase debe decir “sigma32/sigma70
(ambiguous)” y no elegir uno.

## Para otros genomas

1. TSS/RNA-seq del organismo.
2. Promotor curado con coordenada.
3. PWM específico con mejor separación.
4. Revisar la ventana/seed y el inicio de operón.

## Uso en control_loops

Para K-12, `control_loops` usa el promotor curado y dice:

```text
sigma70 (documented, RegulonDB GT lacZp1)
```

Si no hay promotor curado, la frase debe decir:

```text
sigma32/sigma70 (ambiguous)
```

No se declara sigma32 como hecho solo por el PWM.
