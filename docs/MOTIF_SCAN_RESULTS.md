# Escaneo de motivos en promotores de E. coli

## Resultado

```text
promotores: 2544
hits: 6263
promotores con al menos un hit: 2509
```

Por TF:

| TF | hits |
|---|---:|
| CytR | 2369 |
| GalR | 2136 |
| GntR | 1756 |
| Zur | 1 |
| LacI | 1 |

Por tipo:

```text
PWM: 6261
exact: 2
```

## Hits exactos

| TF | operón | secuencia | score |
|---|---|---|---:|
| LacI | `ecoli_k12:NC_000913.3:366428:-` | `AATTGTTATCCGCTCACAATT` | 21 |
| Zur | `ecoli_k12:NC_000913.3:1942662:+` | `ATGAGAAGTGTGATATTATAACATTTCATGACT` | 33 |

LacI cae en la región de `lacI`, consistente con el operador.
Zur cae en una región candidata; requiere revisión.

## Lectura

- Las PWMs de CytR/GalR/GntR generan miles de candidatos.
- No hay umbral calibrado; `score` es PWM, no probabilidad.
- Un hit de PWM no prueba regulación.
- Los hits exactos son más fuertes, pero siguen siendo una coincidencia de secuencia.

## Límite

- Solo E. coli K-12.
- Solo 3 PWMs + 2 exactas.
- No se cruzó aún con pockets de la misma proteína.
- No se usó conservación ni contexto de operón.
- No es calibración.

## Uso

- priorizar promotores para revisión;
- cruzar con pockets DNA-binding;
- alimentar circuitos solo como evidencia, nunca como arista confirmada.

## Archivo

```text
data/benchmark/structural_filters/v4/run/motif_hits_ecoli.tsv
```

## Corrección de anclaje (2026-11-27)

Se corrigió el ancla de hebra negativa en `33_scan_tf_motifs.py`:
`operons.end` en vez de `operons.start`.

Archivo corregido:

```text
motif_hits_ecoli_fixed.tsv
```

Resultado:

```text
6581 hits
2528 promotores
CytR 2450
GalR 2226
GntR 1902
Zur 2 (duplicado por promotores solapados)
LacI 1
```

Contexto corregido:

```text
959 hits strong
hebra +: mediana |dist TSS| 80,5 pb
hebra -: mediana |dist TSS| 79 pb
```

Antes de la corrección, la hebra negativa tenía mediana 1.114 pb.

---

_Última modificación: 2026-11-27._
