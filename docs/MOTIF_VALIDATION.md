# Validación de motivos contra RegulonDB

## Método

- Hits de `motif_hits_ecoli.tsv`.
- Interacciones TF→gen de `NetworkRegulatorConfGene.tsv`.
- Gen diana → operón usando `operons.tsv`.
- Evaluación por TF y umbral de PWM.

## Resultado

| TF | dianas conocidas | hits | recall @5 | precision @5 |
|---|---:|---:|---:|---:|
| GntR | 7 | 1756 | 0,857 | 0,003 |
| CytR | 11 | 2369 | 0,909 | 0,004 |
| GalR | 5 | 2136 | 1,000 | 0,002 |
| LacI | 1 | 1 | 0,000 | 0,000 |
| Zur | 5 | 1 | 0,200 | 1,000 |

## Lectura

- Las PWMs **recuperan** varias dianas conocidas.
- Pero también generan **miles de falsos positivos**.
- Precision @5 es 0,2–0,4 % para GntR/CytR/GalR.
- Subir el umbral reduce hits, pero también recall.
- LacI exacto cae fuera de la diana conocida; no se puede usar como validación.
- Zur exacto acierta 1/5; insuficiente.

## Conclusión

> **El escaneo PWM no está calibrado. Un hit no es una arista TF→gen.**

Falta:

- ventana posicional respecto a TSS;
- conservación;
- contexto de operón;
- comparación con sitios curados;
- umbral calibrado por TF;
- no usar `score` como probabilidad.

## Estado

- `motif_hits_ecoli.tsv`: candidatos, no regulación.
- `tf_motif_evidence.tsv`: secuencias/PWMs.
- `NetworkRegulatorConfGene.tsv`: validación parcial.
- No se alimenta `circuits` todavía.

## Filtro por distancia al TSS

También probé restringir a ±30/50/100/150 pb.

| TF | maxd | predichos | TP | FP | recall | precision |
|---|---:|---:|---:|---:|---:|---:|
| GntR | 100 | 753 | 3 | 750 | 0,429 | 0,004 |
| CytR | 100 | 1109 | 2 | 1107 | 0,182 | 0,002 |
| GalR | 100 | 993 | 3 | 990 | 0,600 | 0,003 |
| Zur | 100 | 1 | 1 | 0 | 0,200 | 1,000 |

Restringir la ventana **no arregla** la precisión.

Conclusión:

> El problema no es solo la ventana; falta un modelo de especificidad y contexto.
> No se puede usar el PWM como clasificador de operadores todavía.

## ¿Se evaluó todo el genoma?

No.

El escaneo usa:

```text
2544 promotores de operones
1677 consensus
 867 unresolved
ventana +/-250 pb
```

No usa:

- todos los espacios intergénicos;
- todo el genoma;
- ambas hebras de cada región no promotora.

## Control de fondo

Script:

```text
scripts/structure/34_motif_background.py
```

300 ventanas genómicas aleatorias de 500 pb:

```text
592 hits
GntR 149
CytR 228
GalR 215
```

Densidad:

```text
fondo:     1,97 hits/ventana
promotores: 2,46 hits/promotor
```

Hay un enriquecimiento leve, pero no especificidad.

## Conclusión

> El escaneo actual es **solo de promotores**, no de todo el genoma. El fondo genómico confirma que el PWM crudo no distingue bien.

Falta:

- escanear todos los interespacios;
- usar hebras y posición/TSS;
- conservación;
- contexto de operón;
- umbral por TF.

## Corrección de anclaje

Con `motif_hits_ecoli_fixed.tsv`:

| TF | mejor umbral | TP/FP/FN | precision | recall |
|---|---:|---|---:|---:|
| GntR | 21,0 | 2/0/5 | 1,000 | 0,286 |
| CytR | 17,5 | 2/5/9 | 0,286 | 0,182 |
| GalR | 20,5 | 2/0/3 | 1,000 | 0,400 |
| LacI | 21 | 1/0/0 | 1,000 | 1,000 |
| Zur | 33 | 2/0/3 | 1,000 | 0,400 |

LacI y Zur siguen siendo n=1 y 5 dianas; GntR/CytR/GalR tienen 5–11.
No calibrado; el F1 es in-sample y el fondo no es negativo limpio.

---

_Última modificación: 2026-11-27._
