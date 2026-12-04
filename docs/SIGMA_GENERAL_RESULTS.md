# Resultados de `sigma_general` (K-12)

> **Última modificación:** 2026-11-29
> **Estado:** prototipo con TREEMM; sin gold de sitios.

## Corrida

```text
genoma:    ecoli_k12
operones:  2.544
ventanas:  2.544
TREEMM:    8 clases de motivos
```

## Promotores

```text
known_sigma:  192
novel_treemm:  708
novel_kmer:      0
unresolved:   1.644
```

## `novel_treemm`: 708 filas, 5 clases

Con TREEMM disponible, las filas antes `novel_kmer` se reclasifican:

```text
novel_treemm: 708
novel_kmer:     0
unresolved:  1.644
```

Distribución:

```text
treemm:1   244
treemm:3   163
treemm:4   159
treemm:2   121
treemm:0    21
```

Los 6-mers siguen siendo la evidencia de secuencia, pero `motif_id` ahora es la
clase TREEMM. Sigue sin ser un nombre de sigma: es un motivo descubierto.

## TREEMM

TREEMM produjo 8 clases; se asignaron 5 clases a promotores:

```text
treemm:1   870
treemm:3   639
treemm:4   512
treemm:2   434
treemm:0    89
```

El campo `treemm_motif` conserva la clase. TREEMM no nombra sigma; solo
clasifica motivos.

## Convergencia

```text
A = 93
B = 752
C = 32
D = 1.408
E = 259
```

`A` significa promotor + TFBS cercano; no unión demostrada.

## FIMO

Instalado y probado con un benchmark sintético:

```text
precision 0,971
recall    1,000
0/100 negativas con hit
```

No es un benchmark biológico.

## Límite

No hay gold de sitios para K-12/B. subtilis/PAE. No se reporta F1 de sitios.
