# Cierre independiente por autoregulación de motivo

> **Última modificación:** 2026-11-30

## Caso

```text
genoma: ecoli_k12
TF: LexA
gen: lexA
operón: ecoli_k12:NC_000913.3:4257115:+
```

## Método

1. Se construye una PWM con los sitios LexA de PRODORIC.
2. Se escanea el promotor upstream del gen lexA.
3. Se calcula un p-valor empírico por shuffles.
4. Si el sitio es significativo, se escribe:

```text
tf_operon   = motif
operon_gene = structural
gene_tf     = structural
```

5. `closure_audit` audita el ciclo.

## Resultado

```text
mejor sitio: CTGTATATACTCACAG
score:       8,653
p:           0,0078
shuffles:    5.000
```

```text
loop_id: rc:LexA:motif_autoreg
status:  closed_independent
signo:   -
```

## Límite

La PWM se construyó con sitios PRODORIC. Por tanto:

```text
la arista TF→operón es de motivo, no documentada
pero no es independiente de la fuente curada
```

No es validación experimental.

## Reproducir

```bash
python tools/regulation/motif_autoreg_closure.py \
  --tf LexA --gene lexA --genome ecoli_k12
```

Salida:

```text
out/motif_autoreg_cycles/regulatory_cycles/ecoli_k12/
out/motif_autoreg_cycles/closure_audit/ecoli_k12/
```

## Créditos

- PRODORIC: sitios LexA.
- `closure_audit`: auditoría de aristas.
- Créditos completos: [`CREDITOS.md`](../CREDITOS.md).
