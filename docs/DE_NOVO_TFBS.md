# Descubrimiento de motivos de novo

> **Última modificación:** 2026-11-30

`de_novo_tfbs` publica clases TREEMM por promotor sin usar regulón documentado.

## Flujo

```text
sigma_general
  → promoter_candidates.tsv
  → treemm_motif
  → de_novo_tfbs.tsv
```

## Contrato

```text
genome, operon_id, contig, strand, tss,
window_start, window_end, motif_class,
source, evidence, claim_level, status
```

## Límite

```text
clase de motivo ≠ TF
no asigna nombre
no cierra lazo por sí solo
```

## Siguiente

```text
1. agrupar clases por similitud
2. comparar con PWMs de TF
3. asignar TF solo con evidencia
4. integrar en regulatory_network como motif_operon
```

## Benchmark

`partial` / sin gold de sitios.
