# Fase 1 de efectores

> **Última modificación:** 2026-11-29
> **Objetivo:** separar evidencia curada, ortología, contexto y consenso.

## Módulos

```text
effector_curated
effector_orthology
effector_context
effector_consensus
```

## Contrato canónico

```text
genome, tf, reference_tf, organism, source_taxon,
effector, effector_type, ion, condition, sign, mechanism,
source, pmid, identity, coverage, evalue,
evidence, claim_level, status, n_sources, sources, conflict
```

## Prioridad del consenso

```text
curated_reference
> ortholog_candidate
> context_candidate
> structural_candidate
```

No se borran fuentes: se conserva `sources` y `conflict`.

## Estados

```text
curated_reference
ortholog_candidate
context_candidate
structural_candidate
consensus
conflict
no_data
not_checked
```

## Regla

```text
efector curado en otra especie ≠ efector local
ortólogo ≠ función idéntica
contexto de ruta ≠ efector
consenso ≠ demostración experimental
```

## Sin gold

No hay gold universal de TF→efector. El benchmark es `partial`/`no_gold`.
