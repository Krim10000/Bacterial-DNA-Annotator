# Catálogo de hipótesis de lazos (evidencia parcial)

> **Última modificación:** 2026-11-30

## Idea

No exige cierre. Publica hipótesis con el nivel de evidencia alcanzado:

```text
topology_only
regulator_missing
role_suspected
multi_evidence
```

Un resultado válido puede ser:

```text
lazo de retroalimentación negativa
TF no identificado
role=repressor_suspected
missing=regulator
```

No se afirma unión ni función in vivo.

## Salida

```text
out/loop_hypothesis_catalog/<genoma>/hypotheses.tsv
```

Columnas:

```text
genome loop_id tf cycle_type topology_status regulator_status
role role_status sign_product support_channels conflict missing status evidence
```

## Control loops

El catálogo incorpora `control_loops` cuando existe:

```text
control_loop_id
control_status
control_suspicion
control_condition
```

K-12:

```text
LacI → control_loop=lac, suspicion=strong_suspicion
TrpR → control_loop=trp, suspicion=strong_suspicion
```

`strong_suspicion` no es cierre.

## K-12

```bash
python tools/regulation/loop_hypothesis_catalog.py \
  --genome ecoli_k12 --include-motif-gaps --write
```

Salida actual:

```text
217 ciclos de regulatory_cycles
+ 3 clases de motivo sin TF
= 220 hipótesis
```

Ejemplos:

```text
AraC     multi_evidence      activador
LacI     role_suspected      represor sospechado
TrpR     role_suspected      represor sospechado
FNR      role_suspected      dual / falta signo
CRP      role_suspected      dual / falta signo
motif:1  regulator_missing   sin TF
motif:3  regulator_missing   sin TF (basR/glaR empatados)
motif:4  regulator_missing   sin TF
```

## LacI

```text
loop_id: rc:LacI:08e646b50c
tf: LacI
topology_status: partial
role: repressor
role_status: suspected_from_prior
sign_product: unknown
support_channels: curated_reference;documented;ortholog_candidate;structural
dna_loop_status: not_checked
dna_loop_evidence: dna_loop:no_evidence
missing: condition_tf;edges;sign
status: strong_suspicion
control_loop_id: lac
control_suspicion: strong_suspicion
```

Aristas:

```text
LacI → lacZYA         documented
lacZYA → lacZ         structural
lacZ → 3.2.1.108      curated_reference
3.2.1.108 → lactose   curated_reference
lactose → LacI        ortholog_candidate / sign unknown
```

Resultado válido:

```text
lazo encontrado
represor LacI identificado
signo del efector no resuelto
loop físico ADN: not_checked (solo O1; O2/O3 no localizados)
```

`dna_loop` se usa como evidencia adicional, no como cierre. Si el módulo devuelve
`candidate`, se reporta `dna_loop:geometry_candidate`; si devuelve `not_checked`,
no se suma como apoyo.

Columnas nuevas:

```text
dna_loop_status
dna_loop_tier
dna_loop_evidence
```

## Regla

```text
parcial ≠ inútil
missing = resultado
```

## Límites

- No descubre ciclos nuevos por sí mismo: usa `regulatory_cycles`.
- Las clases de motivo sin TF se publican como `regulator_missing`.
- El rol `suspected` viene de prior o topología, no de experimento.
- No hay gold; benchmark `partial/no_gold`.

## Herramientas

`regulatory_cycles`, `motif_tf_assignment`, `functional_prior`,
`condition_edges`; ver [`CREDITOS.md`](../CREDITOS.md).
