# Índice de documentación sigma

## Fuente de verdad

1. `SIGMA_SPEC.md` — especificación normativa.
2. `SIGMA_STRATEGIES.md` — experimentos y límites.
3. `SIGMA_INVENTORY.md` — inventario por especie.
4. `SIGMA_KMER_CALIBRATOR.md` — calibrador k-mer.
5. `SIGMA_GOLD.md` — gold y procedencia.
6. `SIGMA_BENCHMARK.md` — benchmark.
7. `SIGMA_400_PLAN.md` — escala a 400.
8. `SIGMA_META_CLASSIFICATION.md` — etiquetas anidadas gen/operón/sigma.
9. `LABELS_MODULE.md` — módulo de etiquetas y su contrato.
10. `../literatura/literatura_sigma.md` — índice bibliográfico.

## Documentos históricos

Los 23 documentos de la fase anterior (handoffs, auditorías, experimentos y
planes cerrados) se movieron a
[`docs/archivo/sigma/`](archivo/sigma/) para que no compitan con la
especificación vigente. Siguen accesibles para trazabilidad, pero no son fuente
de verdad.

Quedan en `docs/` como detalle de consulta:

```text
SIGMA_MODULE.md   cómo se calcula la asignación sigma
SIGMA_SET.md      conjunto y conteos de referencia
```

## Regla

Si dos documentos se contradicen:

```text
SIGMA_SPEC.md gana.
Si el dato es experimental, SIGMA_STRATEGIES.md.
Si es gold/procedencia, SIGMA_GOLD.md.
Si es literatura, `../literatura/literatura_sigma.md`.
```

---

_Última modificación: 2026-11-26._
