# Autopoiesis con GO y rutas curadas

> **Última modificación:** 2026-11-29

## Flujo

```text
nuevo proteoma
├─ go_orthology
│   └─ GO transferida con ISS/IEA, taxón fuente, identidad y cobertura
└─ curated_pathways
    └─ estado por paso (complete/partial/no_homolog/not_checked)

autopoietic_gap_score
  → prioriza capas (límite, información, energía, cofactor)
  → usa la cobertura curada como contexto
  → NO cierra la brecha
```

## Uso correcto

```text
¿La ruta curada tiene evidencia para este paso?
  no  → no_homolog/not_checked; no inventar
  sí  → hipótesis de cierre
¿La GO transferida apoya la función?
  sí  → evidencia ISS/IEA, no curada local
¿La capa es límite/información/energía/cofactor?
  sí  → alta prioridad autopoiética
```

## Prohibiciones

```text
no gap filling automático
no copiar K-12
no llamar complete a una ruta funcional
no llamar curada a una GO transferida
no usar no_homolog como ausencia
```

## Resultados actuales

Ver:

- [`GO_ORTHOLOGY_COVERAGE.md`](GO_ORTHOLOGY_COVERAGE.md)
- [`CURATED_PATHWAYS_COVERAGE.md`](CURATED_PATHWAYS_COVERAGE.md)

## Límite

No hay gold universal de GO ni de rutas para los 400. La cobertura no es F1.

## Reconstrucción y conservación

Ver [`RECONSTRUCTION_FROM_DNA.md`](RECONSTRUCTION_FROM_DNA.md):
GO es pista, no cierre; conservación de materia; faltantes explícitos.
