# Corrida tentativa de la pipeline

## Qué se hizo

Aplicar Tier 0–1 sobre los **1.383 clusters estructurales** actuales usando solo caché:

- P2Rank existente;
- EnzyMM/M-CSA existente;
- sitios activos existentes;
- taxonomía y clustering existentes.

No se recalculó P2Rank, Foldseek, clusters ni genomas.

## Cobertura de evidencia

| evidencia | cobertura |
|---|---:|
| P2Rank con directorio | 1.819 / 2.223 |
| P2Rank con bolsillos en tabla | 1.468 / 2.223 |
| Sin P2Rank | 404 |
| M-CSA/EnzyMM cache | 1.440 |
| Actuales con salida EnzyMM | 186 |
| Actuales con hit M-CSA | **30** |
| AlphaFill actual | **0** |
| Sitios activos actuales | **0** |

A nivel de clusters:

- 978 clusters tienen al menos un P2Rank;
- 22 clusters tienen al menos un hit M-CSA;
- 0 clusters tienen sitios activos;
- 399 clusters no tienen P2Rank ni M-CSA.

## Tiers

| tier | clusters |
|---|---:|
| A_deep | **5** |
| B_review | **4** |
| C_watch | **25** |
| D_archive | **1.349** |

![Tiers](../data/metabolism/clustering/figures/tentative_tiers.png)

## Tier A

| cluster | miembros | genomas | filos | P2Rank | M-CSA | lectura |
|---|---:|---:|---:|---:|---:|---|
| O07609 | 49 | 38 | 17 | 23 | 5 | sugar epimerase/YhfK |
| Q49WV8 | 32 | 28 | 18 | 32 | 0 | N-acetiltransferasa |
| P9WG84 | 30 | 27 | 16 | 27 | 0 | MFS |
| Q04835 | 25 | 22 | 16 | 5 | 0 | membrana |
| P96688 | 24 | 22 | 15 | 11 | 4 | carboxilesterasa |

## Tier B

| cluster | miembros | genomas | filos | P2Rank | M-CSA | lectura |
|---|---:|---:|---:|---:|---:|---|
| P9WLY8 | 20 | 19 | 14 | 12 | 1 | desconocida |
| P47306 | 16 | 15 | 12 | 4 | 0 | glicosiltransferasa |
| P0ACR7 | 19 | 16 | 8 | 5 | 0 | HTH |
| Q57597 | 13 | 13 | 10 | 4 | 1 | desconocida |

## Lectura

- Solo 5 clusters pasan a **A** con la evidencia actual.
- 22 clusters tienen M-CSA, pero muchos son de un solo miembro.
- AlphaFill y sitios activos **no cubren** las estructuras actuales; no se usaron.
- El resto queda en archivo/watch, no porque no importe, sino porque falta evidencia.

## Límites

- 347 cortas sin plegar.
- 169 largas.
- P2Rank: 404 sin cálculo.
- M-CSA: mayoría sin hit o sin cache.
- AlphaFill: 0 actuales.
- Sin validación experimental.

## Salidas

```text
TENTATIVE_PIPELINE.tsv
TENTATIVE_TOP20.tsv
figures/tentative_tiers.png
```

## Regla

> **Tier A no significa función confirmada. Significa “merece el siguiente gasto computacional”.**


## Procedencia y confianza

Cada fila declara:

```text
db_evidence_sources
predicted_evidence_sources
provenance_class
structure_origin
structure_confidence
annotation_confidence
overall_confidence
confidence_rationale
```

Ejemplo O07609:

```text
db: UniProt;RefSeq
pred: ESMFold;Foldseek;P2Rank;EnzyMM/M-CSA
provenance: mixed
structure: ESMFold, high
annotation: low
overall: medium
```

## Aviso

Todas las filas son `experimental_data=none` y llevan:

```text
Sin caracterización funcional oficial; sin datos experimentales asociados.
```

---

_Última modificación: 2026-11-26._
