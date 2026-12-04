# Cobertura real de `curated_pathways`

> **Última modificación:** 2026-11-29
> **Genoma:** `GCF_000010305.1_ASM1030v1`
> **Método:** plantillas P1/P2/P3 + EC/Rhea + DIAMOND/RBH.
> **No es gold:** cobertura de pasos, no F1 universal.

## Resultado

```text
9 rutas
17 pasos
12 complete
 5 no_homolog
coverage_fraction 0.7059
estado partial
```

Rutas completas:

```text
map00260  Glycine, serine and threonine metabolism
map00670  One carbon pool by folate
map00740  Riboflavin metabolism
map00760  Nicotinate and nicotinamide metabolism
map00780  Biotin metabolism
```

Rutas parciales:

```text
map00340  Histidine metabolism
map00770  Pantothenate and CoA biosynthesis
```

Rutas sin homólogo:

```text
map00300  Lysine biosynthesis
map00620  Pyruvate metabolism
```

## Lectura

- `complete` significa que **hay evidencia para todos los pasos de la
  plantilla**, no que la ruta funcione in vivo.
- `partial` no es ruta funcional.
- `no_homolog` no prueba ausencia: puede ser gen divergente, no anotado o
  ausente de la base.
- La plantilla no declara taxón; se escribe `taxon_not_annotated`.

## Salida

```text
data/metabolism/curated_pathways/<genoma>/curated_pathways.tsv
data/metabolism/curated_pathways/<genoma>/pathway_summary.tsv
data/metabolism/curated_pathways/<genoma>/run.json
```

## Regla autopoiética

```text
curated_pathways prioriza vacíos
no rellena vacíos
no copia K-12
no convierte partial en ruta funcional
```
