# Catálogo SQLite (derivado)

> **Última modificación:** 2026-11-27
> **Qué es:** un prototipo de catálogo local para consultar tablas de evidencia
> sin recorrer `data/` con globs.
> **Regla:** los TSV siguen siendo la fuente de verdad; `data/catalog/catalog.sqlite`
> es una caché derivada y reconstruible. No se versiona.

## Por qué

```text
data/ + results/    ~109.000 archivos, ~47 GB
formatos            TSV, JSON, PDB, Parquet, NPZ...
```

Buscar un bolsillo o una brecha recorre directorios. El catálogo indexa las
tablas que más se consultan y responde en milisegundos.

## Uso

```bash
python tools/catalog/build_catalog.py
python tools/catalog/build_catalog.py --benchmark
```

Salida: `data/catalog/catalog.sqlite` (ignorado por git).

## Qué indexa

| tabla | origen | filas |
|---|---|---:|
| `source` | `provenance/sources.tsv` | 35 |
| `pocket` | `data/sigma/structures/pocket_candidates_enriched.tsv` | 12.372 |
| `pocket_metal` | `data/sigma/structures/pocket_metal_curated.tsv` | 12.371 |
| `pocket_metal_pred` | `.../pocket_metal_predictions_by_pocket.tsv` | 423 |
| `pocket_allostery` | `.../pocket_allosteric_prior.tsv` | 1.767 |
| `gap_evidence` | `data/metabolism/evidence/gap_evidence.tsv` | 500 |
| `protein_cost_species` | `data/sigma/protein_cost/protein_cost_by_species.tsv` | 401 |

## Benchmark del prototipo

```text
construcción: 1,72 s, 5,6 MB
pocket por accession: 5,70 ms
metal por etiqueta:   6,36 ms
brechas por estado:   0,44 ms
coste por genoma:     0,15 ms
```

No es una comparación formal contra globs, pero muestra que el índice pesa
poco y responde rápido.

## Cuándo dar el salto a DuckDB

SQLite basta para la GUI y para consultas por clave. Si se necesitan joins
analíticos grandes (por ejemplo, 1,34 M proteínas × 12 k bolsillos × 500
brechas) o leer Parquet sin cargarlo, usar **DuckDB** sobre los mismos TSV o
sobre Parquet. No se necesita un servidor Postgres para una app local.

## Lo que no hace

- No reemplaza los archivos ni decide por ti qué tabla es canónica.
- No valida la procedencia de cada fila; para eso está
  `tools/provenance/check_sources.py` y el contrato de `provenance/README.md`.
- No se versiona: se reconstruye.
