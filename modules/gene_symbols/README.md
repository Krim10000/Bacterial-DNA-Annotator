# Símbolos de genes desde GFF local

> **Última modificación:** 2026-11-30

> **Módulo:** `gene_symbols` · **Alcance:** especie activa · **Estado:** experimental
> **Qué produce:** una tabla que copia `gene_name`/`product` desde un GFF local
> cuando `genes.tsv` trae `cds_*` o `hypothetical`.

## Qué hace y qué no

Hace un **join** entre:

- `regulation/<genoma>/genes.tsv`;
- un GFF local de referencia (`reference_genomes/`) o ab initio
  (`annotations_ab_initio/`).

Usa, en este orden:

1. `locus_tag`/`ID`;
2. solape de coordenadas;
3. misma hebra, si se exige.

**No infiere función desde la secuencia.** Solo copia símbolos que ya están en
la anotación local. Si no hay GFF, conserva lo existente y marca el resto.

## Por qué existe

En varias especies `genes.tsv` tiene:

```text
gene_id=cds_1900  locus_tag=cds_1900  gene_name=""  product=hypothetical protein
```

pero el GFF local sí tiene:

```text
gene=gyrB; locus_tag=AT689_RS09790; product=DNA gyrase subunit B
```

El pipeline que construyó `genes.tsv` no hizo ese merge. Este módulo lo hace
sin modificar los datos originales.

## Entradas

| Entrada | Ruta |
|---|---|
| genes | `regulation/<genoma>/genes.tsv` |
| GFF referencia | `reference_genomes/<genoma>/<genoma>_genomic.gff.gz` |
| GFF raw | `raw/<genoma>_genomic.gff.gz` |
| GFF ab initio | `annotations_ab_initio/<genoma>/annotation.gff3` |

No descarga nada.

## Salidas

En `out/gene_symbols/<genoma>/`:

| Archivo | Contenido |
|---|---|
| `gene_symbols.tsv` | una fila por gen: antes/después, fuente, método, estado |
| `summary.json` | conteos y procedencia |

Campos:

```text
genome gene_id locus_tag contig start end strand
gene_name_before gene_name_after
product_before product_after
source method status confidence evidence notes
```

Estados:

| Estado | Significado |
|---|---|
| `kept` | ya tenía nombre; no se reemplazó |
| `recovered` | se copió un símbolo del GFF |
| `unresolved` | no hubo solape suficiente |
| `conflict` | varios símbolos compatibles; no se elige uno |
| `not_checked` | sin GFF/coordenadas |

## Uso

```python
from modules import get
from modules.base import RunContext

mod = get("gene_symbols")
ctx = RunContext(data_root=..., out_root=..., config={})
result = mod.run(ctx, "spneumoniae")
```

Opciones:

| Opción | Default | Uso |
|---|---|---|
| `min_overlap` | 0.50 | fracción del gen cubierta por la feature |
| `require_same_strand` | True | no cruzar hebras opuestas |
| `keep_existing` | True | no reemplazar nombres existentes |
| `max_genes` | 0 | 0 = todos |

## Resultado de prueba

| Genoma | Genes | Recuperados | Sin resolver | Conflictos |
|---|---:|---:|---:|---:|
| *S. pneumoniae* | 2238 | 2123 | 109 | 6 |
| *S. typhimurium* | 4728 | 4471 | 252 | 5 |
| *E. coli* K-12 | 4534 | 0 | 0 | 0 (ya tenía todos) |

En *S. pneumoniae* recuperó `gyrB` y `topA`; en *S. typhimurium*, también.

## Límites

- No demuestra función; copia anotación.
- Un `gene_name` vacío no significa que el gen no exista.
- El solape por coordenadas puede fallar si los contigs o límites no coinciden.
- `conflict` no se resuelve automáticamente.
- No toca `genes.tsv` ni datos originales.

## Pruebas

```bash
python -m pytest tests/test_gene_symbols.py -q
```

## Herramientas y bases de datos

Datos locales; ver [`CREDITOS.md`](../../CREDITOS.md).

## Benchmark

**Estado:** `partial` / sin gold; verifica copia de símbolos desde GFF local.

<!-- auto:contract:start -->

## Contrato del módulo (generado)

> Generado por `tools/modules/docgen.py` a partir de `module.py`, `modules/artifacts.py`, `provenance/sources.tsv` y `benchmarks/registry.tsv`.
> No editar a mano: edita el contrato y ejecuta `python3 tools/modules/docgen.py --write`.

| Campo | Valor |
|---|---|
| `id` | `gene_symbols` |
| `name` | Símbolos de genes desde GFF local |
| `version` | `0.1.0` |
| `scope` | `species` — solo especie activa (genoma/FASTA/proteínas). |
| `modes` | `species` (Especie) |
| `input_kind` | `genome` — id del genoma activo (lo elige la GUI). |
| `deliverable` | `gene_symbols` |
| `experimental` | sí |
| `gpu` | no |

### Entradas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `genes` | `data/regulation/{genome}/genes.tsv` | Genes normalizados con coordenadas, hebra y producto. |

### Salidas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `gene_symbols` | `out/<módulo>/<genoma>/ (id lógico)` | artefacto lógico sin `ArtifactSpec`; deuda declarada en `modules/artifacts.py`. |

- **Principal** (`deliverable`): `gene_symbols`.
- **Carpeta de ejecución**: `out/gene_symbols/<genoma>/` (o `out/gene_symbols/` si la salida no es por genoma).
- **Manifiesto**: cada ejecución deja `run_manifest.json` con el contrato, las opciones, las entradas, las salidas, las métricas y los créditos (ver `modules/store.py`).
- **Deuda de registro**: `gene_symbols` son ids lógicos fuera de `data_root`; ver `docs/MODULE_CONTRACT.md`.

### Créditos

Sin fuentes externas verificables para este módulo. No se inventan créditos: la deuda está documentada en `docs/CREDITS_MODULES.md`.

### Benchmark

| Estado | Dataset | Métrica | Valor | Fuente |
|---|---|---|---|---|
| partial | GFF local | símbolos genes | K-12 corrección de nombres; sin gold | `docs/` |

### GUI

- Autodescubierto en la página **Módulos** (`modules/registry.py`); no hay registro central que editar.
- **4 opciones**: `min_overlap`, `require_same_strand`, `keep_existing`, `max_genes`.
- Botón de ejecución: «Recuperar símbolos desde GFF»; `input_kind=genome`.

### Enlaces

- [`module.py`](module.py) — contrato y ejecución.
- [`docs/MODULE_CONTRACT.md`](../../docs/MODULE_CONTRACT.md) — plantilla y ciclo de vida de un módulo.
- [`docs/MODULE_REGISTRY.md`](../../docs/MODULE_REGISTRY.md) — registro generado (contrato + DAG).
- [`docs/CREDITS_MODULES.md`](../../docs/CREDITS_MODULES.md) — créditos por módulo y cobertura.
- [`provenance/sources.tsv`](../../provenance/sources.tsv) — registro de fuentes.

<!-- auto:contract:end -->
