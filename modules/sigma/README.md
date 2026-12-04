# Sigmas y promotores (`sigma`)

> **Última modificación:** 2026-11-27
> **Tipo:** módulo GUI · **Orden:** 35 · **Categoría:** regulación
> **Estado:** experimental (v1.0.0) · CPU, sin GPU, sin descargas
> **Fuente de verdad del comportamiento:** [`module.py`](module.py) y
> `scripts/sigma/sigma_annotator.py`.

## Qué hace

Para cada operón de un genoma, asigna el factor sigma más probable de su
promotor combinando: PWM de −35/−10 (o −24/−12 para σ54), arquitectura y
espaciador, p-valor empírico contra un fondo de ventanas aleatorias, inventario
de factores sigma del genoma, contexto funcional del operón y expresión
opcional. También anota el inventario de genes sigma.

Cada fila conserva la evidencia, el paso que la produjo y la confianza. El
resultado es una **hipótesis priorizada**, no una confirmación experimental.

## Entradas

| Entrada | Ruta | Uso |
|---|---|---|
| Genes | `data/regulation/<genoma>/genes.tsv` | coordenadas y producto |
| Operones | `data/regulation/<genoma>/operons.tsv` | unidad a anotar |
| Genes del operón | `data/regulation/<genoma>/operon_genes.tsv` | primer gen y contexto |
| Inventario sigma | `data/regulation/<genoma>/regulators_inventory.tsv` | factores del genoma |
| PWMs sigma | `data/regulondb/gt/promoter_pwms.tsv` | σ24/28/32/38/54/70 (K-12) |
| PWMs DBTBS | `data/dbtbs/promoter_pwms_subtilis_all.tsv` | solo *B. subtilis* |
| Secuencia | `genes_meta.json`, GBFF o `data/annotations/` | ventana del promotor |
| Expresión (opcional) | `data/expression/<genoma>.tsv` | evidencia adicional |
| Calibrador k-mer (opcional) | `webapp/sigma_models/subtilis_kmer.json` | solo *B. subtilis* |

## Salidas

Escribe en `out/sigma/<genoma>/`:

| Archivo | Contenido |
|---|---|
| `sigma_factors.tsv` | una fila por factor sigma del inventario |
| `sigma_promoters.tsv` | una fila por operón, con sigma, z, p, margen, alternativas y evidencia |
| `sigma_summary.json` | conteos, cobertura, parámetros y hash |
| `sigma_report.md` | informe legible con los top promotores |

## Herramientas y bases de datos

| Recurso | Uso | Licencia | Crédito |
|---|---|---|---|
| **RegulonDB** | PWMs de sigma y TSS de K-12 | uso académico, no comercial | [Tierrafría et al. 2022](https://doi.org/10.1093/nar/gkab1050) |
| **DBTBS** | PWMs de *B. subtilis* | uso académico; registro | [DBTBS](http://dbtbs.hgc.jp/) |
| **Pfam / HMMER** | inventario de dominios sigma | CC0 / BSD-3-Clause | [Mistry et al. 2021](https://doi.org/10.1093/nar/gkaa913) |
| **DIAMOND** | agrupación global por ortólogo (`20_group_sigma.py`) | GPL-3.0 | [Buchfink et al. 2021](https://doi.org/10.1038/s41592-021-01101-x) |
| **NumPy** | puntaje PWM y fondo nulo | BSD-3-Clause | [NumPy](https://numpy.org/) |

## Cómo se ejecuta

```bash
# GUI: Módulos → Sigmas y promotores → Anotar sigmas
python -m modules --selftest sigma
python scripts/sigma/10_annotate_sigma.py --genome ecoli_k12
python scripts/sigma/10_annotate_sigma.py --all --jobs 8
python scripts/sigma/20_group_sigma.py --all --threads 8
```

## Opciones

| Opción | Default | Qué controla |
|---|---|---|
| `window` | `180` | ventana aguas arriba del primer gen (nt) |
| `null_windows` | `250` | tamaño del fondo para el p-valor empírico |
| `seed` | `17` | semilla del fondo |
| `max_p` | `0.05` | p-valor máximo |
| `min_z` | `2.0` | z mínimo |
| `min_margin` | `1.0` | margen mínimo entre el primer y segundo sigma |
| `use_expression` | `true` | usa expresión si existe; no falla si falta |
| `pwm_file` | vacío | PWM específica; vacío usa la de K-12 |
| `policy` | `argmax` | `argmax` o `two_stage` (exige margen sobre σ70) |
| `policy_delta` | `1.0` | margen de `two_stage` |
| `kmer_model` | vacío | calibrador k-mer; *B. subtilis* usa el incluido |
| `kmer_threshold` | `0.6` | probabilidad mínima para que decida el k-mer |
| `label_bonus` | `0.0` | suma a z si el operón tiene la etiqueta esperada |

## Límites

- `sospecha_fuerte` no es confirmación experimental.
- La expresión es opcional; sin tabla se declara `not_available`.
- σ54 se escanea con geometría −24/−12, no −35/−10.
- La agrupación por ortólogo es global y manual (`20_group_sigma.py`).
- Gold K-12: top-1 57,0 % (la mayoría trivial es 62,6 %); top-3 90,2 %. No es
  validación independiente: úsese como hipótesis priorizada.
- La PWM de K-12 no debe aplicarse sin más a otra especie; para *B. subtilis*
  se usa DBTBS.

## Benchmark

**Estado:** `partial` · **Dataset:** RegulonDB K-12 · **Métrica:** TSS top-1 / top-3 · **Valor:** 52,22 % / 87,69 %.

Fuente: [`docs/SIGMA_BENCHMARK.md`](../../docs/SIGMA_BENCHMARK.md). Registro: [`benchmarks/registry.tsv`](../../benchmarks/registry.tsv).

## Documentación relacionada

- [Módulo sigma (detalle)](../../docs/SIGMA_MODULE.md)
- [Literatura sigma](../../literatura/literatura_sigma.md)
- [Conjunto sigma](../../docs/SIGMA_SET.md)
- [Módulos](../README.md)
- [Créditos](../../CREDITOS.md)

<!-- auto:contract:start -->

## Contrato del módulo (generado)

> Generado por `tools/modules/docgen.py` a partir de `module.py`, `modules/artifacts.py`, `provenance/sources.tsv` y `benchmarks/registry.tsv`.
> No editar a mano: edita el contrato y ejecuta `python3 tools/modules/docgen.py --write`.

| Campo | Valor |
|---|---|
| `id` | `sigma` |
| `name` | Factores sigma y promotores |
| `version` | `1.0.0` |
| `scope` | `reference_species` — especie activa + referencia/modelo externo. |
| `modes` | `species` (Especie) |
| `input_kind` | `genome` — id del genoma activo (lo elige la GUI). |
| `deliverable` | `sigma_promoters` |
| `experimental` | sí |
| `gpu` | no |

### Entradas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `genes` | `data/regulation/{genome}/genes.tsv` | Genes normalizados con coordenadas, hebra y producto. |
| `operons` | `data/regulation/{genome}/operons.tsv` | Operones por reglas deterministas. |
| `promoters` | `data/regulation/{genome}/promoters.tsv` | Promotores anotados por genoma. |
| `labels` | `data/labels/{genome}/operon_labels.tsv` | Etiquetas de proceso por gen/operón. |
| `regulondb_pwms` | `data/regulondb/gt/promoter_pwms.tsv` | PWMs curadas de RegulonDB usadas como prior por sigma. |
| `expression` | `data/expression/{genome}.tsv` | Expresión opcional para sigma; si falta se declara. |
| `dbtbs_pwms` | `data/dbtbs/promoter_pwms_subtilis_all.tsv` | PWMs de DBTBS para B. subtilis; opcional. |

### Salidas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `sigma_promoters` | `data/sigma/{genome}/sigma_promoters.tsv` | Promotores sigma-dependientes y factor asignado. |
| `sigma_factors` | `out/<módulo>/<genoma>/ (id lógico)` | artefacto lógico sin `ArtifactSpec`; deuda declarada en `modules/artifacts.py`. |

- **Principal** (`deliverable`): `sigma_promoters`.
- **Carpeta de ejecución**: `out/sigma/<genoma>/` (o `out/sigma/` si la salida no es por genoma).
- **Manifiesto**: cada ejecución deja `run_manifest.json` con el contrato, las opciones, las entradas, las salidas, las métricas y los créditos (ver `modules/store.py`).
- **Deuda de registro**: `sigma_factors` son ids lógicos fuera de `data_root`; ver `docs/MODULE_CONTRACT.md`.

### Créditos

- **DBTBS** (`SRC:dbtbs`) — PWMs y operones curados (decorador `@credit`) · [http://dbtbs.hgc.jp/](http://dbtbs.hgc.jp/)
- **DIAMOND** (`SRC:diamond`) — dominios y homología (decorador `@credit`) · [https://github.com/bbuchfink/diamond](https://github.com/bbuchfink/diamond)
- **HMMER** (`SRC:hmmer`) — dominios y homología (decorador `@credit`) · [http://hmmer.org/](http://hmmer.org/)
- **Pfam / InterPro** (`SRC:pfam`) — dominios y homología (decorador `@credit`) · [https://www.ebi.ac.uk/interpro/](https://www.ebi.ac.uk/interpro/)
- **RegulonDB** (`SRC:regulondb`) — PWMs y operones curados (decorador `@credit`) · [https://regulondb.ccg.unam.mx/](https://regulondb.ccg.unam.mx/)
- **BSGatlas** (`SRC:bsgatlas`) (registro de procedencia) · [https://bsgatlas.raikowski.com/](https://bsgatlas.raikowski.com/)
- **MEME Suite / FIMO** (`SRC:meme_suite`) (registro de procedencia) · [https://meme-suite.org/](https://meme-suite.org/)
- **TREEMM** (`SRC:treemm`) (registro de procedencia) · [http://genome.jouy.inra.fr/~pnicolas/treemm/](http://genome.jouy.inra.fr/~pnicolas/treemm/)

### Benchmark

| Estado | Dataset | Métrica | Valor | Fuente |
|---|---|---|---|---|
| partial | RegulonDB K-12 | TSS top-1 / top-3 | 52,22 % / 87,69 % | `docs/SIGMA_BENCHMARK.md` |

### GUI

- Autodescubierto en la página **Módulos** (`modules/registry.py`); no hay registro central que editar.
- **13 opciones**: `window`, `null_windows`, `seed`, `max_p`, `min_z`, `min_margin`, `use_expression`, `pwm_file`, `policy`, `policy_delta`, `kmer_model`, `kmer_threshold`, `label_bonus`.
- Botón de ejecución: «Anotar sigmas»; `input_kind=genome`.

### Enlaces

- [`module.py`](module.py) — contrato y ejecución.
- [`docs/MODULE_CONTRACT.md`](../../docs/MODULE_CONTRACT.md) — plantilla y ciclo de vida de un módulo.
- [`docs/MODULE_REGISTRY.md`](../../docs/MODULE_REGISTRY.md) — registro generado (contrato + DAG).
- [`docs/CREDITS_MODULES.md`](../../docs/CREDITS_MODULES.md) — créditos por módulo y cobertura.
- [`provenance/sources.tsv`](../../provenance/sources.tsv) — registro de fuentes.

<!-- auto:contract:end -->
