# Regulación y operones (`regulation`)

> **Última modificación:** 2026-11-27
> **Tipo:** módulo GUI · **Orden:** 30 · **Categoría:** regulación
> **Fuente de verdad del comportamiento:** [`module.py`](module.py),
> `webapp/regulation_layer.py` y `scripts/regulation/`.

## Qué hace

Organiza los genes de un genoma en **unidades de transcripción** y añade la
evidencia regulatoria disponible: operones por reglas deterministas, promotores
putativos, horquillas de terminación, fronteras TSS/TTS curadas y sospechas por
cadena metabólica. Es la capa que convierte una bolsa de CDS en un programa
transcripcional.

**Aviso de implementación:** el módulo de la GUI es un **resumen de solo
lectura** de tablas ya calculadas. La construcción completa vive en
`scripts/regulation/` y se ejecuta por CLI. Las opciones (`rules`, `hairpins`,
`suspects`, `tss_tts`) documentan las etapas del pipeline, pero `run()` no las
recalcula.

## Entradas

| Entrada | Ruta | Uso |
|---|---|---|
| Genes | `data/regulation/<genoma>/genes.tsv` | coordenadas, hebra, producto |
| Operones | `data/regulation/<genoma>/operons.tsv` | unidades y fronteras |
| Promotores | `data/regulation/<genoma>/promoters.tsv` | promotor por operón |
| Horquillas | `data/regulation/<genoma>/hairpins.tsv` | terminadores candidatos |
| TSS/TTS | `data/regulation/<genoma>/` | fronteras curadas o de alto rendimiento |
| Sospechas metabólicas | `data/metabolism/operon_suspects.tsv` | genes contiguos que comparten metabolito |

## Salidas

`out/regulation/<genoma>_summary.json`:

```text
genome, genes, operons, promoters, hairpins, tss, tts
```

La construcción CLI escribe, para cada genoma:

```text
data/regulation/<genoma>/genes.tsv
data/regulation/<genoma>/operons.tsv
data/regulation/<genoma>/operon_genes.tsv
data/regulation/<genoma>/promoters.tsv
data/regulation/<genoma>/regulon.tsv
data/regulation/<genoma>/hairpins.tsv
```

## Herramientas y bases de datos

| Recurso | Uso | Licencia | Crédito |
|---|---|---|---|
| **RegulonDB** | operones, TSS, promotores, sigma, TFs de K-12 | uso académico, no comercial | [Tierrafría et al. 2022](https://doi.org/10.1093/nar/gkab1050) |
| **DBTBS** | TSS/promotores de *B. subtilis* | uso académico; registro | [DBTBS](http://dbtbs.hgc.jp/) |
| **BSGatlas** | TSS de alto rendimiento (derivado) | ver licencia del recurso | [BSGatlas](https://bsgatlas.raikowski.com/) |
| **ViennaRNA** | ΔG de horquillas de terminación | licencia propia, Universidad de Viena | [Lorenz et al. 2011](https://doi.org/10.1186/1748-7188-6-26) |
| **DIAMOND** | tabla génica y homólogos | GPL-3.0 | [Buchfink et al. 2021](https://doi.org/10.1038/s41592-021-01101-x) |
| **HMMER / Pfam** | inventario de factores y dominios | BSD-3-Clause / CC0 | [Mistry et al. 2021](https://doi.org/10.1093/nar/gkaa913) |
| **Rhea** | sospechas por cadena metabólica | CC BY 4.0 | [Bansal et al. 2022](https://doi.org/10.1093/nar/gkab1016) |

## Cómo se ejecuta

```bash
# GUI: Módulos → Regulación y operones → Resumir regulación
python -m modules --selftest regulation

# Construcción completa (CLI)
python scripts/regulation/10_build_gene_table.py --all --with-seq
python scripts/regulation/11_predict_operons.py --all
python scripts/regulation/12_promoters_sigma.py --all
python scripts/regulation/13_build_regulon.py --all
python scripts/regulation/14_validate.py
```

## Opciones

| Opción | Default | Etapa que documenta |
|---|---|---|
| `rules` | `true` | operones por reglas deterministas (sin modelo) |
| `hairpins` | `true` | horquillas de terminación con ViennaRNA |
| `suspects` | `true` | sospechas por cadena metabólica |
| `tss_tts` | `true` | fronteras TSS/TTS; el dato curado manda sobre la regla |

## Límites

- Un operón por regla de distancia no demuestra cotranscripción.
- Un promotor putativo por consenso σ70 no es un TSS; no modela sigma
  alternativo, UP-element, −10 extendida ni promotores internos.
- Los terminadores son candidatos por horquilla; terminador ≠ atenuador.
- La cobertura de TSS/TTS curados es desigual: K-12 y *B. subtilis* tienen
  curación; el resto depende de alto rendimiento.
- El módulo GUI no reconstruye: si faltan tablas, solo puede resumir lo que
  exista.

## Benchmark

**Estado:** `partial` · **Dataset:** RegulonDB K-12 · **Métrica:** F1 de operones · **Valor:** 0,798 (gen) / 0,771 (intervalo).

Fuente: [`docs/OPERON_BENCHMARK.md`](../../docs/OPERON_BENCHMARK.md). Registro: [`benchmarks/registry.tsv`](../../benchmarks/registry.tsv).

## Documentación relacionada

- [Interfaz L2](../../docs/L2_INTERFACE.md)
- [Red regulatoria](../../docs/REGULATORY_NETWORK.md)
- [Bordes regulatorios](../../docs/REGULATORY_EDGES.md)
- [Módulos](../README.md)
- [Créditos](../../CREDITOS.md)

<!-- auto:contract:start -->

## Contrato del módulo (generado)

> Generado por `tools/modules/docgen.py` a partir de `module.py`, `modules/artifacts.py`, `provenance/sources.tsv` y `benchmarks/registry.tsv`.
> No editar a mano: edita el contrato y ejecuta `python3 tools/modules/docgen.py --write`.

| Campo | Valor |
|---|---|
| `id` | `regulation` |
| `name` | Regulación y operones |
| `version` | `1.0` |
| `scope` | `species` — solo especie activa (genoma/FASTA/proteínas). |
| `modes` | `species` (Especie) |
| `input_kind` | `genome` — id del genoma activo (lo elige la GUI). |
| `deliverable` | `operons` |
| `experimental` | no |
| `gpu` | no |

### Entradas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `genome` | `data/genomes/{genome}.fna` | FASTA de entrada; lo aporta el usuario y puede no estar en data_root. |

### Salidas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `genes` | `data/regulation/{genome}/genes.tsv` | Genes normalizados con coordenadas, hebra y producto. |
| `operons` | `data/regulation/{genome}/operons.tsv` | Operones por reglas deterministas. |
| `operon_genes` | `data/regulation/{genome}/operon_genes.tsv` | Membresía gen → operón. |
| `promoters` | `data/regulation/{genome}/promoters.tsv` | Promotores anotados por genoma. |

- **Principal** (`deliverable`): `operons`.
- **Carpeta de ejecución**: `out/regulation/<genoma>/` (o `out/regulation/` si la salida no es por genoma).
- **Manifiesto**: cada ejecución deja `run_manifest.json` con el contrato, las opciones, las entradas, las salidas, las métricas y los créditos (ver `modules/store.py`).

### Créditos

- **BSGatlas** (`SRC:bsgatlas`) — curaduría regulatoria (decorador `@credit`) · [https://bsgatlas.raikowski.com/](https://bsgatlas.raikowski.com/)
- **DBTBS** (`SRC:dbtbs`) — curaduría regulatoria (decorador `@credit`) · [http://dbtbs.hgc.jp/](http://dbtbs.hgc.jp/)
- **DIAMOND** (`SRC:diamond`) — dominios y homología (decorador `@credit`) · [https://github.com/bbuchfink/diamond](https://github.com/bbuchfink/diamond)
- **HMMER** (`SRC:hmmer`) — dominios y homología (decorador `@credit`) · [http://hmmer.org/](http://hmmer.org/)
- **Pfam / InterPro** (`SRC:pfam`) — dominios y homología (decorador `@credit`) · [https://www.ebi.ac.uk/interpro/](https://www.ebi.ac.uk/interpro/)
- **RegulonDB** (`SRC:regulondb`) — curaduría regulatoria (decorador `@credit`) · [https://regulondb.ccg.unam.mx/](https://regulondb.ccg.unam.mx/)
- **Rhea** (`SRC:rhea`) — reacciones (decorador `@credit`) · [https://www.rhea-db.org/](https://www.rhea-db.org/)
- **ViennaRNA** (`SRC:viennarna`) — horquillas de terminación (decorador `@credit`) · [https://www.tbi.univie.ac.at/RNA/](https://www.tbi.univie.ac.at/RNA/)

### Benchmark

| Estado | Dataset | Métrica | Valor | Fuente |
|---|---|---|---|---|
| partial | RegulonDB K-12 | F1 de operones | 0,798 (gen) / 0,771 (intervalo) | `docs/OPERON_BENCHMARK.md` |

### GUI

- Autodescubierto en la página **Módulos** (`modules/registry.py`); no hay registro central que editar.
- **4 opciones**: `rules`, `hairpins`, `suspects`, `tss_tts`.
- Botón de ejecución: «Resumir regulación»; `input_kind=genome`.

### Enlaces

- [`module.py`](module.py) — contrato y ejecución.
- [`docs/MODULE_CONTRACT.md`](../../docs/MODULE_CONTRACT.md) — plantilla y ciclo de vida de un módulo.
- [`docs/MODULE_REGISTRY.md`](../../docs/MODULE_REGISTRY.md) — registro generado (contrato + DAG).
- [`docs/CREDITS_MODULES.md`](../../docs/CREDITS_MODULES.md) — créditos por módulo y cobertura.
- [`provenance/sources.tsv`](../../provenance/sources.tsv) — registro de fuentes.

<!-- auto:contract:end -->
