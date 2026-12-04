# Anotación de FASTA (`annotation`)

> **Última modificación:** 2026-11-27
> **Tipo:** módulo GUI · **Orden:** 10 · **Categoría:** anotación
> **Fuente de verdad del comportamiento:** [`module.py`](module.py) y
> `webapp/annotator.py`.

## Qué hace

Convierte un FASTA —plano o gzip, uno o varios genomas— en una anotación de
partida: CDS con pyrodigal, tRNA con tRNAscan-SE, rRNA con Infernal/Rfam
(respaldo barrnap), ORFs candidatos en huecos no anotados y desiertos de
anotación. Es la puerta de entrada del pipeline: sin CDS no hay proteínas y,
sin proteínas, los módulos de metabolismo, estructura y regulación se quedan
sin insumo.

No es un anotador de función. La función se añade después con DIAMOND,
InterPro/Pfam, GO, Rhea y estructura. Aquí solo se delimitan las features y se
declara la evidencia de cada una.

## Entradas

| Entrada | Obligatoria | Formato |
|---|---|---|
| FASTA del genoma | sí | `.fna`, `.fa`, `.fasta`, `.fas`, `.gz`; uno o varios |
| Modelo pyrodigal | no | el que trae pyrodigal (meta para bacterias) |
| Rfam/Infernal | no | `rfam_models/*.cm` del proyecto para rRNA |
| Pesos ESM-2 | no | solo si se activa `esm` |

## Salidas

Escribe en `out/annotation/` (o el `out_root` del contexto):

| Archivo | Contenido |
|---|---|
| `<genoma>.gff3` | features: CDS, tRNA, rRNA y ORFs candidatos |
| `<genoma>.proteins.faa` | traducción de los CDS |
| `<genoma>.summary.json` | bp, GC, conteos, cobertura, desiertos |
| `<genoma>.report.md` | informe legible de la anotación |
| `comparison.json` | solo con ≥2 FASTA y `compare` activo: clusters de ORFs conservados |

## Herramientas y bases de datos

| Recurso | Uso | Licencia | Crédito |
|---|---|---|---|
| **pyrodigal** | predicción de CDS | GPL-3.0-or-later | [Hyatt et al. 2022](https://doi.org/10.1093/bioinformatics/btac032) |
| **tRNAscan-SE** | tRNA | GPL-3.0 | [Chan & Lowe 2019](https://doi.org/10.1093/nar/gky1007) |
| **Infernal / cmsearch** | rRNA contra Rfam | BSD-3-Clause | [Nawrocki & Eddy 2013](https://doi.org/10.1093/bioinformatics/btt509) |
| **Rfam** | modelos de rRNA/ncRNA | CC0 | [Rfam 15](https://doi.org/10.1093/nar/gkad1078) |
| **barrnap** | respaldo rRNA | GPL-3.0-or-later | [Seemann](https://github.com/tseemann/barrnap) |
| **ESM-2 / fair-esm** | puntuación opcional de ORFs | MIT (código); pesos: verificar | [Lin et al. 2023](https://doi.org/10.1126/science.ade2574) |

Detalle legal y citas completas: [`CREDITOS.md`](../../CREDITOS.md) y
[`THIRD_PARTY_LICENSES.md`](../../THIRD_PARTY_LICENSES.md).

## Cómo se ejecuta

```bash
# GUI: Módulos → Anotación de FASTA
# CLI equivalente:
python -m modules --selftest annotation
```

La autoprueba usa `webapp/samples/demo.fna` y exige ≥50 CDS. No descarga nada.

## Opciones

| Opción | Default | Qué controla |
|---|---|---|
| `cds` | `true` | CDS con pyrodigal; sin esto no hay análisis posterior |
| `trna` | `true` | tRNAscan-SE |
| `rrna` | `true` | rRNA con Infernal/Rfam o barrnap |
| `ghost` | `true` | ORFs en huecos no anotados |
| `esm` | `false` | puntuar ORFs con ESM-2 (CPU, lento) |
| `esm_top` | `100` | cuántos ORFs puntuar |
| `deserts` | `true` | regiones ≥3 kb sin señales de gen |
| `compare` | `true` | agrupar ORFs parecidos entre varios FASTA |
| `min_region_len` | `150` | longitud mínima de hueco (nt) |
| `min_aa` | `60` | longitud mínima de ORF (aa) |

## Límites

- pyrodigal puede partir genes con marcos alternativos o genes muy cortos; los
  ORFs de `ghost` son candidatos, no genes confirmados.
- rRNA usa la estrategia `recall` (5S con CM completo; 16S/23S localizados con
  HMM) para no penalizar la GUI. Para bordes exactos:
  `scripts/reference/reannotate_rrna.py --strategy exact`.
- `esm` no es evidencia de función: solo prioriza ORFs.
- La comparación entre genomas es por identidad de ORFs, no por ortología
  filogenética.

## Benchmark

**Estado:** `partial` · **Dataset:** 40 genomas de referencia RefSeq · **Métrica:** paridad de conteos/coordenadas CDS/tRNA/rRNA · **Valor:** diagnóstico; no precisión absoluta.

Fuente: [`docs/ANNOTATION_PARITY.md`](../../docs/ANNOTATION_PARITY.md). Registro: [`benchmarks/registry.tsv`](../../benchmarks/registry.tsv).

## Documentación relacionada

- [Anotación y pipeline](../../docs/PIPELINE_LOGIC.md)
- [Estructura del proyecto](../../docs/ARCHITECTURE.md)
- [Módulos](../README.md)
- [Créditos](../../CREDITOS.md)

<!-- auto:contract:start -->

## Contrato del módulo (generado)

> Generado por `tools/modules/docgen.py` a partir de `module.py`, `modules/artifacts.py`, `provenance/sources.tsv` y `benchmarks/registry.tsv`.
> No editar a mano: edita el contrato y ejecuta `python3 tools/modules/docgen.py --write`.

| Campo | Valor |
|---|---|
| `id` | `annotation` |
| `name` | Anotación de FASTA |
| `version` | `1.0` |
| `scope` | `species` — solo especie activa (genoma/FASTA/proteínas). |
| `modes` | `species` (Especie) |
| `input_kind` | `fasta` — FASTA (uno o varios; `.fna`, `.fa`, `.fasta`, `.fas`, `.gz`). |
| `deliverable` | `genome_annotation` |
| `experimental` | no |
| `gpu` | no |

### Entradas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `genome` | `data/genomes/{genome}.fna` | FASTA de entrada; lo aporta el usuario y puede no estar en data_root. |

### Salidas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `genome_annotation` | `data/annotations_ab_initio/{genome}/annotation.gff3` | GFF3 de CDS/tRNA/rRNA/ORFs de la anotación ab initio. |
| `proteins` | `data/annotations_ab_initio/{genome}/proteins.faa` | Proteoma derivado de la anotación. |
| `functional_annotation` | `data/annotations_ab_initio/{genome}/functional.tsv` | Función por gen (DIAMOND/Swiss-Prot) de la anotación. |

- **Principal** (`deliverable`): `genome_annotation`.
- **Carpeta de ejecución**: `out/annotation/<genoma>/` (o `out/annotation/` si la salida no es por genoma).
- **Manifiesto**: cada ejecución deja `run_manifest.json` con el contrato, las opciones, las entradas, las salidas, las métricas y los créditos (ver `modules/store.py`).

### Créditos

- **barrnap** (`SRC:barrnap`) — anotación de tRNA y rRNA (decorador `@credit`) · [https://github.com/tseemann/barrnap](https://github.com/tseemann/barrnap)
- **ESM-2 / fair-esm** (`SRC:esm2`) — puntuación de ORFs con ESM-2 (decorador `@credit`) · [https://github.com/facebookresearch/esm](https://github.com/facebookresearch/esm)
- **Infernal** (`SRC:infernal`) — anotación de tRNA y rRNA (decorador `@credit`) · [http://eddylab.org/infernal/](http://eddylab.org/infernal/)
- **pyrodigal** (`SRC:pyrodigal`) — predicción de CDS (decorador `@credit`) · [https://github.com/althonos/pyrodigal](https://github.com/althonos/pyrodigal)
- **Rfam** (`SRC:rfam`) — anotación de tRNA y rRNA (decorador `@credit`) · [https://rfam.org/](https://rfam.org/)
- **tRNAscan-SE** (`SRC:trnascan`) — anotación de tRNA y rRNA (decorador `@credit`) · [https://github.com/UCSC-LoweLab/tRNAscan-SE](https://github.com/UCSC-LoweLab/tRNAscan-SE)
- **NCBI RefSeq / GenBank** (`SRC:ncbi`) (registro de procedencia) · [https://www.ncbi.nlm.nih.gov/](https://www.ncbi.nlm.nih.gov/)
- **UniProt / Swiss-Prot** (`SRC:uniprot`) (registro de procedencia) · [https://www.uniprot.org/](https://www.uniprot.org/)

### Benchmark

| Estado | Dataset | Métrica | Valor | Fuente |
|---|---|---|---|---|
| partial | 40 genomas de referencia RefSeq | paridad de conteos/coordenadas CDS/tRNA/rRNA | diagnóstico; no precisión absoluta | `docs/ANNOTATION_PARITY.md` |

### GUI

- Autodescubierto en la página **Módulos** (`modules/registry.py`); no hay registro central que editar.
- **10 opciones**: `cds`, `trna`, `rrna`, `ghost`, `esm`, `esm_top`, `deserts`, `compare`, `min_region_len`, `min_aa`.
- Botón de ejecución: «Ejecutar módulo»; `input_kind=fasta`.

### Enlaces

- [`module.py`](module.py) — contrato y ejecución.
- [`docs/MODULE_CONTRACT.md`](../../docs/MODULE_CONTRACT.md) — plantilla y ciclo de vida de un módulo.
- [`docs/MODULE_REGISTRY.md`](../../docs/MODULE_REGISTRY.md) — registro generado (contrato + DAG).
- [`docs/CREDITS_MODULES.md`](../../docs/CREDITS_MODULES.md) — créditos por módulo y cobertura.
- [`provenance/sources.tsv`](../../provenance/sources.tsv) — registro de fuentes.

<!-- auto:contract:end -->
