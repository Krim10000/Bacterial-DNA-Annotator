# Genes fantasma (`ghost`)

> **Última modificación:** 2026-11-27
> **Tipo:** módulo GUI · **Orden:** 60 · **Categoría:** anotación
> **Fuente de verdad del comportamiento:** [`module.py`](module.py) y
> `scripts/ghost/`.

## Qué hace

Busca genes en los huecos que la anotación no cubre: enumera ORFs en los seis
marcos de las regiones intergénicas, traduce con ambigüedad IUPAC/N, puntúa
señales ligeras (codones, Shine-Dalgarno/RBS, composición, hidrofobicidad,
desorden) y, opcionalmente, añade ESM-2 y homología con DIAMOND. Devuelve
candidatos priorizados y desiertos de anotación.

No confirma genes nuevos: produce hipótesis con evidencia y un estado
(`novel`, `consensus`, `validated`, `anomalous`).

## Entradas

| Entrada | Obligatoria | Uso |
|---|---|---|
| FASTA | sí | secuencia del genoma |
| GFF de anotación | no | regiones ya cubiertas; si falta, se usan todas |
| DIAMOND DB | no | Swiss-Prot o proteomas para conservación |
| Pesos ESM-2 | no | puntuación de proteínas |

## Salidas

```text
out/ghost/ghost_candidates.tsv
out/ghost/ghost_summary.json
```

Columnas de candidatos: coordenadas, hebra, longitud, codón de inicio, RBS,
`codon_llr`, `esm_llr`, `rank`, etiqueta, evidencia y confianza.

## Herramientas y bases de datos

| Recurso | Uso | Licencia | Crédito |
|---|---|---|---|
| **pyrodigal** | anotación de CDS de partida | GPL-3.0-or-later | [Hyatt et al. 2022](https://doi.org/10.1093/bioinformatics/btac032) |
| **DIAMOND** | conservación/homología (opcional) | GPL-3.0 | [Buchfink et al. 2021](https://doi.org/10.1038/s41592-021-01101-x) |
| **Swiss-Prot / UniProt** | función de homólogos | CC BY 4.0 | [UniProt 2025](https://doi.org/10.1093/nar/gkae1010) |
| **ESM-2 / fair-esm** | puntuación de proteínas (opcional) | MIT (código); pesos: verificar | [Lin et al. 2023](https://doi.org/10.1126/science.ade2574) |
| **Pfam / HMMER** | cierre por dominio (scripts) | CC0 / BSD-3-Clause | [Mistry et al. 2021](https://doi.org/10.1093/nar/gkaa913) |

## Cómo se ejecuta

```bash
python -m modules --selftest ghost
python3 -m ghost.run --genome <GCF> --data-root data --out ./out
```

## Opciones

| Opción | Default | Qué controla |
|---|---|---|
| `min_region_len` | `150` | longitud mínima de hueco (nt) |
| `min_aa` | `60` | longitud mínima de ORF (aa) |
| `esm` | `false` | puntuar con ESM-2 (CPU, lento) |

## Límites

- Un ORF de novo sin homología ni dominio es `novel`, no un gen confirmado.
- Los seis marcos generan muchos falsos positivos; el ranking no es una
  probabilidad calibrada.
- ESM-2 prioriza, no demuestra función.
- La conservación entre genomas es por identidad, no por ortología.
- Genes muy cortos (<60 aa) y genes con marcos alternativos siguen siendo
  difíciles.

## Benchmark

**Estado:** `partial` · **Dataset:** K CDS ocultos · **Métrica:** recuperación de CDS · **Valor:** holdout interno.

Fuente: [`scripts/ghost/README.md`](../../scripts/ghost/README.md). Registro: [`benchmarks/registry.tsv`](../../benchmarks/registry.tsv).

## Documentación relacionada

- [Ghost genes (detalle)](../../scripts/ghost/README.md)
- [Lógica del pipeline](../../docs/PIPELINE_LOGIC.md)
- [Módulos](../README.md)
- [Créditos](../../CREDITOS.md)

<!-- auto:contract:start -->

## Contrato del módulo (generado)

> Generado por `tools/modules/docgen.py` a partir de `module.py`, `modules/artifacts.py`, `provenance/sources.tsv` y `benchmarks/registry.tsv`.
> No editar a mano: edita el contrato y ejecuta `python3 tools/modules/docgen.py --write`.

| Campo | Valor |
|---|---|
| `id` | `ghost` |
| `name` | Genes fantasma |
| `version` | `1.0` |
| `scope` | `species` — solo especie activa (genoma/FASTA/proteínas). |
| `modes` | `species` (Especie) |
| `input_kind` | `fasta` — FASTA (uno o varios; `.fna`, `.fa`, `.fasta`, `.fas`, `.gz`). |
| `deliverable` | `ghost_candidates` |
| `experimental` | no |
| `gpu` | no |

### Entradas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `genome` | `data/genomes/{genome}.fna` | FASTA de entrada; lo aporta el usuario y puede no estar en data_root. |

### Salidas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `ghost_candidates` | `out/<módulo>/<genoma>/ (id lógico)` | artefacto lógico sin `ArtifactSpec`; deuda declarada en `modules/artifacts.py`. |

- **Principal** (`deliverable`): `ghost_candidates`.
- **Carpeta de ejecución**: `out/ghost/<genoma>/` (o `out/ghost/` si la salida no es por genoma).
- **Manifiesto**: cada ejecución deja `run_manifest.json` con el contrato, las opciones, las entradas, las salidas, las métricas y los créditos (ver `modules/store.py`).
- **Deuda de registro**: `ghost_candidates` son ids lógicos fuera de `data_root`; ver `docs/MODULE_CONTRACT.md`.

### Créditos

- **DIAMOND** (`SRC:diamond`) — homología y anotación (decorador `@credit`) · [https://github.com/bbuchfink/diamond](https://github.com/bbuchfink/diamond)
- **ESM-2 / fair-esm** (`SRC:esm2`) — puntuación y dominios (decorador `@credit`) · [https://github.com/facebookresearch/esm](https://github.com/facebookresearch/esm)
- **HMMER** (`SRC:hmmer`) — puntuación y dominios (decorador `@credit`) · [http://hmmer.org/](http://hmmer.org/)
- **Pfam / InterPro** (`SRC:pfam`) — puntuación y dominios (decorador `@credit`) · [https://www.ebi.ac.uk/interpro/](https://www.ebi.ac.uk/interpro/)
- **pyrodigal** (`SRC:pyrodigal`) — predicción de ORFs (decorador `@credit`) · [https://github.com/althonos/pyrodigal](https://github.com/althonos/pyrodigal)
- **UniProt / Swiss-Prot** (`SRC:uniprot`) — homología y anotación (decorador `@credit`) · [https://www.uniprot.org/](https://www.uniprot.org/)

### Benchmark

| Estado | Dataset | Métrica | Valor | Fuente |
|---|---|---|---|---|
| partial | K CDS ocultos | recuperación de CDS | holdout interno | `scripts/ghost/README.md` |

### GUI

- Autodescubierto en la página **Módulos** (`modules/registry.py`); no hay registro central que editar.
- **3 opciones**: `min_region_len`, `min_aa`, `esm`.
- Botón de ejecución: «Buscar genes fantasma»; `input_kind=fasta`.

### Enlaces

- [`module.py`](module.py) — contrato y ejecución.
- [`docs/MODULE_CONTRACT.md`](../../docs/MODULE_CONTRACT.md) — plantilla y ciclo de vida de un módulo.
- [`docs/MODULE_REGISTRY.md`](../../docs/MODULE_REGISTRY.md) — registro generado (contrato + DAG).
- [`docs/CREDITS_MODULES.md`](../../docs/CREDITS_MODULES.md) — créditos por módulo y cobertura.
- [`provenance/sources.tsv`](../../provenance/sources.tsv) — registro de fuentes.

<!-- auto:contract:end -->
